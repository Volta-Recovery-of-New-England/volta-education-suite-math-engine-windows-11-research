using System.Text;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ui;

public sealed record NotesPageState(string DocumentId, string? SelectedBlockId, NoteFocusState Focus, NoteSelection? Selection, bool IsDirty)
{
    public NotesPageState Validate(NotesDocument document)
    {
        if (!DocumentId.Equals(document.Id.Value.ToString("D"), StringComparison.Ordinal)) throw new ArgumentException("Notes page document identity is invalid.");
        Focus.Validate();
        Selection?.Validate(document.BlockIds);
        if (SelectedBlockId is not null && !document.Contains(SelectedBlockId)) throw new ArgumentException("Selected note block is not present.");
        return this;
    }
}

public sealed partial class NotesPage
{
    private static readonly NoteBlockTransformService TransformService = new();
    private static readonly NoteLinkResolver LinkResolver = new();
    private static readonly NoteEmbedLifecycle EmbedLifecycle = new();
    private static readonly NoteExporter Exporter = new();
    private static readonly NoteMathRenderService MathRenderService = new();
    private readonly HistoryManager _history = new();
    private readonly NavigationState _navigation = new();
    private readonly NoteStructureIndex _structure = new();
    private readonly NoteSearchIndex _search = new();
    private readonly NotesWorkspaceContract _workspace;
    private readonly NoteAutosaveBridge? _autosave;
    private readonly string _documentId;
    private NoteFocusState _focus = new(NoteFocusOwner.Document);
    private NoteSelection? _selection;
    public NotesDocument Document => _workspace.Document;
    public NotesWorkspaceContract Workspace => _workspace;
    public NavigationState Navigation => _navigation;
    public bool IsDirty { get; private set; }
    public bool CanUndo => _history.CanUndo;
    public bool CanRedo => _history.CanRedo;
    public NotesPage(NotesWorkspaceContract workspace, NoteAutosaveBridge? autosave = null)
    {
        _workspace = workspace ?? throw new ArgumentNullException(nameof(workspace));
        _autosave = autosave;
        _documentId = Document.Id.Value.ToString("D");
        _navigation.SetWorkspace(_documentId);
        _navigation.Open(_documentId);
        _structure.Rebuild(Document);
    }
    public NotesPageState State => new NotesPageState(_documentId, Document.SelectedBlockId, _focus, _selection, IsDirty).Validate(Document);
    public IReadOnlyList<NoteHeadingState> Outline { get { _structure.Rebuild(Document); return _structure.Headings; } }
    public IReadOnlySet<string> CollapsedSections => _workspace.CollapsedSections;
    public void SelectBlock(string? blockId)
    {
        Document.Select(blockId);
        if (blockId is null) { _focus = new(NoteFocusOwner.Document); _selection = null; }
        else { _navigation.Select(_documentId); _focus = new(NoteFocusOwner.Block, blockId); _selection = new([blockId], blockId); }
    }
    public void FocusMathematicalEditor(string blockId)
    {
        if (!Document.Contains(blockId)) throw new KeyNotFoundException("The mathematical note block is not present.");
        _focus = new(NoteFocusOwner.MathematicalEditor, blockId); _selection = new([blockId], blockId);
    }
    public void Insert(NoteBlock block, int index)
    {
        var prepared = NoteBlockHydration.Prepare(block);
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("insert-note-block", () => command.Insert(prepared, index), () => command.Delete(prepared.Id)));
        MarkChanged(); _structure.Rebuild(Document); SelectBlock(prepared.Id);
    }
    public string PasteBlock(NoteBlock source, int index)
    {
        ArgumentNullException.ThrowIfNull(source);
        var copy = NoteBlockHydration.Prepare(NoteBlockClipboard.Copy(source));
        var aligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(source.Id, StringComparison.Ordinal));
        var alignedCopy = aligned is null ? null : aligned with { BlockId = copy.Id };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("paste-note-block", () =>
        {
            command.Insert(copy, index);
            if (alignedCopy is not null) _workspace.RegisterAlignedMath(alignedCopy);
        }, () =>
        {
            if (alignedCopy is not null) _workspace.RemoveAlignedMath(alignedCopy.BlockId);
            command.Delete(copy.Id);
        }));
        MarkChanged(); _structure.Rebuild(Document); SelectBlock(copy.Id);
        return copy.Id;
    }
    public void Delete(string blockId)
    {
        var existing = RequireBlock(blockId, "The note block is not present.");
        var index = Document.IndexOf(existing.Id);
        var aligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(blockId, StringComparison.Ordinal));
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("delete-note-block", () =>
        {
            command.Delete(blockId);
            _workspace.MarkBlockRemoved(blockId);
            if (aligned is not null) _workspace.RemoveAlignedMath(blockId);
        }, () =>
        {
            command.Insert(existing, index);
            _workspace.MarkBlockRestored(blockId);
            if (aligned is not null) _workspace.RegisterAlignedMath(aligned);
        }));
        MarkChanged(); _structure.Rebuild(Document); SelectBlock(null);
    }
    public void Move(string blockId, int index)
    {
        var currentIndex = Document.IndexOf(blockId);
        if (currentIndex == index)
        {
            SelectBlock(blockId);
            return;
        }
        var before = Document.Blocks;
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("move-note-block", () => command.Move(blockId, index), () => RestoreOrder(command, before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public void Transform(string blockId, NoteBlockKind kind)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind == kind)
        {
            SelectBlock(blockId);
            return;
        }
        var aligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(blockId, StringComparison.Ordinal));
        _history.Execute(new HistoryOperation("transform-note-block", () =>
        {
            TransformService.Transform(Document, blockId, kind);
            if (aligned is not null && kind != NoteBlockKind.DisplayMath) _workspace.RemoveAlignedMath(blockId);
        }, () =>
        {
            new NotesCommandSet(Document).Replace(before);
            if (aligned is not null && before.Kind == NoteBlockKind.DisplayMath) _workspace.RegisterAlignedMath(aligned);
        }));
        MarkChanged(); SelectBlock(blockId);
    }
    public void ReplaceContent(string blockId, string content)
    {
        ArgumentNullException.ThrowIfNull(content);
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind is not (NoteBlockKind.Paragraph or NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath) && string.IsNullOrWhiteSpace(content)) throw new ArgumentException("Note block content cannot be blank.", nameof(content));
        var priorAligned = before.Kind == NoteBlockKind.DisplayMath
            ? _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(blockId, StringComparison.Ordinal))
            : null;
        var effectiveContent = priorAligned is null ? content : CanonicalizeAlignedContent(content);
        var isHydrated = before.Kind == NoteBlockKind.Paragraph
            ? before.RichContent is not null
            : before.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath
                ? before.MathPresentation is not null
                : true;
        if (isHydrated && string.Equals(effectiveContent, before.Content, StringComparison.Ordinal))
        {
            SelectBlock(blockId);
            return;
        }
        var replacement = before with { Content = effectiveContent, Revision = checked(before.Revision + 1) };
        if (before.Kind == NoteBlockKind.Paragraph)
        {
            var rich = before.RichContent is null ? NoteRichTextEditing.Parse(effectiveContent).Validate() : NoteRichTextEditing.ReconcileTextMetadata(before.RichContent, effectiveContent);
            replacement = replacement with { RichContent = rich, Diagnostics = NoteRichTextEditing.Diagnostics(effectiveContent) };
        }
        else if (before.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)
        {
            var canonical = NoteMathSource.Canonicalize(effectiveContent);
            replacement = replacement with
            {
                RichContent = null,
                MathPresentation = new NoteMathPresentationState(canonical, before.MathPresentation?.Presentation ?? NoteMathPresentation.LinearSource, before.MathPresentation?.Label, before.MathPresentation?.Scale ?? 1, effectiveContent),
                Diagnostics = NoteMathSource.Diagnostics(effectiveContent)
            };
        }
        var nextAligned = priorAligned is null ? null : RebuildAlignedMath(priorAligned, effectiveContent);
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("replace-note-content", () =>
        {
            command.Replace(replacement);
            if (nextAligned is not null) _workspace.UpdateAlignedMath(nextAligned);
        }, () =>
        {
            command.Replace(before);
            if (priorAligned is not null) _workspace.UpdateAlignedMath(priorAligned);
        }));
        MarkChanged(); SelectBlock(blockId);
    }
    public void ReplaceRichContent(string blockId, NoteRichText content)
    {
        ArgumentNullException.ThrowIfNull(content);
        var storedContent = NoteRichTextEditing.Clone(content);
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind != NoteBlockKind.Paragraph) throw new InvalidOperationException("Rich content can only replace paragraph content.");
        if (before.RichContent is not null && NoteRichTextEditing.Equivalent(before.RichContent, storedContent))
        {
            SelectBlock(blockId);
            return;
        }
        var source = NoteRichTextEditing.Serialize(storedContent);
        var replacement = before with { Content = source, RichContent = storedContent, Diagnostics = NoteRichTextEditing.Diagnostics(source), Revision = checked(before.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("replace-rich-note-content", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public void SetDiagnostics(string blockId, IReadOnlyList<NoteDiagnostic>? diagnostics)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        var storedDiagnostics = diagnostics?.Select(diagnostic =>
        {
            if (diagnostic is null) throw new ArgumentException("Note diagnostics cannot contain null entries.", nameof(diagnostics));
            return diagnostic with { };
        }).ToArray();
        if ((diagnostics is null && before.Diagnostics is null) ||
            (storedDiagnostics is not null && before.Diagnostics is not null && storedDiagnostics.SequenceEqual(before.Diagnostics)))
        {
            SelectBlock(blockId);
            return;
        }
        var replacement = before with { Diagnostics = storedDiagnostics, Revision = checked(before.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("set-note-diagnostics", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public NoteMathPresentation ToggleMathPresentation(string blockId)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new InvalidOperationException("Only mathematical blocks have a presentation mode.");
        var prior = MathPresentationFor(before);
        var nextMode = prior.Presentation == NoteMathPresentation.LinearSource ? NoteMathPresentation.Rendered : NoteMathPresentation.LinearSource;
        var parsedPresentation = new MathExpressionParser().Parse(prior.EditableExpression);
        if (parsedPresentation.IsSuccess && parsedPresentation.Expression is not null)
        {
            var presentationSession = new MathPresentationSession(prior.EditableExpression,
                prior.Presentation == NoteMathPresentation.LinearSource ? MathPresentationMode.Linear : MathPresentationMode.MathPrint);
            presentationSession.SetMode(nextMode == NoteMathPresentation.Rendered ? MathPresentationMode.MathPrint : MathPresentationMode.Linear);
            nextMode = presentationSession.Mode == MathPresentationMode.MathPrint ? NoteMathPresentation.Rendered : NoteMathPresentation.LinearSource;
        }
        var replacement = before with { MathPresentation = prior with { Presentation = nextMode }, Revision = checked(before.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("toggle-note-math-presentation", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId); return nextMode;
    }

    public void SetMathLabel(string blockId, string? label)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new InvalidOperationException("Only mathematical blocks can have labels.");
        var prior = MathPresentationFor(before);
        var nextLabel = string.IsNullOrWhiteSpace(label) ? null : label.Trim();
        if (before.MathPresentation is not null && string.Equals(prior.Label, nextLabel, StringComparison.Ordinal))
        {
            SelectBlock(blockId);
            return;
        }
        var next = prior with { Label = nextLabel };
        next.Validate();
        var replacement = before with { MathPresentation = next, Revision = checked(before.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("set-note-math-label", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public void SetMathScale(string blockId, double scale)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new InvalidOperationException("Only mathematical blocks can be resized.");
        var prior = MathPresentationFor(before);
        if (before.MathPresentation is not null && prior.Scale == scale)
        {
            SelectBlock(blockId);
            return;
        }
        var next = prior with { Scale = scale };
        next.Validate();
        var replacement = before with { MathPresentation = next, Revision = checked(before.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("set-note-math-scale", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public IReadOnlyList<string> DuplicateMathLabels()
    {
        return Document.Blocks
            .Where(block => block.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)
            .Select(block => block.MathPresentation?.Label)
            .Where(label => !string.IsNullOrWhiteSpace(label))
            .GroupBy(label => label!, StringComparer.Ordinal)
            .Where(group => group.Count() > 1)
            .Select(group => group.Key)
            .OrderBy(label => label, StringComparer.Ordinal)
            .ToArray();
    }
    public void RenumberMathLabels(string prefix = "eq-")
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(prefix);
        var mathBlocks = Document.Blocks.Where(block => block.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath).Where(block => !string.IsNullOrWhiteSpace(block.MathPresentation?.Label)).ToArray();
        var replacements = mathBlocks.Select((block, index) => block with { MathPresentation = (block.MathPresentation ?? new NoteMathPresentationState(NoteMathSource.Canonicalize(block.Content), SourceExpression: block.Content)) with { Label = $"{prefix}{index + 1}" }, Revision = checked(block.Revision + 1) }).Where((replacement, index) => !string.Equals(mathBlocks[index].MathPresentation?.Label, replacement.MathPresentation?.Label, StringComparison.Ordinal)).ToArray();
        if (replacements.Length == 0) return;
        var before = replacements.ToDictionary(block => block.Id, block => Document.GetBlock(block.Id));
        foreach (var replacement in replacements) replacement.Validate();
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("renumber-note-math-labels", () => { foreach (var replacement in replacements) command.Replace(replacement); }, () => { foreach (var block in before.Values) command.Replace(block); }));
        MarkChanged(); SelectBlock(replacements[0].Id);
    }
    public string CopyMathSource(string blockId)
    {
        var block = RequireBlock(blockId, "The note block is not present.");
        if (block.Kind == NoteBlockKind.Paragraph)
        {
            var rich = block.RichContent ?? NoteRichTextEditing.Parse(block.Content).Validate();
            var mathSpans = rich.Spans.Where(span => span.Kind == NoteInlineSpanKind.InlineMath).ToArray();
            return mathSpans.Length switch
            {
                0 => block.Content,
                1 => mathSpans[0].Source,
                _ => string.Join('\n', mathSpans.Select(span => span.Source)),
            };
        }
        return block.Kind == NoteBlockKind.InlineMath && block.RichContent is not null
            ? block.RichContent.EditableMathSource()
            : block.MathPresentation?.EditableExpression ?? block.Content;
    }
    public string CopyInlineMathSource(string blockId, int mathOrdinal)
    {
        var block = RequireBlock(blockId, "The note block is not present.");
        if (block.Kind != NoteBlockKind.Paragraph) throw new InvalidOperationException("Inline math spans require a paragraph block.");
        var rich = block.RichContent ?? NoteRichTextEditing.Parse(block.Content).Validate();
        var mathSpans = rich.Spans.Where(span => span.Kind == NoteInlineSpanKind.InlineMath).ToArray();
        if (mathOrdinal < 0 || mathOrdinal >= mathSpans.Length) throw new ArgumentOutOfRangeException(nameof(mathOrdinal));
        return mathSpans[mathOrdinal].Source;
    }
    public NoteMathRenderResult RenderMathBlock(string blockId, IMathRenderer renderer, double availableWidth) => MathRenderService.RenderBlock(RequireBlock(blockId, "The note block is not present."), renderer, availableWidth);
    public NoteMathRenderResult RenderInlineMath(string blockId, IMathRenderer renderer, double availableWidth) => MathRenderService.RenderInlineMath(RequireBlock(blockId, "The note block is not present."), renderer, availableWidth);
    public void SetParagraphTextMetadata(string blockId, string key, string value)
    {
        var before = RequireBlock(blockId, "The note block is not present.");
        if (before.Kind != NoteBlockKind.Paragraph) throw new InvalidOperationException("Text metadata can only be applied to paragraph blocks.");
        var rich = before.RichContent ?? NoteRichTextEditing.Parse(before.Content).Validate();
        ArgumentException.ThrowIfNullOrWhiteSpace(key);
        ArgumentNullException.ThrowIfNull(value);
        if (key is not (NoteInlineSpanMetadata.Emphasis or NoteInlineSpanMetadata.Code or NoteInlineSpanMetadata.Link)) throw new ArgumentException("The text metadata key is not supported.", nameof(key));
        var desiredValue = string.IsNullOrWhiteSpace(value) ? null : value;
        var textSpans = rich.Spans.Where(span => span.Kind == NoteInlineSpanKind.Text).ToArray();
        if (textSpans.Length == 0 || textSpans.All(span =>
            (span.Metadata?.TryGetValue(key, out var existingValue) == true ? existingValue : null) == desiredValue))
        {
            SelectBlock(blockId);
            return;
        }
        var replacement = before with
        {
            RichContent = NoteRichTextEditing.WithTextMetadata(rich, key, value),
            Diagnostics = NoteRichTextEditing.Diagnostics(before.Content),
            Revision = checked(before.Revision + 1)
        };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("set-note-text-metadata", () => command.Replace(replacement), () => command.Replace(before)));
        MarkChanged(); SelectBlock(blockId);
    }
    public void Split(string blockId, int offset, string rightId)
    {
        var before = Document.Blocks;
        var aligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(blockId, StringComparison.Ordinal));
        var command = new NotesCommandSet(Document);
        if (aligned is null)
        {
            _history.Execute(new HistoryOperation("split-note-block", () => command.Split(blockId, offset, rightId), () => RestoreOrder(command, before)));
        }
        else
        {
            var source = RequireBlock(blockId, "The note block is not present.");
            if (source.Kind != NoteBlockKind.DisplayMath) throw new InvalidOperationException("Aligned math requires a display-math block.");
            DisplayMathSplitSeparatorStart(source.Content, offset);
            var normalizedSource = CanonicalizeAlignedContent(source.Content);
            var normalizedOffset = CanonicalizeAlignedContent(source.Content[..offset]).Length;
            var separatorStart = DisplayMathSplitSeparatorStart(normalizedSource, normalizedOffset);
            var leftContent = normalizedSource[..separatorStart];
            var rightContent = normalizedSource[normalizedOffset..];
            var left = NotesCommandSet.RebuildContent(source, leftContent, source.Id, checked(source.Revision + 1), preserveMathPresentation: true);
            var right = NotesCommandSet.RebuildContent(source, rightContent, rightId, 1, preserveMathPresentation: false);
            var leftAligned = RebuildAlignedMath(aligned, leftContent);
            var rightAligned = RebuildAlignedMath(aligned with { BlockId = rightId }, rightContent);
            var index = Document.IndexOf(blockId);
            _history.Execute(new HistoryOperation("split-note-block", () =>
            {
                command.Replace(left);
                command.Insert(right, index + 1);
                _workspace.UpdateAlignedMath(leftAligned);
                _workspace.RegisterAlignedMath(rightAligned);
            }, () =>
            {
                _workspace.RemoveAlignedMath(leftAligned.BlockId);
                _workspace.RemoveAlignedMath(rightAligned.BlockId);
                RestoreOrder(command, before);
                _workspace.RegisterAlignedMath(aligned);
            }));
        }
        MarkChanged(); SelectBlock(rightId);
    }
    public void Merge(string leftId, string rightId)
    {
        var before = Document.Blocks;
        var leftAligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(leftId, StringComparison.Ordinal));
        var rightAligned = _workspace.AlignedMath.SingleOrDefault(item => item.BlockId.Equals(rightId, StringComparison.Ordinal));
        var hasAlignedState = leftAligned is not null || rightAligned is not null;
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("merge-note-block", () =>
        {
            command.Merge(leftId, rightId);
            if (hasAlignedState)
            {
                var mergedBlock = Document.GetBlock(leftId);
                var normalizedContent = CanonicalizeAlignedContent(mergedBlock.Content);
                if (!string.Equals(normalizedContent, mergedBlock.Content, StringComparison.Ordinal))
                {
                    mergedBlock = NotesCommandSet.RebuildContent(mergedBlock, normalizedContent, mergedBlock.Id, checked(mergedBlock.Revision + 1), preserveMathPresentation: true);
                    command.Replace(mergedBlock);
                }
                var seed = leftAligned ?? rightAligned!;
                var anchors = (leftAligned?.AlignmentAnchors ?? [])
                    .Concat(rightAligned?.AlignmentAnchors ?? [])
                    .ToArray();
                var merged = RebuildAlignedMath(seed with { BlockId = leftId, AlignmentAnchors = anchors.Length == 0 ? seed.AlignmentAnchors : anchors }, mergedBlock.Content);
                if (leftAligned is null) _workspace.RegisterAlignedMath(merged); else _workspace.UpdateAlignedMath(merged);
                if (rightAligned is not null) _workspace.RemoveAlignedMath(rightId);
            }
        }, () =>
        {
            if (hasAlignedState) _workspace.RemoveAlignedMath(leftId);
            RestoreOrder(command, before);
            if (leftAligned is not null) _workspace.RegisterAlignedMath(leftAligned);
            if (rightAligned is not null) _workspace.RegisterAlignedMath(rightAligned);
        }));
        MarkChanged(); SelectBlock(leftId);
    }
    public void ToggleSection(string headingBlockId)
    {
        _workspace.SetSectionCollapsed(headingBlockId, !_workspace.CollapsedSections.Contains(headingBlockId));
        MarkChanged();
    }
    public NoteBlock NavigateToHeading(string headingBlockId)
    {
        var heading = LinkResolver.Resolve(Document, new NoteLinkTarget(headingBlockId, "outline-navigation"));
        if (heading.Kind != NoteBlockKind.Heading) throw new InvalidOperationException("Outline targets must be heading blocks.");
        SelectBlock(heading.Id); return heading;
    }
    public NoteLinkTarget CreateInternalLink(string blockId, string linkId)
    {
        var target = new NoteLinkTarget(blockId, linkId).Validate();
        _ = LinkResolver.Resolve(Document, target);
        _workspace.RegisterInternalLink(new NoteInternalLinkState(linkId, blockId));
        MarkChanged(); return target;
    }
    public NoteInternalLinkState CreateCrossNoteLink(string targetDocumentId, string targetBlockId, string linkId)
    {
        var target = new NoteLinkTarget(targetBlockId, linkId, targetDocumentId).Validate();
        var state = new NoteInternalLinkState(linkId, target.TargetBlockId, NoteInternalLinkReferenceState.Linked, target.TargetDocumentId);
        _workspace.RegisterInternalLink(state);
        MarkChanged();
        return state;
    }
    public NoteBlock NavigateToInternalLink(string linkId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(linkId);
        if (!_workspace.TryGetInternalLink(linkId, out var link)) throw new KeyNotFoundException("The internal note link is not registered.");
        if (link.State == NoteInternalLinkReferenceState.BrokenReference) throw new InvalidOperationException("The internal note link target is broken.");
        if (link.TargetDocumentId is not null) throw new InvalidOperationException("Cross-note links require a multi-note resolver.");
        var target = LinkResolver.Resolve(Document, new NoteLinkTarget(link.TargetBlockId, link.LinkId));
        SelectBlock(target.Id);
        return target;
    }
    public void SetOrganization(NoteOrganizationMetadata? organization)
    {
        _workspace.SetOrganization(organization);
        MarkChanged();
    }
    public void Undo() { _history.Undo(); MarkChanged(); }
    public void Redo() { _history.Redo(); MarkChanged(); }
    public void MarkSaved() => IsDirty = false;
    public void Rename(string title)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(title);
        var previous = Document.Title;
        if (string.Equals(previous, title, StringComparison.Ordinal))
        {
            return;
        }
        _history.Execute(new HistoryOperation("rename-note", () => Document.Rename(title), () => Document.Rename(previous)));
        MarkChanged();
    }
    public void InsertRichParagraph(NoteRichText content, int index)
    {
        var storedContent = NoteRichTextEditing.Clone(content);
        var source = NoteRichTextEditing.Serialize(storedContent);
        var block = new NoteBlock(Guid.NewGuid().ToString("N"), NoteBlockKind.Paragraph, source, NoteReferenceCollections.Empty)
        {
            RichContent = storedContent,
            Diagnostics = NoteRichTextEditing.Diagnostics(source)
        };
        Insert(block, index);
    }
    public NoteTableState InsertTable(NoteTableState table, int index)
    {
        table.Validate();
        IReadOnlyList<NoteReference> references = table.DatasetReference is { } dataset ? [dataset] : Array.Empty<NoteReference>();
        var block = new NoteBlock(table.BlockId, NoteBlockKind.Table, FormatTableContent(table), references);
        Insert(block, index);
        _workspace.RegisterTable(table);
        return table;
    }
    public NoteTableState EditTable(NoteTableState table)
    {
        table.Validate();
        if (!_workspace.TryGetTable(table.BlockId, out var prior)) throw new KeyNotFoundException("Table state is not registered.");
        var block = Document.GetBlock(table.BlockId);
        var replacement = block with { Content = FormatTableContent(table), Revision = checked(block.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("edit-note-table", () => { command.Replace(replacement); _workspace.UpdateTable(table); }, () => { command.Replace(block); _workspace.UpdateTable(prior); }));
        MarkChanged(); SelectBlock(table.BlockId); return table;
    }
    public NoteListState InsertList(NoteListState list, int index)
    {
        list.Validate(Document.Blocks);
        var block = new NoteBlock(list.BlockId, NoteBlockKind.List, string.Join("\n", list.ItemBlockIds), NoteReferenceCollections.Empty);
        Insert(block, index);
        _workspace.RegisterList(list);
        return list;
    }
    public NoteListState EditList(NoteListState list)
    {
        list.Validate(Document.Blocks);
        if (!_workspace.TryGetList(list.BlockId, out var prior)) throw new KeyNotFoundException("List state is not registered.");
        var block = Document.GetBlock(list.BlockId);
        var replacement = block with { Content = string.Join("\n", list.ItemBlockIds), Revision = checked(block.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("edit-note-list", () => { command.Replace(replacement); _workspace.UpdateList(list); }, () => { command.Replace(block); _workspace.UpdateList(prior); }));
        MarkChanged(); SelectBlock(list.BlockId); return list;
    }
    public NoteAlignedMathState InsertAlignedMath(NoteAlignedMathState aligned, int index)
    {
        aligned.Validate();
        var block = NoteBlockHydration.Prepare(new NoteBlock(aligned.BlockId, NoteBlockKind.DisplayMath, string.Join("\n", aligned.Rows), NoteReferenceCollections.Empty));
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("insert-aligned-math", () =>
        {
            command.Insert(block, index);
            _workspace.RegisterAlignedMath(aligned);
        }, () =>
        {
            _workspace.RemoveAlignedMath(aligned.BlockId);
            command.Delete(aligned.BlockId);
        }));
        MarkChanged(); _structure.Rebuild(Document); SelectBlock(aligned.BlockId); return aligned;
    }
    public NoteCalculationState EvaluateCalculation(NotesCalculationService calculations, string canonicalInput, EvaluationContext context, NoteCalculationMode mode = NoteCalculationMode.Historical, IReadOnlyDictionary<string, string>? dependencies = null)
    {
        ArgumentNullException.ThrowIfNull(calculations); ArgumentNullException.ThrowIfNull(context);
        var block = new NoteBlock(Guid.NewGuid().ToString("N"), NoteBlockKind.Calculation, canonicalInput, NoteReferenceCollections.Empty);
        Insert(block, Document.BlockCount);
        var state = calculations.Evaluate(block.Id, canonicalInput, context, mode, dependencies);
        _workspace.RegisterCalculation(state);
        if (!string.IsNullOrWhiteSpace(state.Diagnostic)) SetDiagnostics(block.Id, [new NoteDiagnostic("calculation.failed", state.Diagnostic, 0, canonicalInput.Length)]);
        return state;
    }
    public NoteCalculationAttempt TryEvaluateCalculation(NotesCalculationService calculations, string canonicalInput, EvaluationContext context, NoteCalculationMode mode = NoteCalculationMode.Historical, IReadOnlyDictionary<string, string>? dependencies = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(calculations); ArgumentNullException.ThrowIfNull(context);
        var blockId = Guid.NewGuid().ToString("N");
        var attempt = calculations.TryEvaluate(blockId, canonicalInput, context, mode, dependencies, cancellationToken);
        if (attempt.Outcome == NoteCalculationOutcome.Completed)
        {
            var block = new NoteBlock(blockId, NoteBlockKind.Calculation, canonicalInput, NoteReferenceCollections.Empty);
            Insert(block, Document.BlockCount);
            _workspace.RegisterCalculation(attempt.Calculation!);
            if (!string.IsNullOrWhiteSpace(attempt.Calculation!.Diagnostic)) SetDiagnostics(blockId, [new NoteDiagnostic("calculation.failed", attempt.Calculation.Diagnostic, 0, canonicalInput.Length)]);
        }
        return attempt;
    }
    public NoteCalculationState ReevaluateCalculation(NotesCalculationService calculations, string blockId, EvaluationContext context)
    {
        ArgumentNullException.ThrowIfNull(calculations); ArgumentNullException.ThrowIfNull(context);
        if (!_workspace.TryGetCalculation(blockId, out var previous)) throw new KeyNotFoundException("Calculation state is not registered.");
        var next = calculations.Reevaluate(previous, context);
        _workspace.UpdateCalculation(next); MarkChanged(); SelectBlock(blockId); return next;
    }
    public NoteCalculationExpansion SetCalculationExpansion(string blockId, NoteCalculationExpansion expansion)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId); ArgumentNullException.ThrowIfNull(expansion); expansion.Validate();
        var block = RequireBlock(blockId, "Calculation block is not present.");
        if (block.Kind != NoteBlockKind.Calculation) throw new KeyNotFoundException("Calculation block is not present.");
        var replacement = block with { CalculationExpansion = expansion, Revision = checked(block.Revision + 1) };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("set-calculation-expansion", () => command.Replace(replacement), () => command.Replace(block)));
        MarkChanged(); SelectBlock(blockId); return expansion;
    }
    public void ReuseCalculationResult(NotesCalculationService calculations, string sourceBlockId, string targetBlockId)
    {
        ArgumentNullException.ThrowIfNull(calculations);
        if (!_workspace.TryGetCalculation(sourceBlockId, out var source)) throw new KeyNotFoundException("Source calculation state is not registered.");
        var target = RequireBlock(targetBlockId, "Target note block is not present.");
        if (target.Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath or NoteBlockKind.Calculation)) throw new InvalidOperationException("Calculation results can only be reused by mathematical blocks.");
        ReplaceContent(targetBlockId, calculations.CanonicalResult(source));
    }
    public NoteEmbedState AddEmbed(NoteEmbedResolver resolver, string sourceObjectId, string sourceRevision, string embedKind)
        => AddEmbed(resolver, sourceObjectId, sourceRevision, embedKind, NoteBlockKind.GraphReference);
    public NoteEmbedState AddEmbed(NoteEmbedResolver resolver, string sourceObjectId, string sourceRevision, string embedKind, NoteBlockKind blockKind)
    {
        ArgumentNullException.ThrowIfNull(resolver);
        if (blockKind is not (NoteBlockKind.GraphReference or NoteBlockKind.GeometryReference or NoteBlockKind.StatisticsReference)) throw new ArgumentException("Embed blocks require a graph, geometry, or statistics reference kind.", nameof(blockKind));
        var blockId = Guid.NewGuid().ToString("N");
        var state = resolver.Resolve(new NoteEmbedState(blockId, new NoteReference(sourceObjectId, sourceRevision), embedKind));
        var block = new NoteBlock(blockId, blockKind, embedKind, [state.Reference]);
        Insert(block, Document.BlockCount);
        try
        {
            _workspace.RegisterEmbed(state);
            return state;
        }
        catch
        {
            Document.Remove(block.Id);
            throw;
        }
    }
    public NoteSourceNavigationRequest NavigateToEmbedSource(string embedBlockId)
    {
        if (!_workspace.TryGetEmbed(embedBlockId, out var embed)) throw new KeyNotFoundException("Embed state is not registered.");
        if (embed.Reference.State is NoteReferenceState.BrokenReference or NoteReferenceState.ProviderUnavailable) throw new InvalidOperationException("The embed source cannot be navigated because its reference is unavailable.");
        var request = new NoteSourceNavigationRequest(embed.Reference.SourceObjectId, embed.Reference.SourceRevision, embed.BlockId).Validate();
        _navigation.Open(request.SourceObjectId);
        return request;
    }
    public NoteEmbedState FreezeEmbed(string embedBlockId, string snapshot, DateTimeOffset capturedAt)
    {
        if (!_workspace.TryGetEmbed(embedBlockId, out var current)) throw new KeyNotFoundException("Embed state is not registered.");
        var frozenReference = EmbedLifecycle.Freeze(current.Reference, snapshot, capturedAt);
        var priorBlock = RequireBlock(embedBlockId, "Embed block is not present.");
        var replacementBlock = priorBlock with { References = [frozenReference], Revision = checked(priorBlock.Revision + 1) };
        var next = current with { Reference = frozenReference };
        var command = new NotesCommandSet(Document);
        _history.Execute(new HistoryOperation("freeze-note-embed", () => { command.Replace(replacementBlock); _workspace.UpdateEmbed(next); }, () => { command.Replace(priorBlock); _workspace.UpdateEmbed(current); }));
        MarkChanged(); SelectBlock(embedBlockId); return next;
    }
    public IReadOnlyList<string> Search(string query) { _search.Rebuild(Document); return _search.Search(query); }
    public NoteExportResult Export(NoteExportProfile profile) => Exporter.Export(Document, profile);
    public string Save(IWorkspaceSerializer serializer)
    {
        ArgumentNullException.ThrowIfNull(serializer);
        var workspace = new WorkspaceAggregate(WorkspaceIdentity.Create(), new("Notes", DateTimeOffset.UtcNow, DateTimeOffset.UtcNow));
        workspace.Attach(_workspace.ToMathDocument());
        var content = serializer.Serialize(workspace); MarkSaved(); return content;
    }
    public string CaptureRecovery(NoteRecoveryBridge recovery, IWorkspaceSerializer serializer)
    {
        ArgumentNullException.ThrowIfNull(recovery); ArgumentNullException.ThrowIfNull(serializer);
        var workspace = new WorkspaceAggregate(WorkspaceIdentity.Create(), new("Notes", DateTimeOffset.UtcNow, DateTimeOffset.UtcNow));
        workspace.Attach(_workspace.ToMathDocument());
        return recovery.Capture(workspace);
    }
    public Task FlushAutosaveAsync(CancellationToken cancellationToken = default) => _autosave?.FlushAsync(cancellationToken) ?? Task.CompletedTask;
    private void MarkChanged()
    {
        IsDirty = true;
        _autosave?.MarkPersistentEdit();
    }
    private NoteBlock RequireBlock(string blockId, string error)
    {
        if (!Document.Contains(blockId)) throw new KeyNotFoundException(error);
        return Document.GetBlock(blockId);
    }
    private static NoteMathPresentationState MathPresentationFor(NoteBlock block) => block.MathPresentation ?? new(NoteMathSource.Canonicalize(block.Content), SourceExpression: block.Content);
    private static NoteAlignedMathState RebuildAlignedMath(NoteAlignedMathState prior, string content)
    {
        var rows = content.Split('\n').Select(row => row.EndsWith('\r') ? row[..^1] : row).ToArray();
        if (rows.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Aligned mathematical rows cannot be blank.", nameof(content));
        var fallbackAnchor = prior.AlignmentAnchors[^1];
        var anchors = rows.Select((_, index) => index < prior.AlignmentAnchors.Count ? prior.AlignmentAnchors[index] : fallbackAnchor).ToArray();
        return new NoteAlignedMathState(prior.BlockId, rows, anchors).Validate();
    }
    private static string CanonicalizeAlignedContent(string content) => content.Replace("\r\n", "\n", StringComparison.Ordinal).Replace('\r', '\n');
    private static int DisplayMathSplitSeparatorStart(string content, int offset)
    {
        if (offset <= 0 || offset >= content.Length || content[offset - 1] != '\n')
            throw new ArgumentOutOfRangeException(nameof(offset), "Aligned display math can only split between rows.");
        var separatorStart = offset - 1;
        if (separatorStart > 0 && content[separatorStart - 1] == '\r') separatorStart--;
        return separatorStart;
    }
    private static string FormatTableContent(NoteTableState table)
    {
        if (table.Rows.Count == 0) return string.Empty;
        var content = new StringBuilder();
        for (var rowIndex = 0; rowIndex < table.Rows.Count; rowIndex++)
        {
            if (rowIndex > 0) content.Append('\n');
            var row = table.Rows[rowIndex];
            for (var cellIndex = 0; cellIndex < row.Count; cellIndex++)
            {
                if (cellIndex > 0) content.Append(" | ");
                content.Append(row[cellIndex]);
            }
        }
        return content.ToString();
    }
    private void RestoreOrder(NotesCommandSet command, IReadOnlyList<NoteBlock> state)
    {
        foreach (var current in Document.Blocks) command.Delete(current.Id);
        var index = 0;
        foreach (var block in state) command.Insert(block, index++);
    }
}
