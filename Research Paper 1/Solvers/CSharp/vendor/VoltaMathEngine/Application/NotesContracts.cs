using System.Collections.Frozen;
using System.Collections.ObjectModel;
using System.Text;
using System.Text.Json;
using System.Text.Json.Serialization;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Application;

public enum NoteBlockKind { Paragraph, Heading, InlineMath, DisplayMath, Calculation, Table, List, GraphReference, GeometryReference, StatisticsReference }
public enum NoteReferenceState { Linked, FrozenSnapshot, BrokenReference, ProviderUnavailable }
public enum NoteFocusOwner { None, Document, Block, MathematicalEditor }

public sealed record NoteSnapshotMetadata(string CaptureContext, string SemanticStatus, string Assumptions, string Units, string Uncertainty, string SourceVersion)
{
    public NoteSnapshotMetadata Validate() => string.IsNullOrWhiteSpace(CaptureContext) || string.IsNullOrWhiteSpace(SemanticStatus) || string.IsNullOrWhiteSpace(Assumptions) || string.IsNullOrWhiteSpace(Units) || string.IsNullOrWhiteSpace(Uncertainty) || string.IsNullOrWhiteSpace(SourceVersion) ? throw new ArgumentException("Frozen snapshot metadata requires context, semantic status, assumptions, units, uncertainty, and source version.") : this;
}
public sealed record NoteReference(string SourceObjectId, string SourceRevision, NoteReferenceState State = NoteReferenceState.Linked, string? Snapshot = null, DateTimeOffset? CapturedAt = null, NoteSnapshotMetadata? SnapshotMetadata = null)
{
    public NoteReference Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceObjectId) || string.IsNullOrWhiteSpace(SourceRevision)) throw new ArgumentException("Note references require stable source identity and revision.");
        if (!Enum.IsDefined(State) || State == NoteReferenceState.FrozenSnapshot && string.IsNullOrWhiteSpace(Snapshot)) throw new ArgumentException("Note references require a supported state and frozen references require snapshot content.");
        if (State != NoteReferenceState.FrozenSnapshot && Snapshot is not null) throw new ArgumentException("Only frozen note references may contain snapshot content.");
        if (State == NoteReferenceState.FrozenSnapshot && CapturedAt is null) throw new ArgumentException("Frozen note references require capture time.");
        if (State == NoteReferenceState.FrozenSnapshot && SnapshotMetadata is null) throw new ArgumentException("Frozen note references require capture metadata.");
        if (State != NoteReferenceState.FrozenSnapshot && SnapshotMetadata is not null) throw new ArgumentException("Only frozen note references may contain snapshot metadata.");
        SnapshotMetadata?.Validate();
        return this;
    }
}

public sealed record NoteBlock(string Id, NoteBlockKind Kind, string Content, IReadOnlyList<NoteReference>? References = null, long Revision = 1, string? ParentId = null, int IndentLevel = 0)
{
    public NoteRichText? RichContent { get; init; }
    public NoteMathPresentationState? MathPresentation { get; init; }
    public NoteCalculationExpansion? CalculationExpansion { get; init; }
    public IReadOnlyList<NoteDiagnostic>? Diagnostics { get; init; }
    public NoteBlock Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !Enum.IsDefined(Kind) || string.IsNullOrWhiteSpace(Content) && Kind is not (NoteBlockKind.Paragraph or NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath) || Revision < 1 || IndentLevel < 0 || string.Equals(Id, ParentId, StringComparison.Ordinal)) throw new ArgumentException("Note blocks require stable identity, supported kind, content, and valid structure metadata.");
        if (References is null) throw new ArgumentException("Note block references are required and cannot contain null entries.");
        foreach (var reference in References)
        {
            if (reference is null) throw new ArgumentException("Note block references are required and cannot contain null entries.");
            reference.Validate();
        }
        if (RichContent is not null)
        {
            RichContent.Validate();
            if (Kind != NoteBlockKind.Paragraph) throw new ArgumentException("Rich content requires a paragraph block.");
            if (!string.Equals(NoteRichTextEditing.Serialize(RichContent), Content, StringComparison.Ordinal)) throw new ArgumentException("Paragraph rich content must serialize to its block content.");
        }
        if (MathPresentation is not null)
        {
            MathPresentation.Validate();
            if (Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new ArgumentException("Math presentation state requires a math block.");
            if (!string.Equals(MathPresentation.EditableExpression, Content, StringComparison.Ordinal)) throw new ArgumentException("Math presentation source must match its block content.");
        }
        if (CalculationExpansion is not null) { CalculationExpansion.Validate(); if (Kind != NoteBlockKind.Calculation) throw new ArgumentException("Calculation expansion requires a calculation block."); }
        if (Diagnostics is not null)
            foreach (var diagnostic in Diagnostics)
            {
                if (diagnostic is null) throw new ArgumentException("Note diagnostics cannot contain null entries.");
                diagnostic.Validate();
                if ((long)diagnostic.SourceStart + diagnostic.SourceLength > Content.Length) throw new ArgumentException("Note diagnostics must remain within their block content.");
            }
        return this;
    }
}

public sealed record NoteDiagnostic(string Code, string Message, int SourceStart, int SourceLength, ErrorSeverity Severity = ErrorSeverity.Error)
{
    public NoteDiagnostic Validate()
    {
        if (string.IsNullOrWhiteSpace(Code) || string.IsNullOrWhiteSpace(Message) || SourceStart < 0 || SourceLength < 0) throw new ArgumentException("Note diagnostics require code, message, and non-negative source span.");
        return this;
    }
}

public sealed record NotesDocumentState(string Id, string Title, IReadOnlyList<NoteBlock> Blocks, string? SelectedBlockId = null, long Revision = 1, IReadOnlyList<NoteCalculationState>? Calculations = null, IReadOnlyList<NoteEmbedState>? Embeds = null, IReadOnlyList<NoteTableState>? Tables = null, IReadOnlyList<NoteListState>? Lists = null, IReadOnlyList<NoteScratchworkState>? Scratchwork = null, IReadOnlyList<NoteColumnLayout>? ColumnLayouts = null, IReadOnlyList<NoteAlignedMathState>? AlignedMath = null, IReadOnlyList<string>? CollapsedSectionIds = null, NoteOrganizationMetadata? Organization = null, IReadOnlyDictionary<string, string>? ExtensionData = null, IReadOnlyList<NoteInternalLinkState>? InternalLinks = null, string SchemaVersion = "notes/1")
{
    public NotesDocumentState Validate()
    {
        if (SchemaVersion != "notes/1" || string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Title) || Blocks is null || Revision < 1) throw new ArgumentException("Notes documents require a supported schema, stable identity, title, blocks, and revision.");
        var blocksById = new Dictionary<string, NoteBlock>(Blocks.Count, StringComparer.Ordinal);
        var identities = new HashSet<string>(Blocks.Count, StringComparer.Ordinal);
        foreach (var block in Blocks)
        {
            if (block is null) throw new ArgumentException("Notes documents cannot contain null blocks.");
            if (!blocksById.TryAdd(block.Id, block) || !identities.Add(block.Id)) throw new ArgumentException("Note block identities must be unique.");
        }
        foreach (var block in Blocks) block.Validate();
        if (SelectedBlockId is not null && !blocksById.ContainsKey(SelectedBlockId)) throw new ArgumentException("Selected note block does not exist.");
        var completedParentChains = new HashSet<string>(blocksById.Count, StringComparer.Ordinal);
        var visited = new HashSet<string>(StringComparer.Ordinal);
        foreach (var block in Blocks)
        {
            if (block.ParentId is not null && !identities.Contains(block.ParentId)) throw new ArgumentException("A note block parent must identify an existing block.");
            visited.Clear();
            var current = block;
            while (current.ParentId is not null && !completedParentChains.Contains(current.Id))
            {
                if (!visited.Add(current.Id)) throw new ArgumentException("Note block nesting cannot contain cycles.");
                current = blocksById[current.ParentId];
            }
            completedParentChains.UnionWith(visited);
        }
        if (Calculations is not null)
        {
            ValidateUniqueIdentities(Calculations, calculation => calculation.BlockId, "Calculation states must have unique block identities.");
            foreach (var calculation in Calculations)
            {
                calculation.Validate();
                if (!blocksById.TryGetValue(calculation.BlockId, out var block) || block.Kind != NoteBlockKind.Calculation) throw new ArgumentException("Calculation state must target a calculation block.");
                if (!block.Content.Equals(calculation.CanonicalInput, StringComparison.Ordinal)) throw new ArgumentException("Calculation state must preserve the block canonical input.");
            }
        }
        if (Embeds is not null)
        {
            ValidateUniqueIdentities(Embeds, embed => embed.BlockId, "Embed states must have unique block identities.");
            foreach (var embed in Embeds)
            {
                embed.Validate();
                if (!blocksById.TryGetValue(embed.BlockId, out var block) || block.Kind is not (NoteBlockKind.GraphReference or NoteBlockKind.GeometryReference or NoteBlockKind.StatisticsReference)) throw new ArgumentException("Embed state must target a provider-reference block.");
                if (block.References is null || !ContainsReference(block.References, embed.Reference)) throw new ArgumentException("Embed state must preserve its block reference payload.");
            }
        }
        if (Tables is not null)
        {
            ValidateUniqueIdentities(Tables, table => table.BlockId, "Table states must have unique block identities.");
            foreach (var table in Tables)
            {
                table.Validate();
                if (!blocksById.TryGetValue(table.BlockId, out var block) || block.Kind != NoteBlockKind.Table) throw new ArgumentException("Table state targets a missing table block.");
                if (table.DatasetReference is { } dataset && (block.References is null || !ContainsReference(block.References, dataset))) throw new ArgumentException("Dataset table state must preserve its source reference payload.");
            }
        }
        if (Lists is not null)
        {
            ValidateUniqueIdentities(Lists, list => list.BlockId, "List states must have unique block identities.");
            foreach (var list in Lists)
            {
                list.Validate();
                if (!blocksById.TryGetValue(list.BlockId, out var block) || block.Kind != NoteBlockKind.List) throw new ArgumentException("List state targets a missing list block.");
                foreach (var item in list.ItemBlockIds)
                    if (!identities.Contains(item)) throw new ArgumentException("List item must identify an existing note block.");
            }
        }
        if (Scratchwork is not null)
            foreach (var group in Scratchwork)
            {
                group.ValidateStructure();
                group.ValidateBlockIdentities(identities);
            }
        if (ColumnLayouts is not null)
            foreach (var layout in ColumnLayouts)
            {
                layout.ValidateStructure();
                layout.ValidateBlockIdentities(identities);
            }
        if (AlignedMath is not null)
        {
            ValidateUniqueIdentities(AlignedMath, aligned => aligned.BlockId, "Aligned math states must have unique block identities.");
            foreach (var aligned in AlignedMath)
            {
                aligned.Validate();
                if (!blocksById.TryGetValue(aligned.BlockId, out var block) || block.Kind != NoteBlockKind.DisplayMath) throw new ArgumentException("Aligned math state targets a missing display-math block.");
                if (!MatchesLines(block.Content, aligned.Rows)) throw new ArgumentException("Aligned math state must preserve its ordered canonical rows.");
            }
        }
        if (CollapsedSectionIds is not null)
        {
            var collapsedSections = new HashSet<string>(CollapsedSectionIds.Count, StringComparer.Ordinal);
            foreach (var id in CollapsedSectionIds)
                if (string.IsNullOrWhiteSpace(id) || !collapsedSections.Add(id) || !blocksById.TryGetValue(id, out var block) || block.Kind != NoteBlockKind.Heading)
                    throw new ArgumentException("Collapsed sections must identify unique existing heading blocks.");
        }
        if (InternalLinks is not null)
        {
            ValidateUniqueIdentities(InternalLinks, link => link.LinkId, "Internal links require unique identities.");
            foreach (var link in InternalLinks) link.Validate(identities, Id);
        }
        Organization?.Validate();
        if (ExtensionData is not null)
            foreach (var item in ExtensionData)
                if (string.IsNullOrWhiteSpace(item.Key) || item.Value is null) throw new ArgumentException("Notes extension data requires stable keys and values.");
        return this;
    }

    private static bool ContainsReference(IReadOnlyList<NoteReference> references, NoteReference expected)
    {
        foreach (var reference in references)
            if (reference.Equals(expected)) return true;
        return false;
    }

    private static bool MatchesLines(string content, IReadOnlyList<string> lines)
    {
        var offset = 0;
        for (var index = 0; index < lines.Count; index++)
        {
            if (index > 0)
            {
                if (offset >= content.Length || content[offset] != '\n') return false;
                offset++;
            }
            var line = lines[index];
            if (content.Length - offset < line.Length || !content.AsSpan(offset, line.Length).SequenceEqual(line.AsSpan())) return false;
            offset += line.Length;
        }
        return offset == content.Length;
    }

    private static void ValidateUniqueIdentities<T>(IReadOnlyList<T> items, Func<T, string> identity, string message) where T : class
    {
        var identities = new HashSet<string>(items.Count, StringComparer.Ordinal);
        foreach (var item in items)
            if (item is null || !identities.Add(identity(item))) throw new ArgumentException(message);
    }
}

public sealed class NotesDocument
{
    private readonly List<NoteBlock> _blocks;
    private IReadOnlyList<NoteBlock>? _blocksSnapshot;
    private Dictionary<string, int>? _blockIndexes;
    private FrozenSet<string>? _blockIdsSnapshot;
    public DocumentIdentity Id { get; }
    public string Title { get; private set; }
    public IReadOnlyList<NoteBlock> Blocks => _blocksSnapshot ??= new ReadOnlyCollection<NoteBlock>(_blocks.ToArray());
    public string? SelectedBlockId { get; private set; }
    public long Revision { get; private set; } = 1;
    public IReadOnlyDictionary<string, string> ExtensionData { get; }
    public NotesDocument(DocumentIdentity id, string title, IEnumerable<NoteBlock>? blocks = null, IReadOnlyDictionary<string, string>? extensionData = null)
        : this(id, title, blocks, extensionData, true)
    {
    }
    private NotesDocument(DocumentIdentity id, string title, IEnumerable<NoteBlock>? blocks, IReadOnlyDictionary<string, string>? extensionData, bool validate)
    {
        if (id.Value == Guid.Empty) throw new ArgumentException("Note identity is invalid.", nameof(id));
        if (string.IsNullOrWhiteSpace(title)) throw new ArgumentException("Note title is required.", nameof(title));
        Id = id; Title = title; ExtensionData = new Dictionary<string, string>(extensionData ?? new Dictionary<string, string>(), StringComparer.Ordinal);
        _blocks = blocks is ICollection<NoteBlock> collection ? new List<NoteBlock>(collection.Count) : [];
        foreach (var block in blocks ?? [])
            _blocks.Add(block is null ? null! : NoteBlockHydration.CloneForOwnership(block));
        if (validate) Snapshot().Validate();
    }
    public void Rename(string title) { if (string.IsNullOrWhiteSpace(title)) throw new ArgumentException("Note title is required.", nameof(title)); Title = title; Touch(); }
    public void Add(NoteBlock block, int? index = null) => Insert(block, index ?? _blocks.Count);
    public void Insert(NoteBlock block, int index) => InsertValidated(NoteBlockHydration.Prepare(block), index);
    internal void InsertValidated(NoteBlock block, int index) { var owned = NoteBlockHydration.CloneForOwnership(block); owned.Validate(); if (index < 0 || index > _blocks.Count) throw new ArgumentOutOfRangeException(nameof(index)); if (GetBlockIndexes().ContainsKey(owned.Id)) throw new InvalidOperationException("Note block identity is already present."); _blocks.Insert(index, owned); SelectedBlockId = owned.Id; Touch(); }
    public NoteBlock Remove(string blockId) { var index = FindIndex(blockId); var removed = _blocks[index]; _blocks.RemoveAt(index); SelectedBlockId = _blocks.Count == 0 ? null : _blocks[Math.Min(index, _blocks.Count - 1)].Id; Touch(); return removed; }
    public void Move(string blockId, int index) { var current = FindIndex(blockId); if (index < 0 || index >= _blocks.Count) throw new ArgumentOutOfRangeException(nameof(index)); var block = _blocks[current]; _blocks.RemoveAt(current); _blocks.Insert(index, block); SelectedBlockId = block.Id; Touch(); }
    public void Select(string? blockId) { if (blockId is not null) FindIndex(blockId); SelectedBlockId = blockId; }
    public NotesDocumentState Snapshot() => Capture().Validate();
    internal NotesDocumentState Capture() => new NotesDocumentState(Id.Value.ToString("D"), Title, Blocks, SelectedBlockId, Revision, ExtensionData: ExtensionData);
    public MathDocument ToMathDocument() => new(Id, new DocumentMetadata(Title, DateTimeOffset.UtcNow, DateTimeOffset.UtcNow, "notes"), NotesDocumentCodec.Serialize(Capture()));
    public static NotesDocument FromMathDocument(MathDocument document)
    {
        var state = ReadState(document);
        return FromState(document.Id, state);
    }
    internal static NotesDocument FromState(DocumentIdentity id, NotesDocumentState state) => new(id, state.Title, state.Blocks.Select(NoteBlockHydration.Prepare), state.ExtensionData, false) { SelectedBlockId = state.SelectedBlockId, Revision = state.Revision };
    internal static NotesDocumentState ReadState(MathDocument document)
    {
        document.Validate();
        if (!document.Metadata.Type.Equals("notes", StringComparison.Ordinal)) throw new ArgumentException("The document is not a notes document.");
        var state = NotesDocumentCodec.Deserialize(document.CanonicalContent);
        if (!state.Id.Equals(document.Id.Value.ToString("D"), StringComparison.Ordinal)) throw new ArgumentException("Notes identity does not match its storage identity.");
        return state;
    }
    internal int IndexOf(string blockId) => FindIndex(blockId);
    internal NoteBlock GetBlock(string blockId) => _blocks[FindIndex(blockId)];
    internal int BlockCount => _blocks.Count;
    internal bool Contains(string blockId) => !string.IsNullOrWhiteSpace(blockId) && GetBlockIndexes().ContainsKey(blockId);
    internal IReadOnlySet<string> BlockIds
    {
        get
        {
            if (_blockIdsSnapshot is not null) return _blockIdsSnapshot;
            var blockIds = new string[_blocks.Count];
            for (var index = 0; index < _blocks.Count; index++) blockIds[index] = _blocks[index].Id;
            return _blockIdsSnapshot = blockIds.ToFrozenSet(StringComparer.Ordinal);
        }
    }
    private int FindIndex(string blockId) { if (string.IsNullOrWhiteSpace(blockId)) throw new ArgumentException("Block identity is required.", nameof(blockId)); return GetBlockIndexes().TryGetValue(blockId, out var index) ? index : throw new KeyNotFoundException("Note block is not present."); }
    private Dictionary<string, int> GetBlockIndexes()
    {
        if (_blockIndexes is not null) return _blockIndexes;
        var indexes = new Dictionary<string, int>(_blocks.Count, StringComparer.Ordinal);
        for (var index = 0; index < _blocks.Count; index++) indexes.Add(_blocks[index].Id, index);
        return _blockIndexes = indexes;
    }
    private void Touch() { Revision++; _blocksSnapshot = null; _blockIndexes = null; _blockIdsSnapshot = null; }
}

public sealed record NoteFocusState(NoteFocusOwner Owner, string? BlockId = null)
{
    public NoteFocusState Validate()
    {
        if (!Enum.IsDefined(Owner) || Owner is NoteFocusOwner.None or NoteFocusOwner.Document && BlockId is not null) throw new ArgumentException("Note focus requires a supported owner and valid block targeting.");
        if (Owner is NoteFocusOwner.Block or NoteFocusOwner.MathematicalEditor && string.IsNullOrWhiteSpace(BlockId)) throw new ArgumentException("Block focus requires a block identity.");
        return this;
    }
}

public sealed record NoteSelection(IReadOnlyList<string> BlockIds, string? AnchorId = null)
{
    public NoteSelection Validate(IReadOnlyList<NoteBlock> blocks)
    {
        if (blocks is null) throw new ArgumentException("Note selections must contain existing unique block identities.");
        var blockIds = new HashSet<string>(blocks.Count, StringComparer.Ordinal);
        foreach (var block in blocks) blockIds.Add(block.Id);
        return Validate(blockIds);
    }
    internal NoteSelection Validate(IReadOnlySet<string> blockIds)
    {
        if (BlockIds is null || blockIds is null) throw new ArgumentException("Note selections must contain existing unique block identities.");
        var selectedIds = new HashSet<string>(BlockIds.Count, StringComparer.Ordinal);
        foreach (var id in BlockIds)
            if (string.IsNullOrWhiteSpace(id) || !selectedIds.Add(id) || !blockIds.Contains(id)) throw new ArgumentException("Note selections must contain existing unique block identities.");
        if (AnchorId is not null && !selectedIds.Contains(AnchorId)) throw new ArgumentException("Selection anchor must be selected.");
        return this;
    }

}

public sealed class NotesCommandSet(NotesDocument document)
{
    public void Insert(NoteBlock block, int index) => document.InsertValidated(NoteBlockHydration.Prepare(block), index);
    public NoteBlock Delete(string blockId) => document.Remove(blockId);
    public void Move(string blockId, int index) => document.Move(blockId, index);
    public void Replace(NoteBlock replacement)
    {
        replacement.Validate();
        var index = document.IndexOf(replacement.Id);
        var old = document.Blocks[index];
        document.Remove(old.Id); document.InsertValidated(replacement, index);
    }
    public (NoteBlock Left, NoteBlock Right) Split(string blockId, int offset, string rightId)
    {
        var source = document.GetBlock(blockId);
        if (offset <= 0 || offset >= source.Content.Length) throw new ArgumentOutOfRangeException(nameof(offset));
        ArgumentException.ThrowIfNullOrWhiteSpace(rightId);
        if (document.Contains(rightId)) throw new ArgumentException("The split target identity is already in use.", nameof(rightId));
        if (source.Kind == NoteBlockKind.Paragraph) EnsureRichTextSplitBoundary(source.Content, offset);
        var index = document.IndexOf(source.Id);
        var left = RebuildContent(source, source.Content[..offset], source.Id, checked(source.Revision + 1), preserveMathPresentation: true);
        var right = RebuildContent(source, source.Content[offset..], rightId, 1, preserveMathPresentation: false);
        Replace(left); Insert(right, index + 1); return (left, right);
    }
    public void Merge(string leftId, string rightId)
    {
        var left = document.GetBlock(leftId);
        var right = document.GetBlock(rightId);
        if (left.Kind != right.Kind) throw new InvalidOperationException("Only blocks of the same kind can be merged.");
        var rightIndex = document.IndexOf(right.Id);
        if (rightIndex != document.IndexOf(left.Id) + 1) throw new InvalidOperationException("Only adjacent note blocks can be merged.");
        var mergedContent = left.Kind == NoteBlockKind.DisplayMath
            ? string.IsNullOrEmpty(left.Content) ? right.Content
                : string.IsNullOrEmpty(right.Content) ? left.Content
                : left.Content + (left.Content.EndsWith('\n') || right.Content.StartsWith('\n') ? string.Empty : "\n") + right.Content
            : left.Content + right.Content;
        var merged = RebuildContent(left, mergedContent, left.Id, checked(left.Revision + 1), preserveMathPresentation: true);
        if (left.Kind == NoteBlockKind.Paragraph)
        {
            var leftRich = left.RichContent ?? NoteRichTextEditing.Parse(left.Content).Validate();
            var rightRich = right.RichContent ?? NoteRichTextEditing.Parse(right.Content).Validate();
            merged = merged with { RichContent = new NoteRichText(leftRich.Spans.Concat(rightRich.Spans).ToArray()).Validate() };
        }
        Replace(merged); document.Remove(right.Id);
    }
    public void Indent(string blockId, int level, string? parentId = null)
    {
        var source = document.GetBlock(blockId);
        if (level < 0 || (parentId is not null && !document.Contains(parentId))) throw new ArgumentOutOfRangeException(nameof(level));
        var ancestors = new HashSet<string>(StringComparer.Ordinal);
        for (var ancestorId = parentId; ancestorId is not null;)
        {
            if (ancestorId.Equals(blockId, StringComparison.Ordinal) || !ancestors.Add(ancestorId))
                throw new InvalidOperationException("Note indentation cannot create a parent cycle.");
            ancestorId = document.GetBlock(ancestorId).ParentId;
        }
        Replace(source with { IndentLevel = level, ParentId = parentId, Revision = checked(source.Revision + 1) });
    }

    internal static NoteBlock RebuildContent(NoteBlock source, string content, string id, long revision, bool preserveMathPresentation)
    {
        if (string.IsNullOrWhiteSpace(content) && source.Kind is not (NoteBlockKind.Paragraph or NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new ArgumentException("Note block content cannot be blank.", nameof(content));
        var replacement = source with { Id = id, Content = content, Revision = revision, Diagnostics = null };
        if (source.Kind == NoteBlockKind.Paragraph)
        {
            var rich = source.RichContent is null ? NoteRichTextEditing.Parse(content).Validate() : NoteRichTextEditing.ReconcileTextMetadata(source.RichContent, content);
            return replacement with { RichContent = rich, MathPresentation = null, CalculationExpansion = null, Diagnostics = NoteRichTextEditing.Diagnostics(content) };
        }

        if (source.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)
        {
            var prior = preserveMathPresentation ? source.MathPresentation : null;
            var presentation = new NoteMathPresentationState(NoteMathSource.Canonicalize(content), prior?.Presentation ?? NoteMathPresentation.LinearSource, prior?.Label, prior?.Scale ?? 1, content).Validate();
            return replacement with { RichContent = null, MathPresentation = presentation, CalculationExpansion = null, Diagnostics = NoteMathSource.Diagnostics(content) };
        }

        return replacement with { RichContent = null, MathPresentation = null, CalculationExpansion = null };
    }

    private static void EnsureRichTextSplitBoundary(string source, int offset)
    {
        var cursor = 0;
        foreach (var span in NoteRichTextEditing.Parse(source).Spans)
        {
            var serializedLength = span.Kind == NoteInlineSpanKind.InlineMath ? span.Source.Length + 4 : span.Source.Length;
            if (span.Kind == NoteInlineSpanKind.InlineMath && offset > cursor && offset < cursor + serializedLength)
                throw new InvalidOperationException("Paragraph splits cannot bisect an inline mathematical span.");
            cursor += serializedLength;
        }
    }
}

public sealed record NoteEmbedState(string BlockId, NoteReference Reference, string EmbedKind, string? Viewport = null)
{
    public NoteEmbedState Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || string.IsNullOrWhiteSpace(EmbedKind)) throw new ArgumentException("Embeds require block identity and kind.");
        Reference.Validate();
        return this;
    }
}

public sealed record NoteSourceNavigationRequest(string SourceObjectId, string SourceRevision, string OriginBlockId)
{
    public NoteSourceNavigationRequest Validate() => string.IsNullOrWhiteSpace(SourceObjectId) || string.IsNullOrWhiteSpace(SourceRevision) || string.IsNullOrWhiteSpace(OriginBlockId) ? throw new ArgumentException("Source navigation requires stable source and origin identities.") : this;
}

public sealed record NoteHeadingState(string BlockId, int Level)
{
    public NoteHeadingState Validate() => string.IsNullOrWhiteSpace(BlockId) || Level is < 1 or > 6 ? throw new ArgumentException("Headings require a stable block identity and a supported level.") : this;
}

public sealed record NoteTableState(string BlockId, IReadOnlyList<IReadOnlyList<string>> Rows, bool IsDatasetReference = false, NoteReference? DatasetReference = null)
{
    public NoteTableState Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || Rows is null) throw new ArgumentException("Tables require stable identity and rectangular rows.");
        var width = Rows.Count == 0 ? 0 : Rows[0]?.Count ?? throw new ArgumentException("Tables require stable identity and rectangular rows.");
        foreach (var row in Rows)
            if (row is null || row.Count != width) throw new ArgumentException("Tables require stable identity and rectangular rows.");
        if (IsDatasetReference != (DatasetReference is not null)) throw new ArgumentException("Dataset tables require an explicit source reference and non-dataset tables cannot carry one.");
        DatasetReference?.Validate();
        return this;
    }
}

public sealed record NoteListState(string BlockId, IReadOnlyList<string> ItemBlockIds, bool Numbered = false)
{
    public NoteListState Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || ItemBlockIds is null) throw new ArgumentException("Lists require unique item identities.");
        var itemIds = new HashSet<string>(ItemBlockIds.Count, StringComparer.Ordinal);
        foreach (var itemId in ItemBlockIds)
            if (string.IsNullOrWhiteSpace(itemId) || !itemIds.Add(itemId)) throw new ArgumentException("Lists require unique item identities.");
        return this;
    }
    internal NoteListState ValidateBlockIdentities(IReadOnlySet<string> blockIds)
    {
        foreach (var id in ItemBlockIds)
            if (!blockIds.Contains(id)) throw new ArgumentException("List items must identify existing note blocks.");
        return this;
    }
    public NoteListState Validate(IReadOnlyList<NoteBlock> blocks)
    {
        Validate();
        if (blocks is null) throw new ArgumentException("List items must identify existing note blocks.");
        var blockIds = new HashSet<string>(blocks.Count, StringComparer.Ordinal);
        foreach (var block in blocks) blockIds.Add(block.Id);
        return ValidateBlockIdentities(blockIds);
    }
}

public sealed record NoteAlignedMathState(string BlockId, IReadOnlyList<string> Rows, IReadOnlyList<string> AlignmentAnchors)
{
    public NoteAlignedMathState Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || Rows is null || Rows.Count == 0 || AlignmentAnchors is null || AlignmentAnchors.Count != Rows.Count) throw new ArgumentException("Aligned math requires ordered canonical rows and one alignment anchor per row.");
        for (var index = 0; index < Rows.Count; index++)
            if (string.IsNullOrWhiteSpace(Rows[index]) || string.IsNullOrWhiteSpace(AlignmentAnchors[index])) throw new ArgumentException("Aligned math requires ordered canonical rows and one alignment anchor per row.");
        return this;
    }
}

public enum NoteVerificationEvidenceKind { SemanticPreservation, RoundTrip, ReferenceIntegrity, Recovery, CrossPage, UserInterface, Fuzz }

internal static class NotesContractKinds
{
    internal static readonly NoteBlockKind[] AllBlockKinds = Enum.GetValues<NoteBlockKind>();
}
internal static class NoteReferenceCollections
{
    internal static readonly IReadOnlyList<NoteReference> Empty = Array.Empty<NoteReference>();
}

public sealed class NotesAcceptanceHarness
{
    private static readonly IReadOnlySet<NoteBlockKind> EmptyExportKinds = new HashSet<NoteBlockKind>();
    private static readonly IReadOnlySet<NoteBlockKind> TableExportKinds = new HashSet<NoteBlockKind> { NoteBlockKind.Table };
    private readonly IWorkspaceSerializer _serializer;
    private readonly IMathApplicationService _math;
    public NotesAcceptanceHarness(IWorkspaceSerializer serializer, IMathApplicationService math)
    {
        _serializer = serializer ?? throw new ArgumentNullException(nameof(serializer));
        _math = math ?? throw new ArgumentNullException(nameof(math));
    }
    public NotesAcceptanceResult Run()
    {
        var observations = new List<NoteVerificationObservation>(16);
        try
        {
            var page = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Acceptance")));
            page.InsertRichParagraph(new NoteRichText([new(NoteInlineSpanKind.Text, "Area ", new Dictionary<string, string>()), new(NoteInlineSpanKind.InlineMath, "x^2", new Dictionary<string, string> { ["canonical-expression"] = "binary(\"^\",symbol(x),integer(2))" })]), 0);
            var calculation = page.EvaluateCalculation(new NotesCalculationService(_math), "1+1", new Numerics.EvaluationContext());
            var embed = page.AddEmbed(new NoteEmbedResolver([]), "future-source", "r1", "future");
            page.InsertTable(new NoteTableState("acceptance-table", new IReadOnlyList<string>[] { new[] { "x", "y" } }), page.Document.BlockCount);
            page.Insert(new NoteBlock("acceptance-item", NoteBlockKind.Paragraph, "item", NoteReferenceCollections.Empty), page.Document.BlockCount);
            page.InsertList(new NoteListState("acceptance-list", ["acceptance-item"]), page.Document.BlockCount);
            page.Workspace.RegisterScratchwork(new NoteScratchworkState("acceptance-scratch", ["acceptance-item"]));
            page.Workspace.RegisterColumnLayout(new NoteColumnLayout(new IReadOnlyList<string>[] { new[] { "acceptance-table" }, new[] { "acceptance-list" } }));
            var saved = page.Save(_serializer);
            var reopened = new NotesWorkspaceService(_serializer).Reopen(saved);
            observations.Add(new("mixed-blocks", "acceptance.mixed-blocks", "typed blocks retain stable identity", reopened.Document.BlockCount == 6));
            observations.Add(new("calculation", "acceptance.calculation", "calculation records authoritative service provenance", calculation.Provenance == "math-application-service"));
            observations.Add(new("cross-page-calculation", "acceptance.cross-page-calculation", "calculator results enter Notes through canonical value semantics", calculation.CanonicalResult == "2", NoteVerificationEvidenceKind.CrossPage));
            observations.Add(new("embed-state", "acceptance.embed-state", "unavailable providers remain explicit", embed.Reference.State == NoteReferenceState.ProviderUnavailable, NoteVerificationEvidenceKind.ReferenceIntegrity));
            var hasRichContent = false;
            foreach (var block in reopened.Document.Blocks)
            {
                if (block.RichContent is not null)
                {
                    hasRichContent = true;
                    break;
                }
            }
            observations.Add(new("round-trip", "acceptance.round-trip", "notes survive workspace save and reopen", hasRichContent, NoteVerificationEvidenceKind.RoundTrip));
            var richEditPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Rich text", [new("paragraph", NoteBlockKind.Paragraph, "Read this", [])])));
            richEditPage.SetParagraphTextMetadata("paragraph", NoteInlineSpanMetadata.Emphasis, "true");
            richEditPage.SetParagraphTextMetadata("paragraph", NoteInlineSpanMetadata.Code, "true");
            richEditPage.SetParagraphTextMetadata("paragraph", NoteInlineSpanMetadata.Link, "https://example.invalid/math");
            richEditPage.ReplaceContent("paragraph", "Read π \\(x^2\\) carefully");
            var editedRich = richEditPage.Document.Blocks.Single().RichContent;
            var inlineEvaluationContext = new EvaluationContext(EvaluationIntent.Approximate, 30, 4, AngleUnit: AngleUnit.Degrees);
            richEditPage.ReplaceRichContent("paragraph", NoteRichTextEditing.WithInlineMathEvaluationContext(editedRich!, 0, inlineEvaluationContext));
            var editedContextPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Edited inline context", [new("paragraph", NoteBlockKind.Paragraph, "Value \\(x^2\\)", []) { RichContent = NoteRichTextEditing.Parse("Value \\(x^2\\)").Validate() }])));
            var editedContextRich = NoteRichTextEditing.WithInlineMathEvaluationContext(editedContextPage.Document.Blocks.Single().RichContent!, 0, inlineEvaluationContext);
            editedContextPage.ReplaceRichContent("paragraph", editedContextRich);
            editedContextPage.ReplaceContent("paragraph", "Value \\(x^3\\)");
            var editedContext = NoteRichTextEditing.TryReadInlineMathEvaluationContext(editedContextPage.Document.Blocks.Single().RichContent!.Spans.Single(span => span.Kind == NoteInlineSpanKind.InlineMath));
            var editedContextRoundTrip = NotesWorkspaceContract.FromMathDocument(editedContextPage.Workspace.ToMathDocument()).Document.Blocks.Single();
            var editedContextRoundTripMath = editedContextRoundTrip.RichContent!.Spans.Single(span => span.Kind == NoteInlineSpanKind.InlineMath);
            var middleContextPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Edited middle context", [])));
            var middleContextRich = new NoteRichText([
                NoteRichTextEditing.CreateInlineMath("x"),
                new(NoteInlineSpanKind.Text, " / ", new Dictionary<string, string>()),
                NoteRichTextEditing.CreateInlineMath("y"),
                new(NoteInlineSpanKind.Text, " / ", new Dictionary<string, string>()),
                NoteRichTextEditing.CreateInlineMath("z")
            ]);
            middleContextRich = NoteRichTextEditing.WithInlineMathEvaluationContext(middleContextRich, 0, inlineEvaluationContext);
            middleContextRich = NoteRichTextEditing.WithInlineMathEvaluationContext(middleContextRich, 1, inlineEvaluationContext with { RequestedPrecision = 8 });
            middleContextRich = NoteRichTextEditing.WithInlineMathEvaluationContext(middleContextRich, 2, inlineEvaluationContext with { RequestedPrecision = 12 });
            middleContextPage.InsertRichParagraph(middleContextRich, 0);
            var middleContextBlockId = middleContextPage.Document.Blocks.Single().Id;
            middleContextPage.ReplaceContent(middleContextBlockId, "\\(x\\) / \\(w\\) / \\(z\\)");
            var middleContextMath = middleContextPage.Document.Blocks.Single().RichContent!.Spans.Where(span => span.Kind == NoteInlineSpanKind.InlineMath).ToArray();
            var invalidContextPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Invalid inline context", [new("paragraph", NoteBlockKind.Paragraph, "Value \\(x^2\\)", []) { RichContent = NoteRichTextEditing.Parse("Value \\(x^2\\)").Validate() }])));
            invalidContextPage.ReplaceRichContent("paragraph", NoteRichTextEditing.WithInlineMathEvaluationContext(invalidContextPage.Document.Blocks.Single().RichContent!, 0, inlineEvaluationContext));
            invalidContextPage.ReplaceContent("paragraph", "Value \\(1+\\)");
            var invalidContext = invalidContextPage.Document.Blocks.Single();
            invalidContextPage.ReplaceContent("paragraph", "Value \\(x^3\\)");
            var recoveredContext = invalidContextPage.Document.Blocks.Single();
            var invalidContextCleared = NoteRichTextEditing.TryReadInlineMathEvaluationContext(invalidContext.RichContent!.Spans.Single(span => span.Kind == NoteInlineSpanKind.InlineMath)) is null;
            var recoveredContextNotResurrected = NoteRichTextEditing.TryReadInlineMathEvaluationContext(recoveredContext.RichContent!.Spans.Single(span => span.Kind == NoteInlineSpanKind.InlineMath)) is null;
            var richRoundTrip = NotesWorkspaceContract.FromMathDocument(richEditPage.Workspace.ToMathDocument()).Document.Blocks.Single();
            var richTextMetadataSurvives = richRoundTrip.RichContent?.Spans.Where(span => span.Kind == NoteInlineSpanKind.Text).Any(span => span.Metadata is not null && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Emphasis, out var emphasis) && emphasis == "true" && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Code, out var code) && code == "true" && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Link, out var link) && link == "https://example.invalid/math") == true;
            var pastedRichId = richEditPage.PasteBlock(richEditPage.Document.Blocks.Single(), 1);
            var pastedRich = richEditPage.Document.GetBlock(pastedRichId);
            var pastedRichTextMetadataSurvives = pastedRich.RichContent?.Spans.Where(span => span.Kind == NoteInlineSpanKind.Text).Any(span => span.Metadata is not null && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Emphasis, out var emphasis) && emphasis == "true" && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Code, out var code) && code == "true" && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Link, out var link) && link == "https://example.invalid/math") == true;
            richEditPage.Undo();
            var undoRestoredRich = richEditPage.Document.BlockCount == 1;
            richEditPage.Redo();
            var redoRich = richEditPage.Document.GetBlock(pastedRichId);
            var redoRichTextMetadataSurvives = redoRich.RichContent?.Spans.Where(span => span.Kind == NoteInlineSpanKind.Text).Any(span => span.Metadata is not null && span.Metadata.TryGetValue(NoteInlineSpanMetadata.Link, out var link) && link == "https://example.invalid/math") == true;
            var roundTrippedInlineContext = richRoundTrip.RichContent is { } roundTripRich
                ? NoteRichTextEditing.TryReadInlineMathEvaluationContext(roundTripRich.Spans.Single(span => span.Kind == NoteInlineSpanKind.InlineMath))
                : null;
            observations.Add(new("rich-text-editing", "acceptance.rich-text-editing", "Unicode paragraph formatting and inline math survive emphasis, code, link, source edits, context persistence, Calculator handoff, copy, paste, undo, and redo", editedRich is not null && editedRich.Spans.Any(span => span.Metadata?.ContainsKey(NoteInlineSpanMetadata.Emphasis) == true) && richTextMetadataSurvives && NoteRichTextEditing.Serialize(editedRich) == "Read π \\(x^2\\) carefully" && richEditPage.CopyInlineMathSource("paragraph", 0) == "x^2" && roundTrippedInlineContext == inlineEvaluationContext && editedContext == inlineEvaluationContext && editedContextRoundTripMath.Source == "x^3" && NoteRichTextEditing.TryReadInlineMathEvaluationContext(editedContextRoundTripMath) == inlineEvaluationContext && editedContextPage.CopyInlineMathSource("paragraph", 0) == "x^3" && middleContextMath.Length == 3 && NoteRichTextEditing.TryReadInlineMathEvaluationContext(middleContextMath[0]) == inlineEvaluationContext && NoteRichTextEditing.TryReadInlineMathEvaluationContext(middleContextMath[1])?.RequestedPrecision == 8 && NoteRichTextEditing.TryReadInlineMathEvaluationContext(middleContextMath[2])?.RequestedPrecision == 12 && invalidContextCleared && invalidContext.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.parse") == true && recoveredContextNotResurrected && richRoundTrip.Content == "Read π \\(x^2\\) carefully" && richRoundTrip.RichContent?.CanonicalMathSource() == "binary(\"^\",symbol(x),integer(2))" && pastedRich.RichContent?.CanonicalMathSource() == "binary(\"^\",symbol(x),integer(2))" && pastedRichTextMetadataSurvives && undoRestoredRich && redoRich.Content == "Read π \\(x^2\\) carefully" && redoRichTextMetadataSurvives, NoteVerificationEvidenceKind.SemanticPreservation));
            var multiMathPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Multiple inline math", [])));
            multiMathPage.InsertRichParagraph(NoteRichTextEditing.Parse("Areas \\(x^2\\) and \\(y^2\\)"), 0);
            var multiMathBlockId = multiMathPage.Document.Blocks.Single().Id;
            var multiMathRich = multiMathPage.Document.Blocks.Single().RichContent!;
            observations.Add(new("multi-inline-handoff", "acceptance.multi-inline-handoff", "multi-inline math preserves bounded editable and canonical source reuse", multiMathPage.CopyMathSource(multiMathBlockId) == "x^2\ny^2" && multiMathRich.CanonicalMathSource() == "binary(\"^\",symbol(x),integer(2))\nbinary(\"^\",symbol(y),integer(2))" && multiMathPage.CopyInlineMathSource(multiMathBlockId, 0) == "x^2" && multiMathPage.CopyInlineMathSource(multiMathBlockId, 1) == "y^2", NoteVerificationEvidenceKind.CrossPage));
            var g2MathPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Math", [new("math", NoteBlockKind.DisplayMath, "0", [])])));
            g2MathPage.ReplaceContent("math", "1 + 2");
            var g2Math = g2MathPage.Document.Blocks.Single().MathPresentation!;
            g2MathPage.SetMathLabel("math", "eq-1");
            g2MathPage.SetMathScale("math", 1.5);
            g2MathPage.ToggleMathPresentation("math");
            g2MathPage.ReplaceContent("math", "2 + 3");
            g2MathPage.ToggleMathPresentation("math");
            g2MathPage.ReplaceContent("math", "3 + 4");
            g2MathPage.ToggleMathPresentation("math");
            observations.Add(new("math-source-canonical", "acceptance.math-source-canonical", "display math keeps editable source separate from canonical semantics", g2Math.SourceExpression == "1 + 2" && g2Math.CanonicalExpression != g2Math.SourceExpression, NoteVerificationEvidenceKind.SemanticPreservation));
            var g2MathRoundTrip = NotesWorkspaceContract.FromMathDocument(g2MathPage.Workspace.ToMathDocument()).Document.Blocks.Single().MathPresentation!;
            var labelPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Labels", [
                new("first", NoteBlockKind.DisplayMath, "x", []) { MathPresentation = new NoteMathPresentationState("x", Label: "duplicate") },
                new("second", NoteBlockKind.DisplayMath, "y", []) { MathPresentation = new NoteMathPresentationState("y", Label: "duplicate") }
            ])));
            var duplicateLabels = labelPage.DuplicateMathLabels();
            labelPage.CreateInternalLink("first", "equation-link");
            labelPage.ReplaceContent("first", "x + 1");
            labelPage.RenumberMathLabels();
            var renumberedLabels = labelPage.Document.Blocks.Select(block => block.MathPresentation?.Label).ToArray();
            var internalLinkSurvivesEdit = labelPage.NavigateToInternalLink("equation-link").Id == "first" && labelPage.Document.Blocks[0].MathPresentation?.Label == "eq-1";
            var linkedDocument = new NotesDocument(DocumentIdentity.Create(), "Linked labels", [new("target", NoteBlockKind.DisplayMath, "z", []) { MathPresentation = new NoteMathPresentationState("z", Label: "eq-target") }]);
            var crossNoteSource = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Cross-note source")));
            var crossNoteLink = crossNoteSource.CreateCrossNoteLink(linkedDocument.Id.Value.ToString("D"), "target", "cross-equation-link");
            var crossNoteRoundTrip = NotesWorkspaceContract.FromMathDocument(crossNoteSource.Workspace.ToMathDocument()).InternalLinks.Single();
            var crossNoteResolves = new NoteCrossNoteLinkResolver().Resolve(new Dictionary<string, NotesDocument> { [linkedDocument.Id.Value.ToString("D")] = linkedDocument }, crossNoteRoundTrip).MathPresentation?.Label == "eq-target";
            observations.Add(new("math-presentation-state", "acceptance.math-presentation-state", "math presentation, labels, scale, repeated source/render edits, duplicate detection, renumbering, source links, and cross-note links survive persistence", g2MathRoundTrip.Label == "eq-1" && g2MathRoundTrip.Scale == 1.5 && g2MathRoundTrip.Presentation == NoteMathPresentation.Rendered && g2MathRoundTrip.SourceExpression == "3 + 4" && duplicateLabels.SequenceEqual(["duplicate"]) && renumberedLabels.SequenceEqual(["eq-1", "eq-2"]) && internalLinkSurvivesEdit && crossNoteLink.TargetDocumentId == linkedDocument.Id.Value.ToString("D") && crossNoteResolves, NoteVerificationEvidenceKind.RoundTrip));
            var sharedRenderer = new VoltaMathEngine.Ui.CanonicalMathRenderer();
            var structuralMathPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Structural math", [new("math", NoteBlockKind.DisplayMath, "matrix(row(1,2),row(3,4))\nderivation(x,x+1)", [])])));
            structuralMathPage.SetMathScale("math", 1.25);
            structuralMathPage.ToggleMathPresentation("math");
            var displayRender = structuralMathPage.RenderMathBlock("math", sharedRenderer, 640);
            var pastedDisplayId = structuralMathPage.PasteBlock(structuralMathPage.Document.GetBlock("math"), 1);
            var pastedDisplay = structuralMathPage.Document.GetBlock(pastedDisplayId);
            structuralMathPage.Undo();
            var undoRestoredDisplay = structuralMathPage.Document.BlockCount == 1;
            structuralMathPage.Redo();
            var redoDisplay = structuralMathPage.Document.GetBlock(pastedDisplayId);
            var longMathPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Long display math", [new("long", NoteBlockKind.DisplayMath, string.Join("+", Enumerable.Repeat("x", 32)), [])])));
            var longDisplayRender = longMathPage.RenderMathBlock("long", sharedRenderer, 80);
            var inlineRenderPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Inline math", [])));
            inlineRenderPage.InsertRichParagraph(NoteRichTextEditing.Parse("Area \\(x^2\\)"), 0);
            var inlineRender = inlineRenderPage.RenderInlineMath(inlineRenderPage.Document.Blocks.Single().Id, sharedRenderer, 640);
            var textOnlyRenderPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Text only", [new("paragraph", NoteBlockKind.Paragraph, "Plain note text", [])])));
            var textOnlyRender = textOnlyRenderPage.RenderInlineMath("paragraph", sharedRenderer, 640);
            observations.Add(new("math-rendering", "acceptance.math-rendering", "inline, multiline, and long display math render with bounded wrapping, accessible results, persisted scale, source-preserving copy, and reversible rendered-mode block copy while text-only paragraphs remain free of math-render failures", displayRender.IsSuccess && displayRender.Lines.Count == 2 && displayRender.Lines.All(line => line.Accessibility is not null && line.Accessibility.Scale == 1.25) && structuralMathPage.CopyMathSource("math") == "matrix(row(1,2),row(3,4))\nderivation(x,x+1)" && pastedDisplay.Content == "matrix(row(1,2),row(3,4))\nderivation(x,x+1)" && pastedDisplay.MathPresentation?.Presentation == NoteMathPresentation.Rendered && redoDisplay.Content == pastedDisplay.Content && redoDisplay.MathPresentation?.Scale == 1.25 && redoDisplay.MathPresentation?.Presentation == NoteMathPresentation.Rendered && undoRestoredDisplay && longDisplayRender.IsSuccess && longDisplayRender.Diagnostics is null && longDisplayRender.Lines.Single().Layout?.Boxes.Count > 1 && inlineRender.IsSuccess && inlineRender.Lines.Count == 1 && inlineRender.Lines.All(line => line.Accessibility is not null) && textOnlyRender.IsSuccess && textOnlyRender.Lines.Count == 0 && textOnlyRender.Diagnostics is null, NoteVerificationEvidenceKind.UserInterface));
            var incompleteDiagnostics = NoteRichTextEditing.Diagnostics("before \\(1 + 2");
            var recoveryService = new NotesWorkspaceService(_serializer);
            var recoveryPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Diagnostic recovery", [new("paragraph", NoteBlockKind.Paragraph, "before \\(1 + 2", [])])));
            var reopenedRecoveryPage = new VoltaMathEngine.Ui.NotesPage(recoveryService.Reopen(recoveryService.Save(recoveryPage.Workspace)));
            reopenedRecoveryPage.ReplaceContent("paragraph", "before \\(1 + 2\\) after");
            var recoveredParagraph = reopenedRecoveryPage.Document.Blocks.Single();
            var displayRecoveryPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Display diagnostic recovery", [new("math", NoteBlockKind.DisplayMath, "1+", [])])));
            var reopenedDisplayRecoveryPage = new VoltaMathEngine.Ui.NotesPage(recoveryService.Reopen(recoveryService.Save(displayRecoveryPage.Workspace)));
            var invalidDisplayRender = reopenedDisplayRecoveryPage.RenderMathBlock("math", sharedRenderer, 640);
            var storedDomainDiagnostic = new NoteDiagnostic("math.domain", "The expression requires an unavailable domain.", 0, 1);
            var domainDiagnosticPage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Domain diagnostic", [new("math", NoteBlockKind.DisplayMath, "x", []) { Diagnostics = [storedDomainDiagnostic] }])));
            var domainDiagnosticRender = domainDiagnosticPage.RenderMathBlock("math", sharedRenderer, 640);
            var rendererFailurePage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Renderer diagnostic", [new("math", NoteBlockKind.DisplayMath, "x", [])])));
            var rendererFailureRender = rendererFailurePage.RenderMathBlock("math", new FailingAcceptanceMathRenderer(), 640);
            var throwingRendererRender = rendererFailurePage.RenderMathBlock("math", new ThrowingAcceptanceMathRenderer(), 640);
            var lineFailurePage = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Line renderer diagnostic", [new("math", NoteBlockKind.DisplayMath, "x\ny", [])])));
            var lineFailureRender = lineFailurePage.RenderMathBlock("math", new ThrowingFirstAcceptanceMathRenderer(), 640);
            var malformedRendererRender = rendererFailurePage.RenderMathBlock("math", new MalformedSuccessAcceptanceMathRenderer(), 640);
            reopenedDisplayRecoveryPage.ReplaceContent("math", "1 + 2");
            var recoveredDisplay = reopenedDisplayRecoveryPage.Document.Blocks.Single();
            var recoveredDisplayRender = reopenedDisplayRecoveryPage.RenderMathBlock("math", sharedRenderer, 640);
            observations.Add(new("math-diagnostics", "acceptance.math-diagnostics", "incomplete inline and display math preserve parser, domain, and renderer diagnostics while remaining editable and recoverable", incompleteDiagnostics.Any(diagnostic => diagnostic.Code == "math.parse.incomplete") && invalidDisplayRender.IsSuccess == false && invalidDisplayRender.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.parse") == true && domainDiagnosticRender.IsSuccess == false && domainDiagnosticRender.Diagnostics?.Contains(storedDomainDiagnostic) == true && domainDiagnosticRender.Lines.Count == 1 && rendererFailureRender.IsSuccess == false && rendererFailureRender.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.render") == true && rendererFailureRender.Lines.Count == 1 && throwingRendererRender.IsSuccess == false && throwingRendererRender.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.render") == true && throwingRendererRender.Lines.Count == 1 && !lineFailureRender.IsSuccess && lineFailureRender.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.render" && diagnostic.SourceStart == 0 && diagnostic.SourceLength == 1) == true && lineFailureRender.Lines.Count == 2 && !lineFailureRender.Lines[0].IsSuccess && lineFailureRender.Lines[1].IsSuccess && malformedRendererRender.IsSuccess == false && malformedRendererRender.Diagnostics?.Any(diagnostic => diagnostic.Code == "math.render") == true && malformedRendererRender.Lines.Count == 1 && malformedRendererRender.Lines[0].IsSuccess == false && recoveredParagraph.Diagnostics is { Count: 0 } && recoveredParagraph.Content == "before \\(1 + 2\\) after" && recoveredDisplay.Diagnostics is null && recoveredDisplayRender.IsSuccess, NoteVerificationEvidenceKind.UserInterface));
            var pageCommands = new NotesCommandSet(reopened.Document);
            var first = reopened.Document.Blocks[0];
            pageCommands.Indent(first.Id, 1, reopened.Document.Blocks[1].Id);
            observations.Add(new("structure", "acceptance.structure", "structural edits preserve valid parent identity", reopened.Document.Blocks[0].ParentId == reopened.Document.Blocks[1].Id, NoteVerificationEvidenceKind.UserInterface));
            var lifecyclePage = new VoltaMathEngine.Ui.NotesPage(reopened);
            lifecyclePage.CreateInternalLink(first.Id, "acceptance-link");
            lifecyclePage.Delete(first.Id);
            observations.Add(new("internal-link-lifecycle", "acceptance.internal-link-lifecycle", "deleted internal targets remain explicit broken references", reopened.InternalLinks.Single().State == NoteInternalLinkReferenceState.BrokenReference, NoteVerificationEvidenceKind.ReferenceIntegrity));
            var staleGate = new NoteLiveCalculationGate();
            var staleRejected = false;
            try { staleGate.Accept("calc", 1, 2, new Dictionary<string, string> { ["source"] = "r1" }, new Dictionary<string, string> { ["source"] = "r1" }); }
            catch (InvalidOperationException) { staleRejected = true; }
            observations.Add(new("stale-state", "acceptance.stale-state", "older dependency results are rejected", staleRejected));
            using var cancellation = new CancellationTokenSource();
            cancellation.Cancel();
            var cancelled = new VoltaMathEngine.Ui.NotesPage(new NotesWorkspaceContract(new NotesDocument(DocumentIdentity.Create(), "Cancellation"))).TryEvaluateCalculation(new NotesCalculationService(_math), "1+1", new Numerics.EvaluationContext(), cancellationToken: cancellation.Token);
            observations.Add(new("cancellation", "acceptance.cancellation", "cancelled calculations publish no note state", cancelled.Outcome == NoteCalculationOutcome.Cancelled && cancelled.Calculation is null, NoteVerificationEvidenceKind.Recovery));
            var extension = NotesDocumentCodec.Deserialize(NotesDocumentCodec.Serialize(reopened.Document.Snapshot() with { ExtensionData = new Dictionary<string, string> { ["future"] = "preserved" } }));
            observations.Add(new("extension-data", "acceptance.extension-data", "unknown note extension data survives round-trip", extension.ExtensionData!["future"] == "preserved"));
            observations.Add(new("support-matrix", "acceptance.support-matrix", "every note block kind has an explicit profile", NotesCapabilityCatalog.CreateDefault().Profiles.Count == NotesContractKinds.AllBlockKinds.Length));
            var resources = NoteResourceProfileCatalog.CreateDefault();
            var longDocument = resources.Single(profile => profile.ProfileId == "notes.long-document");
            var resourceRun = new NotesResourceHarness().Run(longDocument);
            observations.Add(new("resource-profiles", "acceptance.resource-profiles", "long-document performance uses a named bounded scenario", resourceRun.Passed && resourceRun.BlockCount == longDocument.BlockCount && resourceRun.EmbedCount == longDocument.EmbedCount, NoteVerificationEvidenceKind.UserInterface));
            observations.Add(new("typed-layout", "acceptance.typed-layout", "table, list, scratchwork, and columns survive reopen", reopened.Tables.Count == 1 && reopened.Lists.Count == 1 && reopened.Scratchwork.Count == 1 && reopened.ColumnLayouts.Count == 1));
            observations.Add(new("lossy-export", "acceptance.lossy-export", "lossy export is explicitly classified and warned", new VoltaMathEngine.Ui.NotesPage(reopened).Export(new NoteExportProfile("text", EmptyExportKinds, TableExportKinds, true)).IsLossy));
            observations.Add(new("history", "acceptance.history", "page mutations remain reversible", VerifyHistory(reopened), NoteVerificationEvidenceKind.Recovery));
        }
        catch (Exception exception)
        {
            observations.Add(new("harness-failure", "acceptance.harness-failure", $"{exception.GetType().Name}: {exception.Message}", false));
        }
        var allPassed = true;
        foreach (var observation in observations)
        {
            if (!observation.Passed)
            {
                allPassed = false;
                break;
            }
        }
        return new NotesAcceptanceResult(allPassed, observations).Validate();
    }
    private sealed class FailingAcceptanceMathRenderer : VoltaMathEngine.Ui.IMathRenderer
    {
        public VoltaMathEngine.Ui.MathRendererResult Render(VoltaMathEngine.Ui.MathRenderRequest request) => new(false, null, null, "acceptance-renderer-failed");
    }

    private sealed class ThrowingAcceptanceMathRenderer : VoltaMathEngine.Ui.IMathRenderer
    {
        public VoltaMathEngine.Ui.MathRendererResult Render(VoltaMathEngine.Ui.MathRenderRequest request) => throw new InvalidOperationException("acceptance-renderer-threw");
    }

    private sealed class ThrowingFirstAcceptanceMathRenderer : VoltaMathEngine.Ui.IMathRenderer
    {
        private int _calls;

        public VoltaMathEngine.Ui.MathRendererResult Render(VoltaMathEngine.Ui.MathRenderRequest request)
        {
            if (Interlocked.Increment(ref _calls) == 1) throw new InvalidOperationException("acceptance-renderer-threw");
            return new VoltaMathEngine.Ui.CanonicalMathRenderer().Render(request);
        }
    }

    private sealed class MalformedSuccessAcceptanceMathRenderer : VoltaMathEngine.Ui.IMathRenderer
    {
        public VoltaMathEngine.Ui.MathRendererResult Render(VoltaMathEngine.Ui.MathRenderRequest request) => new(true, null, null, null);
    }

    private static bool VerifyHistory(NotesWorkspaceContract workspace)
    {
        var page = new VoltaMathEngine.Ui.NotesPage(workspace);
        var id = workspace.Document.Blocks[0].Id;
        var before = workspace.Document.BlockCount;
        page.SelectBlock(id); page.Delete(id); page.Undo();
        return workspace.Document.BlockCount == before && workspace.Document.Contains(id);
    }
}

public sealed partial class NotesWorkspaceContract
{
    private readonly Dictionary<string, NoteCalculationState> _calculations = new(StringComparer.Ordinal);
    private readonly Dictionary<string, NoteEmbedState> _embeds = new(StringComparer.Ordinal);
    private readonly Dictionary<string, NoteTableState> _tables = new(StringComparer.Ordinal);
    private readonly Dictionary<string, NoteListState> _lists = new(StringComparer.Ordinal);
    private readonly Dictionary<string, NoteScratchworkState> _scratchwork = new(StringComparer.Ordinal);
    private readonly List<NoteColumnLayout> _columnLayouts = [];
    private readonly Dictionary<string, NoteAlignedMathState> _alignedMath = new(StringComparer.Ordinal);
    private readonly HashSet<string> _collapsedSections = new(StringComparer.Ordinal);
    private readonly Dictionary<string, NoteInternalLinkState> _internalLinks = new(StringComparer.Ordinal);
    private NoteOrganizationMetadata? _organization;
    private IReadOnlyList<NoteCalculationState>? _calculationsSnapshot;
    private IReadOnlyList<NoteEmbedState>? _embedsSnapshot;
    private IReadOnlyList<NoteTableState>? _tablesSnapshot;
    private IReadOnlyList<NoteListState>? _listsSnapshot;
    private IReadOnlyList<NoteScratchworkState>? _scratchworkSnapshot;
    private IReadOnlyList<NoteColumnLayout>? _columnLayoutsSnapshot;
    private IReadOnlyList<NoteAlignedMathState>? _alignedMathSnapshot;
    private IReadOnlyList<NoteInternalLinkState>? _internalLinksSnapshot;
    private IReadOnlyList<string>? _collapsedSectionIdsSnapshot;
    private FrozenSet<string>? _collapsedSectionsSnapshot;
    public NotesDocument Document { get; }
    public IReadOnlyList<NoteCalculationState> Calculations => _calculationsSnapshot ??= Snapshot(_calculations.Values);
    public IReadOnlyList<NoteEmbedState> Embeds => _embedsSnapshot ??= Snapshot(_embeds.Values);
    public IReadOnlyList<NoteTableState> Tables => _tablesSnapshot ??= Snapshot(_tables.Values);
    public IReadOnlyList<NoteListState> Lists => _listsSnapshot ??= Snapshot(_lists.Values);
    public IReadOnlyList<NoteScratchworkState> Scratchwork => _scratchworkSnapshot ??= Snapshot(_scratchwork.Values);
    public IReadOnlyList<NoteColumnLayout> ColumnLayouts => _columnLayoutsSnapshot ??= Snapshot(_columnLayouts);
    public IReadOnlyList<NoteAlignedMathState> AlignedMath => _alignedMathSnapshot ??= Snapshot(_alignedMath.Values);
    public IReadOnlySet<string> CollapsedSections => _collapsedSectionsSnapshot ??= _collapsedSections.ToFrozenSet(StringComparer.Ordinal);
    private IReadOnlyList<string> CollapsedSectionIds => _collapsedSectionIdsSnapshot ??= _collapsedSections.ToArray();
    public IReadOnlyList<NoteInternalLinkState> InternalLinks => _internalLinksSnapshot ??= Snapshot(_internalLinks.Values);
    public NoteOrganizationMetadata? Organization => _organization;
    public NotesWorkspaceContract(NotesDocument document) => Document = document ?? throw new ArgumentNullException(nameof(document));
    private static IReadOnlyList<T> Snapshot<T>(ICollection<T> values)
    {
        var snapshot = new T[values.Count];
        values.CopyTo(snapshot, 0);
        return new ReadOnlyCollection<T>(snapshot);
    }
    internal bool TryGetCalculation(string? blockId, out NoteCalculationState calculation) { if (string.IsNullOrWhiteSpace(blockId)) { calculation = null!; return false; } return _calculations.TryGetValue(blockId, out calculation!); }
    internal bool TryGetEmbed(string? blockId, out NoteEmbedState embed) { if (string.IsNullOrWhiteSpace(blockId)) { embed = null!; return false; } return _embeds.TryGetValue(blockId, out embed!); }
    internal bool TryGetTable(string? blockId, out NoteTableState table) { if (string.IsNullOrWhiteSpace(blockId)) { table = null!; return false; } return _tables.TryGetValue(blockId, out table!); }
    internal bool TryGetList(string? blockId, out NoteListState list) { if (string.IsNullOrWhiteSpace(blockId)) { list = null!; return false; } return _lists.TryGetValue(blockId, out list!); }
    internal bool TryGetInternalLink(string? linkId, out NoteInternalLinkState link) { if (string.IsNullOrWhiteSpace(linkId)) { link = null!; return false; } return _internalLinks.TryGetValue(linkId, out link!); }
    private void RequireBlockKind(string blockId, NoteBlockKind kind, string message)
    {
        if (Document.GetBlock(blockId).Kind != kind) throw new KeyNotFoundException(message);
    }
    private void RequireEmbedBlock(string blockId)
    {
        if (Document.GetBlock(blockId).Kind is not (NoteBlockKind.GraphReference or NoteBlockKind.GeometryReference or NoteBlockKind.StatisticsReference)) throw new KeyNotFoundException("Embed block is not present in the note.");
    }
    public MathDocument ToMathDocument()
    {
        var state = Document.Capture() with { Calculations = Calculations, Embeds = Embeds, Tables = Tables, Lists = Lists, Scratchwork = Scratchwork, ColumnLayouts = ColumnLayouts, AlignedMath = AlignedMath, CollapsedSectionIds = CollapsedSectionIds, Organization = Organization, InternalLinks = InternalLinks };
        return new MathDocument(Document.Id, new DocumentMetadata(Document.Title, DateTimeOffset.UtcNow, DateTimeOffset.UtcNow, "notes"), NotesDocumentCodec.Serialize(state));
    }
    public static NotesWorkspaceContract FromMathDocument(MathDocument document)
    {
        var state = NotesDocument.ReadState(document);
        var note = NotesDocument.FromState(document.Id, state);
        var result = new NotesWorkspaceContract(note);
        result.LoadValidatedState(state);
        return result;
    }
    private void LoadValidatedState(NotesDocumentState state)
    {
        _calculations.EnsureCapacity(state.Calculations?.Count ?? 0);
        _embeds.EnsureCapacity(state.Embeds?.Count ?? 0);
        _tables.EnsureCapacity(state.Tables?.Count ?? 0);
        _lists.EnsureCapacity(state.Lists?.Count ?? 0);
        _scratchwork.EnsureCapacity(state.Scratchwork?.Count ?? 0);
        _columnLayouts.EnsureCapacity(state.ColumnLayouts?.Count ?? 0);
        _alignedMath.EnsureCapacity(state.AlignedMath?.Count ?? 0);
        _collapsedSections.EnsureCapacity(state.CollapsedSectionIds?.Count ?? 0);
        _internalLinks.EnsureCapacity(state.InternalLinks?.Count ?? 0);
        foreach (var calculation in state.Calculations ?? []) _calculations.Add(calculation.BlockId, calculation);
        foreach (var embed in state.Embeds ?? []) _embeds.Add(embed.BlockId, embed);
        foreach (var table in state.Tables ?? []) _tables.Add(table.BlockId, table);
        foreach (var list in state.Lists ?? []) _lists.Add(list.BlockId, list);
        foreach (var group in state.Scratchwork ?? []) _scratchwork.Add(group.GroupId, group);
        if (state.ColumnLayouts is not null) _columnLayouts.AddRange(state.ColumnLayouts);
        foreach (var aligned in state.AlignedMath ?? []) _alignedMath.Add(aligned.BlockId, aligned);
        if (state.CollapsedSectionIds is not null) _collapsedSections.UnionWith(state.CollapsedSectionIds);
        foreach (var link in state.InternalLinks ?? []) _internalLinks.Add(link.LinkId, link);
        _organization = state.Organization;
    }
}


