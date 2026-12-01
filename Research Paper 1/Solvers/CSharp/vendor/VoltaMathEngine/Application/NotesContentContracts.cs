using System.Collections.ObjectModel;
using System.Text;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Application;

public enum NoteInlineSpanKind { Text, InlineMath }
public enum NoteMathPresentation { LinearSource, Rendered }
public sealed record NoteInlineSpan(NoteInlineSpanKind Kind, string Source, IReadOnlyDictionary<string, string>? Metadata = null)
{
    public NoteInlineSpan Validate()
    {
        if (!Enum.IsDefined(Kind) || Source is null) throw new ArgumentException("Inline spans require a supported kind and source content.");
        if (Metadata is not null)
            foreach (var item in Metadata)
            {
                if (string.IsNullOrWhiteSpace(item.Key) || item.Value is null) throw new ArgumentException("Inline span metadata requires stable keys and non-null values.");
                if (IsReservedMetadataKey(item.Key) && !IsCanonicalReservedMetadataKey(item.Key)) throw new ArgumentException("Inline span metadata uses a non-canonical reserved key.");
            }
        if (Kind == NoteInlineSpanKind.InlineMath)
        {
            if (Metadata is null || !Metadata.Keys.Contains(NoteInlineSpanMetadata.CanonicalExpression, StringComparer.Ordinal)) throw new ArgumentException("Inline math spans require canonical expression metadata.");
            var canonical = Metadata[NoteInlineSpanMetadata.CanonicalExpression];
            if (Metadata.Keys.Any(key => key is NoteInlineSpanMetadata.Emphasis or NoteInlineSpanMetadata.Code or NoteInlineSpanMetadata.Link))
                throw new ArgumentException("Inline math spans cannot contain text-formatting metadata.");
            var parse = new MathExpressionParser().Parse(Source);
            if (parse.Expression is not null && !string.Equals(canonical, parse.Expression.CanonicalForm, StringComparison.Ordinal) && !IsLegacyStructuralCanonical(canonical, Source)) throw new ArgumentException("Inline math canonical data must match its editable expression.");
            if (parse.Expression is null && !string.Equals(canonical, Source, StringComparison.Ordinal) && !IsLegacyStructuralCanonical(canonical, Source)) throw new ArgumentException("Invalid inline math must retain its editable source as fallback canonical data.");
        }
        return this;
    }

    /// <summary>
    /// Workspaces saved before structural calculus and matrix syntax stored these names as ordinary function calls. The
    /// stored canonical form is kept as written when it holds a call of that name and the source really contains one, so older notes load.
    /// </summary>
    private static bool IsLegacyStructuralCanonical(string canonical, string source) =>
        new[] { "matrix", "summation", "product", "integral", "limit", "vector", "determinant", "row" }
            .Any(name => canonical.Contains($"function({name};", StringComparison.OrdinalIgnoreCase) && source.Contains(name + "(", StringComparison.OrdinalIgnoreCase));

    private static bool IsReservedMetadataKey(string key) =>
        string.Equals(key, NoteInlineSpanMetadata.CanonicalExpression, StringComparison.OrdinalIgnoreCase) ||
        string.Equals(key, NoteInlineSpanMetadata.EvaluationContext, StringComparison.OrdinalIgnoreCase) ||
        string.Equals(key, NoteInlineSpanMetadata.Emphasis, StringComparison.OrdinalIgnoreCase) ||
        string.Equals(key, NoteInlineSpanMetadata.Code, StringComparison.OrdinalIgnoreCase) ||
        string.Equals(key, NoteInlineSpanMetadata.Link, StringComparison.OrdinalIgnoreCase);

    private static bool IsCanonicalReservedMetadataKey(string key) =>
        key is NoteInlineSpanMetadata.CanonicalExpression or NoteInlineSpanMetadata.EvaluationContext or NoteInlineSpanMetadata.Emphasis or NoteInlineSpanMetadata.Code or NoteInlineSpanMetadata.Link;
}

public sealed record NoteMathPresentationState(string CanonicalExpression, NoteMathPresentation Presentation = NoteMathPresentation.LinearSource, string? Label = null, double Scale = 1, string? SourceExpression = null, string? FormulaReferenceId = null)
{
    public NoteMathPresentationState Validate()
    {
        if (!Enum.IsDefined(Presentation) || SourceExpression is null && string.IsNullOrWhiteSpace(CanonicalExpression) || Label is not null && (string.IsNullOrWhiteSpace(Label) || Label.Length > 120) || FormulaReferenceId is not null && string.IsNullOrWhiteSpace(FormulaReferenceId) || double.IsNaN(Scale) || double.IsInfinity(Scale) || Scale is < .75 or > 2.5)
            throw new ArgumentException("Math presentation requires a supported mode, canonical expression data, source-compatible expression data, valid optional label, and bounded scale.");
        if (SourceExpression is not null && !string.Equals(CanonicalExpression, NoteMathSource.Canonicalize(SourceExpression), StringComparison.Ordinal))
            throw new ArgumentException("Math presentation canonical data must match its editable expression.");
        return this;
    }
    public string EditableExpression => SourceExpression ?? CanonicalExpression;
}

internal static class NoteMathSource
{
    public static string Canonicalize(string source)
    {
        ArgumentNullException.ThrowIfNull(source);
        return string.Join('\n', source.Split('\n').Select(line =>
        {
            var normalizedLine = line.TrimEnd('\r');
            return new MathExpressionParser().Parse(normalizedLine).Expression?.CanonicalForm ?? normalizedLine;
        }));
    }

    public static IReadOnlyList<NoteDiagnostic>? Diagnostics(string source)
    {
        ArgumentNullException.ThrowIfNull(source);
        var diagnostics = new List<NoteDiagnostic>();
        var offset = 0;
        foreach (var line in source.Split('\n'))
        {
            var normalizedLine = line.TrimEnd('\r');
            var parse = new MathExpressionParser().Parse(normalizedLine);
            if (!parse.IsSuccess)
                diagnostics.Add(new NoteDiagnostic("math.parse", parse.Diagnostic ?? "The mathematical expression could not be parsed.", offset, normalizedLine.Length));
            offset += line.Length + 1;
        }
        return diagnostics.Count == 0 ? null : diagnostics;
    }
}

public sealed record NoteCalculationExpansion(string? ExactValue = null, string? ApproximateValue = null, IReadOnlyList<string>? Conditions = null, IReadOnlyList<string>? DerivationSteps = null, IReadOnlyList<string>? Diagnostics = null)
{
    public NoteCalculationExpansion Validate()
    {
        if (ExactValue is null && ApproximateValue is null && (Conditions is null || Conditions.Count == 0) && (DerivationSteps is null || DerivationSteps.Count == 0) && (Diagnostics is null || Diagnostics.Count == 0)) throw new ArgumentException("Calculation expansion must contain structured result details.");
        ValidateDetails(Conditions);
        ValidateDetails(DerivationSteps);
        ValidateDetails(Diagnostics);
        return this;
    }
    private static void ValidateDetails(IReadOnlyList<string>? details)
    {
        if (details is null) return;
        foreach (var detail in details)
            if (string.IsNullOrWhiteSpace(detail)) throw new ArgumentException("Calculation expansion details cannot be blank.");
    }
}

public sealed record NoteRichText(IReadOnlyList<NoteInlineSpan> Spans)
{
    public NoteRichText Validate()
    {
        if (Spans is null || Spans.Count == 0) throw new ArgumentException("Rich text requires typed spans.");
        foreach (var span in Spans)
            if (span is null) throw new ArgumentException("Rich text requires typed spans.");
        foreach (var span in Spans) span.Validate();
        return this;
    }
    public string CanonicalMathSource()
    {
        return string.Join('\n', Spans
            .Where(span => span.Kind == NoteInlineSpanKind.InlineMath)
            .Select(span => span.Metadata!["canonical-expression"]));
    }
    public string EditableMathSource()
    {
        return string.Join('\n', Spans
            .Where(span => span.Kind == NoteInlineSpanKind.InlineMath)
            .Select(span => span.Source));
    }
    public string SourceText()
    {
        StringBuilder? source = null;
        foreach (var span in Spans) (source ??= new StringBuilder(span.Source.Length)).Append(span.Source);
        return source?.ToString() ?? string.Empty;
    }
}

public sealed record NoteLinkTarget(string TargetBlockId, string LinkId, string? TargetDocumentId = null)
{
    public NoteLinkTarget Validate() => string.IsNullOrWhiteSpace(TargetBlockId) || string.IsNullOrWhiteSpace(LinkId) || TargetDocumentId is not null && string.IsNullOrWhiteSpace(TargetDocumentId) ? throw new ArgumentException("Internal links require stable target and link identities.") : this;
}

public enum NoteInternalLinkReferenceState { Linked, BrokenReference }

public sealed record NoteInternalLinkState(string LinkId, string TargetBlockId, NoteInternalLinkReferenceState State = NoteInternalLinkReferenceState.Linked, string? TargetDocumentId = null)
{
    public NoteInternalLinkState Validate(IReadOnlySet<string> blockIds, string? currentDocumentId = null)
    {
        if (string.IsNullOrWhiteSpace(LinkId) || string.IsNullOrWhiteSpace(TargetBlockId) || !Enum.IsDefined(State) || blockIds is null || TargetDocumentId is not null && string.IsNullOrWhiteSpace(TargetDocumentId)) throw new ArgumentException("Internal links require stable identities and supported reference state.");
        if (State == NoteInternalLinkReferenceState.Linked && TargetDocumentId is null && !blockIds.Contains(TargetBlockId)) throw new KeyNotFoundException("A linked internal target must exist.");
        if (TargetDocumentId is not null && currentDocumentId is not null && TargetDocumentId.Equals(currentDocumentId, StringComparison.Ordinal)) throw new ArgumentException("Cross-note links require a different target document.");
        return this;
    }
}

public sealed class NoteStructureIndex
{
    public IReadOnlyList<NoteHeadingState> Headings { get; private set; } = [];
    private NotesDocument? _document;
    private long _documentRevision;
    public void Rebuild(NotesDocument document)
    {
        ArgumentNullException.ThrowIfNull(document);
        if (ReferenceEquals(_document, document) && _documentRevision == document.Revision) return;
        var headings = new List<NoteHeadingState>(document.BlockCount);
        foreach (var block in document.Blocks)
        {
            if (block.Kind != NoteBlockKind.Heading) continue;
            var digitCount = 0;
            while (digitCount < block.Content.Length && char.IsDigit(block.Content[digitCount])) digitCount++;
            var level = digitCount > 0 && int.TryParse(block.Content.AsSpan(0, digitCount), out var parsed) ? parsed : 1;
            headings.Add(new NoteHeadingState(block.Id, Math.Clamp(level, 1, 6)).Validate());
        }
        Headings = new ReadOnlyCollection<NoteHeadingState>(headings);
        _document = document;
        _documentRevision = document.Revision;
    }
}
