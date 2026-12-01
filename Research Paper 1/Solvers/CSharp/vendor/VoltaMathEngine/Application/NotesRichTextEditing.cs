using System.Collections.ObjectModel;
using System.Text.Json;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Application;

/// <summary>Stable metadata keys used by rich note spans.</summary>
public static class NoteInlineSpanMetadata
{
    public const string CanonicalExpression = "canonical-expression";
    public const string EvaluationContext = "evaluation-context";
    public const string Emphasis = "emphasis";
    public const string Code = "code";
    public const string Link = "link";
}

/// <summary>Parses the editable note source into typed spans without replacing math with rendered text.</summary>
public static class NoteRichTextEditing
{
    public static NoteRichText WithTextMetadata(NoteRichText content, string key, string value)
    {
        ArgumentNullException.ThrowIfNull(content);
        ArgumentException.ThrowIfNullOrWhiteSpace(key);
        ArgumentNullException.ThrowIfNull(value);
        if (key is not (NoteInlineSpanMetadata.Emphasis or NoteInlineSpanMetadata.Code or NoteInlineSpanMetadata.Link)) throw new ArgumentException("The text metadata key is not supported.", nameof(key));
        content.Validate();
        var spans = content.Spans.Select(span =>
        {
            if (span.Kind != NoteInlineSpanKind.Text) return CloneSpan(span);
            var metadata = new Dictionary<string, string>(span.Metadata ?? new Dictionary<string, string>());
            if (string.IsNullOrWhiteSpace(value)) metadata.Remove(key);
            else metadata[key] = value;
            return span with { Metadata = metadata };
        }).ToArray();
        return NormalizeMathMetadata(new NoteRichText(OwnSpans(spans)).Validate());
    }

    internal static NoteRichText Clone(NoteRichText content)
    {
        ArgumentNullException.ThrowIfNull(content);
        content.Validate();
        return NormalizeMathMetadata(new NoteRichText(OwnSpans(content.Spans.Select(CloneSpan))).Validate());
    }

    internal static bool Equivalent(NoteRichText left, NoteRichText right)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        if (left.Spans.Count != right.Spans.Count) return false;
        for (var index = 0; index < left.Spans.Count; index++)
        {
            var leftSpan = left.Spans[index];
            var rightSpan = right.Spans[index];
            if (leftSpan.Kind != rightSpan.Kind || !string.Equals(leftSpan.Source, rightSpan.Source, StringComparison.Ordinal)) return false;
            var leftMetadataCount = leftSpan.Metadata?.Count ?? 0;
            var rightMetadataCount = rightSpan.Metadata?.Count ?? 0;
            if (leftMetadataCount != rightMetadataCount) return false;
            if (leftMetadataCount > 0 && leftSpan.Metadata!.Any(item => !rightSpan.Metadata!.TryGetValue(item.Key, out var value) || !string.Equals(item.Value, value, StringComparison.Ordinal))) return false;
        }
        return true;
    }

    public static NoteRichText Parse(string source)
    {
        ArgumentNullException.ThrowIfNull(source);
        var spans = new List<NoteInlineSpan>();
        var textStart = 0;
        var cursor = 0;
        while (cursor < source.Length)
        {
            if (source[cursor] == '\\' && cursor + 1 < source.Length && source[cursor + 1] == '(')
            {
                if (cursor > textStart) spans.Add(new(NoteInlineSpanKind.Text, source[textStart..cursor], new Dictionary<string, string>()));
                var closing = FindClosingDelimiter(source, cursor + 2);
                if (closing < 0)
                {
                    spans.Add(new(NoteInlineSpanKind.Text, source[cursor..], new Dictionary<string, string>()));
                    textStart = source.Length;
                    break;
                }

                var expression = source[(cursor + 2)..closing];
                var parsed = new MathExpressionParser().Parse(expression);
                spans.Add(new(NoteInlineSpanKind.InlineMath, expression, new Dictionary<string, string>
                {
                    [NoteInlineSpanMetadata.CanonicalExpression] = parsed.Expression?.CanonicalForm ?? expression
                }));
                cursor = closing + 2;
                textStart = cursor;
                continue;
            }
            cursor++;
        }

        if (textStart < source.Length) spans.Add(new(NoteInlineSpanKind.Text, source[textStart..], new Dictionary<string, string>()));
        if (spans.Count == 0) spans.Add(new(NoteInlineSpanKind.Text, string.Empty, new Dictionary<string, string>()));
        return new NoteRichText(new ReadOnlyCollection<NoteInlineSpan>(spans));
    }

    public static NoteRichText ReconcileTextMetadata(NoteRichText previous, string source)
    {
        ArgumentNullException.ThrowIfNull(previous);
        ArgumentNullException.ThrowIfNull(source);
        previous.Validate();
        var parsed = Parse(source);
        var priorText = previous.Spans.Where(span => span.Kind == NoteInlineSpanKind.Text).ToList();
        var priorMath = previous.Spans.Where(span => span.Kind == NoteInlineSpanKind.InlineMath).ToList();
        var parsedMathSpans = parsed.Spans.Where(span => span.Kind == NoteInlineSpanKind.InlineMath).ToArray();
        var usedText = new bool[priorText.Count];
        var usedMath = new bool[priorMath.Count];
        var textOrdinal = 0;
        var mathOrdinal = 0;
        var spans = parsed.Spans.Select(span =>
        {
            if (span.Kind == NoteInlineSpanKind.InlineMath)
            {
                var canonical = span.Metadata![NoteInlineSpanMetadata.CanonicalExpression];
                var mathIndex = mathOrdinal++;
                var ordinalMatch = mathIndex < priorMath.Count && !usedMath[mathIndex] && (priorMath[mathIndex].Source.Equals(span.Source, StringComparison.Ordinal) || priorMath[mathIndex].Metadata?.TryGetValue(NoteInlineSpanMetadata.CanonicalExpression, out var ordinalCanonical) == true && ordinalCanonical.Equals(canonical, StringComparison.Ordinal))
                    ? mathIndex
                    : -1;
                var mathMatch = ordinalMatch >= 0 ? ordinalMatch : Enumerable.Range(0, priorMath.Count)
                    .Where(index => !usedMath[index] && (priorMath[index].Source.Equals(span.Source, StringComparison.Ordinal) || priorMath[index].Metadata?.TryGetValue(NoteInlineSpanMetadata.CanonicalExpression, out var priorCanonical) == true && priorCanonical.Equals(canonical, StringComparison.Ordinal)))
                    .FirstOrDefault(-1);
                var laterMathRepeatsOrdinalIdentity = mathIndex < priorMath.Count && parsedMathSpans.Skip(mathIndex + 1).Any(candidate => MathSpansMatch(priorMath[mathIndex], candidate));
                if (mathMatch < 0 && parsedMathSpans.Length == priorMath.Count && mathIndex < priorMath.Count && !usedMath[mathIndex] && !laterMathRepeatsOrdinalIdentity) mathMatch = mathIndex;
                if (mathMatch >= 0)
                {
                    usedMath[mathMatch] = true;
                    var metadata = new Dictionary<string, string>(priorMath[mathMatch].Metadata ?? new Dictionary<string, string>(), StringComparer.Ordinal)
                    {
                        [NoteInlineSpanMetadata.CanonicalExpression] = canonical
                    };
                    return span with { Metadata = metadata };
                }
                return span;
            }
            if (span.Kind != NoteInlineSpanKind.Text) return span;
            var ordinal = textOrdinal++;
            var match = Enumerable.Range(0, priorText.Count)
                .Where(index => !usedText[index] && priorText[index].Source.Length > 0 && (priorText[index].Source.Equals(span.Source, StringComparison.Ordinal) || span.Source.Contains(priorText[index].Source, StringComparison.Ordinal) || priorText[index].Source.Contains(span.Source, StringComparison.Ordinal)))
                .OrderByDescending(index => priorText[index].Source.Length)
                .FirstOrDefault(-1);
            if (match < 0 && ordinal < priorText.Count && !usedText[ordinal]) match = ordinal;
            if (match >= 0)
            {
                usedText[match] = true;
                return span with { Metadata = new Dictionary<string, string>(priorText[match].Metadata ?? new Dictionary<string, string>()) };
            }
            return span;
        }).ToArray();
        return NormalizeMathMetadata(new NoteRichText(OwnSpans(spans)).Validate());
    }

    public static string Serialize(NoteRichText content)
    {
        ArgumentNullException.ThrowIfNull(content);
        content.Validate();
        return string.Concat(content.Spans.Select(span => span.Kind == NoteInlineSpanKind.InlineMath
            ? $"\\({span.Source}\\)"
            : span.Source));
    }

    public static NoteInlineSpan CreateInlineMath(string expression)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(expression);
        var canonical = new MathExpressionParser().Parse(expression).Expression?.CanonicalForm ?? expression;
        return new NoteInlineSpan(NoteInlineSpanKind.InlineMath, expression, new Dictionary<string, string>
        {
            [NoteInlineSpanMetadata.CanonicalExpression] = canonical
        }).Validate();
    }

    public static NoteRichText WithInlineMathEvaluationContext(NoteRichText content, int mathOrdinal, EvaluationContext? context)
    {
        ArgumentNullException.ThrowIfNull(content);
        content.Validate();
        if (mathOrdinal < 0) throw new ArgumentOutOfRangeException(nameof(mathOrdinal));
        var mathIndices = content.Spans.Select((span, index) => (span, index)).Where(item => item.span.Kind == NoteInlineSpanKind.InlineMath).Select(item => item.index).ToArray();
        if (mathOrdinal >= mathIndices.Length) throw new ArgumentOutOfRangeException(nameof(mathOrdinal));
        var targetIndex = mathIndices[mathOrdinal];
        var target = content.Spans[targetIndex];
        var parsed = new MathExpressionParser().Parse(target.Source);
        if (context is not null && !parsed.IsSuccess) throw new InvalidOperationException("Only parseable inline mathematical expressions can retain an evaluation context.");
        var metadata = new Dictionary<string, string>(target.Metadata ?? new Dictionary<string, string>(), StringComparer.Ordinal);
        if (context is null) metadata.Remove(NoteInlineSpanMetadata.EvaluationContext);
        else metadata[NoteInlineSpanMetadata.EvaluationContext] = JsonSerializer.Serialize(context.Validate());
        var spans = content.Spans.Select((span, index) => index == targetIndex ? span with { Metadata = metadata } : CloneSpan(span)).ToArray();
        return NormalizeMathMetadata(new NoteRichText(OwnSpans(spans)).Validate());
    }

    public static EvaluationContext? TryReadInlineMathEvaluationContext(NoteInlineSpan span)
    {
        ArgumentNullException.ThrowIfNull(span);
        span.Validate();
        if (span.Kind != NoteInlineSpanKind.InlineMath || span.Metadata?.TryGetValue(NoteInlineSpanMetadata.EvaluationContext, out var serialized) != true || string.IsNullOrWhiteSpace(serialized)) return null;
        try { return JsonSerializer.Deserialize<EvaluationContext>(serialized)?.Validate(); }
        catch (JsonException) { return null; }
        catch (ArgumentException) { return null; }
    }

    public static IReadOnlyList<NoteDiagnostic> Diagnostics(string source)
    {
        ArgumentNullException.ThrowIfNull(source);
        var diagnostics = new List<NoteDiagnostic>();
        var sourceOffset = 0;
        foreach (var span in Parse(source).Spans)
        {
            if (span.Kind != NoteInlineSpanKind.InlineMath)
            {
                sourceOffset += span.Source.Length;
                continue;
            }
            var parse = new MathExpressionParser().Parse(span.Source);
            if (!parse.IsSuccess)
                diagnostics.Add(new("math.parse", parse.Diagnostic ?? "The mathematical expression could not be parsed.", sourceOffset, span.Source.Length + 4));
            sourceOffset += span.Source.Length + 4;
        }

        var unmatchedStart = source.IndexOf("\\(", StringComparison.Ordinal);
        while (unmatchedStart >= 0)
        {
            var closing = FindClosingDelimiter(source, unmatchedStart + 2);
            if (closing < 0)
            {
                diagnostics.Add(new("math.parse.incomplete", "The inline mathematical expression is incomplete.", unmatchedStart, source.Length - unmatchedStart));
                break;
            }

            var nextStart = source.IndexOf("\\(", closing + 2, StringComparison.Ordinal);
            unmatchedStart = nextStart;
        }
        return new ReadOnlyCollection<NoteDiagnostic>(diagnostics);
    }

    private static int FindClosingDelimiter(string source, int start)
    {
        for (var index = start; index + 1 < source.Length; index++)
            if (source[index] == '\\' && source[index + 1] == ')') return index;
        return -1;
    }

    private static bool MathSpansMatch(NoteInlineSpan left, NoteInlineSpan right) =>
        left.Source.Equals(right.Source, StringComparison.Ordinal) ||
        left.Metadata?.TryGetValue(NoteInlineSpanMetadata.CanonicalExpression, out var leftCanonical) == true &&
        right.Metadata?.TryGetValue(NoteInlineSpanMetadata.CanonicalExpression, out var rightCanonical) == true &&
        leftCanonical.Equals(rightCanonical, StringComparison.Ordinal);

    private static NoteInlineSpan CloneSpan(NoteInlineSpan span) => span with
    {
        Metadata = span.Metadata is null ? null : new Dictionary<string, string>(span.Metadata, StringComparer.Ordinal)
    };

    internal static IReadOnlyList<NoteInlineSpan> OwnSpans(IEnumerable<NoteInlineSpan> spans) => new ReadOnlyCollection<NoteInlineSpan>(spans.ToArray());

    internal static NoteRichText NormalizeMathMetadata(NoteRichText content)
    {
        ArgumentNullException.ThrowIfNull(content);
        content.Validate();
        var spans = content.Spans.Select(span =>
        {
            if (span.Kind != NoteInlineSpanKind.InlineMath || span.Metadata is null) return CloneSpan(span);
            var parse = new MathExpressionParser().Parse(span.Source);
            if (parse.Expression is not null || !span.Metadata.ContainsKey(NoteInlineSpanMetadata.EvaluationContext)) return CloneSpan(span);
            var metadata = new Dictionary<string, string>(span.Metadata, StringComparer.Ordinal);
            metadata.Remove(NoteInlineSpanMetadata.EvaluationContext);
            return span with { Metadata = metadata };
        }).ToArray();
        return new NoteRichText(OwnSpans(spans)).Validate();
    }
}
