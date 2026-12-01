using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

/// <summary>Where an expression came from. Every origin goes through the same validation; the origin is recorded for provenance only.</summary>
public enum LabInputOrigin { Typed, Pasted, Intent }

public enum LabParseKind { Empty, Parsed, SyntaxError }

/// <summary>The structured form of one input. Positions refer to the text the user wrote, not to normalised text.</summary>
public sealed record LabParseOutcome(
    LabParseKind Kind,
    string Source,
    ExpressionNode? Expression,
    string? Diagnostic,
    int? Position,
    int Length,
    LabInputOrigin Origin,
    bool WasNormalized)
{
    public bool IsParsed => Kind == LabParseKind.Parsed && Expression is not null;
    public string? UnderstoodForm => Expression is null ? null : ReadableMathFormatter.Format(Expression);
}

/// <summary>
/// The one entry point from text to expression for the lab. Typed input, pasted input and input proposed by the
/// intent interpreter all take this path, so nothing skips validation.
/// </summary>
public sealed class LabExpressionParser
{
    private const int MaxLength = 4000;
    private readonly MathExpressionParser _parser = new();

    public LabParseOutcome Parse(string? source, LabInputOrigin origin)
    {
        if (!Enum.IsDefined(origin)) throw new ArgumentOutOfRangeException(nameof(origin));
        source ??= string.Empty;
        if (string.IsNullOrWhiteSpace(source)) return new(LabParseKind.Empty, source, null, null, null, 0, origin, false);
        if (source.Length > MaxLength) return new(LabParseKind.SyntaxError, source, null, "The expression is too long.", MaxLength, 1, origin, false);

        var normalization = MathInputNormalization.Normalize(source);
        var wasNormalized = !normalization.NormalizedText.Equals(source, StringComparison.Ordinal);
        var parse = _parser.Parse(normalization.NormalizedText);
        if (parse.IsSuccess) return new(LabParseKind.Parsed, source, parse.Expression, null, null, 0, origin, wasNormalized);

        var diagnostic = parse.Diagnostic ?? "The expression could not be read.";
        var position = LabDiagnosticPosition.TryRead(diagnostic, out var offset) ? MapToOriginal(normalization, offset) : (int?)null;
        return new(LabParseKind.SyntaxError, source, null, diagnostic, position, position is null ? 0 : 1, origin, wasNormalized);
    }

    /// <summary>Maps an offset in normalised text back to the user's original text, so highlights land where the user typed.</summary>
    private static int MapToOriginal(MathInputNormalizationResult normalization, int normalizedOffset)
    {
        foreach (var mapping in normalization.Mappings)
        {
            if (normalizedOffset >= mapping.NormalizedStart && normalizedOffset < mapping.NormalizedStart + Math.Max(1, mapping.NormalizedLength))
                return mapping.OriginalStart;
        }
        return Math.Clamp(normalizedOffset, 0, normalization.OriginalText.Length);
    }
}

internal static class LabDiagnosticPosition
{
    public static bool TryRead(string diagnostic, out int position)
    {
        position = 0;
        const string marker = "position ";
        var index = diagnostic.LastIndexOf(marker, StringComparison.OrdinalIgnoreCase);
        if (index < 0) return false;
        var start = index + marker.Length;
        var end = start;
        while (end < diagnostic.Length && char.IsDigit(diagnostic[end])) end++;
        return end > start && int.TryParse(diagnostic.AsSpan(start, end - start), out position);
    }
}
