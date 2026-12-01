namespace VoltaMathEngine.Ui;

public sealed record MathInputNormalizationMapping(int OriginalStart, int OriginalLength, int NormalizedStart, int NormalizedLength);

public sealed record MathInputNormalizationResult(
    string OriginalText,
    string NormalizedText,
    IReadOnlyList<MathInputNormalizationMapping> Mappings);

public static class MathInputNormalization
{
    public static MathInputNormalizationResult Normalize(string source)
    {
        ArgumentNullException.ThrowIfNull(source);
        var builder = new System.Text.StringBuilder(source.Length);
        var mappings = new List<MathInputNormalizationMapping>();
        for (var index = 0; index < source.Length; index++)
        {
            var originalStart = index;
            if (SuperscriptRun(source, index) is { } run)
            {
                builder.Append(run.Text);
                mappings.Add(new(originalStart, run.Length, builder.Length - run.Text.Length, run.Text.Length));
                index += run.Length - 1;
                continue;
            }
            if (SubscriptFraction(source, index) is { } fraction)
            {
                builder.Append(fraction.Text);
                mappings.Add(new(originalStart, fraction.Length, builder.Length - fraction.Text.Length, fraction.Text.Length));
                index += fraction.Length - 1;
                continue;
            }
            var replacement = source[index] switch
            {
                '×' or '⋅' or '∙' => "*",
                '⁄' => "/",
                '″' => "''",
                '½' => "(1/2)",
                '⅓' => "(1/3)",
                '⅔' => "(2/3)",
                '¼' => "(1/4)",
                '¾' => "(3/4)",
                >= '₀' and <= '₉' => ((char)('0' + (source[index] - '₀'))).ToString(),
                '÷' => "/",
                '−' or '–' or '—' => "-",
                '≤' => "<=",
                '≥' => ">=",
                'π' => "pi",
                '√' => "sqrt",
                _ => source[index].ToString()
            };
            builder.Append(replacement);
            mappings.Add(new(originalStart, 1, builder.Length - replacement.Length, replacement.Length));
        }
        return new(source, builder.ToString(), mappings);
    }

    // J₁/₂ keeps its subscript as _(1/2), so the slash is not read as a division of J1 by 2.
    private static (string Text, int Length)? SubscriptFraction(string source, int start)
    {
        var index = start;
        var top = new System.Text.StringBuilder();
        while (index < source.Length && source[index] is >= '₀' and <= '₉') top.Append((char)('0' + (source[index++] - '₀')));
        if (top.Length == 0 || index >= source.Length || source[index] is not ('/' or '⁄')) return null;
        index++;
        var bottom = new System.Text.StringBuilder();
        while (index < source.Length && source[index] is >= '₀' and <= '₉') bottom.Append((char)('0' + (source[index++] - '₀')));
        return bottom.Length == 0 ? null : ($"_({top}/{bottom})", index - start);
    }

    private const string SuperscriptDigits = "⁰¹²³⁴⁵⁶⁷⁸⁹";

    // A run of superscript digits (with an optional sign) becomes ^n or ^(-n); a lone ² or ³ is left for the tokenizer.
    private static (string Text, int Length)? SuperscriptRun(string source, int start)
    {
        var index = start;
        var negative = false;
        if (source[index] is '⁻' or '⁺')
        {
            negative = source[index] == '⁻';
            index++;
        }
        var digits = new System.Text.StringBuilder();
        while (index < source.Length && SuperscriptDigits.IndexOf(source[index]) is var d and >= 0)
        {
            digits.Append((char)('0' + d));
            index++;
        }
        if (digits.Length == 0) return null;
        var length = index - start;
        if (length == 1 && source[start] is '²' or '³') return null;
        return (negative ? $"^(-{digits})" : $"^{digits}", length);
    }
}
