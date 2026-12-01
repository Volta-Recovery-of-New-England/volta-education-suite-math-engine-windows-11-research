using System.Text;
using System.Text.RegularExpressions;

namespace VoltaMathEngine.Parsing;

/// <summary>
/// Reads the way these operations are written in a textbook as the call that owns them: Γ(x), J_n(x), L{f}, exp of a matrix, Aᴴ,
/// ∮ |z|=r f dz, and f(x) = g on [−L, L]. Only the written form is translated; the work stays in the operation's own module.
/// Anything that does not match is returned unchanged.
/// </summary>
public static partial class TextbookNotation
{
    public static string Rewrite(string text)
    {
        if (string.IsNullOrEmpty(text)) return text;
        text = Systems(text);
        text = Contour(text);
        text = Series(text);
        text = Transforms(text);
        text = Bessel(text);
        text = Gamma(text);
        text = ConjugateTranspose(text);
        text = MatrixExponential(text);
        return text;
    }

    /// <summary>The index of the bracket that closes the one at <paramref name="open"/>, or -1.</summary>
    private static int Close(string text, int open)
    {
        var depth = 0;
        for (var index = open; index < text.Length; index++)
        {
            if (text[index] is '(' or '[' or '{') depth++;
            else if (text[index] is ')' or ']' or '}' && --depth == 0) return index;
        }
        return -1;
    }

    /// <summary>The start of the operand that ends at <paramref name="end"/> (an identifier, or a call with its brackets), for a postfix mark such as ᴴ.</summary>
    private static int OperandStart(string text, int end)
    {
        var index = end;
        if (index >= 0 && text[index] == ')')
        {
            var depth = 0;
            for (; index >= 0; index--)
            {
                if (text[index] == ')') depth++;
                else if (text[index] == '(' && --depth == 0) break;
            }
            // A closing bracket with no opening one before it has no operand, so the mark is left for the parser to reject.
            if (index < 0) return end + 1;
            index--;
        }
        while (index >= 0 && (char.IsLetterOrDigit(text[index]) || text[index] == '_')) index--;
        return index + 1;
    }

    /// <summary>x + y = 5; x − y = 1 is a system, joined the way the solver already reads one.</summary>
    private static string Systems(string text)
    {
        var separator = text.Contains(';', StringComparison.Ordinal) ? ';' : PrimeOdeNotation.HasPrime(text) ? '\0' : ',';
        if (separator == '\0' || !text.Contains(separator, StringComparison.Ordinal) || text.Contains('{', StringComparison.Ordinal)) return text;
        var depth = 0;
        var parts = new List<string>();
        var start = 0;
        for (var index = 0; index < text.Length; index++)
        {
            if (text[index] is '(' or '[') depth++;
            else if (text[index] is ')' or ']') depth--;
            else if (text[index] == separator && depth == 0) { parts.Add(text[start..index]); start = index + 1; }
        }
        parts.Add(text[start..]);
        parts = [.. parts.Where(static part => !string.IsNullOrWhiteSpace(part))];
        // x = 2; x = 3 lists the roots of one unknown, which are alternatives rather than conditions that must all hold.
        if (parts.Count > 1 && parts.All(static part => part.Count(static c => c == '=') == 1 && !part.Contains("<=", StringComparison.Ordinal) && !part.Contains(">=", StringComparison.Ordinal)))
        {
            var sides = parts.Select(static part => part.Split('=')).ToList();
            var unknown = sides[0][0].Trim();
            if (Regex.IsMatch(unknown, @"^[A-Za-z][A-Za-z0-9_]*$") && sides.All(side => side[0].Trim() == unknown && !Regex.IsMatch(side[1], $@"(?<![A-Za-z0-9_]){Regex.Escape(unknown)}(?![A-Za-z0-9_])")))
                return string.Join(" or ", parts.Select(static part => part.Trim()));
        }
        return parts.Count > 1 && parts.All(static part => part.Count(static c => c == '=') == 1 && !part.Contains("<=", StringComparison.Ordinal) && !part.Contains(">=", StringComparison.Ordinal))
            ? string.Join(" and ", parts.Select(static part => part.Trim()))
            : text;
    }

    [GeneratedRegex(@"∮\s*\|\s*(?<v>[a-zA-Z])\s*(?:(?<sign>[+-])\s*(?<c>[0-9.]+)\s*)?\|\s*=\s*(?<r>[0-9.]+)\s*(?<body>.+?)\s*d\k<v>\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex ContourPattern();

    /// <summary>∮ |z − a| = r f(z) dz, a circle of radius r about a real centre a, counterclockwise.</summary>
    private static string Contour(string text)
    {
        var match = ContourPattern().Match(text.Replace('−', '-'));
        if (!match.Success) return text;
        var centre = match.Groups["c"].Success ? (match.Groups["sign"].Value == "-" ? "" : "-") + match.Groups["c"].Value : "0";
        var variable = match.Groups["v"].Value;
        return $"contourcircle({match.Groups["body"].Value},{variable},{centre},0,{match.Groups["r"].Value})";
    }

    [GeneratedRegex(@"^\s*(?:[a-zA-Z]\(\s*(?<v>[a-zA-Z])\s*\)\s*=\s*)?(?<body>.+?)\s+on\s+\[\s*[-−]\s*(?<l>[^,\]]+?)\s*,\s*(?<r>[^,\]]+?)\s*\]\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex SeriesPattern();

    /// <summary>f(x) = g on [−L, L], the Fourier series of g with half-period L.</summary>
    private static string Series(string text)
    {
        var match = SeriesPattern().Match(text);
        if (!match.Success || match.Groups["l"].Value.Trim() != match.Groups["r"].Value.Trim()) return text;
        var variable = match.Groups["v"].Success ? match.Groups["v"].Value : "x";
        return $"fseries({match.Groups["body"].Value},{variable},{match.Groups["l"].Value.Trim()})";
    }

    /// <summary>L{f} is the Laplace transform in t and s; L⁻¹{F} is the inverse, in s and t.</summary>
    private static string Transforms(string text)
    {
        var builder = new StringBuilder();
        for (var index = 0; index < text.Length; index++)
        {
            var inverse = text.AsSpan(index).StartsWith("L⁻¹{", StringComparison.Ordinal) || text.AsSpan(index).StartsWith("ℒ⁻¹{", StringComparison.Ordinal) || text.AsSpan(index).StartsWith("L^-1{", StringComparison.Ordinal);
            var forward = !inverse && (text.AsSpan(index).StartsWith("L{", StringComparison.Ordinal) || text.AsSpan(index).StartsWith("ℒ{", StringComparison.Ordinal));
            var previousIsName = index > 0 && (char.IsLetterOrDigit(text[index - 1]) || text[index - 1] == '_');
            if ((inverse || forward) && !previousIsName)
            {
                var open = text.IndexOf('{', index);
                var close = Close(text, open);
                if (close > 0)
                {
                    var body = text[(open + 1)..close].Trim();
                    builder.Append(inverse ? $"invlaplace({body},s,t)" : $"laplace({body},t,s)");
                    index = close;
                    continue;
                }
            }
            builder.Append(text[index]);
        }
        return builder.ToString();
    }

    [GeneratedRegex(@"(?<![A-Za-z0-9_])J(?:_\(?(?<n>-?[0-9]+(?:/[0-9]+)?)\)?|(?<n>[0-9]+))\(", RegexOptions.CultureInvariant)]
    private static partial Regex BesselPattern();

    /// <summary>J_n(x), J_(1/2)(x) and J0(x) are Bessel functions of the first kind.</summary>
    private static string Bessel(string text) => BesselPattern().Replace(text, static match => $"spbesselj({match.Groups["n"].Value},");

    [GeneratedRegex(@"(?<![A-Za-z0-9_])(?:Γ|gamma)\(", RegexOptions.CultureInvariant)]
    private static partial Regex GammaPattern();

    private static string Gamma(string text) => GammaPattern().Replace(text, "spgamma(");

    /// <summary>Aᴴ and A^H are the conjugate transpose.</summary>
    private static string ConjugateTranspose(string text)
    {
        while (true)
        {
            var mark = text.IndexOf('ᴴ', StringComparison.Ordinal);
            var width = 1;
            if (mark < 0)
            {
                mark = text.IndexOf("^H", StringComparison.Ordinal);
                width = 2;
                if (mark < 0 || mark + 2 < text.Length && char.IsLetterOrDigit(text[mark + 2])) return text;
            }
            if (mark == 0) return text;
            var start = OperandStart(text, mark - 1);
            if (start >= mark) return text;
            text = text[..start] + "ctranspose(" + text[start..mark] + ")" + text[(mark + width)..];
        }
    }

    /// <summary>exp of a matrix is e^(A t) at t = 1.</summary>
    private static string MatrixExponential(string text)
    {
        var result = new StringBuilder();
        for (var index = 0; index < text.Length; index++)
        {
            if (text.AsSpan(index).StartsWith("exp(matrix(", StringComparison.Ordinal) && (index == 0 || !char.IsLetterOrDigit(text[index - 1])))
            {
                var close = Close(text, index + 3);
                if (close > 0)
                {
                    result.Append("odematexp(").Append(text, index + 4, close - index - 4).Append(",1)");
                    index = close;
                    continue;
                }
            }
            result.Append(text[index]);
        }
        return result.ToString();
    }
}
