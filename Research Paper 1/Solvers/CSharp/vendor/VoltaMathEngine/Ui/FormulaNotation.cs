using System.Text;
using System.Text.RegularExpressions;

namespace VoltaMathEngine.Ui;

/// <summary>Shared handling for formula strings written in plain-text notation: telling real math from a description, and showing it with math symbols.</summary>
public static partial class FormulaNotation
{
    // Two ASCII words side by side (one of them longer than a letter) mean the text is a sentence, not an expression:
    // the parser would read the gap as multiplication and print "equate × accumulation × factors".
    [GeneratedRegex(@"[A-Za-z]{2,}\s+[A-Za-z]|[A-Za-z]\s+[A-Za-z]{2,}")]
    private static partial Regex AdjacentWords();

    public static bool IsMathematical(string? text) =>
        !string.IsNullOrWhiteSpace(text) && !text.Contains(';') && !AdjacentWords().IsMatch(text);

    private const string SuperFrom = "0123456789+-=()nirtxyNktd";
    private const string SuperTo = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱʳᵗˣʸᴺᵏᵗᵈ";
    private const string SubFrom = "0123456789+-=()aehijklmnoprstuvx";
    private const string SubTo = "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₕᵢⱼₖₗₘₙₒₚᵣₛₜᵤᵥₓ";

    /// <summary>Plain-text notation with math symbols: x^(rt) and B_(t-1) as super/subscripts, * and comparison operators as symbols.</summary>
    public static string ToDisplay(string text)
    {
        if (string.IsNullOrEmpty(text)) return text;
        var s = text.Replace(">=", "≥").Replace("<=", "≤").Replace("!=", "≠").Replace("*", "×");
        s = BoundedSums(s);
        s = Script(s, '^', SuperFrom, SuperTo);
        return Script(s, '_', SubFrom, SubTo);
    }

    private static string Script(string text, char marker, string from, string to)
    {
        var result = new StringBuilder();
        for (var i = 0; i < text.Length; i++)
        {
            if (text[i] != marker || i + 1 >= text.Length) { result.Append(text[i]); continue; }
            string group; int end;
            if (text[i + 1] == '(')
            {
                var close = MatchingClose(text, i + 1);
                if (close < 0) { result.Append(text[i]); continue; }
                // A product inside a script is written by juxtaposition, as in e^(rt): the × is dropped, not left in the plain line.
                group = Juxtapose(text[(i + 1)..(close + 1)]); end = close;
                if (group[1..^1].All(char.IsLetterOrDigit)) group = group[1..^1];
            }
            else
            {
                var j = i + 1;
                while (j < text.Length && char.IsLetterOrDigit(text[j])) j++;
                group = text[(i + 1)..j]; end = j - 1;
            }
            if (group.Length == 0 || group.Any(c => from.IndexOf(c) < 0)) { result.Append(text[i]); continue; }
            foreach (var c in group) result.Append(to[from.IndexOf(c)]);
            i = end;
        }
        return result.ToString();
    }

    /// <summary>Drops each × that juxtaposition can replace. Between two digits it stays, since 2×3 written together is 23.</summary>
    private static string Juxtapose(string group)
    {
        var result = new StringBuilder();
        for (var k = 0; k < group.Length; k++)
        {
            if (group[k] == '×' && !(k > 0 && k + 1 < group.Length && char.IsDigit(group[k - 1]) && char.IsDigit(group[k + 1]))) continue;
            result.Append(group[k]);
        }
        return result.ToString();
    }

    /// <summary>sum(term, i, a, b) as Σ with its index and limits: sum(CF_t/(1+r)^t, t, 0, N) shows as Σₜ₌₀ᴺ CFₜ/(1+r)ᵗ.</summary>
    private static string BoundedSums(string text)
    {
        for (var at = text.IndexOf("sum(", StringComparison.Ordinal); at >= 0; at = text.IndexOf("sum(", at + 1, StringComparison.Ordinal))
        {
            if (at > 0 && char.IsLetter(text[at - 1])) continue;
            var close = MatchingClose(text, at + 3);
            if (close < 0) continue;
            var parts = TopLevel(text[(at + 4)..close], ',');
            if (parts.Count != 4) continue;
            var term = BoundedSums(parts[0].Trim());
            if (TopLevel(term, '+').Count > 1 || TopLevel(term, '-').Count > 1) term = $"({term})";
            var lower = $"{parts[1].Trim()}={parts[2].Trim()}";
            var upper = parts[3].Trim();
            var sum = "Σ" + (Mapped(lower, SubFrom, SubTo) ?? $"_({lower})") + (Mapped(upper, SuperFrom, SuperTo) ?? $"^({upper})") + " " + term;
            text = text[..at] + sum + text[(close + 1)..];
        }
        return text;
    }

    private static string? Mapped(string text, string from, string to) =>
        text.Length > 0 && text.All(from.Contains) ? string.Concat(text.Select(c => to[from.IndexOf(c)])) : null;

    /// <summary>Splits on a separator that sits outside every bracket pair; a leading sign is not a split.</summary>
    private static List<string> TopLevel(string text, char separator)
    {
        var parts = new List<string>();
        var depth = 0; var start = 0;
        for (var k = 0; k < text.Length; k++)
        {
            if (text[k] == '(') depth++;
            else if (text[k] == ')') depth--;
            else if (text[k] == separator && depth == 0 && k > 0) { parts.Add(text[start..k]); start = k + 1; }
        }
        parts.Add(text[start..]);
        return parts;
    }

    /// <summary>The bracket that closes the one at <paramref name="open"/>, counting nested pairs, or −1 when it is never closed.</summary>
    private static int MatchingClose(string text, int open)
    {
        var depth = 0;
        for (var k = open; k < text.Length; k++)
        {
            if (text[k] == '(') depth++;
            else if (text[k] == ')' && --depth == 0) return k;
        }
        return -1;
    }
}
