using System.Text;
using System.Text.RegularExpressions;

namespace VoltaMathEngine.Parsing;

/// <summary>
/// Turns text pasted from documents, web pages and LaTeX into the plain syntax the parser reads: typographic dashes and operators, invisible characters,
/// full-width brackets, vulgar fractions, super and subscripts, \frac and \sqrt, and grouping brackets. Every rewrite keeps the meaning of the text it
/// replaces, and text with none of these characters comes back unchanged.
/// </summary>
internal static partial class InputNormalizer
{
    private const string Superscripts = "⁰¹²³⁴⁵⁶⁷⁸⁹";
    private const string Subscripts = "₀₁₂₃₄₅₆₇₈₉";

    private static readonly Dictionary<char, string> Fractions = new()
    {
        ['½'] = "1/2", ['⅓'] = "1/3", ['⅔'] = "2/3", ['¼'] = "1/4", ['¾'] = "3/4", ['⅕'] = "1/5", ['⅖'] = "2/5", ['⅗'] = "3/5", ['⅘'] = "4/5",
        ['⅙'] = "1/6", ['⅚'] = "5/6", ['⅛'] = "1/8", ['⅜'] = "3/8", ['⅝'] = "5/8", ['⅞'] = "7/8", ['⅐'] = "1/7", ['⅑'] = "1/9", ['⅒'] = "1/10"
    };

    [GeneratedRegex(@"(?<mixed>\d+)?(?<fraction>[½⅓⅔¼¾⅕⅖⅗⅘⅙⅚⅛⅜⅝⅞⅐⅑⅒])", RegexOptions.CultureInvariant)]
    private static partial Regex FractionGlyph();

    [GeneratedRegex(@"(?<sign>[⁺⁻])?(?<digits>[⁰¹²³⁴⁵⁶⁷⁸⁹]+)", RegexOptions.CultureInvariant)]
    private static partial Regex SuperscriptRun();

    [GeneratedRegex(@"(?<=[\p{L}\)])(?<digits>[₀₁₂₃₄₅₆₇₈₉]+)", RegexOptions.CultureInvariant)]
    private static partial Regex SubscriptRun();

    [GeneratedRegex(@"(?<kind>[∛∜])\s*(?<operand>\d+(?:\.\d+)?|\p{L}[\p{L}\p{N}_]*|\([^()]*\))", RegexOptions.CultureInvariant)]
    private static partial Regex RootGlyph();

    [GeneratedRegex(@"^\s*lim\s*_\s*[\(\{]\s*(?<var>[A-Za-z][A-Za-z0-9]*)\s*(?:->|→|\\to|\\rightarrow)\s*(?<point>[^\)\}]+?)\s*[\)\}]\s*(?<body>.+?)\s*$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase)]
    private static partial Regex LimitSubscript();

    [GeneratedRegex(@"(?<name>[A-Za-z][A-Za-z0-9_]*|\([^()]*\))ᵀ", RegexOptions.CultureInvariant)]
    private static partial Regex Transpose();

    [GeneratedRegex(@"∂\s*(?<ord>[²³])?\s*/\s*∂\s*(?<var>[A-Za-z][A-Za-z0-9]*)(?<ord2>[²³])?", RegexOptions.CultureInvariant)]
    private static partial Regex PartialDerivative();

    [GeneratedRegex(@"\\(?<name>arcsin|arccos|arctan|sinh|cosh|tanh|sin|cos|tan|sec|csc|cot|ln|log|exp)(?![A-Za-z])", RegexOptions.CultureInvariant)]
    private static partial Regex LatexFunction();

    public static string Normalize(string text)
    {
        if (text.Length == 0 || !NeedsWork(text)) return text;
        var builder = new StringBuilder(text.Length);
        foreach (var c in text)
        {
            switch (c)
            {
                case '​' or '‌' or '‍' or '⁠' or '﻿' or '­': break;
                case '–' or '—' or '‒' or '‐' or '‑' or '﹣' or '－': builder.Append('-'); break;
                case '∗' or '⋅' or '∙': builder.Append('*'); break;
                case '∕' or '⁄': builder.Append('/'); break;
                case '＋': builder.Append('+'); break;
                case '＝': builder.Append('='); break;
                case '（': builder.Append('('); break;
                case '）': builder.Append(')'); break;
                case '［': builder.Append('['); break;
                case '］': builder.Append(']'); break;
                case '｛': builder.Append('{'); break;
                case '｝': builder.Append('}'); break;
                case '，': builder.Append(','); break;
                case '″': builder.Append("''"); break;
                case '‴': builder.Append("'''"); break;
                default: builder.Append(c); break;
            }
        }
        text = builder.ToString();
        text = StripWrappingQuotes(text);
        text = text.Replace("**", "^", StringComparison.Ordinal);
        text = FractionGlyph().Replace(text, static m =>
        {
            var fraction = Fractions[m.Groups["fraction"].Value[0]];
            return m.Groups["mixed"].Success ? $"({m.Groups["mixed"].Value}+{fraction})" : $"({fraction})";
        });
        text = SuperscriptRun().Replace(text, static m =>
        {
            var digits = new string(m.Groups["digits"].Value.Select(static d => (char)('0' + Superscripts.IndexOf(d))).ToArray());
            return m.Groups["sign"].Value == "⁻" ? $"^(-{digits})" : "^" + digits;
        });
        text = SubscriptRun().Replace(text, static m => "_" + new string(m.Groups["digits"].Value.Select(static d => (char)('0' + Subscripts.IndexOf(d))).ToArray()));
        text = RootGlyph().Replace(text, static m => $"root({(m.Groups["kind"].Value == "∛" ? 3 : 4)},{m.Groups["operand"].Value})");
        text = text.Replace("∞", "infinity", StringComparison.Ordinal);
        text = Transpose().Replace(text, static m => $"transpose({m.Groups["name"].Value})");
        text = PartialDerivative().Replace(text, static m =>
        {
            var order = m.Groups["ord"].Success ? m.Groups["ord"].Value : m.Groups["ord2"].Value;
            return order.Length == 0 ? $"d/d{m.Groups["var"].Value}" : $"d^{(order == "²" ? 2 : 3)}/d{m.Groups["var"].Value}^{(order == "²" ? 2 : 3)}";
        });
        if (text.Contains('\\', StringComparison.Ordinal) || text.Contains('$', StringComparison.Ordinal)) text = Latex(text);
        if (LimitSubscript().Match(text) is { Success: true } limit)
            text = $"limit({limit.Groups["var"].Value} -> {limit.Groups["point"].Value.Trim()}, {limit.Groups["body"].Value})";
        return GroupingBrackets(text);
    }

    private static bool NeedsWork(string text)
    {
        foreach (var c in text)
        {
            if (c > 127 && c is not ('×' or '÷' or '−' or '·' or 'π' or '√' or '∫' or '°' or '≤' or '≥' or '≠' or '′')) return true;
            if (c is '\\' or '$' or '{' or '[') return true;
        }
        return text.Contains("**", StringComparison.Ordinal) || text.Contains("lim_", StringComparison.OrdinalIgnoreCase);
    }

    private static string StripWrappingQuotes(string text)
    {
        var trimmed = text.Trim();
        if (trimmed.Length >= 2 && (trimmed[0] == '“' && trimmed[^1] == '”' || trimmed[0] == '‘' && trimmed[^1] == '’')) return trimmed[1..^1];
        return text;
    }

    private static string Latex(string text)
    {
        text = text.Replace("$", "", StringComparison.Ordinal).Replace("\\left", "", StringComparison.Ordinal).Replace("\\right", "", StringComparison.Ordinal)
            .Replace("\\(", "(", StringComparison.Ordinal).Replace("\\)", ")", StringComparison.Ordinal)
            .Replace("\\,", " ", StringComparison.Ordinal).Replace("\\;", " ", StringComparison.Ordinal).Replace("\\!", "", StringComparison.Ordinal)
            .Replace("\\cdot", "*", StringComparison.Ordinal).Replace("\\times", "*", StringComparison.Ordinal).Replace("\\div", "/", StringComparison.Ordinal)
            .Replace("\\pi", "π", StringComparison.Ordinal).Replace("\\infty", "infinity", StringComparison.Ordinal)
            .Replace("\\leq", "<=", StringComparison.Ordinal).Replace("\\geq", ">=", StringComparison.Ordinal).Replace("\\neq", "!=", StringComparison.Ordinal);
        text = LatexFunction().Replace(text, "${name}");
        for (var guard = 0; guard < 64; guard++)
        {
            var frac = text.LastIndexOf("\\frac", StringComparison.Ordinal);
            var sqrt = text.LastIndexOf("\\sqrt", StringComparison.Ordinal);
            if (frac < 0 && sqrt < 0) break;
            if (frac >= sqrt && TryFraction(text, frac, out var fracResult)) { text = fracResult; continue; }
            if (sqrt >= 0 && TrySquareRoot(text, sqrt, out var sqrtResult)) { text = sqrtResult; continue; }
            break;
        }
        // x^{2} and x_{n}: braces are plain grouping once \frac and \sqrt are gone.
        return text.Replace('{', '(').Replace('}', ')');
    }

    private static bool TryFraction(string text, int at, out string result)
    {
        result = text;
        var index = at + "\\frac".Length;
        if (!TryGroup(text, ref index, out var numerator) || !TryGroup(text, ref index, out var denominator)) return false;
        result = text[..at] + $"(({numerator})/({denominator}))" + text[index..];
        return true;
    }

    private static bool TrySquareRoot(string text, int at, out string result)
    {
        result = text;
        var index = at + "\\sqrt".Length;
        string? degree = null;
        if (index < text.Length && text[index] == '[')
        {
            var close = text.IndexOf(']', index);
            if (close < 0) return false;
            degree = text[(index + 1)..close];
            index = close + 1;
        }
        if (!TryGroup(text, ref index, out var radicand)) return false;
        result = text[..at] + (degree is null ? $"sqrt({radicand})" : $"root({degree},{radicand})") + text[index..];
        return true;
    }

    private static bool TryGroup(string text, ref int index, out string content)
    {
        content = "";
        while (index < text.Length && text[index] == ' ') index++;
        if (index >= text.Length) return false;
        if (text[index] != '{')
        {
            content = text[index].ToString();
            index++;
            return true;
        }
        var depth = 0;
        for (var cursor = index; cursor < text.Length; cursor++)
        {
            if (text[cursor] == '{') depth++;
            else if (text[cursor] == '}' && --depth == 0)
            {
                content = text[(index + 1)..cursor];
                index = cursor + 1;
                return true;
            }
        }
        return false;
    }

    /// <summary>True when the nearest unclosed bracket before the index is a square or curly one, so the text at the index is a row or element of a list or matrix.</summary>
    private static bool InsideList(char[] characters, int index)
    {
        var stack = new Stack<char>();
        for (var i = 0; i < index; i++)
        {
            if (characters[i] is '(' or '[' or '{') stack.Push(characters[i]);
            else if (characters[i] is ')' or ']' or '}' && stack.Count > 0) stack.Pop();
        }
        return stack.Count > 0 && stack.Peek() is '[' or '{';
    }

    /// <summary>[2 + 3] and {2 + 3} with no comma or semicolon at their top level are plain grouping, written as (2 + 3). Lists and matrices keep their brackets.</summary>
    private static string GroupingBrackets(string text)
    {
        if (!text.Contains('[', StringComparison.Ordinal) && !text.Contains('{', StringComparison.Ordinal)) return text;
        var characters = text.ToCharArray();
        for (var index = 0; index < characters.Length; index++)
        {
            var open = characters[index];
            if (open is not ('[' or '{')) continue;
            var closer = open == '[' ? ']' : '}';
            var previous = index - 1;
            while (previous >= 0 && characters[previous] == ' ') previous--;
            if (previous >= 0 && (char.IsLetterOrDigit(characters[previous]) || characters[previous] is ')' or ']' or '_')) continue;
            if (InsideList(characters, index)) continue;
            var depth = 0;
            var close = -1;
            var separated = false;
            var nested = false;
            for (var cursor = index; cursor < characters.Length; cursor++)
            {
                var c = characters[cursor];
                if (c is '(' or '[' or '{')
                {
                    depth++;
                    if (cursor > index && c is '[' or '{') nested = true;
                }
                else if (c is ')' or ']' or '}')
                {
                    if (--depth == 0) { close = cursor; break; }
                }
                else if (depth == 1 && c is ',' or ';') separated = true;
            }
            if (close < 0 || characters[close] != closer || separated || nested) continue;
            characters[index] = '(';
            characters[close] = ')';
        }
        return new string(characters);
    }
}
