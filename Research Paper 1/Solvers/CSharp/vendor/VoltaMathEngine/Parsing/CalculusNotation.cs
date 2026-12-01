using System.Text.RegularExpressions;

namespace VoltaMathEngine.Parsing;

/// <summary>
/// Reads the printed forms d/dx f and limit(x to a, f) as the same diff(...) and limit(...) calls the function syntax uses.
/// The derivative form applies only when the whole input starts with d/d and a variable, so d and dx are never taken for symbols elsewhere.
/// </summary>
internal static partial class CalculusNotation
{
    [GeneratedRegex(@"^\s*(?<open>\()?\s*d(?<ord>[²³]|\^\s*\d+)?\s*/\s*d\s*(?<var>[A-Za-z][A-Za-z0-9]*)(?<ord2>[²³]|\^\s*\d+)?\s*(?(open)\))\s*(?<body>-?[^\s*/^=+\-)].*)$", RegexOptions.CultureInvariant)]
    private static partial Regex Derivative();

    [GeneratedRegex(@"^\s*(?:derivative|deriv)\s*\(", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase)]
    private static partial Regex DerivativeCall();

    [GeneratedRegex(@"^\s*(?:limit|lim)\s*\((?<inner>.*)\)\s*$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase)]
    private static partial Regex Limit();

    [GeneratedRegex(@"^\s*(?<var>[A-Za-z][A-Za-z0-9]*)\s*(?:to|->|→)\s*(?<pt>[+\-]?\s*(?:\([^)]*\)|[^\s,]+))\s*,?\s*(?<body>.+?)\s*$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase)]
    private static partial Regex VariableFirst();

    [GeneratedRegex(@"^\s*(?<body>.+?)\s*,\s*(?<var>[A-Za-z][A-Za-z0-9]*)\s*(?:to|->|→)\s*(?<pt>[+\-]?\s*(?:\([^)]*\)|[^\s,]+))\s*$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase)]
    private static partial Regex VariableLast();

    public static string Rewrite(string text)
    {
        if (text.Contains('∞', StringComparison.Ordinal) && (Limit().IsMatch(text) || text.Contains("to", StringComparison.OrdinalIgnoreCase)))
            text = text.Replace("∞", "infinity", StringComparison.Ordinal);
        if (DerivativeCall().Match(text) is { Success: true } call)
            return "diff(" + text[call.Length..];
        if (Derivative().Match(text) is { Success: true } derivative)
        {
            var order = OrderOf(derivative.Groups["ord"].Value);
            var body = derivative.Groups["body"].Value.TrimEnd();
            var variable = derivative.Groups["var"].Value;
            // d/dx x^2 + 1 can mean the derivative of the sum or of the first term plus one, and guessing is a silent misread.
            if (SplitAtSum(body).Tail.Length > 0)
                throw new FormatException($"It is not clear how much d/d{variable} applies to. Put brackets around everything it should differentiate, as in d/d{variable} ({body}).");
            return order > 1 ? $"diff({body},{variable},{order})" : $"diff({body},{variable})";
        }
        if (Limit().Match(text) is not { Success: true } limit) return text;
        var inner = limit.Groups["inner"].Value;
        var match = VariableLast().Match(inner);
        if (!match.Success) match = VariableFirst().Match(inner);
        if (!match.Success) return text;
        var point = Regex.Replace(match.Groups["pt"].Value, @"\s+", "");
        return $"limit({match.Groups["body"].Value},{match.Groups["var"].Value},{point})";
    }

    private static (string Body, string Tail) SplitAtSum(string body)
    {
        var depth = 0;
        for (var index = 0; index < body.Length; index++)
        {
            var c = body[index];
            if (c is '(' or '[') depth++;
            else if (c is ')' or ']') depth--;
            else if (depth == 0 && index > 0 && c is '+' or '-' or '−')
            {
                var previous = index - 1;
                while (previous >= 0 && body[previous] == ' ') previous--;
                if (previous >= 0 && body[previous] is not ('*' or '/' or '^' or '(' or '+' or '-' or '−' or ',' or '=' or '×' or '÷'))
                    return (body[..index].TrimEnd(), " " + body[index..]);
            }
        }
        return (body, "");
    }

    private static int OrderOf(string marker) => marker switch
    {
        "" => 1,
        "²" => 2,
        "³" => 3,
        _ => int.TryParse(marker.TrimStart('^').Trim(), out var order) ? order : 1
    };
}
