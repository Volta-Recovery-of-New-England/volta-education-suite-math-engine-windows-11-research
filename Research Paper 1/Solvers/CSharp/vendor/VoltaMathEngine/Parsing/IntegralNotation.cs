using System.Text.RegularExpressions;

namespace VoltaMathEngine.Parsing;

/// <summary>
/// Reads the printed form of an integral, as in ∫ x^2 dx or ∫_0^1 x^2 dx, as the same integral(...) form the function syntax uses.
/// The differential is recognised only at the end of an input that starts with the integral sign, so d is never taken for a variable elsewhere.
/// </summary>
internal static partial class IntegralNotation
{
    [GeneratedRegex(@"^(?<pre>[^∫]*)∫\s*(?:_\s*(?<lo>\([^)]*\)|[^\s^]+)\s*\^\s*(?<hi>\([^)]*\)|[^\s]+))?\s*(?<body>.+?)\s*d(?<var>[A-Za-z][A-Za-z0-9]*)(?<post>\s*[+\-*/^)=<>].*)?\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex Pattern();

    public static string Rewrite(string text)
    {
        if (!text.Contains('∫', StringComparison.Ordinal)) return text;
        var match = Pattern().Match(text);
        if (!match.Success) return text;
        var body = match.Groups["body"].Value;
        var variable = match.Groups["var"].Value;
        var bounds = match.Groups["lo"].Success ? $",{Strip(match.Groups["lo"].Value)},{Strip(match.Groups["hi"].Value)}" : "";
        // 2 * ∫ x dx and ∫ x dx + 3: what comes before the sign and after the differential stays outside the integral.
        var before = match.Groups["pre"].Value;
        if (before.TrimEnd() is { Length: > 0 } trimmed && (char.IsLetterOrDigit(trimmed[^1]) || trimmed[^1] == ')')) before = trimmed + " * ";
        var after = match.Groups["post"].Success ? Rewrite(match.Groups["post"].Value) : "";
        return $"{before}integral({body},{variable}{bounds}){after}";
    }

    private static string Strip(string bound) => bound.StartsWith('(') && bound.EndsWith(')') ? bound[1..^1] : bound;
}
