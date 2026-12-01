using System.Globalization;

namespace VoltaMathEngine.Lab;

public enum LabDiffKind { Same, Changed, OnlyHere }

/// <summary>One written token in a side-by-side comparison, with a short reason when it differs.</summary>
public sealed record LabDiffToken(string Text, LabDiffKind Kind, string? Explanation);

public sealed record LabSyntaxDiff(IReadOnlyList<LabDiffToken> Left, IReadOnlyList<LabDiffToken> Right)
{
    public bool IsIdentical => Left.All(token => token.Kind == LabDiffKind.Same) && Right.All(token => token.Kind == LabDiffKind.Same);
}

/// <summary>
/// Lines two written forms of an expression up token by token and marks what changed. It compares text only: neither side is
/// parsed for meaning or evaluated, and the result is read-only.
/// </summary>
public static class LabSyntaxComparer
{
    public static LabSyntaxDiff Compare(string? left, LabNotation leftNotation, string? right, LabNotation rightNotation)
    {
        var a = LabBridgeTokenizer.Read(left).Select(token => token.Text).ToArray();
        var b = LabBridgeTokenizer.Read(right).Select(token => token.Text).ToArray();
        var table = new int[a.Length + 1, b.Length + 1];
        for (var i = a.Length - 1; i >= 0; i--)
            for (var j = b.Length - 1; j >= 0; j--)
                table[i, j] = a[i] == b[j] ? table[i + 1, j + 1] + 1 : Math.Max(table[i + 1, j], table[i, j + 1]);

        var leftTokens = new List<LabDiffToken>();
        var rightTokens = new List<LabDiffToken>();
        var (x, y) = (0, 0);
        while (x < a.Length || y < b.Length)
        {
            if (x < a.Length && y < b.Length && a[x] == b[y])
            {
                leftTokens.Add(new(a[x], LabDiffKind.Same, null));
                rightTokens.Add(new(b[y], LabDiffKind.Same, null));
                x++;
                y++;
                continue;
            }

            var gapLeft = new List<string>();
            var gapRight = new List<string>();
            while (x < a.Length && (y >= b.Length || a[x] != b[y]) && (y >= b.Length || table[x + 1, y] >= table[x, y + 1])) gapLeft.Add(a[x++]);
            while (y < b.Length && (x >= a.Length || a[x] != b[y]) && (x >= a.Length || table[x, y + 1] > table[x + 1, y])) gapRight.Add(b[y++]);
            if (gapLeft.Count == 0 && gapRight.Count == 0)
            {
                if (x < a.Length) gapLeft.Add(a[x++]);
                else gapRight.Add(b[y++]);
            }

            var paired = Math.Min(gapLeft.Count, gapRight.Count);
            for (var k = 0; k < paired; k++)
            {
                var reason = Explain(gapLeft[k], leftNotation, gapRight[k], rightNotation);
                leftTokens.Add(new(gapLeft[k], LabDiffKind.Changed, reason));
                rightTokens.Add(new(gapRight[k], LabDiffKind.Changed, reason));
            }

            for (var k = paired; k < gapLeft.Count; k++) leftTokens.Add(new(gapLeft[k], LabDiffKind.OnlyHere, string.Format(LabMessages.DiffOnlyHere.Text, gapLeft[k])));
            for (var k = paired; k < gapRight.Count; k++) rightTokens.Add(new(gapRight[k], LabDiffKind.OnlyHere, string.Format(LabMessages.DiffOnlyHere.Text, gapRight[k])));
        }

        return new(leftTokens, rightTokens);
    }

    private static string Explain(string left, LabNotation leftNotation, string right, LabNotation rightNotation)
    {
        foreach (var entry in LabFunctionMappings.Entries)
        {
            if (entry.Matches(left, leftNotation) && string.Equals(entry.NameFor(rightNotation), right, StringComparison.OrdinalIgnoreCase))
                return string.Format(LabMessages.DiffFunction.Text, left, right, LabNotations.NameOf(rightNotation).Text);
        }

        if (LabBridgeConstants.Spell(left, LabNotation.Lab) == LabBridgeConstants.Spell(right, LabNotation.Lab))
            return string.Format(LabMessages.DiffConstant.Text, left, right, LabNotations.NameOf(rightNotation).Text);

        return string.Format(LabMessages.DiffSymbol.Text, left, right);
    }
}

public enum LabAccuracyStatus { Passed, Failed, Unverified }

/// <summary>What the accuracy check found. Evaluation was done by the engine; this only holds the comparison.</summary>
public sealed record LabAccuracyReport(LabAccuracyStatus Status, int PointsTried, int PointsCompared, int PointsRequired, string? Difference, string Summary);

/// <summary>
/// Compares an expression with what it became after a trip through a calculator's notation, by evaluating both with the engine
/// at the same test points. Too few usable points is Unverified, not a pass, and a pass never claims equivalence everywhere.
/// </summary>
public static class LabTranslationAccuracy
{
    public const int RequiredWithVariables = 5;
    public const double Tolerance = 1e-9;
    private static readonly double[] Candidates = [0.5, 1.5, -2.25, 3.0, 0.1, 7.5, 2.0, -0.75, 4.2, 1.1, 2.7, -3.3];

    public static LabAccuracyReport Check(LabConversion conversion)
    {
        ArgumentNullException.ThrowIfNull(conversion);
        return Check(conversion.LabText, conversion.ReadBack);
    }

    public static LabAccuracyReport Check(string? original, string? readBack)
    {
        var left = LabEngineBridge.Parse(original);
        var right = LabEngineBridge.Parse(readBack);
        if (left is null || right is null) return Unverified(0, 0, 1);
        var names = LabEngineBridge.FreeVariables(left).Concat(LabEngineBridge.FreeVariables(right)).Distinct(StringComparer.Ordinal).ToArray();
        var required = names.Length == 0 ? 1 : RequiredWithVariables;
        var tried = names.Length == 0 ? 1 : Candidates.Length;
        var compared = 0;
        for (var point = 0; point < tried; point++)
        {
            var values = names.Select((name, index) => (name, value: Candidates[(point + 3 * index) % Candidates.Length])).ToDictionary(pair => pair.name, pair => pair.value, StringComparer.Ordinal);
            var a = LabEngineBridge.Evaluate(left, values);
            var b = LabEngineBridge.Evaluate(right, values);
            if (a is not { } first || b is not { } second) continue;
            compared++;
            if (Math.Abs(first - second) > Tolerance * Math.Max(1, Math.Max(Math.Abs(first), Math.Abs(second))))
            {
                var where = names.Length == 0 ? string.Empty : string.Join(", ", values.Select(pair => $"{pair.Key} = {pair.Value.ToString("G6", CultureInfo.InvariantCulture)}"));
                var difference = string.Format(LabMessages.AccuracyDifference.Text, where.Length == 0 ? "-" : where, first.ToString("G10", CultureInfo.InvariantCulture), second.ToString("G10", CultureInfo.InvariantCulture));
                return new(LabAccuracyStatus.Failed, tried, compared, required, difference, difference);
            }
        }

        if (compared < required) return Unverified(tried, compared, required);
        return new(LabAccuracyStatus.Passed, tried, compared, required, null, string.Format(LabMessages.AccuracyPassed.Text, compared, tried));
    }

    private static LabAccuracyReport Unverified(int tried, int compared, int required)
        => new(LabAccuracyStatus.Unverified, tried, compared, required, null, string.Format(LabMessages.AccuracyUnverified.Text, compared, required));
}

public enum LabKeyKind { Press, Shift, Alpha, Menu, Type }

/// <summary>One step of entering an expression: a key, a modifier key, a menu choice, or letters to type.</summary>
public sealed record LabKeyStep(string Label, LabKeyKind Kind);

/// <summary>The steps for an expression and the parts the key table has no entry for, which are shown as a catalog or menu step.</summary>
public sealed record LabKeystrokePreview(LabNotation Calculator, IReadOnlyList<LabKeyStep> Steps, IReadOnlyList<string> Unlisted);

/// <summary>
/// Reads calculator text and lists the keys to press for it. The key tables are reference data for each calculator's layout.
/// This is a guide to typing. Nothing is sent to a device and nothing is evaluated.
/// </summary>
public static class LabKeystrokePreviewer
{
    private static LabKeyStep Press(string label) => new(label, LabKeyKind.Press);

    private static LabKeyStep Shift(string label) => new(label, LabKeyKind.Shift);

    private static readonly Dictionary<string, LabKeyStep[]> CasioKeys = new(StringComparer.Ordinal)
    {
        ["+"] = [Press("+")], ["-"] = [Press("−")], ["*"] = [Press("×")], ["/"] = [Press("÷")], ["^"] = [Press("^")],
        ["("] = [Press("(")], [")"] = [Press(")")], ["."] = [Press(".")], [","] = [Shift("SHIFT"), Press(")")],
        ["sin"] = [Press("sin")], ["cos"] = [Press("cos")], ["tan"] = [Press("tan")],
        ["sin⁻¹"] = [Shift("SHIFT"), Press("sin")], ["cos⁻¹"] = [Shift("SHIFT"), Press("cos")], ["tan⁻¹"] = [Shift("SHIFT"), Press("tan")],
        ["ln"] = [Press("ln")], ["log"] = [Press("log")], ["√"] = [Press("√▪")], ["e"] = [new("ALPHA", LabKeyKind.Alpha), Press("×10ˣ")],
        ["π"] = [Shift("SHIFT"), Press("×10ˣ")], ["!"] = [Shift("SHIFT"), Press("x⁻¹")], ["e^"] = [Shift("SHIFT"), Press("ln")]
    };

    private static readonly Dictionary<string, LabKeyStep[]> TiKeys = new(StringComparer.Ordinal)
    {
        ["+"] = [Press("+")], ["-"] = [Press("−")], ["*"] = [Press("×")], ["/"] = [Press("÷")], ["^"] = [Press("^")],
        ["("] = [Press("(")], [")"] = [Press(")")], ["."] = [Press(".")], [","] = [Press(",")], ["="] = [Press("=")], ["!"] = [Press("!")]
    };

    public static LabKeystrokePreview Preview(string? calculatorText, LabNotation calculator)
    {
        if (!LabNotations.IsCalculator(calculator)) throw new ArgumentOutOfRangeException(nameof(calculator));
        var table = calculator == LabNotation.Casio ? CasioKeys : TiKeys;
        var steps = new List<LabKeyStep>();
        var unlisted = new List<string>();
        var tokens = LabBridgeTokenizer.Read(calculatorText);
        for (var index = 0; index < tokens.Count; index++)
        {
            var token = tokens[index];
            if (token.Kind == LabTokenKind.Number)
            {
                steps.AddRange(token.Text.Select(digit => Press(digit.ToString())));
                continue;
            }

            if (token.Text == "-" && (index == 0 || tokens[index - 1] is { Kind: LabTokenKind.Symbol, Text: not ")" }))
            {
                steps.Add(Press("(−)"));
                continue;
            }

            if (table.TryGetValue(token.Text, out var keys))
            {
                steps.AddRange(keys);
                continue;
            }

            unlisted.Add(token.Text);
            steps.Add(calculator == LabNotation.TiNspire && token.Kind == LabTokenKind.Word && token.Text.All(char.IsAsciiLetterOrDigit)
                ? new(token.Text, LabKeyKind.Type)
                : new(string.Format(LabMessages.KeysCatalog.Text, token.Text), LabKeyKind.Menu));
        }

        return new(calculator, steps, unlisted);
    }
}
