using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Calculator calls for LP duality, sensitivity and optimality reporting. Each takes the base model of lpmax, maximize c·x subject to A x ≤ b and
/// x ≥ 0, as vector(c), a matrix A and vector(b), in exact rational arithmetic.
/// </summary>
internal static class LpDualityOperations
{
    internal const string DualName = "lp-dual";
    internal const string ReducedName = "lp-reduced-costs";
    internal const string ShadowName = "lp-shadow-prices";
    internal const string RhsRangeName = "lp-rhs-ranges";
    internal const string ObjectiveRangeName = "lp-objective-ranges";
    internal const string SensitivityName = "lp-objective-sensitivity";
    internal const string ObjectiveHundredName = "lp-objective-hundred-percent";
    internal const string RhsHundredName = "lp-rhs-hundred-percent";
    internal const string CheckName = "lp-optimality-check";
    internal const string DegeneracyName = "lp-degeneracy";
    internal const string ReportName = "lp-report";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (DualName, "The dual solution y of max c·x subject to A x ≤ b, x ≥ 0, read from the optimal basis and returned only when it passes the dual feasibility and zero-gap checks: lpdual(c, A, b)", (e, _) => Guard(e, DualName, "lpdual", 3, 3, Dual)),
        (ReducedName, "Reduced costs c_j − A_jᵀy at the optimum; ≤ 0, and 0 on basic variables: lpreduced(c, A, b)", (e, _) => Guard(e, ReducedName, "lpreduced", 3, 3, Reduced)),
        (ShadowName, "Shadow prices with their left and right slopes, found over the whole set of optimal duals, so a degenerate vertex gives one-sided values: lpshadow(c, A, b)", (e, _) => Guard(e, ShadowName, "lpshadow", 3, 3, Shadow)),
        (RhsRangeName, "For each bᵢ, the range over which the optimal basis, and so its shadow price, stays valid: lprange(c, A, b)", (e, _) => Guard(e, RhsRangeName, "lprange", 3, 3, RhsRanges)),
        (ObjectiveRangeName, "For each c_j, the range over which the optimal basis stays optimal: lpobjrange(c, A, b)", (e, _) => Guard(e, ObjectiveRangeName, "lpobjrange", 3, 3, ObjectiveRanges)),
        (SensitivityName, "The optimal value and vertex as c_j alone varies, as linear pieces with their breakpoints: lpsens(c, A, b, j)", (e, _) => Guard(e, SensitivityName, "lpsens", 4, 4, Sensitivity)),
        (ObjectiveHundredName, "The 100% rule for simultaneous changes of the objective coefficients; a pass is sufficient only: lpobj100(c, A, b, dc)", (e, _) => Guard(e, ObjectiveHundredName, "lpobj100", 4, 4, args => Hundred(args, objective: true))),
        (RhsHundredName, "The 100% rule for simultaneous changes of the right-hand sides; a pass is sufficient only: lprhs100(c, A, b, db)", (e, _) => Guard(e, RhsHundredName, "lprhs100", 4, 4, args => Hundred(args, objective: false))),
        (CheckName, "Checks a given pair x, y: primal and dual feasibility, complementary slackness and the duality gap, with the verdict optimal, bounded-by or infeasible-pair: lpcheck(c, A, b, x, y) or lpcheck(c, A, b, x, y, tol)", (e, _) => Guard(e, CheckName, "lpcheck", 5, 6, Check)),
        (DegeneracyName, "Primal and dual degeneracy at the optimum, alternative optima proved or ruled out, and one-sided shadow prices of the tied rows: lpdegen(c, A, b)", (e, _) => Guard(e, DegeneracyName, "lpdegen", 3, 3, Degeneracy)),
        (ReportName, "The full LP sensitivity record as JSON, with a status on every field, the sign convention and the tolerance: lpreport(c, A, b)", (e, _) => Guard(e, ReportName, "lpreport", 3, 3, Report)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Refusal stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private sealed class Refusal(string message) : Exception(message);

    // ---- arguments --------------------------------------------------------------------------------------------------------------------------------

    private static LpProblem Problem(FunctionExpression call)
    {
        var c = Vector(call.Arguments[0], "objective");
        if (call.Arguments[1] is not MatrixExpression matrix) throw new Refusal("The constraint coefficients must be a matrix object.");
        if (matrix.Columns != c.Length) throw new Refusal("The matrix needs one column per objective coefficient.");
        var b = Vector(call.Arguments[2], "right-hand side");
        if (b.Length != matrix.Rows) throw new Refusal("The right-hand side needs one entry per matrix row.");
        var rows = new List<IReadOnlyList<Rational>>();
        for (var i = 0; i < matrix.Rows; i++)
        {
            var row = new Rational[matrix.Columns];
            for (var j = 0; j < matrix.Columns; j++) if (!Ex.TryRational(matrix[i, j], out row[j])) throw new Refusal("Every constraint coefficient must be a rational number.");
            rows.Add(row);
        }
        return LpProblem.Canonical(c, rows, b);
    }

    private static Rational[] Vector(ExpressionNode node, string what)
    {
        if (node is not FunctionExpression { Name: "vector" } vector) throw new Refusal($"The {what} must be vector(...) of rational numbers.");
        var values = new Rational[vector.Arguments.Length];
        for (var i = 0; i < values.Length; i++) if (!Ex.TryRational(vector.Arguments[i], out values[i])) throw new Refusal($"Every entry of the {what} must be a rational number.");
        return values;
    }

    private static LpAnalysis Optimum(LpProblem problem)
    {
        var analysis = LpDuality.Analyze(problem);
        if (!analysis.HasBasis) throw new Refusal($"{analysis.Status}: {analysis.Diagnostic}");
        return analysis;
    }

    private static ExpressionNode Vec(IEnumerable<Rational> values) => Ex.Fn("vector", values.Select(static v => Ex.Rat(v)).ToArray());
    private static SymbolicResult Text(string text, string operation) => SymbolicResult.Evaluated(LiteralExpression.Text(text), operation);
    private static string F(Rational value) => value.ToString();
    private static string Upper(Rational? value) => value is { } v ? v.ToString() : "+∞";

    private static string Lower(Rational? value) => value is { } v ? v.ToString() : "−∞";

    // ---- handlers ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Dual(FunctionExpression call)
    {
        var report = LpDuality.Dual(Optimum(Problem(call)));
        if (report.Status != LpReportStatus.Certified) throw new Refusal($"{report.Status}: {report.Diagnostic}");
        return SymbolicResult.Evaluated(Vec(report.Y), DualName);
    }

    private static SymbolicResult Reduced(FunctionExpression call)
    {
        var analysis = Optimum(Problem(call));
        return SymbolicResult.Evaluated(Vec(LpDuality.ReducedCosts(analysis.Problem, analysis.Y)), ReducedName);
    }

    private static SymbolicResult Shadow(FunctionExpression call)
    {
        var prices = LpDuality.ShadowPrices(Optimum(Problem(call)));
        var lines = prices.Select(p => p.Status == LpReportStatus.Unverified
            ? $"row {p.Row + 1}: y = {F(p.Y)}, slopes unverified"
            : p.Unique
                ? $"row {p.Row + 1}: shadow price {F(p.Y)} (unique)"
                : $"row {p.Row + 1}: reported y = {F(p.Y)}, one-sided: left slope {Upper(p.LeftSlope)}, right slope {Lower(p.RightSlope)}");
        return Text(string.Join("; ", lines), ShadowName);
    }

    private static SymbolicResult RhsRanges(FunctionExpression call)
    {
        var ranges = LpDuality.RhsRanges(Optimum(Problem(call)));
        return Text(string.Join("; ", ranges.Select(r => $"b{r.Index + 1} = {F(r.Nominal)}: {r.Range} ({r.Status}{(r.Note is null ? "" : ", " + r.Note)})")), RhsRangeName);
    }

    private static SymbolicResult ObjectiveRanges(FunctionExpression call)
    {
        var ranges = LpDuality.ObjectiveRanges(Optimum(Problem(call)));
        return Text(string.Join("; ", ranges.Select(r => $"c{r.Index + 1} = {F(r.Nominal)}: {r.Range} ({r.Status})")), ObjectiveRangeName);
    }

    private static SymbolicResult Sensitivity(FunctionExpression call)
    {
        var problem = Problem(call);
        if (!Ex.TryRational(call.Arguments[3], out var index) || index.Denominator != 1 || index < Rational.One || index > new Rational(problem.Variables, 1))
            throw new Refusal($"The variable index must be a whole number from 1 to {problem.Variables}.");
        var j = (int)index.Numerator - 1;
        var report = LpDuality.ObjectiveSensitivity(Optimum(problem), j);
        if (report.Status != LpReportStatus.Exact) throw new Refusal($"{report.Status}: {report.Diagnostic}");
        var pieces = report.Pieces.Select(p => $"c{j + 1} in {p.Range}: x = {LpDuality.Format(p.X)}, value {F(p.Intercept)} + {F(p.Slope)}·c{j + 1}");
        var breaks = report.Pieces.Zip(report.Pieces.Skip(1)).Select(pair => $"at c{j + 1} = {F(pair.First.Range.Upper!.Value)} both {LpDuality.Format(pair.First.X)} and {LpDuality.Format(pair.Second.X)} are optimal");
        return Text(string.Join("; ", pieces.Concat(breaks)), SensitivityName);
    }

    private static SymbolicResult Hundred(FunctionExpression call, bool objective)
    {
        var problem = Problem(call);
        var changes = Vector(call.Arguments[3], "vector of changes");
        var analysis = Optimum(problem);
        var ranges = objective ? LpDuality.ObjectiveRanges(analysis) : LpDuality.RhsRanges(analysis);
        if (changes.Length != ranges.Length) throw new Refusal($"The changes need one entry for each {(objective ? "objective coefficient" : "right-hand side")}.");
        var result = LpDuality.HundredPercent(changes, ranges);
        return Text($"{result.Status}: {result.Explanation}", objective ? ObjectiveHundredName : RhsHundredName);
    }

    private static SymbolicResult Check(FunctionExpression call)
    {
        var problem = Problem(call);
        var x = Vector(call.Arguments[3], "point x");
        var y = Vector(call.Arguments[4], "dual point y");
        if (x.Length != problem.Variables) throw new Refusal("x needs one entry per objective coefficient.");
        if (y.Length != problem.Rows) throw new Refusal("y needs one entry per constraint row.");
        var tolerance = Rational.Zero;
        if (call.Arguments.Length == 6 && (!Ex.TryRational(call.Arguments[5], out tolerance) || tolerance < Rational.Zero)) throw new Refusal("The tolerance must be a non-negative rational number.");
        var report = LpDuality.Optimality(problem, x, y, tolerance);
        var parts = new List<string>
        {
            $"verdict {report.Verdict} ({report.Status})",
            report.Explanation,
            $"primal: max violation {F(report.Primal.MaxViolation)}{(report.Primal.Worst is null ? "" : $" at {report.Primal.Worst}")} ({report.Primal.Status})",
        };
        if (report.Dual is { } dual) parts.Add($"dual: max violation {F(dual.MaxViolation)}{(dual.Worst is null ? "" : $" at {dual.Worst}")} ({dual.Status})");
        if (report.Complementarity is { } cs) parts.Add($"complementary slackness: largest product {F(cs.MaxProduct)} ({cs.Status})");
        if (report.Gap is { } gap) parts.Add($"gap b·y − c·x = {F(gap)}");
        return Text(string.Join("; ", parts), CheckName);
    }

    private static SymbolicResult Degeneracy(FunctionExpression call)
    {
        var analysis = Optimum(Problem(call));
        var report = LpDuality.Degeneracy(analysis);
        var parts = new List<string> { $"{report.Classification}: {report.Explanation}" };
        foreach (var row in report.TiedRows)
            parts.Add(row.Unique ? $"row {row.Row + 1} is tight with shadow price {F(row.Y)}" : $"row {row.Row + 1} is tight: left slope {Upper(row.LeftSlope)}, right slope {Lower(row.RightSlope)} (reported y = {F(row.Y)})");
        foreach (var group in report.DuplicateRows)
        {
            var total = group.Aggregate(Rational.Zero, (sum, i) => sum + analysis.Y[i]);
            parts.Add($"rows {string.Join(" and ", group.Select(static i => (i + 1).ToString(CultureInfo.InvariantCulture)))} are copies; their total dual is {F(total)}");
        }
        return Text(string.Join("; ", parts), DegeneracyName);
    }

    private static SymbolicResult Report(FunctionExpression call)
        => Text(LpReportSerializer.Serialize(LpReportSerializer.Build(Optimum(Problem(call)))), ReportName);
}
