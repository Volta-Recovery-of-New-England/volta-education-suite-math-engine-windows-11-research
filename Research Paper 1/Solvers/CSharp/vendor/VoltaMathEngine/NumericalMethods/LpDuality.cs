using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// A linear program in the form the duality and sensitivity reports use: maximize c·x subject to the rows and x ≥ 0. A minimization is reported by
/// maximizing −c·x. The dual is minimize b·y subject to Aᵀy ≥ c, with yᵢ ≥ 0 on a ≤ row, yᵢ ≤ 0 on a ≥ row and yᵢ free on an equality row, so yᵢ
/// is the rate at which the optimal value rises per unit increase of bᵢ.
/// </summary>
public sealed record LpProblem(ImmutableArray<Rational> Objective, ImmutableArray<LpConstraint> Constraints)
{
    public int Variables => Objective.Length;
    public int Rows => Constraints.Length;

    /// <summary>The base model: maximize c·x subject to A x ≤ b and x ≥ 0.</summary>
    public static LpProblem Canonical(IReadOnlyList<Rational> objective, IReadOnlyList<IReadOnlyList<Rational>> matrix, IReadOnlyList<Rational> rhs)
        => new([.. objective], [.. matrix.Select((row, i) => new LpConstraint([.. row], LpRelation.LessOrEqual, rhs[i]))]);

    public LpVariableSign DualSign(int row) => Constraints[row].Relation switch
    {
        LpRelation.LessOrEqual => LpVariableSign.NonNegative,
        LpRelation.GreaterOrEqual => LpVariableSign.NonPositive,
        _ => LpVariableSign.Free,
    };

    public Rational RowValue(int row, IReadOnlyList<Rational> x)
    {
        var sum = Rational.Zero;
        for (var j = 0; j < Variables; j++) sum += Constraints[row].Coefficients[j] * x[j];
        return sum;
    }

    public Rational ColumnValue(int column, IReadOnlyList<Rational> y)
    {
        var sum = Rational.Zero;
        for (var i = 0; i < Rows; i++) sum += Constraints[i].Coefficients[column] * y[i];
        return sum;
    }
}

public enum LpVariableSign { NonNegative, NonPositive, Free, Zero }

/// <summary>An interval whose null ends are infinite: a null lower end is −∞ and a null upper end is +∞.</summary>
public sealed record LpInterval(Rational? Lower, Rational? Upper)
{
    public bool Contains(Rational value) => (Lower is not { } lo || value >= lo) && (Upper is not { } hi || value <= hi);

    public override string ToString() => $"[{(Lower is { } lo ? lo.ToString() : "−∞")}, {(Upper is { } hi ? hi.ToString() : "+∞")}]";
}

/// <summary>The status words the reports use. Each number keeps the status it was computed with.</summary>
public static class LpReportStatus
{
    public const string Certified = "certified";
    public const string Exact = "exact";
    public const string Numerical = "numerical";
    public const string Unverified = "unverified";
    public const string OneSided = "one-sided";
    public const string BasisDependent = "basis-dependent";
    public const string Unique = "unique";
    public const string InfeasibleViolation = "infeasible:violation";
    public const string NegativeGap = "negative-gap";
    public const string InfeasibleOrUnbounded = "unsupported:infeasible-or-unbounded";
    public const string SufficientOnly = "conditional:sufficient-only";
    public const string Inconclusive = "inconclusive";
    public const string Optimal = "optimal";
    public const string BoundedBy = "bounded-by";
    public const string InfeasiblePair = "infeasible-pair";
    public const string ViolatedPrefix = "violated:";
    public const string MissingField = "unsupported:missing-field";
    public const string ParseError = "parse-error";
}

public sealed record LpDualReport(ImmutableArray<Rational> Y, Rational Objective, string Source, string Status, string? Diagnostic);

public sealed record LpShadowPrice(int Row, Rational Y, Rational? LeftSlope, Rational? RightSlope, bool Unique, string Status);

public sealed record LpRangeReport(int Index, Rational Nominal, LpInterval Range, string Status, string? Note);

public sealed record LpHundredPercentResult(Rational? Ratio, string Status, string Explanation);

/// <summary>One linear piece of the optimal value as c_j varies: on [Lower, Upper] the vertex X is optimal and the value is Intercept + c_j·Slope.</summary>
public sealed record LpSensitivityPiece(LpInterval Range, ImmutableArray<Rational> X, Rational Slope, Rational Intercept);

public sealed record LpSensitivityReport(int Variable, Rational Nominal, ImmutableArray<LpSensitivityPiece> Pieces, string Status, string? Diagnostic);

public sealed record LpFeasibilityReport(Rational MaxViolation, string? Worst, ImmutableArray<Rational> Violations, ImmutableArray<double> RelativeViolations, Rational? EqualityResidual, string Status);

public sealed record LpComplementarityReport(ImmutableArray<Rational> RowProducts, ImmutableArray<Rational> ColumnProducts, Rational MaxProduct, bool GapIdentityHolds, string Status);

public sealed record LpObjectiveComparison(Rational Primal, Rational Dual, Rational Gap, Rational RelativeGap, string Status);

public sealed record LpOptimalityReport(string Verdict, Rational? Lower, Rational? Upper, Rational? Gap, string Status, LpFeasibilityReport Primal, LpFeasibilityReport? Dual, LpComplementarityReport? Complementarity, string Explanation);

public sealed record LpDegeneracyReport(
    bool PrimalDegenerate,
    bool DualDegenerate,
    bool AlternativeOptimaProved,
    int ActiveConstraints,
    int Dimension,
    ImmutableArray<LpShadowPrice> TiedRows,
    ImmutableArray<ImmutableArray<int>> DuplicateRows,
    string Classification,
    string Explanation);

/// <summary>An optimal basis of the problem in standard form, with everything computed from it in exact arithmetic.</summary>
public sealed class LpAnalysis
{
    internal LpAnalysis(LpProblem problem, LpSolution solution, string status, string? diagnostic)
    {
        Problem = problem;
        Solution = solution;
        Status = status;
        Diagnostic = diagnostic;
    }

    public LpProblem Problem { get; }
    public LpSolution Solution { get; }
    /// <summary>certified when the solver's x and y pass the independent checks exactly; unsupported:infeasible-or-unbounded when there is no optimum; unverified when the basis could not be rebuilt.</summary>
    public string Status { get; }
    public string? Diagnostic { get; }
    public bool HasBasis => BasisColumns.Length > 0;

    /// <summary>Basic standard-form columns: j &lt; n is x_j, and the column of a slack is given by <see cref="SlackColumn"/>.</summary>
    public ImmutableArray<int> BasisColumns { get; internal init; } = [];
    public ImmutableArray<int> SlackColumn { get; internal init; } = [];
    internal Rational[][] Columns { get; init; } = [];
    internal Rational[] Cost { get; init; } = [];
    internal Rational[,] Inverse { get; init; } = new Rational[0, 0];
    public ImmutableArray<Rational> X { get; internal init; } = [];
    public ImmutableArray<Rational> Slacks { get; internal init; } = [];
    public ImmutableArray<Rational> Y { get; internal init; } = [];
    /// <summary>Reduced cost of every standard-form column, ĉ_k − yᵀM_k; non-positive at an optimum of the maximization.</summary>
    public ImmutableArray<Rational> StandardReducedCosts { get; internal init; } = [];
    public Rational Value => Solution.Objective;

    public bool IsBasic(int column) => BasisColumns.Contains(column);

    internal Rational[] Tableau(int column)
    {
        var m = Problem.Rows;
        var alpha = new Rational[m];
        for (var r = 0; r < m; r++)
        {
            var sum = Rational.Zero;
            for (var i = 0; i < m; i++) sum += Inverse[r, i] * Columns[column][i];
            alpha[r] = sum;
        }
        return alpha;
    }

    internal Rational BasicValue(int row)
    {
        var sum = Rational.Zero;
        for (var i = 0; i < Problem.Rows; i++) sum += Inverse[row, i] * Problem.Constraints[i].Rhs;
        return sum;
    }
}

/// <summary>
/// Duality, sensitivity and optimality reporting over the exact simplex solver. The verification functions take a caller's x and y and never call
/// the solver, so a wrong pair fails them; the solver's own pair is labelled certified only after it passes them with zero violation.
/// </summary>
public static class LpDuality
{
    public const string SignConvention = "maximize c·x subject to the rows and x ≥ 0; yᵢ ≥ 0 on a ≤ row, yᵢ ≤ 0 on a ≥ row, yᵢ free on an = row; yᵢ is the rise of the optimal value per unit increase of bᵢ; reduced cost c_j − A_jᵀy ≤ 0 at an optimum";
    public const int MaximumPieces = 64;

    // ---- solving and the basis ------------------------------------------------------------------------------------------------------------------

    public static LpAnalysis Analyze(LpProblem problem)
    {
        var solution = LinearProgramming.Maximize(problem.Objective, problem.Constraints);
        if (solution.Status is LpStatus.Infeasible or LpStatus.Unbounded)
            return new(problem, solution, LpReportStatus.InfeasibleOrUnbounded, $"The problem is {solution.Status.ToString().ToLowerInvariant()}, so there is no optimal pair; the solver gives no Farkas certificate to report. {solution.Diagnostic}");
        if (solution.Status != LpStatus.Optimal) return new(problem, solution, LpReportStatus.Unverified, solution.Diagnostic);

        var m = problem.Rows;
        var n = problem.Variables;
        var columns = new List<Rational[]>();
        var cost = new List<Rational>();
        for (var j = 0; j < n; j++) { columns.Add([.. problem.Constraints.Select(c => c.Coefficients[j])]); cost.Add(problem.Objective[j]); }
        var slackColumn = new int[m];
        for (var i = 0; i < m; i++)
        {
            slackColumn[i] = -1;
            if (problem.Constraints[i].Relation == LpRelation.Equal) continue;
            var column = Enumerable.Repeat(Rational.Zero, m).ToArray();
            column[i] = problem.Constraints[i].Relation == LpRelation.LessOrEqual ? Rational.One : -Rational.One;
            slackColumn[i] = columns.Count;
            columns.Add(column);
            cost.Add(Rational.Zero);
        }
        if (solution.Basis.Any(static b => b < 0))
            return new(problem, solution, LpReportStatus.Unverified, "A redundant equality row kept an artificial variable in the basis, so the basis-level reports are not available.");
        var basis = solution.Basis.Select(b => b < n ? b : slackColumn[b - n]).ToArray();
        var matrix = new Rational[m, m];
        for (var r = 0; r < m; r++) for (var i = 0; i < m; i++) matrix[i, r] = columns[basis[r]][i];
        var inverse = Invert(matrix);
        if (inverse is null) return new(problem, solution, LpReportStatus.Unverified, "The basis returned by the solver is singular.");

        var standard = Enumerable.Repeat(Rational.Zero, columns.Count).ToArray();
        for (var r = 0; r < m; r++)
        {
            var sum = Rational.Zero;
            for (var i = 0; i < m; i++) sum += inverse[r, i] * problem.Constraints[i].Rhs;
            standard[basis[r]] = sum;
        }
        var y = new Rational[m];
        for (var i = 0; i < m; i++)
        {
            var sum = Rational.Zero;
            for (var r = 0; r < m; r++) sum += cost[basis[r]] * inverse[r, i];
            y[i] = sum;
        }
        var reduced = new Rational[columns.Count];
        for (var k = 0; k < columns.Count; k++)
        {
            var sum = cost[k];
            for (var i = 0; i < m; i++) sum -= y[i] * columns[k][i];
            reduced[k] = sum;
        }
        var x = standard.Take(n).ToArray();
        var slacks = Enumerable.Range(0, m).Select(i => problem.Constraints[i].Relation switch
        {
            LpRelation.LessOrEqual => problem.Constraints[i].Rhs - problem.RowValue(i, x),
            LpRelation.GreaterOrEqual => problem.RowValue(i, x) - problem.Constraints[i].Rhs,
            _ => problem.Constraints[i].Rhs - problem.RowValue(i, x),
        }).ToArray();

        var primal = CheckPrimal(problem, x, Rational.Zero);
        var dual = CheckDual(problem, y, Rational.Zero);
        var comparison = Compare(problem, x, y, Rational.Zero);
        var consistent = x.SequenceEqual(solution.X) && standard.All(static v => v >= Rational.Zero) && reduced.All(static d => d <= Rational.Zero);
        var certified = consistent && primal.Status == LpReportStatus.Certified && dual.Status == LpReportStatus.Certified && comparison.Status == LpReportStatus.Certified;
        return new(problem, solution, certified ? LpReportStatus.Certified : LpReportStatus.Unverified, certified ? null : "The solver's pair did not pass the independent checks.")
        {
            BasisColumns = [.. basis],
            SlackColumn = [.. slackColumn],
            Columns = [.. columns],
            Cost = [.. cost],
            Inverse = inverse,
            X = [.. x],
            Slacks = [.. slacks],
            Y = [.. y],
            StandardReducedCosts = [.. reduced],
        };
    }

    private static Rational[,]? Invert(Rational[,] matrix)
    {
        var n = matrix.GetLength(0);
        var a = new Rational[n, 2 * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < 2 * n; j++)
                a[i, j] = j < n ? matrix[i, j] : (j - n == i ? Rational.One : Rational.Zero);
        for (var col = 0; col < n; col++)
        {
            var pivot = -1;
            for (var r = col; r < n; r++) if (a[r, col] != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) return null;
            if (pivot != col) for (var j = 0; j < 2 * n; j++) (a[col, j], a[pivot, j]) = (a[pivot, j], a[col, j]);
            var p = a[col, col];
            for (var j = 0; j < 2 * n; j++) a[col, j] /= p;
            for (var r = 0; r < n; r++)
            {
                if (r == col || a[r, col] == Rational.Zero) continue;
                var factor = a[r, col];
                for (var j = 0; j < 2 * n; j++) a[r, j] -= factor * a[col, j];
            }
        }
        var inverse = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) inverse[i, j] = a[i, j + n];
        return inverse;
    }

    // ---- dual values and reduced costs ----------------------------------------------------------------------------------------------------------

    /// <summary>The dual solution read from the optimal basis, y = c_Bᵀ B⁻¹. It is labelled certified only after the independent dual feasibility and zero-gap checks pass.</summary>
    public static LpDualReport Dual(LpAnalysis analysis)
    {
        if (analysis.Status == LpReportStatus.InfeasibleOrUnbounded) return new([], Rational.Zero, "none", analysis.Status, analysis.Diagnostic);
        if (!analysis.HasBasis) return new([], Rational.Zero, "none", LpReportStatus.Unverified, analysis.Diagnostic);
        var objective = Rational.Zero;
        for (var i = 0; i < analysis.Problem.Rows; i++) objective += analysis.Problem.Constraints[i].Rhs * analysis.Y[i];
        return new(analysis.Y, objective, "optimal basis of the exact simplex (y = c_Bᵀ B⁻¹)", analysis.Status, analysis.Diagnostic);
    }

    /// <summary>Reduced costs c_j − A_jᵀy for a caller's y; at an optimum of the maximization they are ≤ 0 and zero on basic variables.</summary>
    public static ImmutableArray<Rational> ReducedCosts(LpProblem problem, IReadOnlyList<Rational> y)
    {
        if (y.Count != problem.Rows) throw new ArgumentException("y needs one entry per constraint row.");
        return [.. Enumerable.Range(0, problem.Variables).Select(j => problem.Objective[j] - problem.ColumnValue(j, y))];
    }

    // ---- shadow prices --------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The optimal value v(b) of the maximization is concave and piecewise linear in b. Its right derivative in bᵢ is the smallest yᵢ over the set of
    /// optimal duals and its left derivative the largest, so both are found exactly by two linear programs over that set. An unbounded largest yᵢ
    /// means any decrease of bᵢ makes the problem infeasible; it is reported as an infinite left slope.
    /// </summary>
    public static ImmutableArray<LpShadowPrice> ShadowPrices(LpAnalysis analysis)
    {
        if (!analysis.HasBasis) return [];
        var problem = analysis.Problem;
        var list = new List<LpShadowPrice>();
        for (var i = 0; i < problem.Rows; i++)
        {
            var (right, rightStatus) = DualFaceExtreme(analysis, i, maximize: false);
            var (left, leftStatus) = DualFaceExtreme(analysis, i, maximize: true);
            if (rightStatus is not (LpStatus.Optimal or LpStatus.Unbounded) || leftStatus is not (LpStatus.Optimal or LpStatus.Unbounded))
            {
                list.Add(new(i, analysis.Y[i], null, null, false, LpReportStatus.Unverified));
                continue;
            }
            var unique = left is { } l && right is { } r && l == r;
            list.Add(new(i, analysis.Y[i], left, right, unique, unique ? LpReportStatus.Exact : LpReportStatus.OneSided));
        }
        return [.. list];
    }

    private static (Rational? Value, LpStatus Status) DualFaceExtreme(LpAnalysis analysis, int row, bool maximize)
    {
        var problem = analysis.Problem;
        var m = problem.Rows;
        var signs = Enumerable.Range(0, m).Select(problem.DualSign).ToArray();
        var rows = new List<(Rational[] Coefficients, LpRelation Relation, Rational Rhs)>();
        for (var j = 0; j < problem.Variables; j++) rows.Add(([.. problem.Constraints.Select(c => c.Coefficients[j])], LpRelation.GreaterOrEqual, problem.Objective[j]));
        rows.Add(([.. problem.Constraints.Select(c => c.Rhs)], LpRelation.Equal, analysis.Value));
        var objective = Enumerable.Repeat(Rational.Zero, m).ToArray();
        objective[row] = Rational.One;
        var (status, _, value) = SolveSigned(maximize, objective, signs, rows);
        return (status == LpStatus.Optimal ? value : null, status);
    }

    /// <summary>Solves an LP whose variables carry signs by writing each as non-negative parts.</summary>
    internal static (LpStatus Status, Rational[] Values, Rational Objective) SolveSigned(bool maximize, Rational[] objective, LpVariableSign[] signs, IReadOnlyList<(Rational[] Coefficients, LpRelation Relation, Rational Rhs)> rows)
    {
        var parts = new List<(int Variable, Rational Sign)>();
        for (var v = 0; v < signs.Length; v++)
        {
            switch (signs[v])
            {
                case LpVariableSign.NonNegative: parts.Add((v, Rational.One)); break;
                case LpVariableSign.NonPositive: parts.Add((v, -Rational.One)); break;
                case LpVariableSign.Free: parts.Add((v, Rational.One)); parts.Add((v, -Rational.One)); break;
            }
        }
        if (parts.Count == 0) parts.Add((-1, Rational.Zero));
        var c = parts.Select(p => p.Variable < 0 ? Rational.Zero : objective[p.Variable] * p.Sign).ToArray();
        var constraints = rows.Select(r => new LpConstraint([.. parts.Select(p => p.Variable < 0 ? Rational.Zero : r.Coefficients[p.Variable] * p.Sign)], r.Relation, r.Rhs)).ToArray();
        var solution = maximize ? LinearProgramming.Maximize(c, constraints) : LinearProgramming.Minimize(c, constraints);
        if (solution.Status != LpStatus.Optimal) return (solution.Status, [], Rational.Zero);
        var values = Enumerable.Repeat(Rational.Zero, signs.Length).ToArray();
        for (var k = 0; k < parts.Count; k++) if (parts[k].Variable >= 0) values[parts[k].Variable] += solution.X[k] * parts[k].Sign;
        return (LpStatus.Optimal, values, solution.Objective);
    }

    // ---- right-hand-side ranges -----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// For each row, the set of bᵢ + t with B⁻¹(b + t eᵢ) ≥ 0, found by the ratio test on the column B⁻¹eᵢ. Over that range the basis stays optimal
    /// and yᵢ is the slope of the optimal value. A degenerate basis can give zero width on one side, and then the range depends on the basis.
    /// </summary>
    public static ImmutableArray<LpRangeReport> RhsRanges(LpAnalysis analysis)
    {
        if (!analysis.HasBasis) return [];
        var problem = analysis.Problem;
        var m = problem.Rows;
        var list = new List<LpRangeReport>();
        for (var i = 0; i < m; i++)
        {
            Rational? low = null, high = null;
            for (var r = 0; r < m; r++)
            {
                var d = analysis.Inverse[r, i];
                if (d == Rational.Zero) continue;
                var limit = -analysis.BasicValue(r) / d;
                if (d > Rational.Zero) { if (low is null || limit > low.Value) low = limit; }
                else if (high is null || limit < high.Value) high = limit;
            }
            var b = problem.Constraints[i].Rhs;
            var zeroSide = low == Rational.Zero || high == Rational.Zero;
            list.Add(new(i, b, new(low is { } lo ? b + lo : null, high is { } hi ? b + hi : null), zeroSide ? LpReportStatus.BasisDependent : LpReportStatus.Exact,
                zeroSide ? "zero width on one side: the basis is degenerate, and another basis for the same vertex gives a different range" : null));
        }
        return [.. list];
    }

    // ---- objective-coefficient ranges ----------------------------------------------------------------------------------------------------------

    /// <summary>
    /// For each c_j, the interval over which the current basis stays optimal. A nonbasic x_j may rise until its reduced cost reaches 0. A basic x_j in
    /// row r changes every nonbasic reduced cost d_k by −δ·α_rk, so the ratio test runs over every nonbasic standard-form column, slacks included.
    /// </summary>
    public static ImmutableArray<LpRangeReport> ObjectiveRanges(LpAnalysis analysis)
    {
        if (!analysis.HasBasis) return [];
        var problem = analysis.Problem;
        var degenerate = PrimalDegenerate(analysis);
        var list = new List<LpRangeReport>();
        for (var j = 0; j < problem.Variables; j++)
        {
            var c = problem.Objective[j];
            var row = analysis.BasisColumns.IndexOf(j);
            LpInterval range;
            if (row < 0) range = new(null, c - analysis.StandardReducedCosts[j]);
            else
            {
                Rational? down = null, up = null;
                for (var k = 0; k < analysis.Columns.Length; k++)
                {
                    if (analysis.IsBasic(k)) continue;
                    var alpha = analysis.Tableau(k)[row];
                    if (alpha == Rational.Zero) continue;
                    var limit = analysis.StandardReducedCosts[k] / alpha;
                    if (alpha > Rational.Zero) { if (down is null || limit > down.Value) down = limit; }
                    else if (up is null || limit < up.Value) up = limit;
                }
                range = new(down is { } d ? c + d : null, up is { } u ? c + u : null);
            }
            list.Add(new(j, c, range, degenerate ? LpReportStatus.BasisDependent : LpReportStatus.Exact, degenerate ? "the optimal basis is degenerate, so this range belongs to the basis the solver returned" : null));
        }
        return [.. list];
    }

    /// <summary>
    /// The 100% rule: if Σ |δ_j| / (allowed change on the side of δ_j) ≤ 1 the basis stays optimal. The rule is sufficient only, so a sum above 1 says
    /// nothing either way.
    /// </summary>
    public static LpHundredPercentResult HundredPercent(IReadOnlyList<Rational> changes, IReadOnlyList<LpRangeReport> ranges)
    {
        if (changes.Count != ranges.Count) throw new ArgumentException("There must be one change for each range.");
        var sum = Rational.Zero;
        for (var j = 0; j < changes.Count; j++)
        {
            var delta = changes[j];
            if (delta == Rational.Zero) continue;
            var allowed = delta > Rational.Zero
                ? ranges[j].Range.Upper is { } hi ? hi - ranges[j].Nominal : (Rational?)null
                : ranges[j].Range.Lower is { } lo ? ranges[j].Nominal - lo : (Rational?)null;
            if (allowed is null) continue;
            if (allowed.Value == Rational.Zero)
                return new(null, LpReportStatus.Inconclusive, $"entry {j + 1} moves to a side with no room, so the rule cannot apply; the basis may or may not change");
            sum += (delta > Rational.Zero ? delta : -delta) / allowed.Value;
        }
        return sum <= Rational.One
            ? new(sum, LpReportStatus.SufficientOnly, $"the fractions of the allowed changes add to {sum} ≤ 1, so the current basis stays optimal")
            : new(sum, LpReportStatus.Inconclusive, $"the fractions add to {sum} > 1; the rule is sufficient only, so this does not show that the basis changes");
    }

    // ---- objective sensitivity ------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The optimal value as c_j alone varies, as linear pieces, each with the vertex optimal on it. The range of a vertex is found exactly as the set
    /// of t for which some dual y certifies it optimal for the objective with c_j = t. To cross a breakpoint, the next vertex is the one with the
    /// largest (or smallest) x_j on the optimal face there. At a breakpoint both neighbouring vertices are optimal.
    /// </summary>
    public static LpSensitivityReport ObjectiveSensitivity(LpAnalysis analysis, int variable)
    {
        var problem = analysis.Problem;
        if (variable < 0 || variable >= problem.Variables) throw new ArgumentException($"The variable index must be from 1 to {problem.Variables}.");
        if (!analysis.HasBasis) return new(variable, problem.Objective[variable], [], analysis.Status == LpReportStatus.InfeasibleOrUnbounded ? analysis.Status : LpReportStatus.Unverified, analysis.Diagnostic);
        var nominal = problem.Objective[variable];
        var first = Piece(problem, variable, [.. analysis.X]);
        if (first is null) return new(variable, nominal, [], LpReportStatus.Unverified, "The range of the optimal vertex could not be computed.");
        var pieces = new List<LpSensitivityPiece> { first };
        string? diagnostic = null;
        foreach (var right in new[] { true, false })
        {
            var current = first;
            while (pieces.Count < MaximumPieces)
            {
                var edge = right ? current.Range.Upper : current.Range.Lower;
                if (edge is not { } t) break;
                var next = NextVertex(problem, variable, current.X, t, right);
                var piece = next is null ? null : Piece(problem, variable, next.Value);
                if (piece is null || piece.Slope == current.Slope) { diagnostic = $"The vertex beyond c_{variable + 1} = {t} could not be found."; break; }
                if (right) pieces.Add(piece); else pieces.Insert(0, piece);
                current = piece;
            }
        }
        if (pieces.Count >= MaximumPieces) diagnostic ??= $"Stopped after {MaximumPieces} pieces.";
        return new(variable, nominal, [.. pieces], diagnostic is null ? LpReportStatus.Exact : LpReportStatus.Unverified, diagnostic);
    }

    private static LpSensitivityPiece? Piece(LpProblem problem, int variable, ImmutableArray<Rational> x)
    {
        var range = VertexRange(problem, variable, x);
        if (range is null) return null;
        var intercept = Rational.Zero;
        for (var k = 0; k < problem.Variables; k++) if (k != variable) intercept += problem.Objective[k] * x[k];
        return new(range, x, x[variable], intercept);
    }

    /// <summary>The set of t for which x is optimal when c_j = t: dual feasibility for that objective plus complementary slackness with x, an LP in (y, t).</summary>
    private static LpInterval? VertexRange(LpProblem problem, int variable, ImmutableArray<Rational> x)
    {
        var m = problem.Rows;
        var signs = new LpVariableSign[m + 1];
        for (var i = 0; i < m; i++)
        {
            var active = problem.RowValue(i, x) == problem.Constraints[i].Rhs;
            signs[i] = active ? problem.DualSign(i) : LpVariableSign.Zero;
        }
        signs[m] = LpVariableSign.Free;
        var rows = new List<(Rational[], LpRelation, Rational)>();
        for (var k = 0; k < problem.Variables; k++)
        {
            var coefficients = new Rational[m + 1];
            for (var i = 0; i < m; i++) coefficients[i] = problem.Constraints[i].Coefficients[k];
            coefficients[m] = k == variable ? -Rational.One : Rational.Zero;
            rows.Add((coefficients, x[k] > Rational.Zero ? LpRelation.Equal : LpRelation.GreaterOrEqual, k == variable ? Rational.Zero : problem.Objective[k]));
        }
        var objective = new Rational[m + 1];
        Array.Fill(objective, Rational.Zero);
        objective[m] = Rational.One;
        var low = SolveSigned(false, objective, signs, rows);
        var high = SolveSigned(true, objective, signs, rows);
        if (low.Status is not (LpStatus.Optimal or LpStatus.Unbounded) || high.Status is not (LpStatus.Optimal or LpStatus.Unbounded)) return null;
        return new(low.Status == LpStatus.Optimal ? low.Objective : null, high.Status == LpStatus.Optimal ? high.Objective : null);
    }

    private static ImmutableArray<Rational>? NextVertex(LpProblem problem, int variable, ImmutableArray<Rational> x, Rational t, bool right)
    {
        var c = problem.Objective.SetItem(variable, t);
        var value = Rational.Zero;
        for (var k = 0; k < problem.Variables; k++) value += c[k] * x[k];
        var objective = Enumerable.Range(0, problem.Variables).Select(k => k == variable ? Rational.One : Rational.Zero).ToArray();
        var constraints = problem.Constraints.Add(new LpConstraint(c, LpRelation.Equal, value));
        var solution = right ? LinearProgramming.Maximize(objective, constraints) : LinearProgramming.Minimize(objective, constraints);
        return solution.Status == LpStatus.Optimal ? solution.X : null;
    }

    // ---- verification of a caller's pair ---------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Primal feasibility of a caller's x: the largest violation of an inequality row or of x ≥ 0, with the worst one named. Equality rows are reported
    /// separately as an absolute residual. Zero violation is certified; a violation within a positive tolerance is numerical.
    /// </summary>
    public static LpFeasibilityReport CheckPrimal(LpProblem problem, IReadOnlyList<Rational> x, Rational tolerance)
    {
        if (x.Count != problem.Variables) throw new ArgumentException("x needs one entry per variable.");
        var violations = new Rational[problem.Rows];
        var relative = new double[problem.Rows];
        var max = Rational.Zero;
        string? worst = null;
        Rational? equality = null;
        for (var i = 0; i < problem.Rows; i++)
        {
            var row = problem.Constraints[i];
            var lhs = problem.RowValue(i, x);
            var v = row.Relation switch
            {
                LpRelation.LessOrEqual => Positive(lhs - row.Rhs),
                LpRelation.GreaterOrEqual => Positive(row.Rhs - lhs),
                _ => Abs(lhs - row.Rhs),
            };
            violations[i] = v;
            var norm = Math.Sqrt(row.Coefficients.Sum(static a => a.ToDouble() * a.ToDouble()));
            relative[i] = norm > 0 ? v.ToDouble() / norm : v.ToDouble();
            if (row.Relation == LpRelation.Equal) { if (equality is null || v > equality.Value) equality = v; }
            if (v > max) { max = v; worst = $"row {i + 1}"; }
        }
        for (var j = 0; j < problem.Variables; j++)
        {
            var v = Positive(-x[j]);
            if (v > max) { max = v; worst = $"x{j + 1} ≥ 0"; }
        }
        return new(max, worst, [.. violations], [.. relative], equality, Grade(max, tolerance, LpReportStatus.InfeasibleViolation));
    }

    /// <summary>Dual feasibility of a caller's y: the largest violation of A_jᵀy ≥ c_j and of the sign of each yᵢ. An equality row's yᵢ is free and is not sign-checked.</summary>
    public static LpFeasibilityReport CheckDual(LpProblem problem, IReadOnlyList<Rational> y, Rational tolerance)
    {
        if (y.Count != problem.Rows) throw new ArgumentException("y needs one entry per constraint row.");
        var violations = new Rational[problem.Variables];
        var relative = new double[problem.Variables];
        var max = Rational.Zero;
        string? worst = null;
        for (var j = 0; j < problem.Variables; j++)
        {
            var v = Positive(problem.Objective[j] - problem.ColumnValue(j, y));
            violations[j] = v;
            var norm = Math.Sqrt(problem.Constraints.Sum(c => c.Coefficients[j].ToDouble() * c.Coefficients[j].ToDouble()));
            relative[j] = norm > 0 ? v.ToDouble() / norm : v.ToDouble();
            if (v > max) { max = v; worst = $"dual row for x{j + 1}"; }
        }
        for (var i = 0; i < problem.Rows; i++)
        {
            var v = problem.DualSign(i) switch { LpVariableSign.NonNegative => Positive(-y[i]), LpVariableSign.NonPositive => Positive(y[i]), _ => Rational.Zero };
            if (v > max) { max = v; worst = $"sign of y{i + 1}"; }
        }
        return new(max, worst, [.. violations], [.. relative], null, Grade(max, tolerance, LpReportStatus.InfeasibleViolation));
    }

    /// <summary>
    /// Complementary slackness: yᵢ(bᵢ − Aᵢx) and x_j(A_jᵀy − c_j), with the identity b·y − c·x = Σ yᵢ(bᵢ − Aᵢx) + Σ x_j(A_jᵀy − c_j) checked alongside.
    /// A product is compared to the tolerance scaled by the sizes of its factors.
    /// </summary>
    public static LpComplementarityReport CheckComplementarity(LpProblem problem, IReadOnlyList<Rational> x, IReadOnlyList<Rational> y, Rational tolerance)
    {
        if (x.Count != problem.Variables || y.Count != problem.Rows) throw new ArgumentException("x needs one entry per variable and y one per row.");
        var rowProducts = new Rational[problem.Rows];
        var columnProducts = new Rational[problem.Variables];
        var max = Rational.Zero;
        var worst = -1;
        var withinTolerance = true;
        var sum = Rational.Zero;
        for (var i = 0; i < problem.Rows; i++)
        {
            var slack = problem.Constraints[i].Rhs - problem.RowValue(i, x);
            var p = y[i] * slack;
            rowProducts[i] = p;
            sum += p;
            withinTolerance &= Abs(p) <= tolerance * Scale(y[i]) * Scale(slack);
            if (Abs(p) > max) { max = Abs(p); worst = i; }
        }
        for (var j = 0; j < problem.Variables; j++)
        {
            var dualSlack = problem.ColumnValue(j, y) - problem.Objective[j];
            var p = x[j] * dualSlack;
            columnProducts[j] = p;
            sum += p;
            withinTolerance &= Abs(p) <= tolerance * Scale(x[j]) * Scale(dualSlack);
            if (Abs(p) > max) { max = Abs(p); worst = problem.Rows + j; }
        }
        var comparison = Compare(problem, x, y, tolerance);
        var identity = comparison.Gap == sum;
        var status = max == Rational.Zero ? LpReportStatus.Certified
            : withinTolerance ? LpReportStatus.Numerical
            : LpReportStatus.ViolatedPrefix + (worst < problem.Rows ? $"row {worst + 1}" : $"x{worst - problem.Rows + 1}");
        return new([.. rowProducts], [.. columnProducts], max, identity, status);
    }

    /// <summary>
    /// The primal value c·x, the dual value b·y and the gap b·y − c·x, absolute and relative to max(1, |c·x|). A negative gap beyond the tolerance is
    /// reported as negative-gap, never clipped: it means one of the points is infeasible.
    /// </summary>
    public static LpObjectiveComparison Compare(LpProblem problem, IReadOnlyList<Rational> x, IReadOnlyList<Rational> y, Rational tolerance)
    {
        var primal = Rational.Zero;
        for (var j = 0; j < problem.Variables; j++) primal += problem.Objective[j] * x[j];
        var dual = Rational.Zero;
        for (var i = 0; i < problem.Rows; i++) dual += problem.Constraints[i].Rhs * y[i];
        var gap = dual - primal;
        var relative = gap / (Abs(primal) > Rational.One ? Abs(primal) : Rational.One);
        var status = gap < -tolerance ? LpReportStatus.NegativeGap
            : gap == Rational.Zero && CheckPrimal(problem, x, Rational.Zero).Status == LpReportStatus.Certified && CheckDual(problem, y, Rational.Zero).Status == LpReportStatus.Certified ? LpReportStatus.Certified
            : LpReportStatus.Numerical;
        return new(primal, dual, gap, relative, status);
    }

    /// <summary>
    /// The optimality verdict for a caller's pair. optimal needs primal feasibility, dual feasibility and a gap within the tolerance, each checked here
    /// and not taken from a solver. A feasible pair with a positive gap bounds the optimum: c·x ≤ z* ≤ b·y. Without y nothing is verified.
    /// </summary>
    public static LpOptimalityReport Optimality(LpProblem problem, IReadOnlyList<Rational> x, IReadOnlyList<Rational>? y, Rational tolerance)
    {
        var primal = CheckPrimal(problem, x, tolerance);
        if (y is null)
            return new(LpReportStatus.Unverified, null, null, null, LpReportStatus.Unverified, primal, null, null, "No dual point was given, so optimality cannot be verified.");
        var dual = CheckDual(problem, y, tolerance);
        var complementarity = CheckComplementarity(problem, x, y, tolerance);
        var comparison = Compare(problem, x, y, tolerance);
        var primalOk = primal.Status != LpReportStatus.InfeasibleViolation;
        var dualOk = dual.Status != LpReportStatus.InfeasibleViolation;
        var exact = primal.Status == LpReportStatus.Certified && dual.Status == LpReportStatus.Certified;
        if (!primalOk || !dualOk)
        {
            var which = !primalOk && !dualOk ? "both points are infeasible" : !primalOk ? $"x is infeasible (worst: {primal.Worst}, violation {primal.MaxViolation})" : $"y is infeasible (worst: {dual.Worst}, violation {dual.MaxViolation})";
            var negative = comparison.Status == LpReportStatus.NegativeGap ? $"; the gap {comparison.Gap} is negative, which a feasible pair cannot give" : "";
            return new(LpReportStatus.InfeasiblePair, null, null, comparison.Gap, exact ? LpReportStatus.Certified : LpReportStatus.Numerical, primal, dual, complementarity, which + negative);
        }
        var status = exact ? LpReportStatus.Certified : LpReportStatus.Numerical;
        if (Abs(comparison.Gap) <= tolerance)
            return new(LpReportStatus.Optimal, comparison.Primal, comparison.Dual, comparison.Gap, status, primal, dual, complementarity,
                exact ? "x and y are feasible exactly and the gap is zero, so both are optimal" : "x and y are feasible and the gap is zero within the tolerance; this is a numerical verdict, not a certificate");
        return new(LpReportStatus.BoundedBy, comparison.Primal, comparison.Dual, comparison.Gap, status, primal, dual, complementarity,
            exact ? $"x and y are feasible exactly, so {comparison.Primal} ≤ z* ≤ {comparison.Dual}" : $"within the tolerance {tolerance}, {comparison.Primal} ≤ z* ≤ {comparison.Dual}; a numerical interval, not a certified one");
    }

    // ---- degeneracy -----------------------------------------------------------------------------------------------------------------------------

    public static bool PrimalDegenerate(LpAnalysis analysis)
        => analysis.HasBasis && Enumerable.Range(0, analysis.Problem.Rows).Any(r => analysis.BasicValue(r) == Rational.Zero);

    /// <summary>
    /// Basis degeneracy (a basic variable at zero) and dual degeneracy (a nonbasic column with zero reduced cost). A zero reduced cost is only a
    /// candidate for another optimal point, so alternative optima are proved by finding two optimal points that differ: the smallest and largest x_j
    /// over the optimal face. The count of active constraints is reported beside the dimension as an indicator only.
    /// </summary>
    public static LpDegeneracyReport Degeneracy(LpAnalysis analysis, ImmutableArray<LpShadowPrice>? prices = null)
    {
        var problem = analysis.Problem;
        if (!analysis.HasBasis)
            return new(false, false, false, 0, problem.Variables, [], [], analysis.Status == LpReportStatus.InfeasibleOrUnbounded ? analysis.Status : LpReportStatus.Unverified, analysis.Diagnostic ?? "No optimal basis.");
        var primalDegenerate = PrimalDegenerate(analysis);
        var dualDegenerate = Enumerable.Range(0, analysis.Columns.Length).Any(k => !analysis.IsBasic(k) && analysis.StandardReducedCosts[k] == Rational.Zero);
        var alternative = false;
        if (dualDegenerate)
        {
            var objective = problem.Objective.ToArray();
            var constraints = problem.Constraints.Add(new LpConstraint(problem.Objective, LpRelation.Equal, analysis.Value));
            for (var j = 0; j < problem.Variables && !alternative; j++)
            {
                var unit = Enumerable.Range(0, problem.Variables).Select(k => k == j ? Rational.One : Rational.Zero).ToArray();
                var high = LinearProgramming.Maximize(unit, constraints);
                var low = LinearProgramming.Minimize(unit, constraints);
                alternative = high.Status == LpStatus.Unbounded || (high.Status == LpStatus.Optimal && low.Status == LpStatus.Optimal && high.Objective != low.Objective);
            }
        }
        var activeRows = Enumerable.Range(0, problem.Rows).Where(i => problem.Constraints[i].Relation == LpRelation.Equal || analysis.Slacks[i] == Rational.Zero).ToArray();
        var activeBounds = analysis.X.Count(static v => v == Rational.Zero);
        var shadow = prices is { } given ? given : ShadowPrices(analysis);
        var tied = activeRows.Select(i => shadow[i]).ToImmutableArray();
        var duplicates = DuplicateRows(problem);
        var classification = primalDegenerate || alternative ? LpReportStatus.BasisDependent : LpReportStatus.Unique;
        var parts = new List<string>
        {
            primalDegenerate ? "the basis is degenerate (a basic variable is 0), so the duals and ranges belong to the basis the solver returned" : alternative ? "the basis is not degenerate, so the dual solution is unique, but the reported vertex is one of several optimal points" : "the basis is not degenerate, so the dual solution is unique",
            dualDegenerate ? alternative ? "a zero reduced cost leads to another optimal point: the optimum is not unique (proved)" : "a nonbasic column has zero reduced cost, but every optimal point is the same: the optimum is unique (proved)" : "no nonbasic column has zero reduced cost",
            $"{activeRows.Length + activeBounds} constraints are active against dimension {problem.Variables} (an indicator, not the definition)",
        };
        if (shadow.Any(static s => s.Status == LpReportStatus.OneSided)) parts.Add("some shadow prices are one-sided");
        if (duplicates.Length > 0) parts.Add("duplicated rows split their dual, and only the sum over each group is meaningful");
        return new(primalDegenerate, dualDegenerate, alternative, activeRows.Length + activeBounds, problem.Variables, tied, duplicates, classification, string.Join("; ", parts));
    }

    /// <summary>Groups of rows with the same relation whose coefficients and right-hand side are positive multiples of each other.</summary>
    public static ImmutableArray<ImmutableArray<int>> DuplicateRows(LpProblem problem)
    {
        var seen = new bool[problem.Rows];
        var groups = new List<ImmutableArray<int>>();
        for (var i = 0; i < problem.Rows; i++)
        {
            if (seen[i]) continue;
            var group = new List<int> { i };
            for (var k = i + 1; k < problem.Rows; k++)
                if (!seen[k] && SameRow(problem.Constraints[i], problem.Constraints[k])) { group.Add(k); seen[k] = true; }
            if (group.Count > 1) groups.Add([.. group]);
        }
        return [.. groups];
    }

    private static bool SameRow(LpConstraint a, LpConstraint b)
    {
        if (a.Relation != b.Relation) return false;
        Rational? ratio = null;
        var left = a.Coefficients.Add(a.Rhs);
        var right = b.Coefficients.Add(b.Rhs);
        for (var j = 0; j < left.Length; j++)
        {
            if ((left[j] == Rational.Zero) != (right[j] == Rational.Zero)) return false;
            if (left[j] == Rational.Zero) continue;
            var r = right[j] / left[j];
            if (r <= Rational.Zero || (ratio is { } q && q != r)) return false;
            ratio = r;
        }
        return ratio is not null;
    }

    // ---- helpers ----------------------------------------------------------------------------------------------------------------------------------

    private static Rational Positive(Rational value) => value > Rational.Zero ? value : Rational.Zero;
    private static Rational Abs(Rational value) => value < Rational.Zero ? -value : value;
    private static Rational Scale(Rational value) => Abs(value) > Rational.One ? Abs(value) : Rational.One;

    private static string Grade(Rational violation, Rational tolerance, string failure)
        => violation == Rational.Zero ? LpReportStatus.Certified : violation <= tolerance ? LpReportStatus.Numerical : failure;

    internal static string Format(Rational value) => value.ToString();
    internal static string Format(IEnumerable<Rational> values) => "(" + string.Join(", ", values.Select(Format)) + ")";
    internal static string Format(Rational? value, bool upper) => value is { } v ? v.ToString() : upper ? "+∞" : "−∞";
    internal static string Invariant(double value) => value.ToString("R", CultureInfo.InvariantCulture);
}
