using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumericalMethods;

public enum LpRelation { LessOrEqual, GreaterOrEqual, Equal }

/// <summary>One row: coefficients . x (relation) rhs. All variables are non-negative.</summary>
public sealed record LpConstraint(ImmutableArray<Rational> Coefficients, LpRelation Relation, Rational Rhs);

public enum LpStatus { Optimal, Infeasible, Unbounded, InvalidProblem, ResourceLimit }

/// <summary>The allowable change in a right-hand side over which the optimal basis, and so the dual value, stays valid.</summary>
public sealed record RhsRange(Rational? LowerChange, Rational? UpperChange);

public sealed record LpSolution(
    LpStatus Status,
    ImmutableArray<Rational> X,
    Rational Objective,
    ImmutableArray<Rational> Duals,
    ImmutableArray<Rational> ReducedCosts,
    ImmutableArray<RhsRange> RhsRanges,
    int Pivots,
    string? Diagnostic)
{
    /// <summary>
    /// The final basis, one entry per constraint row in tableau order: j below the variable count is the variable x_j, n + i is the slack (or
    /// surplus) of row i, and −1 − i is an artificial variable left basic on row i, which happens only on a redundant equality row. Empty when the
    /// solve did not reach an optimum.
    /// </summary>
    public ImmutableArray<int> Basis { get; init; } = [];
}

public sealed record LpVerification(bool PrimalFeasible, bool DualFeasible, bool ReducedCostsNonNegative, bool StrongDuality, Rational PrimalObjective, Rational DualObjective)
{
    public bool Certified => PrimalFeasible && DualFeasible && ReducedCostsNonNegative && StrongDuality;
}

/// <summary>
/// Linear programming by the two-phase simplex method in exact rational arithmetic, with Bland's rule so it cannot cycle. The support profile is stated
/// here: at most 60 variables and 60 constraints, every variable non-negative, no integer restrictions.
/// </summary>
public static class LinearProgramming
{
    public const int MaximumVariables = 60;
    public const int MaximumConstraints = 60;
    public const int MaximumPivots = 20_000;

    public const string SupportProfile = "Exact rational simplex: up to 60 variables and 60 constraints, all variables non-negative, <=, >= and = rows, minimize or maximize. No integer variables, no free variables, no quadratic terms.";

    public static LpSolution Minimize(IReadOnlyList<Rational> objective, IReadOnlyList<LpConstraint> constraints) => Solve(objective, constraints, maximize: false);

    public static LpSolution Maximize(IReadOnlyList<Rational> objective, IReadOnlyList<LpConstraint> constraints) => Solve(objective, constraints, maximize: true);

    private static LpSolution Fail(LpStatus status, string diagnostic, int pivots = 0) => new(status, [], Rational.Zero, [], [], [], pivots, diagnostic);

    private static LpSolution Solve(IReadOnlyList<Rational> objective, IReadOnlyList<LpConstraint> constraints, bool maximize)
    {
        var n = objective.Count;
        var m = constraints.Count;
        if (n == 0) return Fail(LpStatus.InvalidProblem, "The problem has no variables.");
        if (n > MaximumVariables || m > MaximumConstraints) return Fail(LpStatus.ResourceLimit, $"The problem has {n} variables and {m} constraints; the supported size is {MaximumVariables} by {MaximumConstraints}.");
        if (constraints.Any(c => c.Coefficients.Length != n)) return Fail(LpStatus.InvalidProblem, "Every constraint needs one coefficient per variable.");
        var cost = objective.Select(c => maximize ? -c : c).ToArray();

        var flip = new int[m];
        var relation = new LpRelation[m];
        var rhs = Zeros(m);
        for (var i = 0; i < m; i++)
        {
            var negative = constraints[i].Rhs < Rational.Zero;
            flip[i] = negative ? -1 : 1;
            rhs[i] = negative ? -constraints[i].Rhs : constraints[i].Rhs;
            relation[i] = !negative ? constraints[i].Relation : constraints[i].Relation switch { LpRelation.LessOrEqual => LpRelation.GreaterOrEqual, LpRelation.GreaterOrEqual => LpRelation.LessOrEqual, _ => LpRelation.Equal };
        }
        var slackColumn = new int[m];
        Array.Fill(slackColumn, -1);
        var columns = n;
        for (var i = 0; i < m; i++) if (relation[i] != LpRelation.Equal) slackColumn[i] = columns++;
        var artificialStart = columns;
        var artificialColumn = new int[m];
        Array.Fill(artificialColumn, -1);
        for (var i = 0; i < m; i++) if (relation[i] != LpRelation.LessOrEqual) artificialColumn[i] = columns++;

        var width = columns + 1;
        var tableau = Zeros(m, width);
        for (var i = 0; i < m; i++)
        {
            for (var j = 0; j < n; j++) tableau[i, j] = flip[i] == 1 ? constraints[i].Coefficients[j] : -constraints[i].Coefficients[j];
            if (slackColumn[i] >= 0) tableau[i, slackColumn[i]] = relation[i] == LpRelation.LessOrEqual ? Rational.One : -Rational.One;
            if (artificialColumn[i] >= 0) tableau[i, artificialColumn[i]] = Rational.One;
            tableau[i, columns] = rhs[i];
        }
        var basis = new int[m];
        var unitColumn = new int[m];
        for (var i = 0; i < m; i++) { basis[i] = artificialColumn[i] >= 0 ? artificialColumn[i] : slackColumn[i]; unitColumn[i] = basis[i]; }

        var pivots = 0;
        if (artificialStart < columns)
        {
            var phaseOne = Zeros(columns);
            for (var j = artificialStart; j < columns; j++) phaseOne[j] = Rational.One;
            var outcome = Iterate(tableau, basis, phaseOne, columns, columns, ref pivots);
            if (outcome == LpStatus.ResourceLimit) return Fail(LpStatus.ResourceLimit, "The pivot limit was reached in the feasibility phase.", pivots);
            var infeasibility = Rational.Zero;
            for (var i = 0; i < m; i++) if (basis[i] >= artificialStart) infeasibility += tableau[i, columns];
            if (infeasibility > Rational.Zero) return Fail(LpStatus.Infeasible, "No point satisfies all the constraints: the smallest total violation is " + infeasibility + ".", pivots);
            for (var i = 0; i < m; i++)
            {
                if (basis[i] < artificialStart) continue;
                for (var j = 0; j < artificialStart; j++)
                {
                    if (tableau[i, j] == Rational.Zero) continue;
                    Pivot(tableau, basis, i, j, columns);
                    pivots++;
                    break;
                }
            }
        }
        var phaseTwo = Zeros(columns);
        for (var j = 0; j < n; j++) phaseTwo[j] = cost[j];
        var status = Iterate(tableau, basis, phaseTwo, artificialStart, columns, ref pivots);
        if (status == LpStatus.Unbounded) return Fail(LpStatus.Unbounded, "The objective can be improved without limit along a feasible direction.", pivots);
        if (status == LpStatus.ResourceLimit) return Fail(LpStatus.ResourceLimit, "The pivot limit was reached.", pivots);

        var x = Zeros(n);
        for (var i = 0; i < m; i++) if (basis[i] < n) x[basis[i]] = tableau[i, columns];
        var value = Rational.Zero;
        for (var j = 0; j < n; j++) value += cost[j] * x[j];

        var y = Zeros(m);
        for (var i = 0; i < m; i++)
        {
            var sum = Rational.Zero;
            for (var k = 0; k < m; k++) sum += phaseTwo[basis[k]] * tableau[k, unitColumn[i]];
            y[i] = sum;
        }
        var ranges = new RhsRange[m];
        for (var i = 0; i < m; i++)
        {
            Rational? low = null, high = null;
            for (var k = 0; k < m; k++)
            {
                var d = tableau[k, unitColumn[i]];
                if (d == Rational.Zero) continue;
                var limit = -tableau[k, columns] / d;
                if (d > Rational.Zero) { if (low is null || limit > low.Value) low = limit; }
                else if (high is null || limit < high.Value) high = limit;
            }
            ranges[i] = flip[i] == 1 ? new(low, high) : new(high is { } h ? -h : null, low is { } l ? -l : null);
        }
        var duals = y.Select((v, i) => flip[i] == 1 ? v : -v).ToArray();
        var reduced = Zeros(n);
        for (var j = 0; j < n; j++)
        {
            var sum = Rational.Zero;
            for (var i = 0; i < m; i++) sum += duals[i] * constraints[i].Coefficients[j];
            reduced[j] = cost[j] - sum;
        }
        if (maximize) { value = -value; duals = duals.Select(static v => -v).ToArray(); reduced = reduced.Select(static v => -v).ToArray(); }
        var finalBasis = new int[m];
        for (var k = 0; k < m; k++)
        {
            var column = basis[k];
            finalBasis[k] = column < n ? column
                : column < artificialStart ? n + Array.IndexOf(slackColumn, column)
                : -1 - Array.IndexOf(artificialColumn, column);
        }
        return new(LpStatus.Optimal, [.. x], value, [.. duals], [.. reduced], [.. ranges], pivots, null) { Basis = [.. finalBasis] };
    }

    private static Rational[] Zeros(int length)
    {
        var values = new Rational[length];
        Array.Fill(values, Rational.Zero);
        return values;
    }

    private static Rational[,] Zeros(int rows, int columns)
    {
        var values = new Rational[rows, columns];
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) values[i, j] = Rational.Zero;
        return values;
    }

    private static LpStatus Iterate(Rational[,] t, int[] basis, Rational[] cost, int enterLimit, int columns, ref int pivots)
    {
        var m = basis.Length;
        while (true)
        {
            if (pivots > MaximumPivots) return LpStatus.ResourceLimit;
            var entering = -1;
            for (var j = 0; j < enterLimit; j++)
            {
                if (basis.Contains(j)) continue;
                var reduced = cost[j];
                for (var i = 0; i < m; i++) reduced -= cost[basis[i]] * t[i, j];
                if (reduced < Rational.Zero) { entering = j; break; }
            }
            if (entering < 0) return LpStatus.Optimal;
            var leaving = -1;
            Rational best = Rational.Zero;
            for (var i = 0; i < m; i++)
            {
                if (t[i, entering] <= Rational.Zero) continue;
                var ratio = t[i, columns] / t[i, entering];
                if (leaving < 0 || ratio < best || (ratio == best && basis[i] < basis[leaving])) { leaving = i; best = ratio; }
            }
            if (leaving < 0) return LpStatus.Unbounded;
            Pivot(t, basis, leaving, entering, columns);
            pivots++;
        }
    }

    private static void Pivot(Rational[,] t, int[] basis, int row, int column, int columns)
    {
        var m = basis.Length;
        var pivot = t[row, column];
        for (var j = 0; j <= columns; j++) t[row, j] /= pivot;
        for (var i = 0; i < m; i++)
        {
            if (i == row) continue;
            var factor = t[i, column];
            if (factor == Rational.Zero) continue;
            for (var j = 0; j <= columns; j++) t[i, j] -= factor * t[row, j];
        }
        basis[row] = column;
    }

    /// <summary>
    /// Checks a solution against the problem in exact arithmetic, without trusting the solver: primal feasibility, dual feasibility, non-negative
    /// reduced costs and equality of the primal and dual objectives. A wrong solution fails here.
    /// </summary>
    public static LpVerification Verify(IReadOnlyList<Rational> objective, IReadOnlyList<LpConstraint> constraints, LpSolution solution, bool maximize)
    {
        if (solution.Status != LpStatus.Optimal || solution.X.Length != objective.Count || solution.Duals.Length != constraints.Count)
            return new(false, false, false, false, Rational.Zero, Rational.Zero);
        var sign = maximize ? -Rational.One : Rational.One;
        var primalFeasible = solution.X.All(static v => v >= Rational.Zero);
        for (var i = 0; i < constraints.Count && primalFeasible; i++)
        {
            var lhs = Rational.Zero;
            for (var j = 0; j < objective.Count; j++) lhs += constraints[i].Coefficients[j] * solution.X[j];
            primalFeasible = constraints[i].Relation switch { LpRelation.LessOrEqual => lhs <= constraints[i].Rhs, LpRelation.GreaterOrEqual => lhs >= constraints[i].Rhs, _ => lhs == constraints[i].Rhs };
        }
        var dualFeasible = true;
        for (var i = 0; i < constraints.Count; i++)
        {
            var y = solution.Duals[i] * sign;
            dualFeasible &= constraints[i].Relation switch { LpRelation.LessOrEqual => y <= Rational.Zero, LpRelation.GreaterOrEqual => y >= Rational.Zero, _ => true };
        }
        var reducedFine = true;
        var primalObjective = Rational.Zero;
        for (var j = 0; j < objective.Count; j++)
        {
            primalObjective += objective[j] * solution.X[j];
            var dualSide = Rational.Zero;
            for (var i = 0; i < constraints.Count; i++) dualSide += solution.Duals[i] * constraints[i].Coefficients[j];
            reducedFine &= (objective[j] - dualSide) * sign >= Rational.Zero;
        }
        var dualObjective = Rational.Zero;
        for (var i = 0; i < constraints.Count; i++) dualObjective += solution.Duals[i] * constraints[i].Rhs;
        return new(primalFeasible, dualFeasible, reducedFine, primalObjective == dualObjective, primalObjective, dualObjective);
    }
}
