using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Conic;
using VoltaMathEngine.Optimization.Convex;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>What the exact check of a constrained point found.</summary>
internal enum KktKind
{
    /// <summary>No rounding of the point is an exact KKT point, or the functions are not rational there.</summary>
    Undecided,
    /// <summary>The KKT conditions hold exactly and the active gradients are independent, but the second-order test does not decide.</summary>
    KktPoint,
    /// <summary>The KKT conditions hold exactly, LICQ holds, and the Hessian of the Lagrangian is positive definite on the critical directions.</summary>
    StrictLocalMinimum,
    /// <summary>The KKT conditions hold exactly with LICQ and strict complementarity, and the Hessian of the Lagrangian has a negative critical direction.</summary>
    NotLocalMinimum,
    /// <summary>The active gradients are dependent, so LICQ fails; the stationarity equations are consistent and the multipliers are not unique.</summary>
    LicqFails,
}

/// <summary>
/// The answer of the exact check. <see cref="Multipliers"/> has one entry per constraint, equalities first and then inequalities, in the convention
/// ∇f = Σ λᵢ ∇cᵢ of L = f − λᵀc_E − μᵀc_I with c_I ≥ 0 and μ ≥ 0; an inactive inequality has multiplier 0. It is empty when no multipliers were proven.
/// </summary>
internal sealed record ExactKktResult(
    KktKind Kind, ImmutableArray<Rational> Point, ImmutableArray<Rational> Multipliers, ImmutableArray<int> Active, int Rank,
    bool? StrictComplementarity, Inertia? ReducedInertia, double Distance, string Detail)
{
    internal static ExactKktResult None(string detail) => new(KktKind.Undecided, [], [], [], 0, null, null, double.NaN, detail);
}

/// <summary>
/// Turns a numerical constrained point into an exact KKT point when the problem allows it, extending the exact verifier of conic answers to smooth
/// problems. The point is rounded by continued fractions with denominators up to 10, 100 and so on up to 10⁶, and a candidate within 10⁻³ · max(1, ‖x‖)
/// of the point is substituted into every constraint: each equality must be exactly 0 and each inequality exactly nonnegative, and the active set is the
/// set of constraints that are exactly 0. The multipliers are not rounded: they are solved for exactly from ∇f = Σ λᵢ ∇cᵢ over the active set, so the
/// exact rank of the active gradients decides LICQ. With LICQ the multipliers are unique, and each inequality multiplier must be nonnegative. The
/// second-order test diagonalizes the exact Hessian of the Lagrangian on the null space of the gradients of the equalities and of the inequalities with
/// positive multipliers. Nothing here is numerical.
/// </summary>
internal static class ExactKktPoint
{
    internal static ExactKktResult Check(
        ExpressionNode f, IReadOnlyList<ExpressionNode> equalities, IReadOnlyList<ExpressionNode> inequalities, IReadOnlyList<string> variables,
        IReadOnlyList<double> x, IReadOnlyList<double>? numericalMultipliers = null)
    {
        var n = variables.Count;
        var constraints = equalities.Concat(inequalities).ToArray();
        var m = constraints.Length;
        ExpressionNode[] gradF;
        ExpressionNode[][] gradC;
        try
        {
            gradF = Gradient(f, variables);
            gradC = [.. constraints.Select(c => Gradient(c, variables))];
        }
        catch (VariationsStop stop) { return ExactKktResult.None($"the exact gradients were not formed: {stop.Message}"); }

        var radius = 1e-3 * Math.Max(1, Dense.Norm(x));
        var seen = new HashSet<string>(StringComparer.Ordinal);
        string? reason = null;
        for (var limit = new BigInteger(10); limit <= 1_000_000; limit *= 10)
        {
            var candidate = ConicVerifier.Round(x, limit);
            if (!seen.Add(string.Join(",", candidate))) continue;
            var distance = Math.Sqrt(candidate.Select((r, i) => Math.Pow(ConicSolver.ToDouble(r) - x[i], 2)).Sum());
            if (distance > radius) continue;
            var values = candidate.Select(static r => (ExpressionNode)Ex.Rat(r)).ToArray();
            var where = $"({string.Join(", ", candidate.Select(ConvexText.Number))})";

            var c = new Rational[m];
            var usable = true;
            for (var i = 0; i < m && usable; i++)
                if (!At(constraints[i], variables, values, out c[i])) usable = false;
            if (!usable) { reason ??= $"a constraint is not a rational number at {where}"; continue; }
            if (Enumerable.Range(0, equalities.Count).Any(i => c[i] != Rational.Zero)
                || Enumerable.Range(equalities.Count, inequalities.Count).Any(i => c[i] < Rational.Zero))
                continue;
            var active = Enumerable.Range(0, m).Where(i => i < equalities.Count || c[i] == Rational.Zero).ToArray();

            var g = new Rational[n];
            var columns = new Rational[active.Length][];
            for (var j = 0; j < n && usable; j++) usable = At(gradF[j], variables, values, out g[j]);
            for (var a = 0; a < active.Length && usable; a++)
            {
                columns[a] = new Rational[n];
                for (var j = 0; j < n && usable; j++) usable = At(gradC[active[a]][j], variables, values, out columns[a][j]);
            }
            if (!usable) { reason ??= $"a gradient is not a rational number at {where}"; continue; }

            var k = active.Length;
            Rational[] lambdaActive;
            int rank;
            if (k == 0)
            {
                if (g.Any(static v => v != Rational.Zero)) continue;
                lambdaActive = [];
                rank = 0;
            }
            else
            {
                var matrix = new ExactMatrix(n, k, Enumerable.Range(0, n * k).Select(e => columns[e % k][e / k]));
                var solution = matrix.Solve(g);
                if (solution.Kind == SolutionKind.Inconsistent) continue;
                rank = solution.PivotColumns.Length;
                if (solution.Kind != SolutionKind.Unique)
                {
                    var witness = Witness(numericalMultipliers, active, limit, matrix, g, equalities.Count);
                    var licq = $"at {where} the {k} active constraint gradients have exact rank {rank}, so LICQ fails and the multipliers are not unique";
                    return witness is null
                        ? new(KktKind.LicqFails, [.. candidate], [], [.. active], rank, null, null, distance,
                            $"{licq}; the stationarity equations ∇f = Σ λᵢ ∇cᵢ are consistent, but no rounding of the numerical multipliers is a solution with every inequality multiplier nonnegative, so a KKT multiplier is not proven to exist")
                        : new(KktKind.LicqFails, [.. candidate], [.. Spread(witness, active, m)], [.. active], rank, null, null, distance,
                            $"{licq}; one solution of ∇f = Σ λᵢ ∇cᵢ with every inequality multiplier nonnegative is λ = ({string.Join(", ", Spread(witness, active, m).Select(ConvexText.Number))}), so the point is a KKT point, but its multipliers are not unique");
                }
                lambdaActive = [.. solution.Particular];
            }

            var multipliers = Spread(lambdaActive, active, m);
            var negative = Enumerable.Range(equalities.Count, inequalities.Count).FirstOrDefault(i => multipliers[i] < Rational.Zero, -1);
            if (negative >= 0)
            {
                reason = $"at {where} the unique multiplier of inequality {negative - equalities.Count + 1} is {ConvexText.Number(multipliers[negative])} < 0, so that point is not a KKT point";
                continue;
            }
            var strict = Enumerable.Range(equalities.Count, inequalities.Count).Where(i => active.Contains(i)).All(i => multipliers[i] > Rational.Zero);
            return SecondOrder(f, constraints, variables, values, candidate, multipliers, active, columns, rank, strict, distance, where, equalities.Count);
        }
        return ExactKktResult.None(reason ?? "no rounding of the point with denominator up to 10⁶ satisfies the constraints and the stationarity equations exactly, so the point stays numerical");
    }

    private static ExactKktResult SecondOrder(
        ExpressionNode f, ExpressionNode[] constraints, IReadOnlyList<string> variables, ExpressionNode[] values, Rational[] candidate,
        Rational[] multipliers, int[] active, Rational[][] columns, int rank, bool strict, double distance, string where, int equalityCount)
    {
        var n = variables.Count;
        var lambda = $"λ = ({string.Join(", ", multipliers.Select(ConvexText.Number))})";
        var kkt = $"at {where} every constraint holds exactly, the {active.Length} active gradients are independent (LICQ), and ∇f = Σ λᵢ ∇cᵢ has the unique solution {lambda}"
            + (strict ? "" : ", where an active inequality has multiplier 0, so strict complementarity fails");
        var lagrangian = f;
        for (var i = 0; i < constraints.Length; i++)
            if (multipliers[i] != Rational.Zero) lagrangian = Ex.Sub(lagrangian, Ex.Mul(Ex.Rat(multipliers[i]), constraints[i]));
        var h = new Rational[n * n];
        try
        {
            var gradient = Gradient(lagrangian, variables);
            for (var i = 0; i < n; i++)
                for (var j = i; j < n; j++)
                {
                    if (!At(HessianCertifier.Tidy(VariationalAlgebra.D(gradient[i], variables[j])), variables, values, out var r))
                        return new(KktKind.KktPoint, [.. candidate], [.. multipliers], [.. active], rank, strict, null, distance, $"{kkt}; the Hessian of the Lagrangian is not rational there, so the second-order test was not run");
                    h[i * n + j] = h[j * n + i] = r;
                }
        }
        catch (VariationsStop stop) { return new(KktKind.KktPoint, [.. candidate], [.. multipliers], [.. active], rank, strict, null, distance, $"{kkt}; the Hessian of the Lagrangian was not formed: {stop.Message}"); }

        // The critical directions lie in the null space of the gradients of the equalities and of the inequalities with positive multipliers.
        var binding = Enumerable.Range(0, active.Length).Where(a => active[a] < equalityCount || multipliers[active[a]] > Rational.Zero).ToArray();
        var hessian = new ExactMatrix(n, n, h);
        ExactMatrix reduced;
        int dimension;
        if (binding.Length == 0) { reduced = hessian; dimension = n; }
        else
        {
            var rows = new ExactMatrix(binding.Length, n, Enumerable.Range(0, binding.Length * n).Select(e => columns[binding[e / n]][e % n]));
            var basis = rows.NullSpaceBasis();
            dimension = basis.Length;
            if (dimension == 0)
                return new(KktKind.StrictLocalMinimum, [.. candidate], [.. multipliers], [.. active], rank, strict, new Inertia(0, 0, 0), distance,
                    $"{kkt}; the gradients of the binding constraints span every direction, so there is no critical direction and the point is a strict local minimum");
            var z = new ExactMatrix(n, dimension, Enumerable.Range(0, n * dimension).Select(e => basis[e % dimension][e / dimension]));
            reduced = z.Transpose() * hessian * z;
        }
        if (QuadraticForms.Diagonalize(reduced) is not { } diagonal)
            return new(KktKind.KktPoint, [.. candidate], [.. multipliers], [.. active], rank, strict, null, distance, $"{kkt}; the reduced Hessian could not be diagonalized");
        var inertia = diagonal.Inertia;
        var space = binding.Length == 0 ? "on every direction" : $"on the {dimension}-dimensional null space of the binding constraint gradients";
        if (inertia.Negative == 0 && inertia.Zero == 0)
            return new(KktKind.StrictLocalMinimum, [.. candidate], [.. multipliers], [.. active], rank, strict, inertia, distance,
                $"{kkt}; the exact Hessian of the Lagrangian is positive definite {space} (inertia {inertia}), so the second-order sufficient condition holds and the point is a strict local minimum");
        if (inertia.Negative > 0 && strict)
            return new(KktKind.NotLocalMinimum, [.. candidate], [.. multipliers], [.. active], rank, strict, inertia, distance,
                $"{kkt}; the exact Hessian of the Lagrangian has {inertia.Negative} negative direction(s) {space} (inertia {inertia}), so the second-order necessary condition fails and the point is not a local minimum");
        return new(KktKind.KktPoint, [.. candidate], [.. multipliers], [.. active], rank, strict, inertia, distance,
            $"{kkt}; the exact Hessian of the Lagrangian {space} has inertia {inertia}, so the second-order test does not decide whether the point is a local minimum");
    }

    /// <summary>A rounding of the numerical multipliers of the active constraints that solves the stationarity equations exactly with μ ≥ 0, or null.</summary>
    private static Rational[]? Witness(IReadOnlyList<double>? numerical, int[] active, BigInteger limit, ExactMatrix matrix, Rational[] g, int equalityCount)
    {
        if (numerical is null) return null;
        for (var l = new BigInteger(10); l <= BigInteger.Max(limit, 1_000_000); l *= 10)
        {
            var guess = ConicVerifier.Round([.. active.Select(i => numerical[i])], l);
            if (active.Select((i, a) => (i, a)).Any(e => e.i >= equalityCount && guess[e.a] < Rational.Zero)) continue;
            var ok = true;
            for (var row = 0; row < matrix.Rows && ok; row++)
            {
                var sum = Rational.Zero;
                for (var col = 0; col < matrix.Columns; col++) sum += matrix[row, col] * guess[col];
                ok = sum == g[row];
            }
            if (ok) return guess;
        }
        return null;
    }

    private static Rational[] Spread(IReadOnlyList<Rational> activeValues, int[] active, int m)
    {
        var all = new Rational[m];
        Array.Fill(all, Rational.Zero);
        for (var a = 0; a < active.Length; a++) all[active[a]] = activeValues[a];
        return all;
    }

    private static ExpressionNode[] Gradient(ExpressionNode f, IReadOnlyList<string> variables) => [.. variables.Select(v => HessianCertifier.Tidy(VariationalAlgebra.D(f, v)))];

    private static bool At(ExpressionNode e, IReadOnlyList<string> variables, ExpressionNode[] values, out Rational value)
    {
        value = Rational.Zero;
        try { return Ex.TryRational(VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(e, variables, values)), out value); }
        catch (VariationsStop) { return false; }
    }
}
