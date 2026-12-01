using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>Nie's optimality conditions at one point: the active set, the exact multipliers and the verdict for each condition.</summary>
public sealed record NiePointCheck(
    ImmutableArray<Rational> Point,
    Rational Value,
    ImmutableArray<int> ActiveInequalities,
    bool ConstraintQualification,
    ImmutableArray<Rational>? EquationMultipliers,
    ImmutableArray<Rational>? InequalityMultipliers,
    bool? StrictComplementarity,
    bool? SecondOrder,
    int TangentDimension,
    string Detail);

/// <summary>The finite-convergence verdict: per-point checks, the Archimedean certificate and an exact lower bound on the minimum when one was found.</summary>
public sealed record NieResult(
    string Status,
    ImmutableArray<NiePointCheck> Points,
    string ArchimedeanStatus,
    Rational? ArchimedeanN,
    Rational? ExactLowerBound,
    string Detail);

/// <summary>
/// Nie's sufficient condition for finite convergence of Lasserre's hierarchy (Nie, arXiv 1206.0319v2, Theorem 1.1): the quadratic module is
/// Archimedean and, at every global minimizer, the constraint qualification, strict complementarity and the second-order sufficiency condition
/// hold. Here the constraint qualification is the one in that theorem's setup — the gradients of the equations and of the active inequalities are
/// linearly independent — and every condition is decided in exact rational arithmetic at the given points. The theorem is cited, not proved.
/// </summary>
public static class NieConditions
{
    /// <summary>The largest number of minimizers checked in one call.</summary>
    public const int PointCap = 16;

    public static NieResult Check(ExactPolynomial f, SemialgebraicSet set, IReadOnlyList<ImmutableArray<Rational>> minimizers, int archimedeanOrder = 2)
    {
        var n = set.Variables;
        if (minimizers.Count == 0)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "give at least one minimizer; the conditions are checked point by point");
        if (minimizers.Count > PointCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"{minimizers.Count} points were given; the cap is {PointCap}");
        foreach (var x in minimizers)
        {
            if (x.Length != n)
                throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"every point needs {n} coordinates");
            if (set.Member(x).Status == PolynomialOptimizationCodes.Outside)
                throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the point ({string.Join(", ", x)}) is not in K");
        }

        var checks = minimizers.Select(x => CheckPoint(f, set, x)).ToImmutableArray();
        var values = checks.Select(static c => c.Value).Distinct().ToList();
        var archimedean = QuadraticModules.Archimedean(set, archimedeanOrder);

        // An exact identity f − v ∈ M at the common value v proves v is the global minimum (it does not prove the list of points is complete).
        Rational? bound = null;
        var boundNote = "";
        if (values.Count == 1)
        {
            var v = values[0];
            var minimum = MomentHierarchy.MinimumOrder(f, set);
            var generators = QuadraticModules.Generators(set, preordering: false);
            foreach (var order in new[] { minimum, minimum + 1 })
            {
                try
                {
                    if (!QuadraticModules.CertifyBound(f, n, QuadraticModules.Blocks(n, generators, order), v)) continue;
                    bound = v;
                    boundNote = $"an exact identity f − ({v}) ∈ M at order {order} proves {v} is the global minimum value, so these points are global minimizers";
                    break;
                }
                catch (PolynomialOptimizationRefusal) { break; }
            }
            if (bound is null) boundNote = $"f − ({v}) was not certified in the quadratic module at orders {minimum} and {minimum + 1}, so global optimality of the points is taken from the input";
        }

        string status;
        string detail;
        var failing = checks.FirstOrDefault(static c => !c.ConstraintQualification || c.StrictComplementarity != true || c.SecondOrder != true);
        if (values.Count > 1)
        {
            status = PolynomialOptimizationCodes.FiniteNotClaimed;
            detail = $"the points have different objective values ({string.Join(", ", values)}), so they are not all global minimizers; no finite-convergence claim is made";
        }
        else if (failing is not null)
        {
            status = PolynomialOptimizationCodes.FiniteNotClaimed;
            detail = $"at ({string.Join(", ", failing.Point)}) {failing.Detail}; Theorem 1.1's hypotheses are not met there, so no finite-convergence claim is made (finite convergence may still occur)";
        }
        else if (archimedean.Status != PolynomialOptimizationCodes.ArchimedeanCertified)
        {
            status = PolynomialOptimizationCodes.FiniteNotClaimed;
            detail = $"the conditions hold at every point, but the quadratic module is not certified Archimedean ({archimedean.Status}), so Theorem 1.1 does not apply";
        }
        else
        {
            status = PolynomialOptimizationCodes.FiniteHolds;
            detail = $"the module is Archimedean (exact certificate with N = {archimedean.N}) and the constraint qualification, strict complementarity and second-order sufficiency hold exactly at every given point, so Lasserre's hierarchy has finite convergence provided these are all the global minimizers (Nie, Theorem 1.1, cited)";
        }
        return new(status, checks, archimedean.Status, archimedean.N, bound, $"{detail}; {boundNote}");
    }

    /// <summary>The active set, exact KKT multipliers, strict complementarity and SOSC (LDLᵀ of the Lagrangian Hessian on the tangent space) at x.</summary>
    public static NiePointCheck CheckPoint(ExactPolynomial f, SemialgebraicSet set, ImmutableArray<Rational> x)
    {
        var n = set.Variables;
        var value = f.Evaluate(x);
        var active = set.Inequalities.Select((g, j) => (g, j)).Where(p => p.g.Evaluate(x) == Rational.Zero).Select(static p => p.j).ToImmutableArray();
        var constraints = set.Equations.Concat(active.Select(j => set.Inequalities[j])).ToList();
        var m = constraints.Count;
        var jacobian = new Rational[m, n];
        for (var i = 0; i < m; i++) for (var k = 0; k < n; k++) jacobian[i, k] = constraints[i].Derivative(k).Evaluate(x);
        var gradient = Enumerable.Range(0, n).Select(k => f.Derivative(k).Evaluate(x)).ToArray();

        var rank = m == 0 ? 0 : ExactPsd.Rank(jacobian);
        if (rank < m)
            return new(x, value, active, false, null, null, null, null, 0,
                $"the {m} gradients of the equations and active inequalities have rank {rank}, so the constraint qualification fails");

        // ∇f = Σ λᵢ∇cᵢ; with independent gradients the multipliers are unique and solve the normal equations J Jᵀ λ = J ∇f.
        var lambda = new Rational[m];
        if (m > 0)
        {
            var normal = new Rational[m, m];
            var rhs = new Rational[m];
            for (var i = 0; i < m; i++)
            {
                rhs[i] = Rational.Zero;
                for (var k = 0; k < n; k++) rhs[i] += jacobian[i, k] * gradient[k];
                for (var j = 0; j < m; j++)
                {
                    normal[i, j] = Rational.Zero;
                    for (var k = 0; k < n; k++) normal[i, j] += jacobian[i, k] * jacobian[j, k];
                }
            }
            lambda = ExactPsd.Solve(normal, rhs)!;
        }
        for (var k = 0; k < n; k++)
        {
            var residual = gradient[k];
            for (var i = 0; i < m; i++) residual -= lambda[i] * jacobian[i, k];
            if (residual != Rational.Zero)
                return new(x, value, active, true, null, null, null, null, 0,
                    "∇f is not a combination of the active constraint gradients, so the point is not a KKT point and cannot be a minimizer satisfying the constraint qualification");
        }
        var equationMultipliers = lambda.Take(set.Equations.Length).ToImmutableArray();
        var inequalityMultipliers = lambda.Skip(set.Equations.Length).ToImmutableArray();
        if (inequalityMultipliers.Any(static l => l < Rational.Zero))
            return new(x, value, active, true, equationMultipliers, inequalityMultipliers, false, null, 0,
                $"an active inequality has a negative multiplier ({string.Join(", ", inequalityMultipliers)}), so the first-order condition fails and the point is not a local minimizer");
        var strict = inequalityMultipliers.All(static l => l > Rational.Zero);

        // Hessian of L = f − Σ λᵢcᵢ at x, restricted to the tangent space {v : ∇cᵢ·v = 0}.
        var lagrangian = f;
        for (var i = 0; i < m; i++) lagrangian = lagrangian.Subtract(constraints[i].Scale(lambda[i]));
        var hessian = new Rational[n, n];
        for (var a = 0; a < n; a++) for (var b = 0; b < n; b++) hessian[a, b] = lagrangian.Derivative(a).Derivative(b).Evaluate(x);
        var tangent = m == 0 ? Enumerable.Range(0, n).Select(k => Enumerable.Range(0, n).Select(j => j == k ? Rational.One : Rational.Zero).ToArray()).ToList() : MomentChecks.Nullspace(jacobian);
        var d = tangent.Count;
        bool second;
        string secondNote;
        if (d == 0) { second = true; secondNote = "the tangent space is {0}, so the second-order condition holds trivially"; }
        else
        {
            var reduced = new Rational[d, d];
            for (var p = 0; p < d; p++)
                for (var q = 0; q < d; q++)
                {
                    var s = Rational.Zero;
                    for (var a = 0; a < n; a++) for (var b = 0; b < n; b++) s += tangent[p][a] * hessian[a, b] * tangent[q][b];
                    reduced[p, q] = s;
                }
            var ldl = ExactPsd.Ldl(reduced);
            second = ldl.Verdict == PsdVerdict.PositiveDefinite;
            secondNote = second
                ? $"the Lagrangian Hessian is positive definite on the {d}-dimensional tangent space (exact LDLᵀ)"
                : $"the Lagrangian Hessian is {ldl.Verdict} on the {d}-dimensional tangent space, so the second-order sufficiency condition fails";
        }
        var parts = new List<string> { $"the {m} active gradient(s) are independent" };
        parts.Add(m == 0 ? "no constraint is active, so ∇f = 0" : $"multipliers ({string.Join(", ", lambda)})");
        if (!strict) parts.Add("an active inequality has a zero multiplier, so strict complementarity fails");
        parts.Add(secondNote);
        return new(x, value, active, true, equationMultipliers, inequalityMultipliers, strict, second, d, string.Join("; ", parts));
    }
}
