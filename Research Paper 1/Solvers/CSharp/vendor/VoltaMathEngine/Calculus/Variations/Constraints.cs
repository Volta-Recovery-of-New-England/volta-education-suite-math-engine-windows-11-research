using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>The equations of a constrained problem: one per unknown with the multiplier terms, then the constraints, with the checks made on them.</summary>
internal sealed record ConstrainedSystem(
    IReadOnlyList<ExpressionNode> Equations,
    IReadOnlyList<string> Multipliers,
    IReadOnlyList<VariationsCondition> Conditions,
    IReadOnlyList<string> Notes);

/// <summary>A candidate checked against a constrained system: the multipliers it forces, and whether every equation then holds.</summary>
internal sealed record CandidateCheck(VariationsDisposition Disposition, IReadOnlyList<ExpressionNode> Multipliers, string Detail);

/// <summary>
/// Problems with constraints, by Lagrange multipliers. An isoperimetric constraint ∫ G dx = c adds a constant multiplier: extremals that are not extremals of
/// ∫ G satisfy E(L + λ G) = 0. Holonomic constraints g(x, y) = 0 add a multiplier function for each: E_i(L) + Σ λ_k ∂g_k/∂y_i = 0. Constraints linear in the
/// velocities, a(x, y) · y′ + b = 0, enter through the Lagrange–d'Alembert principle with ∂c_k/∂y′_i in place of the gradient; those equations are not the
/// variational equations of the constrained action, and the system says so.
/// </summary>
internal static class Constraints
{
    internal const int MaximumConstraints = 3;

    internal static IReadOnlyList<string> MultiplierNames(int count) =>
        count == 1 ? ["lambda"] : [.. Enumerable.Range(1, count).Select(static k => $"lambda_{k}")];

    /// <summary>The isoperimetric system: E(L + λ G) = 0 and ∫_a^b G dx = c.</summary>
    internal static (EulerLagrangeSystem System, ExpressionNode Augmented) Isoperimetric(ExpressionNode lagrangian, ExpressionNode constraint, JetSpace space, int smoothness)
    {
        var augmented = Ex.Add(lagrangian, Ex.Mul(Ex.Sym("lambda"), constraint));
        var k = Math.Max(space.Order(lagrangian), space.Order(constraint));
        if (smoothness < 2 * k)
            throw new VariationsStop(VariationsDisposition.Refused, $"the functionals have derivatives of order {k}, so the multiplier rule in strong form needs admissible functions in C^{2 * k}; the declared class is C^{smoothness}");
        return (EulerLagrange.Derive(augmented, space, smoothness), augmented);
    }

    /// <summary>
    /// The multiplier for a scalar candidate: λ = −E(L)/E(G) along the candidate, which must be constant. A candidate on which E(G) vanishes is an extremal of
    /// the constraint functional, the abnormal case, where the rule with λ0 = 1 does not apply.
    /// </summary>
    internal static CandidateCheck IsoperimetricCandidate(ExpressionNode lagrangian, ExpressionNode constraint, JetSpace space, ExpressionNode candidate)
    {
        var y = space.Unknowns[0];
        var path = new Dictionary<string, ExpressionNode> { [y] = candidate };
        var el = space.AlongCurve(space.Euler(lagrangian, y), path);
        var eg = space.AlongCurve(space.Euler(constraint, y), path);
        var abnormal = VariationalAlgebra.DecideZero(eg);
        if (abnormal.Value == true)
        {
            var also = VariationalAlgebra.DecideZero(el).Value == true ? " It is also an extremal of J, so any multiplier works." : "";
            return new(VariationsDisposition.Unknown, [], $"the candidate is an extremal of the constraint functional (E(G) = 0 along it), the abnormal case, so the multiplier rule with a nonzero coefficient on L does not apply.{also}");
        }
        if (abnormal.Value is null)
            return new(VariationsDisposition.Unknown, [], "whether the candidate is an extremal of the constraint functional could not be decided");
        var lambda = JetSpace.Compact(Ex.Neg(Ex.Div(el, eg)));
        var varies = VariationalAlgebra.DecideZero(VariationalAlgebra.D(lambda, space.Independent));
        var value = varies.Value == true ? ConstantValue(lambda, space.Independent) : lambda;
        return varies.Value switch
        {
            true => new(VariationsDisposition.Proven, [value], $"along the candidate E(L) + λ E(G) = 0 with the constant λ = {VariationalAlgebra.Text(value)}"),
            false => new(VariationsDisposition.Failed, [VariationalAlgebra.Display(lambda)], $"along the candidate −E(L)/E(G) = {VariationalAlgebra.Text(lambda)} is not constant, so no constant multiplier makes it an extremal"),
            null => new(VariationsDisposition.Unknown, [VariationalAlgebra.Display(lambda)], $"whether −E(L)/E(G) = {VariationalAlgebra.Text(lambda)} is constant along the candidate could not be decided"),
        };
    }

    /// <summary>
    /// A multiplier already proven constant, shown as a rational number when a small-denominator rational close to a sampled value is proven equal to it;
    /// otherwise the expression itself.
    /// </summary>
    private static ExpressionNode ConstantValue(ExpressionNode constant, string variable)
    {
        foreach (var x in new[] { 0.3, 0.37, 0.1, 0.61, 1.3, 2.1, -0.4 })
        {
            if (VoltaMathEngine.Lab.LabEngineBridge.Evaluate(constant, new Dictionary<string, double> { [variable] = x }) is not { } sampled) continue;
            if (Nearest(sampled, 1000) is not { } guess || Math.Abs(guess.ToDouble() - sampled) > 1e-9) return constant;
            return VariationalAlgebra.DecideZero(Ex.Sub(constant, Ex.Rat(guess))).Value == true ? Ex.Rat(guess) : constant;
        }
        return constant;
    }

    /// <summary>The continued-fraction convergent of a value with the largest denominator not above the bound.</summary>
    private static Rational? Nearest(double value, long bound)
    {
        if (!double.IsFinite(value) || Math.Abs(value) > 1e12) return null;
        var (p0, q0, p1, q1) = (0L, 1L, 1L, 0L);
        var rest = value;
        for (var step = 0; step < 40; step++)
        {
            var a = (long)Math.Floor(rest);
            var (p2, q2) = (a * p1 + p0, a * q1 + q0);
            if (q2 > bound) break;
            (p0, q0, p1, q1) = (p1, q1, p2, q2);
            var fraction = rest - a;
            if (Math.Abs(fraction) < 1e-12) break;
            rest = 1 / fraction;
        }
        return q1 == 0 ? null : new Rational(p1, q1);
    }

    /// <summary>Holonomic constraints g_k(x, y) = 0: E_i(L) + Σ_k λ_k ∂g_k/∂y_i = 0, with the rank of the constraint Jacobian checked.</summary>
    internal static ConstrainedSystem Holonomic(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> constraints, int smoothness)
    {
        Count(constraints, space);
        foreach (var g in constraints)
            if (space.Order(g) > 0 || MentionsMultiplier(g))
                throw new VariationsStop(VariationsDisposition.Refused, $"the constraint {ReadableMathFormatter.Format(g)} involves derivatives, so it is not holonomic; use nonholonomic for a constraint on the velocities");
        var gradients = constraints.Select(g => space.Unknowns.Select(u => JetSpace.Partial(g, u)).ToArray()).ToArray();
        var system = Assemble(lagrangian, space, constraints, gradients, smoothness);
        var notes = new List<string>(system.Notes)
        {
            "Each multiplier is a function of the independent variable; it is the force that keeps the motion on the constraint.",
        };
        return system with { Conditions = [.. system.Conditions, Rank(gradients, space, "position")], Notes = notes };
    }

    /// <summary>
    /// Constraints affine in the velocities: E_i(L) + Σ_k λ_k ∂c_k/∂y′_i = 0, the Lagrange–d'Alembert equations. For one constraint the Frobenius test ω ∧ dω = 0
    /// decides whether it is integrable, in which case it is holonomic in disguise.
    /// </summary>
    internal static ConstrainedSystem Nonholonomic(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> constraints, int smoothness)
    {
        Count(constraints, space);
        var velocities = space.Unknowns.Select(u => JetSpace.Name(u, 1)).ToArray();
        foreach (var c in constraints)
        {
            if (space.Order(c) > 1)
                throw new VariationsStop(VariationsDisposition.Refused, $"the constraint {ReadableMathFormatter.Format(c)} involves derivatives above the first, which is outside this method");
            if (!velocities.Any(v => Ex.FreeSymbols(c).Contains(v)))
                throw new VariationsStop(VariationsDisposition.Refused, $"the constraint {ReadableMathFormatter.Format(c)} involves no velocity; use holonomic for it");
            foreach (var v in velocities)
                foreach (var w in velocities)
                {
                    var curvature = VariationalAlgebra.DecideZero(JetSpace.Partial(JetSpace.Partial(c, v), w));
                    if (curvature.Value == true) continue;
                    throw new VariationsStop(VariationsDisposition.Refused, curvature.Value == false
                        ? $"the constraint {ReadableMathFormatter.Format(c)} is not linear in the velocities; the Lagrange–d'Alembert principle here covers constraints of the form a · y′ + b = 0"
                        : $"whether the constraint {ReadableMathFormatter.Format(c)} is linear in the velocities could not be decided");
                }
        }
        var gradients = constraints.Select(c => velocities.Select(v => JetSpace.Partial(c, v)).ToArray()).ToArray();
        var system = Assemble(lagrangian, space, constraints, gradients, smoothness);
        var conditions = new List<VariationsCondition>(system.Conditions) { Rank(gradients, space, "velocity") };
        var notes = new List<string>(system.Notes)
        {
            "These are the Lagrange–d'Alembert equations: the constraint forces do no work on velocities allowed by the constraints. They are not the Euler–Lagrange equations of the action restricted to the constraint, which give a different motion when the constraint is not integrable.",
        };
        if (constraints.Count == 1) conditions.Add(Integrability(constraints[0], gradients[0], space));
        else notes.Add("Integrability is tested for a single constraint; with several, the Frobenius condition on the whole system is not checked.");
        return system with { Conditions = conditions, Notes = notes };
    }

    private static void Count(IReadOnlyList<ExpressionNode> constraints, JetSpace space)
    {
        if (constraints.Count == 0 || constraints.Count > MaximumConstraints)
            throw new VariationsStop(VariationsDisposition.Refused, $"give from 1 to {MaximumConstraints} constraints");
        if (constraints.Count >= space.Unknowns.Count)
            throw new VariationsStop(VariationsDisposition.Refused, $"{constraints.Count} constraint{(constraints.Count == 1 ? "" : "s")} on {space.Unknowns.Count} unknown{(space.Unknowns.Count == 1 ? "" : "s")} leave no freedom to vary; give fewer constraints than unknowns");
    }

    private static bool MentionsMultiplier(ExpressionNode expression) =>
        Ex.FreeSymbols(expression).Any(s => s.StartsWith("lambda", StringComparison.Ordinal));

    private static ConstrainedSystem Assemble(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> constraints, ExpressionNode[][] gradients, int smoothness)
    {
        if (Ex.FreeSymbols(lagrangian).Any(s => s.StartsWith("lambda", StringComparison.Ordinal)))
            throw new VariationsStop(VariationsDisposition.Refused, "the names starting with lambda are kept for the multipliers; rename the symbol in the Lagrangian");
        var unconstrained = EulerLagrange.Derive(lagrangian, space, smoothness);
        var multipliers = MultiplierNames(constraints.Count);
        var equations = new List<ExpressionNode>();
        for (var i = 0; i < space.Unknowns.Count; i++)
        {
            var left = unconstrained.Expressions[i];
            for (var k = 0; k < constraints.Count; k++) left = Ex.Add(left, Ex.Mul(Ex.Sym(multipliers[k]), gradients[k][i]));
            equations.Add(EulerLagrange.Equation(VariationalAlgebra.Display(JetSpace.Compact(left)), Ex.Int(0)));
        }
        foreach (var g in constraints) equations.Add(EulerLagrange.Equation(VariationalAlgebra.Display(g), Ex.Int(0)));
        var notes = new List<string>
        {
            $"{space.Unknowns.Count} equation{(space.Unknowns.Count == 1 ? "" : "s")} with multiplier terms and {constraints.Count} constraint{(constraints.Count == 1 ? "" : "s")}, for the unknowns {string.Join(", ", space.Unknowns)} and the multiplier{(constraints.Count == 1 ? "" : "s")} {string.Join(", ", multipliers)}.",
        };
        var firstVariation = unconstrained.Conditions.Where(static c => c.Name == "first variation");
        return new(equations, multipliers, [.. firstVariation], notes);
    }

    /// <summary>Some m × m minor of the constraint Jacobian is not identically zero, so the constraints are independent where it does not vanish.</summary>
    private static VariationsCondition Rank(ExpressionNode[][] gradients, JetSpace space, string kind)
    {
        const string name = "constraint rank";
        var m = gradients.Length;
        var undecided = false;
        foreach (var columns in Combinations(space.Unknowns.Count, m))
        {
            var minor = JetSpace.Compact(EulerLagrange.Determinant([.. gradients.Select(row => columns.Select(c => row[c]).ToArray())]));
            var decision = VariationalAlgebra.DecideZero(minor);
            if (decision.Value == false)
                return new(name, VariationsDisposition.Proven, decision.Status,
                    $"the {kind} gradients of the constraints are independent wherever {VariationalAlgebra.Text(minor)} ≠ 0, which is what the multiplier rule needs");
            if (decision.Value is null) undecided = true;
        }
        return undecided
            ? new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"whether the {kind} gradients of the constraints are independent could not be decided")
            : new(name, VariationsDisposition.Failed, AmpStatus.Exact, $"every {m} × {m} minor of the {kind} gradients is identically zero, so the constraints are dependent and the multipliers are not determined");
    }

    private static IEnumerable<int[]> Combinations(int n, int m)
    {
        if (m == 0) { yield return []; yield break; }
        for (var first = 0; first <= n - m; first++)
            foreach (var rest in Combinations(n - first - 1, m - 1))
                yield return [first, .. rest.Select(r => r + first + 1)];
    }

    /// <summary>
    /// The Frobenius test for one constraint written as the form ω = Σ a_i dy_i + b dx: it is integrable exactly when ω ∧ dω = 0, that is when
    /// a_i(∂_j a_k − ∂_k a_j) + a_j(∂_k a_i − ∂_i a_k) + a_k(∂_i a_j − ∂_j a_i) vanishes for every triple of coordinates.
    /// </summary>
    private static VariationsCondition Integrability(ExpressionNode constraint, ExpressionNode[] velocityGradient, JetSpace space)
    {
        const string name = "integrability";
        ExpressionNode b = constraint;
        for (var i = 0; i < space.Unknowns.Count; i++) b = Ex.Sub(b, Ex.Mul(velocityGradient[i], JetSpace.Jet(space.Unknowns[i], 1)));
        b = JetSpace.Compact(b);
        string[] coordinates = [.. space.Unknowns, space.Independent];
        ExpressionNode[] a = [.. velocityGradient, b];
        var undecided = false;
        foreach (var triple in Combinations(coordinates.Length, 3))
        {
            var (i, j, k) = (triple[0], triple[1], triple[2]);
            ExpressionNode P(int p, int q) => JetSpace.Partial(a[p], coordinates[q]);
            var term = Ex.Add(Ex.Add(
                Ex.Mul(a[i], Ex.Sub(P(k, j), P(j, k))),
                Ex.Mul(a[j], Ex.Sub(P(i, k), P(k, i)))),
                Ex.Mul(a[k], Ex.Sub(P(j, i), P(i, j))));
            var decision = VariationalAlgebra.DecideZero(JetSpace.Compact(term));
            if (decision.Value == false)
                return new(name, VariationsDisposition.Failed, decision.Status,
                    "ω ∧ dω is not zero, so the constraint is not integrable: it is genuinely nonholonomic and cannot be replaced by a constraint on positions");
            if (decision.Value is null) undecided = true;
        }
        if (coordinates.Length < 3)
            return VariationsCondition.Exact(name, "with fewer than three coordinates every single constraint is integrable, so it is holonomic in disguise");
        return undecided
            ? new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "whether ω ∧ dω vanishes could not be decided")
            : VariationsCondition.Exact(name, "ω ∧ dω = 0, so the constraint is integrable: it is a holonomic constraint in disguise, and integrating it gives a constraint on positions");
    }

    /// <summary>
    /// A candidate motion: the multipliers are solved from the first equations whose multiplier coefficients form a nonsingular matrix along it, and then every
    /// remaining equation and every constraint must vanish identically.
    /// </summary>
    internal static CandidateCheck Candidate(ConstrainedSystem system, JetSpace space, IReadOnlyList<ExpressionNode> candidate)
    {
        if (candidate.Count != space.Unknowns.Count)
            throw new VariationsStop(VariationsDisposition.Refused, $"give one candidate function for each unknown: {space.Unknowns.Count} expected, {candidate.Count} given");
        var path = space.Unknowns.Select((u, i) => (u, candidate[i])).ToDictionary(static p => p.u, static p => p.Item2, StringComparer.Ordinal);
        var n = space.Unknowns.Count;
        var m = system.Multipliers.Count;
        var differences = system.Equations.Select(static e => e is BinaryExpression { Operator: "=", Left: var l, Right: var r } ? Ex.Sub(l, r) : e).ToArray();
        var along = differences.Select(d => space.AlongCurve(d, path)).ToArray();

        // Coefficients of each multiplier in each equation, and the part free of multipliers, along the candidate.
        var zeros = system.Multipliers.ToDictionary(static name => name, static _ => (ExpressionNode)Ex.Int(0), StringComparer.Ordinal);
        var coefficient = new ExpressionNode[n][];
        var free = new ExpressionNode[n];
        for (var i = 0; i < n; i++)
        {
            free[i] = JetSpace.Compact(VariationalAlgebra.Substitute(along[i], [.. zeros.Keys], [.. zeros.Values]));
            coefficient[i] = [.. system.Multipliers.Select(name => JetSpace.Compact(JetSpace.Partial(along[i], name)))];
        }

        foreach (var rows in Combinations(n, m))
        {
            var matrix = rows.Select(r => coefficient[r]).ToArray();
            var determinant = JetSpace.Compact(EulerLagrange.Determinant(matrix));
            if (VariationalAlgebra.DecideZero(determinant).Value != false) continue;
            var lambdas = Cramer(matrix, [.. rows.Select(r => Ex.Neg(free[r]))], determinant);
            var bound = system.Multipliers.Select((name, k) => (name, lambdas[k])).ToArray();
            var undecided = new List<string>();
            for (var e = 0; e < along.Length; e++)
            {
                if (e < n && rows.Contains(e)) continue;
                var residual = JetSpace.Compact(VariationalAlgebra.Substitute(along[e], [.. bound.Select(static b => b.name)], [.. bound.Select(static b => b.Item2)]));
                var decision = VariationalAlgebra.DecideZero(residual);
                var label = e < n ? $"the equation for {space.Unknowns[e]}" : $"the constraint {ReadableMathFormatter.Format(system.Equations[e])}";
                if (decision.Value == false)
                    return new(VariationsDisposition.Failed, lambdas, $"with the multipliers the other equations force, {label} leaves {VariationalAlgebra.Text(residual)}, so the candidate is not a solution");
                if (decision.Value is null) undecided.Add(label);
            }
            var shown = string.Join(", ", bound.Select(static b => $"{b.name} = {VariationalAlgebra.Text(b.Item2)}"));
            return undecided.Count == 0
                ? new(VariationsDisposition.Proven, lambdas, $"the candidate satisfies every equation and constraint with {shown}")
                : new(VariationsDisposition.Unknown, lambdas, $"with {shown}, whether {string.Join(" and ", undecided)} vanish{(undecided.Count == 1 ? "es" : "")} along the candidate could not be decided");
        }
        return new(VariationsDisposition.Unknown, [], "no set of equations determines the multipliers along the candidate, so they could not be solved for");
    }
    private static ExpressionNode[] Cramer(ExpressionNode[][] matrix, ExpressionNode[] right, ExpressionNode determinant)
    {
        var size = matrix.Length;
        var result = new ExpressionNode[size];
        for (var k = 0; k < size; k++)
        {
            var replaced = matrix.Select((row, r) => row.Select((value, c) => c == k ? right[r] : value).ToArray()).ToArray();
            result[k] = VariationalAlgebra.Display(JetSpace.Compact(Ex.Div(EulerLagrange.Determinant(replaced), determinant)));
        }
        return result;
    }
}
