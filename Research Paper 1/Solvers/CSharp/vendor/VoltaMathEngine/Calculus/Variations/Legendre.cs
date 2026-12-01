using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// The Legendre transform of a regular first-order Lagrangian: the Hamiltonian, Hamilton's canonical equations, and the checks that tie them to the
/// Euler–Lagrange equations. Anything that is not decided is reported as undecided, not assumed.
/// </summary>
internal sealed record HamiltonianSystem(
    ExpressionNode Hamiltonian,
    IReadOnlyList<string> Momenta,
    IReadOnlyList<ExpressionNode> CanonicalEquations,
    IReadOnlyList<VariationsCondition> Conditions,
    IReadOnlyList<string> Notes,
    VariationsDisposition Disposition,
    string Detail);

/// <summary>
/// The Legendre transform L(x, y, y′) ↦ H(x, y, p) = p · y′ − L with p = ∂L/∂y′. The momentum relation is inverted by the equation solver for one unknown,
/// by Cramer's rule when the momenta are linear in the velocities, or from an inversion the caller gives; every inversion is checked by substitution
/// before it is used. A Lagrangian whose velocity Hessian is singular is refused: that is the province of Dirac's constraint theory, which is not here.
/// </summary>
internal static class Legendre
{
    internal const int MaximumUnknowns = 3;

    /// <summary>The momentum names: p for one unknown, p_y for the unknown y otherwise.</summary>
    internal static IReadOnlyList<string> MomentumNames(IReadOnlyList<string> unknowns) =>
        unknowns.Count == 1 ? ["p"] : [.. unknowns.Select(static u => $"p_{u}")];

    internal static HamiltonianSystem Transform(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode>? inversion)
    {
        var n = space.Unknowns.Count;
        if (n > MaximumUnknowns) throw new VariationsStop(VariationsDisposition.Refused, $"give from 1 to {MaximumUnknowns} unknown functions");
        var order = space.Order(lagrangian);
        if (order == 0) throw new VariationsStop(VariationsDisposition.Refused, "the Lagrangian has no velocities, so there are no momenta to transform to");
        if (order > 1)
            throw new VariationsStop(VariationsDisposition.Refused, "the Lagrangian has derivatives above the first; the Hamiltonian form of a higher-order Lagrangian needs Ostrogradsky's construction, which is not covered here");

        var momenta = MomentumNames(space.Unknowns);
        var used = new HashSet<string>(Ex.FreeSymbols(lagrangian), StringComparer.Ordinal) { space.Independent };
        foreach (var p in momenta)
            if (used.Contains(p) || used.Contains(JetSpace.Name(p, 1)) || space.IsJet(p, out _, out _))
                throw new VariationsStop(VariationsDisposition.Refused, $"the momentum name {p} is already used in the problem; rename that symbol");

        var velocities = space.Unknowns.Select(static u => JetSpace.Name(u, 1)).ToArray();
        var momentumOf = velocities.Select(v => JetSpace.Partial(lagrangian, v)).ToArray();
        var hessian = momentumOf.Select(pi => velocities.Select(v => JetSpace.Partial(pi, v)).ToArray()).ToArray();
        var determinant = JetSpace.Compact(EulerLagrange.Determinant(hessian));
        var regular = VariationalAlgebra.DecideZero(determinant);
        if (regular.Value == true)
            throw new VariationsStop(VariationsDisposition.Refused,
                "the Lagrangian is singular: the Hessian of L in the velocities is identically zero in determinant, so the momenta do not determine the velocities. Singular Lagrangians lead to Dirac's theory of constrained Hamiltonian systems, which is outside this method");
        if (regular.Value is null)
            throw new VariationsStop(VariationsDisposition.Refused, $"whether the velocity Hessian determinant {VariationalAlgebra.Text(determinant)} is identically zero could not be decided, so regularity is not established");

        var region = new List<ExpressionNode>();
        var constantHessian = Ex.FreeSymbols(determinant).Count == 0;
        var conditions = new List<VariationsCondition>
        {
            VariationsCondition.Exact("regularity", constantHessian
                ? $"the velocity Hessian determinant is the nonzero constant {VariationalAlgebra.Text(determinant)}, so L is regular everywhere"
                : $"the velocity Hessian determinant {VariationalAlgebra.Text(determinant)} is not identically zero, so L is regular where it does not vanish"),
        };
        if (!constantHessian) region.Add(new BinaryExpression("!=", VariationalAlgebra.Display(determinant), Ex.Int(0)));

        // The velocities as functions of the momenta.
        var (velocity, source) = inversion is not null ? Given(inversion, space, velocities)
            : n == 1 ? Solve(momentumOf[0], momenta[0], velocities[0], region)
            : Linear(momentumOf, hessian, momenta, velocities);

        var inverted = Verify(momentumOf, momenta, velocities, velocity, source);
        conditions.Add(inverted);
        if (inverted.Disposition == VariationsDisposition.Failed)
            return new(Ex.Int(0), momenta, [], conditions, [], VariationsDisposition.Failed, inverted.Detail);

        ExpressionNode hamiltonian = Ex.Neg(VariationalAlgebra.Substitute(lagrangian, velocities, velocity));
        for (var i = 0; i < n; i++) hamiltonian = Ex.Add(hamiltonian, Ex.Mul(Ex.Sym(momenta[i]), velocity[i]));
        hamiltonian = JetSpace.Compact(hamiltonian);

        var canonical = new List<ExpressionNode>();
        for (var i = 0; i < n; i++)
            canonical.Add(EulerLagrange.Equation(JetSpace.Jet(space.Unknowns[i], 1), VariationalAlgebra.Display(JetSpace.Partial(hamiltonian, momenta[i]))));
        for (var i = 0; i < n; i++)
            canonical.Add(EulerLagrange.Equation(JetSpace.Jet(momenta[i], 1), VariationalAlgebra.Display(JetSpace.Compact(Ex.Neg(JetSpace.Partial(hamiltonian, space.Unknowns[i]))))));

        conditions.Add(Equivalence(lagrangian, hamiltonian, space, momenta, velocities, momentumOf));
        conditions.Add(Energy(hamiltonian, space.Independent));

        var notes = new List<string>
        {
            $"Momenta: {string.Join(", ", momenta.Select((p, i) => $"{p} = {VariationalAlgebra.Text(momentumOf[i])}"))}.",
            $"Velocities from {source}: {string.Join(", ", velocities.Select((v, i) => $"{v} = {VariationalAlgebra.Text(velocity[i])}"))}.",
        };
        var where = region.Select(ReadableMathFormatter.Format).Distinct(StringComparer.Ordinal).ToList();
        if (where.Count > 0) notes.Add($"The transform holds where {string.Join(" and ", where)}; it is local, not global.");

        var undecided = conditions.Where(static c => c.Disposition != VariationsDisposition.Proven && c.Name != "energy").ToList();
        if (undecided.Count == 0) return new(hamiltonian, momenta, canonical, conditions, notes, VariationsDisposition.Proven, "");
        var failed = undecided.FirstOrDefault(static c => c.Disposition == VariationsDisposition.Failed);
        return failed is not null
            ? new(hamiltonian, momenta, canonical, conditions, notes, VariationsDisposition.Failed, failed.Detail)
            : new(hamiltonian, momenta, canonical, conditions, notes, VariationsDisposition.Unknown, undecided[0].Detail);
    }

    private static (ExpressionNode[] Velocity, string Source) Given(IReadOnlyList<ExpressionNode> inversion, JetSpace space, string[] velocities)
    {
        if (inversion.Count != velocities.Length)
            throw new VariationsStop(VariationsDisposition.Refused, $"give one velocity expression for each unknown: {velocities.Length} expected, {inversion.Count} given");
        foreach (var v in inversion)
            if (Ex.FreeSymbols(v).Any(s => space.IsJet(s, out _, out var k) && k > 0))
                throw new VariationsStop(VariationsDisposition.Refused, $"the inversion {ReadableMathFormatter.Format(v)} must give the velocities in terms of the momenta, positions and the independent variable, without derivatives");
        return ([.. inversion], "the inversion given");
    }

    /// <summary>One momentum relation p = ∂L/∂y′ solved for y′ by the equation solver. Only a single inverse, possibly on a stated region, is accepted.</summary>
    private static (ExpressionNode[] Velocity, string Source) Solve(ExpressionNode momentum, string p, string v, List<ExpressionNode> region)
    {
        var relation = EulerLagrange.Equation(Ex.Sym(p), momentum);
        SolveResult result;
        try { result = EquationSolver.Solve(new SolverRequest(relation, [v])); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            throw Unsolved(p, momentum, v, ex.Message);
        }
        if (result.Status != SolveStatus.Solved) throw Unsolved(p, momentum, v, result.FallbackReason ?? result.Status.ToString().ToLowerInvariant());
        switch (result.Solutions)
        {
            case FiniteSolutionSet { Entries: [var only] }:
                return ([VariationalAlgebra.Display(JetSpace.Compact(only.Value))], $"the equation solver ({result.Strategy})");
            case FiniteSolutionSet { Entries.Length: > 1 } many:
                throw new VariationsStop(VariationsDisposition.Unknown,
                    $"{p} = {VariationalAlgebra.Text(momentum)} has {many.Entries.Length} solutions for {v}, so the velocity is not a single-valued function of the momentum; give the branch wanted as the last argument and it is checked by substitution");
            case ConditionalSolutionSet conditional:
                // Only the case with a single inverse is usable; the others (such as a vanishing mass) are where the momentum does not determine the
                // velocity, and the region excludes them.
                var single = conditional.Branches.Where(static b => b.Solutions is FiniteSolutionSet { Entries.Length: 1 }).ToList();
                if (single is [var branch])
                {
                    region.Add(Positive(branch.Condition));
                    return ([VariationalAlgebra.Display(JetSpace.Compact(((FiniteSolutionSet)branch.Solutions).Entries[0].Value))], $"the equation solver ({result.Strategy})");
                }
                throw new VariationsStop(VariationsDisposition.Unknown,
                    $"the solution of {p} = {VariationalAlgebra.Text(momentum)} for {v} has a single inverse in {single.Count} of the cases the solver distinguishes, so no one inversion applies; give the inversion wanted as the last argument and it is checked by substitution");
            default:
                throw Unsolved(p, momentum, v, "no single solution");
        }
    }

    /// <summary>A condition −a ≠ 0 is shown as a ≠ 0, so the same condition is not listed twice.</summary>
    private static ExpressionNode Positive(ExpressionNode condition)
    {
        if (condition is not BinaryExpression { Operator: "!=", Left: var left, Right: var right } || !Ex.IsZero(right)) return condition;
        if (!ReadableMathFormatter.Format(left).StartsWith('−') && !ReadableMathFormatter.Format(left).StartsWith('-')) return condition;
        return new BinaryExpression("!=", VariationalAlgebra.Display(JetSpace.Compact(Ex.Neg(left))), right);
    }

    private static VariationsStop Unsolved(string p, ExpressionNode momentum, string v, string reason) =>
        new(VariationsDisposition.Unknown,
            $"the equation solver could not invert {p} = {VariationalAlgebra.Text(momentum)} for {v} ({reason}); give the inversion as the last argument and it is checked by substitution");

    /// <summary>Momenta p = A y′ + b with A free of the velocities: y′ = A⁻¹(p − b) by Cramer's rule.</summary>
    private static (ExpressionNode[] Velocity, string Source) Linear(ExpressionNode[] momentumOf, ExpressionNode[][] hessian, IReadOnlyList<string> momenta, string[] velocities)
    {
        foreach (var row in hessian)
            foreach (var entry in row)
                foreach (var v in velocities)
                    if (VariationalAlgebra.DecideZero(JetSpace.Partial(entry, v)).Value != true)
                        throw new VariationsStop(VariationsDisposition.Unknown,
                            "the momenta are not linear in the velocities, and a nonlinear inversion of several momenta is not attempted; give the velocities as a vector last and the inversion is checked by substitution");
        var zeros = velocities.Select(static _ => (ExpressionNode)Ex.Int(0)).ToArray();
        var offset = momentumOf.Select(pi => JetSpace.Compact(VariationalAlgebra.Substitute(pi, velocities, zeros))).ToArray();
        var right = momenta.Select((p, i) => Ex.Sub(Ex.Sym(p), offset[i])).ToArray();
        var determinant = JetSpace.Compact(EulerLagrange.Determinant(hessian));
        var result = new ExpressionNode[velocities.Length];
        for (var k = 0; k < velocities.Length; k++)
        {
            var replaced = hessian.Select((row, r) => row.Select((value, c) => c == k ? right[r] : value).ToArray()).ToArray();
            result[k] = VariationalAlgebra.Display(JetSpace.Compact(Ex.Div(EulerLagrange.Determinant(replaced), determinant)));
        }
        return (result, "Cramer's rule, since the momenta are linear in the velocities");
    }

    /// <summary>The inversion is accepted only when ∂L/∂y′ evaluated at the velocities it gives is identically the momentum.</summary>
    private static VariationsCondition Verify(ExpressionNode[] momentumOf, IReadOnlyList<string> momenta, string[] velocities, ExpressionNode[] velocity, string source)
    {
        const string name = "inversion";
        var undecided = new List<string>();
        for (var i = 0; i < momenta.Count; i++)
        {
            var residual = JetSpace.Compact(Ex.Sub(VariationalAlgebra.Substitute(momentumOf[i], velocities, velocity), Ex.Sym(momenta[i])));
            var decision = VariationalAlgebra.DecideZero(residual);
            if (decision.Value == false)
                return new(name, VariationsDisposition.Failed, decision.Status,
                    $"with the velocities from {source}, ∂L/∂{velocities[i]} − {momenta[i]} is {VariationalAlgebra.Text(residual)}, not zero, so they do not invert the momentum relation");
            if (decision.Value is null) undecided.Add(momenta[i]);
        }
        return undecided.Count == 0
            ? VariationsCondition.Exact(name, $"substituting the velocities from {source} into ∂L/∂y′ gives back every momentum identically")
            : new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"whether the velocities from {source} give back {string.Join(" and ", undecided)} could not be decided");
    }

    /// <summary>
    /// With p = ∂L/∂y′ put back into H: ∂H/∂p = y′ and ∂H/∂y = −∂L/∂y identically. The first makes ẏ = ∂H/∂p an identity and the second turns ṗ = −∂H/∂y into
    /// d/dx ∂L/∂y′ = ∂L/∂y, so the canonical equations are the Euler–Lagrange equations as a first-order system.
    /// </summary>
    internal static VariationsCondition Equivalence(ExpressionNode lagrangian, ExpressionNode hamiltonian, JetSpace space, IReadOnlyList<string> momenta, string[] velocities, ExpressionNode[] momentumOf)
    {
        const string name = "equivalence with Euler–Lagrange";
        var undecided = false;
        for (var i = 0; i < momenta.Count; i++)
        {
            var checks = new[]
            {
                (Ex.Sub(JetSpace.Partial(hamiltonian, momenta[i]), Ex.Sym(velocities[i])), $"∂H/∂{momenta[i]} − {velocities[i]}"),
                (Ex.Add(JetSpace.Partial(hamiltonian, space.Unknowns[i]), JetSpace.Partial(lagrangian, space.Unknowns[i])), $"∂H/∂{space.Unknowns[i]} + ∂L/∂{space.Unknowns[i]}"),
            };
            foreach (var (difference, label) in checks)
            {
                var back = JetSpace.Compact(VariationalAlgebra.Substitute(difference, momenta, momentumOf));
                var decision = VariationalAlgebra.DecideZero(back);
                if (decision.Value == false)
                    return new(name, VariationsDisposition.Failed, decision.Status, $"with p = ∂L/∂y′, {label} is {VariationalAlgebra.Text(back)}, not zero");
                if (decision.Value is null) undecided = true;
            }
        }
        return undecided
            ? new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "whether the canonical equations reduce to the Euler–Lagrange equations could not be decided")
            : VariationsCondition.Exact(name, "with p = ∂L/∂y′, ∂H/∂p = y′ and ∂H/∂y = −∂L/∂y identically, so the canonical equations are the Euler–Lagrange equations written as a first-order system");
    }

    /// <summary>Along solutions dH/dx = ∂H/∂x, so H is conserved exactly when it does not depend on the independent variable explicitly.</summary>
    private static VariationsCondition Energy(ExpressionNode hamiltonian, string independent)
    {
        const string name = "energy";
        var explicitly = JetSpace.Partial(hamiltonian, independent);
        var decision = VariationalAlgebra.DecideZero(explicitly);
        return decision.Value switch
        {
            true => VariationsCondition.Exact(name, $"∂H/∂{independent} = 0, so H is conserved along every solution of the canonical equations"),
            false => new(name, VariationsDisposition.Failed, decision.Status, $"∂H/∂{independent} = {VariationalAlgebra.Text(explicitly)}, so H is not conserved; along solutions dH/d{independent} equals it"),
            null => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"whether ∂H/∂{independent} = {VariationalAlgebra.Text(explicitly)} vanishes could not be decided"),
        };
    }

    /// <summary>The canonical Poisson bracket {F, G} = Σ (∂F/∂q_i ∂G/∂p_i − ∂F/∂p_i ∂G/∂q_i), with the convention {q, p} = 1.</summary>
    internal static ExpressionNode Bracket(ExpressionNode f, ExpressionNode g, IReadOnlyList<string> positions, IReadOnlyList<string> momenta)
    {
        ExpressionNode sum = Ex.Int(0);
        for (var i = 0; i < positions.Count; i++)
            sum = Ex.Add(sum, Ex.Sub(
                Ex.Mul(JetSpace.Partial(f, positions[i]), JetSpace.Partial(g, momenta[i])),
                Ex.Mul(JetSpace.Partial(f, momenta[i]), JetSpace.Partial(g, positions[i]))));
        return JetSpace.Compact(sum);
    }
}
