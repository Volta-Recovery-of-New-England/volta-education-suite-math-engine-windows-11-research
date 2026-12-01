using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Lab;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

internal static partial class VariationsOperations
{
    internal const string EulerLagrangeEquations = "euler-lagrange-equations";
    internal const string NaturalBoundary = "natural-boundary-conditions";
    internal const string NoetherConservation = "noether-conserved-quantity";
    internal const string NoetherSymmetrySearch = "noether-symmetry-search";
    internal const string IsoperimetricProblem = "isoperimetric-problem";
    internal const string HolonomicConstraints = "holonomic-constraints";
    internal const string NonholonomicConstraints = "nonholonomic-constraints";
    internal const string LegendreTransform = "legendre-transform";
    internal const string PoissonBracket = "poisson-bracket";
    internal const string FenchelConjugate = "fenchel-conjugate";
    internal const string SecondVariationTest = "second-variation";

    /// <summary>The calculus-of-variations calls.</summary>
    private static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> VariationalCalls =>
    [
        (EulerLagrangeEquations, "Euler–Lagrange or Euler–Poisson equations of a functional, with the first variation checked exactly", (e, _) => Guard(e, EulerLagrangeEquations, EvaluateEulerLagrange)),
        (NaturalBoundary, "Natural boundary and transversality conditions for declared free endpoint data, with the condition count checked", (e, _) => Guard(e, NaturalBoundary, EvaluateNaturalBoundary)),
        (NoetherConservation, "Conserved quantity of a variational symmetry by Noether's theorem, with the symmetry condition and the Noether identity checked exactly", (e, _) => Guard(e, NoetherConservation, EvaluateNoether)),
        (NoetherSymmetrySearch, "Every polynomial point symmetry of a rational Lagrangian up to a degree, by an exact linear system, with each conserved quantity", (e, _) => Guard(e, NoetherSymmetrySearch, EvaluateNoetherSearch)),
        (IsoperimetricProblem, "Extremals of a functional under an integral constraint by a constant Lagrange multiplier, with an optional candidate checked", (e, _) => Guard(e, IsoperimetricProblem, EvaluateIsoperimetric)),
        (HolonomicConstraints, "Equations of motion under constraints on positions by Lagrange multipliers, with the constraint rank and an optional candidate checked exactly", (e, _) => Guard(e, HolonomicConstraints, EvaluateHolonomic)),
        (NonholonomicConstraints, "Lagrange–d'Alembert equations under constraints linear in the velocities, with integrability and an optional candidate checked exactly", (e, _) => Guard(e, NonholonomicConstraints, EvaluateNonholonomic)),
        (LegendreTransform, "Hamiltonian and canonical equations of a regular Lagrangian by the Legendre transform, with the inversion and the equivalence with Euler–Lagrange checked exactly", (e, _) => Guard(e, LegendreTransform, EvaluateHamiltonian)),
        (PoissonBracket, "Canonical Poisson bracket of two functions of positions and momenta, with the convention {q, p} = 1", (e, _) => Guard(e, PoissonBracket, EvaluatePoissonBracket)),
        (FenchelConjugate, "Legendre–Fenchel conjugate: exact on a certified convex interval, otherwise a labelled numerical supremum over a declared interval", (e, _) => Guard(e, FenchelConjugate, EvaluateFenchel)),
        (SecondVariationTest, "Second variation along an extremal with fixed endpoints: the Legendre, Jacobi and Weierstrass conditions, separating weak and strong minima", (e, _) => Guard(e, SecondVariationTest, EvaluateSecondVariation)),
    ];

    // eulerlagrange(L, x, y, s) or eulerlagrange(L, x, vector(y, z), s); eulerlagrange(L, vector(x, t), u, s) for several independent variables.
    private static SymbolicResult EvaluateEulerLagrange(ExpressionNode expression)
    {
        if (!TryCall(expression, "eulerlagrange", EulerLagrangeEquations, 4, 4, out var call, out var failure)) return failure!;
        var lagrangian = call.Arguments[0];
        var independents = Names(call.Arguments[1], "independent variables");
        var unknowns = Names(call.Arguments[2], "unknown functions");
        var smoothness = Integer(call.Arguments[3], "smoothness of the admissible functions", 0);

        if (independents.Count > 1)
        {
            if (unknowns.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "with several independent variables, give one unknown function");
            var (field, fieldNotes) = FieldEulerLagrange.Derive(lagrangian, independents, unknowns[0], smoothness);
            var solving = VariationsCondition.Missing("solving", VariationsProviders.PartialDifferentialEquations,
                "the Euler–Lagrange equation in several independent variables is a partial differential equation; it is produced and not solved");
            return Report(EulerLagrangeEquations, EulerLagrange.Equation(VariationalAlgebra.Display(field), Ex.Int(0)), VariationsDisposition.Proven, AmpStatus.Exact, [solving], "", fieldNotes);
        }

        var system = EulerLagrange.Derive(lagrangian, new JetSpace(independents[0], unknowns), smoothness);
        var equations = system.Expressions.Select(e => EulerLagrange.Equation(VariationalAlgebra.Display(e), Ex.Int(0))).ToArray();
        var answer = equations.Length == 1 ? equations[0] : Ex.Fn("vector", equations);
        var notes = system.Notes.ToList();
        if (system.Expressions.Count == 1 && VariationalAlgebra.ClearedNumerator(VariationalAlgebra.Display(system.Expressions[0])) is { } cleared)
            notes.Insert(0, $"Where the denominator is nonzero, the equation is {ReadableMathFormatter.Format(EulerLagrange.Equation(cleared, Ex.Int(0)))}.");
        return Report(EulerLagrangeEquations, answer, VariationsDisposition.Proven, AmpStatus.Exact, system.Conditions, "", notes);
    }

    // naturalbc(L, x, y, s, endpoint(a, ...), endpoint(b, ...))
    private static SymbolicResult EvaluateNaturalBoundary(ExpressionNode expression)
    {
        if (!TryCall(expression, "naturalbc", NaturalBoundary, 6, 6, out var call, out var failure)) return failure!;
        var lagrangian = call.Arguments[0];
        var independent = Names(call.Arguments[1], "independent variable");
        var unknown = Names(call.Arguments[2], "unknown function");
        if (independent.Count != 1 || unknown.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable and one unknown function");
        var smoothness = Integer(call.Arguments[3], "smoothness of the admissible functions", 0);
        var space = new JetSpace(independent[0], unknown);
        var system = EulerLagrange.Derive(lagrangian, space, smoothness);
        if (system.LagrangianOrder == 0) throw new VariationsStop(VariationsDisposition.Refused, "the Lagrangian has no derivatives, so there is no boundary term");

        var reserved = new HashSet<string>(Ex.FreeSymbols(lagrangian), StringComparer.Ordinal) { independent[0] };
        var left = ParseEndpoint(call.Arguments[4], "left", space, reserved);
        var right = ParseEndpoint(call.Arguments[5], "right", space, reserved);
        if (left.FreeName is not null && left.FreeName == right.FreeName) throw new VariationsStop(VariationsDisposition.Refused, "give the two free endpoint positions different names");

        var set = NaturalConditions.Generate(lagrangian, space, system.LagrangianOrder, left, right);
        var lines = new List<string>(set.Notes);
        lines.AddRange(set.Conditions.Select(c => $"{Capitalize(c.Source)}: {ReadableMathFormatter.Format(c.Equation)}."));
        var triples = set.Conditions.Select(c => NaturalConditions.AsConditionTriple(c, unknown[0])).ToArray();
        if (triples.Length > 0 && triples.All(static t => t is not null))
            lines.Add($"As conditions for odecondcheck: odecondcheck({system.EquationOrder}, {string.Join(", ", triples.Select(t => ReadableMathFormatter.Format(t!)))}).");

        var answer = Ex.Fn("vector", [.. set.Conditions.Select(static c => c.Equation)]);
        if (!set.Balanced)
        {
            var how = set.Conditions.Count < set.Needed ? "underdetermined" : "overdetermined";
            return Report(NaturalBoundary, answer, VariationsDisposition.Refused, AmpStatus.Exact, system.Conditions,
                $"the conditions are {how}: {set.Conditions.Count} condition{(set.Conditions.Count == 1 ? "" : "s")} where {set.Needed} are needed", lines);
        }
        return Report(NaturalBoundary, answer, VariationsDisposition.Proven, AmpStatus.Exact, system.Conditions, "", lines);
    }

    // noether(L, x, y, xi, eta) or noether(L, x, vector(y, z), xi, vector(eta_y, eta_z)), with an optional gauge term Phi last.
    private static SymbolicResult EvaluateNoether(ExpressionNode expression)
    {
        if (!TryCall(expression, "noether", NoetherConservation, 5, 6, out var call, out var failure)) return failure!;
        var lagrangian = call.Arguments[0];
        var independent = Names(call.Arguments[1], "independent variable");
        if (independent.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable");
        var space = new JetSpace(independent[0], Names(call.Arguments[2], "unknown functions"));
        var eta = Items(call.Arguments[4]);
        if (eta.Count != space.Unknowns.Count)
            throw new VariationsStop(VariationsDisposition.Refused, $"give one component of η for each unknown: {space.Unknowns.Count} expected, {eta.Count} given");
        var xi = call.Arguments[3];
        var phi = call.Arguments.Length == 6 ? call.Arguments[5] : Ex.Int(0);
        var order = space.Order(lagrangian);
        var system = EulerLagrange.Derive(lagrangian, space, 2 * order);
        var check = Noether.Check(lagrangian, space, system.Expressions, xi, eta, phi);

        var generalized = new[] { xi, phi }.Concat(eta).Any(g => Ex.FreeSymbols(g).Any(s => space.IsJet(s, out _, out var k) && k > 0));
        var notes = new List<string> { $"Generator: {Noether.Describe(check, space)}." };
        if (generalized) notes.Add("The generator depends on derivatives, so it is a generalized symmetry; the theorem and the identity hold for it in the same form.");
        var symmetry = check.Symmetry.Value switch
        {
            true => VariationsCondition.Exact("symmetry condition", "pr X(L) + L D(ξ) − D(Φ) is identically zero"),
            false => new VariationsCondition("symmetry condition", VariationsDisposition.Failed, check.Symmetry.Status, $"pr X(L) + L D(ξ) − D(Φ) is {Noether.Text(check.SymmetryCondition)}, which is not zero"),
            null => new VariationsCondition("symmetry condition", VariationsDisposition.Unknown, AmpStatus.Formal, $"whether pr X(L) + L D(ξ) − D(Φ) = {Noether.Text(check.SymmetryCondition)} vanishes could not be decided"),
        };
        var conditions = new[] { symmetry, check.Identity };
        var answer = VariationalAlgebra.Display(check.Conserved);
        if (check.Identity.Disposition != VariationsDisposition.Proven)
            return Report(NoetherConservation, answer, VariationsDisposition.Unknown, AmpStatus.Formal, conditions, "the Noether identity was not confirmed, so the conserved quantity is not claimed", notes);
        switch (check.Symmetry.Value)
        {
            case true:
                notes.Add($"{Noether.Text(check.Conserved)} is constant along every solution of the Euler–Lagrange equations.");
                return Report(NoetherConservation, answer, VariationsDisposition.Proven, AmpStatus.Exact, conditions, "", notes);
            case false:
                notes.Add($"Along a solution, the derivative of {Noether.Text(check.Conserved)} equals the symmetry condition, so it is not conserved.");
                return Report(NoetherConservation, VariationalAlgebra.Display(check.SymmetryCondition), VariationsDisposition.Failed, check.Symmetry.Status, conditions, "", notes);
            default:
                return Report(NoetherConservation, answer, VariationsDisposition.Unknown, AmpStatus.Formal, conditions, "whether the generator is a variational symmetry could not be decided, so conservation is not claimed", notes);
        }
    }

    // noethersearch(L, x, y, d) or noethersearch(L, x, vector(y, z), d)
    private static SymbolicResult EvaluateNoetherSearch(ExpressionNode expression)
    {
        if (!TryCall(expression, "noethersearch", NoetherSymmetrySearch, 4, 4, out var call, out var failure)) return failure!;
        var lagrangian = call.Arguments[0];
        var independent = Names(call.Arguments[1], "independent variable");
        if (independent.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable");
        var space = new JetSpace(independent[0], Names(call.Arguments[2], "unknown functions"));
        var degree = Integer(call.Arguments[3], "degree of the generators", 0);
        var system = EulerLagrange.Derive(lagrangian, space, 2 * space.Order(lagrangian));
        var search = Noether.Search(lagrangian, space, system.Expressions, degree);

        var notes = new List<string>(search.Notes);
        var confirmed = new List<NoetherCheck>();
        foreach (var check in search.Symmetries)
        {
            if (check.Symmetry.Value != true || check.Identity.Disposition != VariationsDisposition.Proven)
                return Report(NoetherSymmetrySearch, Symbol("none"), VariationsDisposition.Unknown, AmpStatus.Formal, [check.Identity],
                    $"the generator {Noether.Describe(check, space)} from the linear system did not pass the independent check, so no result is claimed", notes);
            confirmed.Add(check);
            notes.Add($"{Noether.Describe(check, space)}: conserved {Noether.Text(check.Conserved)}.");
        }
        if (confirmed.Count == 0)
        {
            notes.Insert(0, "There is no variational point symmetry of this form.");
            return Report(NoetherSymmetrySearch, Ex.Fn("vector"), VariationsDisposition.Proven, AmpStatus.Exact, [], "", notes);
        }
        notes.Insert(0, $"{confirmed.Count} independent symmetr{(confirmed.Count == 1 ? "y" : "ies")}, each checked again from its generator with the Noether identity.");
        var answer = Ex.Fn("vector", [.. confirmed.Select(static c => VariationalAlgebra.Display(c.Conserved))]);
        return Report(NoetherSymmetrySearch, answer, VariationsDisposition.Proven, AmpStatus.Exact, [], "", notes);
    }

    // isoperimetric(L, G, c, x, y, s, a, b) with an optional candidate last: extremals of ∫ L subject to ∫_a^b G dx = c.
    private static SymbolicResult EvaluateIsoperimetric(ExpressionNode expression)
    {
        if (!TryCall(expression, "isoperimetric", IsoperimetricProblem, 8, 9, out var call, out var failure)) return failure!;
        var (lagrangian, constraint, value) = (call.Arguments[0], call.Arguments[1], call.Arguments[2]);
        var independent = Names(call.Arguments[3], "independent variable");
        var unknown = Names(call.Arguments[4], "unknown function");
        if (independent.Count != 1 || unknown.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable and one unknown function");
        var smoothness = Integer(call.Arguments[5], "smoothness of the admissible functions", 0);
        var (a, b) = (call.Arguments[6], call.Arguments[7]);
        if (new[] { lagrangian, constraint, value, a, b }.Any(n => Ex.FreeSymbols(n).Any(static s => s.StartsWith("lambda", StringComparison.Ordinal))))
            throw new VariationsStop(VariationsDisposition.Refused, "the names starting with lambda are kept for the multiplier; rename the symbol in the problem");
        var space = new JetSpace(independent[0], unknown);
        if (space.Order(constraint) == 0 && space.Order(lagrangian) == 0)
            throw new VariationsStop(VariationsDisposition.Refused, "neither functional has derivatives, so the problem is pointwise and not variational");
        var (system, _) = Constraints.Isoperimetric(lagrangian, constraint, space, smoothness);
        var integral = EulerLagrange.Equation(Ex.Fn("integral", constraint, Ex.Sym(independent[0]), a, b), value);
        var equation = EulerLagrange.Equation(VariationalAlgebra.Display(system.Expressions[0]), Ex.Int(0));
        var notes = new List<string>
        {
            $"By the multiplier rule, an extremal that is not an extremal of ∫ G satisfies the Euler–Lagrange equation of L + λ G for a constant λ. The equation has order {system.EquationOrder}, so its {system.EquationOrder} constants and λ are fixed by {system.EquationOrder} boundary conditions and the constraint.",
        };
        if (call.Arguments.Length == 8)
            return Report(IsoperimetricProblem, Ex.Fn("vector", equation, integral), VariationsDisposition.Proven, AmpStatus.Exact, system.Conditions, "", notes);

        var candidate = call.Arguments[8];
        var check = Constraints.IsoperimetricCandidate(lagrangian, constraint, space, candidate);
        var multiplier = new VariationsCondition("multiplier", check.Disposition, AmpStatus.Exact, check.Detail);
        var constraintValue = IntegralValue(constraint, space, candidate, a, b, value);
        var conditions = new[] { multiplier, constraintValue };
        var answer = check.Multipliers.Count == 1 ? EulerLagrange.Equation(Ex.Sym("lambda"), check.Multipliers[0]) : Symbol("none");
        if (check.Disposition == VariationsDisposition.Failed || constraintValue.Disposition == VariationsDisposition.Failed)
            return Report(IsoperimetricProblem, answer, VariationsDisposition.Failed, check.Disposition == VariationsDisposition.Failed ? AmpStatus.Exact : constraintValue.Status, conditions, "", notes);
        if (check.Disposition != VariationsDisposition.Proven)
            return Report(IsoperimetricProblem, answer, VariationsDisposition.Unknown, AmpStatus.Formal, conditions, check.Detail, notes);
        if (constraintValue.Disposition != VariationsDisposition.Proven)
        {
            var detail = constraintValue.Status == AmpStatus.Numerical
                ? "the candidate is an extremal for the multiplier shown, and its constraint integral agrees with the required value numerically, but that agreement is not a proof"
                : "the candidate is an extremal for the multiplier shown, but whether it meets the constraint value was not checked";
            return Report(IsoperimetricProblem, answer, VariationsDisposition.Unverified, AmpStatus.Formal, conditions, detail, notes);
        }
        // Both conditions are proven; the result is only as strong as the weaker of the two.
        return Report(IsoperimetricProblem, answer, VariationsDisposition.Proven, AmpStatusRules.Weakest(multiplier.Status, constraintValue.Status), conditions, "", notes);
    }

    /// <summary>
    /// ∫_a^b G dx along the candidate, compared with c. When the fundamental theorem gives the integral exactly, of G or of G with its square roots
    /// reduced where that is shown to be an identity on the range, an exact comparison proves or refutes the constraint. Otherwise composite Simpson's rule is run: a clear mismatch shows the constraint fails, but agreement within its
    /// tolerance is only numerical evidence, so it is reported as not verified and never as proven.
    /// </summary>
    private static VariationsCondition IntegralValue(ExpressionNode constraint, JetSpace space, ExpressionNode candidate, ExpressionNode a, ExpressionNode b, ExpressionNode value)
    {
        const string name = "constraint value";
        var along = space.AlongCurve(constraint, new Dictionary<string, ExpressionNode> { [space.Unknowns[0]] = candidate });
        var exact = ExactIntegral(along, space.Independent, a, b);
        var reduction = "";
        if (exact is null && ReducedIntegrand(along, space.Independent, a, b) is { } reduced && ExactIntegral(reduced, space.Independent, a, b) is { } fromReduced)
        {
            exact = fromReduced;
            reduction = $"along the candidate G reduces to {ReadableMathFormatter.Format(reduced)}, which holds because every radicand in G is positive on the range by a Sturm sequence, and ";
        }
        if (exact is not null)
        {
            var decision = VariationalAlgebra.DecideEqual(exact, value);
            var shownExact = ReadableMathFormatter.Format(exact);
            if (decision.Value == true)
                return new(name, VariationsDisposition.Proven, decision.Status, $"{reduction}the fundamental theorem gives ∫ G = {shownExact}, which equals the required value");
            // With free parameters, "not identically equal" does not refute the constraint for particular parameter values.
            if (decision.Value == false && Ex.FreeSymbols(Ex.Sub(exact, value)).Count == 0)
            {
                var decimalForm = LabEngineBridge.Evaluate(exact) is { } approximate ? $" ≈ {approximate.ToString("G10", System.Globalization.CultureInfo.InvariantCulture)}" : "";
                return new(name, VariationsDisposition.Failed, decision.Status, $"{reduction}the fundamental theorem gives ∫ G = {shownExact}{decimalForm}, not the required {ReadableMathFormatter.Format(value)}");
            }
        }
        var (left, right, target) = (LabEngineBridge.Evaluate(a), LabEngineBridge.Evaluate(b), LabEngineBridge.Evaluate(value));
        if (left is not { } x0 || right is not { } x1 || target is not { } c)
            return new(name, VariationsDisposition.Unverified, AmpStatus.Formal, "the limits and the constraint value must be numbers for the numerical check");
        const int panels = 2000;
        var h = (x1 - x0) / panels;
        var sum = 0.0;
        for (var i = 0; i <= panels; i++)
        {
            var weight = i == 0 || i == panels ? 1 : i % 2 == 1 ? 4 : 2;
            if (LabEngineBridge.Evaluate(along, new Dictionary<string, double> { [space.Independent] = x0 + i * h }) is not { } g)
                return new(name, VariationsDisposition.Unverified, AmpStatus.Formal, "the constraint integrand could not be evaluated along the candidate at every sample point");
            sum += weight * g;
        }
        var integral = sum * h / 3;
        var tolerance = 1e-7 * Math.Max(1, Math.Abs(c));
        var shown = integral.ToString("G10", System.Globalization.CultureInfo.InvariantCulture);
        return Math.Abs(integral - c) <= tolerance
            ? new(name, VariationsDisposition.Unverified, AmpStatus.Numerical, $"Simpson's rule with {panels} panels gives ∫ G = {shown}, which agrees with the required value to within {tolerance.ToString("G3", System.Globalization.CultureInfo.InvariantCulture)}; that is numerical evidence, not a proof")
            : new(name, VariationsDisposition.Failed, AmpStatus.Numerical, $"Simpson's rule with {panels} panels gives ∫ G = {shown}, not the required {ReadableMathFormatter.Format(value)}");
    }

    /// <summary>
    /// G with its square roots reduced, as √(1 + x²/(1 − x²)) becomes 1/√(1 − x²), when the limits are rational and every radicand used or left is a
    /// rational function of x proved positive on the closed range by a Sturm sequence. Positive radicands make the reduction an identity on the range, so an exact
    /// integral of the reduced form is an exact integral of G. Null when there is nothing to reduce or positivity is not proved.
    /// </summary>
    private static ExpressionNode? ReducedIntegrand(ExpressionNode integrand, string variable, ExpressionNode a, ExpressionNode b)
    {
        if (!Ex.TryRational(a, out var low) || !Ex.TryRational(b, out var high)) return null;
        if (high < low) (low, high) = (high, low);
        var range = new Optimization.Convex.VariableRange(variable, low, true, high, true);
        if (VariationalAlgebra.ReduceRadicals(integrand, Positive) is not { } reduction) return null;
        return reduction.Radicands.All(Positive) ? reduction.Reduced : null;

        // n/d > 0 exactly where n·d > 0, and n·d > 0 on the closed range also keeps d away from zero there.
        bool Positive(ExpressionNode radicand) =>
            RationalFunctionParser.TryParse(radicand, variable, out var numerator, out var denominator)
            && Optimization.Convex.SignProver.Univariate(numerator.Mul(denominator), range, strict: true).Holds == true;
    }

    /// <summary>The integral by the fundamental theorem with every hypothesis verified, or null; a sampled antiderivative check does not count.</summary>
    private static ExpressionNode? ExactIntegral(ExpressionNode integrand, string variable, ExpressionNode lower, ExpressionNode upper)
    {
        try
        {
            var result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(integrand, variable, lower, upper));
            return result.IsProven ? result.ExactValue : null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    // holonomic(L, t, vector(q), vector(g), s) with an optional vector of candidate functions last.
    private static SymbolicResult EvaluateHolonomic(ExpressionNode expression) => EvaluateConstrained(expression, "holonomic", HolonomicConstraints, Constraints.Holonomic);

    // nonholonomic(L, t, vector(q), vector(c), s) with an optional vector of candidate functions last.
    private static SymbolicResult EvaluateNonholonomic(ExpressionNode expression) => EvaluateConstrained(expression, "nonholonomic", NonholonomicConstraints, Constraints.Nonholonomic);

    private static SymbolicResult EvaluateConstrained(ExpressionNode expression, string name, string operation, Func<ExpressionNode, JetSpace, IReadOnlyList<ExpressionNode>, int, ConstrainedSystem> build)
    {
        if (!TryCall(expression, name, operation, 5, 6, out var call, out var failure)) return failure!;
        var independent = Names(call.Arguments[1], "independent variable");
        if (independent.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable");
        var space = new JetSpace(independent[0], Names(call.Arguments[2], "unknown functions"));
        var smoothness = Integer(call.Arguments[4], "smoothness of the admissible functions", 0);
        var system = build(call.Arguments[0], space, Items(call.Arguments[3]), smoothness);
        if (call.Arguments.Length == 5)
            return Report(operation, Ex.Fn("vector", [.. system.Equations]), VariationsDisposition.Proven, AmpStatus.Exact, system.Conditions, "", system.Notes);

        var check = Constraints.Candidate(system, space, Items(call.Arguments[5]));
        var conditions = new List<VariationsCondition>(system.Conditions) { new("candidate", check.Disposition, AmpStatus.Exact, check.Detail) };
        var answer = check.Multipliers.Count == 0 ? Symbol("none")
            : Ex.Fn("vector", [.. system.Multipliers.Select((m, k) => EulerLagrange.Equation(Ex.Sym(m), check.Multipliers[k]))]);
        return check.Disposition switch
        {
            VariationsDisposition.Proven or VariationsDisposition.Failed => Report(operation, answer, check.Disposition, AmpStatus.Exact, conditions, "", system.Notes),
            _ => Report(operation, answer, VariationsDisposition.Unknown, AmpStatus.Formal, conditions, check.Detail, system.Notes),
        };
    }

    /// <summary>
    /// endpoint(position, d0, ..., d(k−1)): the position is a value or free(name); each datum is a value, free, or oncurve(φ) for y on the curve y = φ(x).
    /// </summary>
    private static Endpoint ParseEndpoint(ExpressionNode node, string side, JetSpace space, HashSet<string> reserved)
    {
        if (node is not FunctionExpression { Name: "endpoint" } call || call.Arguments.Length < 2)
            throw new VariationsStop(VariationsDisposition.Refused, $"write the {side} endpoint as endpoint(position, value of y, value of y1, ...), with free for an unprescribed datum");
        string? freeName = null;
        var position = call.Arguments[0];
        if (position is SymbolExpression { Name: "free" })
            throw new VariationsStop(VariationsDisposition.Refused, $"name the free {side} endpoint position, as free(b)");
        if (position is FunctionExpression { Name: "free" } named)
        {
            if (named.Arguments is not [SymbolExpression { Name: var name }])
                throw new VariationsStop(VariationsDisposition.Refused, $"name the free {side} endpoint position with a single symbol, as free(b)");
            if (reserved.Contains(name) || space.IsJet(name, out _, out _))
                throw new VariationsStop(VariationsDisposition.Refused, $"the free position name {name} is already used in the problem; choose another");
            freeName = name;
        }

        var data = new List<EndpointDatum>();
        for (var m = 1; m < call.Arguments.Length; m++)
        {
            var datum = call.Arguments[m];
            if (datum is SymbolExpression { Name: "free" }) data.Add(new(DatumKind.Free, null));
            else if (datum is FunctionExpression { Name: "oncurve", Arguments: [var curve] })
            {
                if (m != 1) throw new VariationsStop(VariationsDisposition.Refused, "only the value of y can lie on a curve, so oncurve(φ) belongs in the first datum");
                if (freeName is null)
                    throw new VariationsStop(VariationsDisposition.Refused,
                        $"the {side} endpoint has a fixed position and a value on a curve, which matches two cases: a fixed endpoint with y equal to φ there, written endpoint({ReadableMathFormatter.Format(position)}, φ({ReadableMathFormatter.Format(position)})), or an endpoint free to move along y = φ, written endpoint(free(b), oncurve(φ))");
                data.Add(new(DatumKind.OnCurve, curve));
            }
            else data.Add(new(DatumKind.Prescribed, datum));
        }
        return new(position, freeName, data);
    }
}
