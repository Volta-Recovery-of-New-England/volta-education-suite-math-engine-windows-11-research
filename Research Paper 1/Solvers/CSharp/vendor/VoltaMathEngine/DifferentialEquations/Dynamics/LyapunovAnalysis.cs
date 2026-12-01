using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>The strongest stability statement a supplied Lyapunov function proves for an equilibrium.</summary>
internal enum LyapunovVerdict { None, Stable, LocallyAsymptoticallyStable, GloballyAsymptoticallyStable }

/// <summary>The names of the conditions a Lyapunov or LaSalle check reports, so callers and tests can find each one.</summary>
internal static class LyapunovConditions
{
    internal const string Equilibrium = "equilibrium";
    internal const string WholeSpace = "region is the whole state space";
    internal const string PositiveDefinite = "candidate positive definite";
    internal const string DerivativeNonPositive = "derivative nonpositive";
    internal const string DerivativeNegativeDefinite = "derivative negative off the equilibrium";
    internal const string RadiallyUnbounded = "candidate radially unbounded";
    internal const string LevelPositive = "level positive";
    internal const string SublevelCompact = "sublevel set compact";
    internal const string SublevelInvariant = "sublevel set positively invariant";
    internal const string LargestInvariantSet = "largest invariant set";
    internal const string LinearizationCandidate = "linearization candidate";
    internal const string LinearizedDecay = "derivative quadratic part negative definite";
    internal const string SumOfSquaresCandidate = "sum-of-squares candidate";
}

/// <summary>
/// The result of checking a supplied Lyapunov candidate. <see cref="Derivative"/> is the orbital derivative in the caller's coordinates;
/// <see cref="TranslatedCandidate"/> and <see cref="TranslatedDerivative"/> are the same functions after the equilibrium is moved to the origin,
/// which is where every sign condition is decided.
/// </summary>
internal sealed record LyapunovCheck(
    ImmutableArray<Rational> Equilibrium,
    SparsePolynomial? Candidate,
    SparsePolynomial? Derivative,
    SparsePolynomial? TranslatedCandidate,
    SparsePolynomial? TranslatedDerivative,
    DefinitenessDecision? Definiteness,
    ImmutableArray<DynamicsCondition> Conditions,
    LyapunovVerdict Verdict)
{
    internal DynamicsCondition? Condition(string name) => Conditions.FirstOrDefault(c => c.Name == name);
}

/// <summary>What LaSalle's argument established about the largest invariant set M inside {V̇ = 0} within the sublevel set.</summary>
internal enum LaSalleInvariantSet
{
    /// <summary>M was not determined.</summary>
    Undetermined,
    /// <summary>M is the finite list of equilibria in <see cref="LaSalleCheck.Equilibria"/>.</summary>
    Equilibria,
    /// <summary>V̇ vanishes identically, so the whole sublevel set is invariant and M is all of it.</summary>
    WholeSublevelSet,
}

/// <summary>
/// The result of LaSalle's invariance argument on Ω = {V ≤ level}. <see cref="Equilibria"/> are in the caller's coordinates.
/// <see cref="Chain"/> holds g₀ = V̇ and its successive orbital derivatives in the translated coordinates, as far as they were built.
/// </summary>
internal sealed record LaSalleCheck(
    Rational Level,
    ImmutableArray<DynamicsCondition> Conditions,
    DynamicsDisposition Disposition,
    LaSalleInvariantSet InvariantSet,
    ImmutableArray<ImmutableArray<Rational>> Equilibria,
    ImmutableArray<SparsePolynomial> Chain,
    bool AsymptoticallyStable,
    string Detail)
{
    internal DynamicsCondition? Condition(string name) => Conditions.FirstOrDefault(c => c.Name == name);
}

/// <summary>
/// The outcome of a constructive route that builds a Lyapunov candidate. <see cref="Gram"/> is the matrix P of a quadratic candidate (x − x*)ᵀP(x − x*),
/// <see cref="Check"/> is the ordinary check of that candidate, and <see cref="LocalDecay"/> records the separate argument from the linearization.
/// <see cref="Verdict"/> is the strongest statement either establishes. No candidate is built when the route fails or its provider is missing.
/// </summary>
internal sealed record LyapunovConstruction(
    SparsePolynomial? Candidate,
    ExactMatrix? Linearization,
    DynamicsCondition Condition,
    ExactMatrix? Gram = null,
    LyapunovCheck? Check = null,
    DynamicsCondition? LocalDecay = null,
    LyapunovVerdict Verdict = LyapunovVerdict.None);

/// <summary>
/// Checks a caller-supplied polynomial Lyapunov function for an equilibrium of an autonomous polynomial system x′ = F(x), and runs LaSalle's
/// invariance argument on a sublevel set.
/// <para>
/// The equilibrium is moved to the origin before anything is decided, so the sign declarations of the region's state variables apply to the
/// translated coordinates x − x*. Parameters keep the signs the region declares for them (for example a damping coefficient declared positive).
/// </para>
/// <para>
/// A sign-declared region is an orthant-type set, and such a set is a neighbourhood of the origin only when it leaves every state variable
/// unrestricted. Lyapunov's theorems need the conditions on a neighbourhood of the equilibrium, so every stability verdict requires the region
/// to be the whole state space; a restricted region still has its conditions decided and reported, but it yields no verdict. Global asymptotic
/// stability additionally needs the candidate to be radially unbounded and the derivative negative off the equilibrium on that whole space.
/// </para>
/// <para>
/// Every sign is decided by <see cref="ExactSign"/>; nothing is sampled. Conditions decided by the exact routes carry <see cref="AmpStatus.Exact"/>.
/// Conditions proven by a sum-of-squares certificate carry <see cref="AmpStatus.Certified"/>: a semidefinite program only suggests the certificate,
/// which counts only after it is rounded to rationals and checked in exact arithmetic. Strict claims need a strict margin in that certificate:
/// V − Σ εᵢₖ·xᵢ^(2k) a sum of squares with some εᵢₖ &gt; 0 for every state variable proves V positive definite and radially unbounded, and the
/// same for −V̇ proves V̇ &lt; 0 off the equilibrium. A certificate for −V̇ with no margin proves only V̇ ≤ 0, which gives at most stability.
/// Certificates are sought only on the whole state space with no sign-declared parameter, because a certificate for a restricted region would need
/// Putinar or S-procedure multipliers, which are not implemented. An undecided condition is reported as unknown with the reason, and any verdict
/// that depends on it is withheld.
/// </para>
/// </summary>
internal static partial class LyapunovAnalysis
{
    /// <summary>How many successive orbital derivatives LaSalle's argument builds before it stops.</summary>
    internal const int DefaultChainCap = 6;

    /// <summary>
    /// Checks a candidate given as text. Polynomial candidates and fields go through the exact polynomial check. When the candidate or a field
    /// component is not polynomial, the conditions are decided locally by certified interval enclosures (<see cref="CheckByEnclosure"/>).
    /// </summary>
    internal static LyapunovCheck Check(IReadOnlyList<string> variables, IReadOnlyList<string> components, IReadOnlyList<Rational> equilibrium, string candidate, SignDomain region)
    {
        ArgumentNullException.ThrowIfNull(variables);
        ArgumentNullException.ThrowIfNull(components);
        ArgumentNullException.ThrowIfNull(candidate);
        if (!PolynomialVectorField.TryParsePolynomial(candidate, out var v) || !PolynomialVectorField.TryParse(variables, components, out var field, out _))
            return CheckByEnclosure(variables, components, equilibrium, candidate, region);
        return Check(field!, equilibrium, v, region);
    }

    /// <summary>Checks a polynomial candidate <paramref name="candidate"/> for the equilibrium <paramref name="equilibrium"/> on <paramref name="region"/>.</summary>
    internal static LyapunovCheck Check(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, SparsePolynomial candidate, SignDomain region)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(equilibrium);
        ArgumentNullException.ThrowIfNull(candidate);
        ArgumentNullException.ThrowIfNull(region);
        if (equilibrium.Count != field.Dimension) throw new ArgumentException("The equilibrium needs one coordinate per state variable.", nameof(equilibrium));

        var state = field.Variables;
        var derivative = field.LieDerivative(candidate);
        var translatedField = field.TranslatedTo(equilibrium);
        var vt = field.Shift(candidate, equilibrium);
        var vdot = translatedField.LieDerivative(vt);
        var conditions = new List<DynamicsCondition>();

        var equilibriumCondition = EquilibriumCondition(translatedField);
        conditions.Add(equilibriumCondition);
        if (!equilibriumCondition.IsProven)
            return new([.. equilibrium], candidate, derivative, vt, vdot, null, [.. conditions], LyapunovVerdict.None);

        var whole = region.IsUnrestricted(state)
            ? Proven(LyapunovConditions.WholeSpace, "sign declarations", "no state variable carries a sign restriction, so the region is all of the state space and a neighbourhood of the equilibrium")
            : new DynamicsCondition(LyapunovConditions.WholeSpace, DynamicsDisposition.Failed, AmpStatus.Exact, "sign declarations",
                $"the region restricts a state variable ({region}); an orthant-type region is not a neighbourhood of the equilibrium, so no stability verdict follows from it");
        conditions.Add(whole);

        var definiteness = ExactSign.PositiveDefinite(vt, state, region);
        var positive = PositivityCondition(definiteness);
        conditions.Add(positive);

        var negativeDefinite = NegativeDefiniteCondition(vdot, state, region);
        var nonPositive = NonPositiveCondition(vdot, region, negativeDefinite);
        conditions.Add(nonPositive);
        conditions.Add(negativeDefinite);

        var radial = definiteness.PositiveOffOrigin == true && definiteness.RadiallyUnbounded
            ? Proven(LyapunovConditions.RadiallyUnbounded, definiteness.Route, "the candidate tends to infinity in every direction of the state space", definiteness.Status)
            : new DynamicsCondition(LyapunovConditions.RadiallyUnbounded, DynamicsDisposition.Unknown, AmpStatus.Formal, definiteness.Route,
                "no route established that the candidate is radially unbounded on the whole state space");
        conditions.Add(radial);

        var prerequisites = Holds(equilibriumCondition) && Holds(whole) && Holds(positive);
        var verdict = LyapunovVerdict.None;
        if (prerequisites && Holds(negativeDefinite) && Holds(radial)) verdict = LyapunovVerdict.GloballyAsymptoticallyStable;
        else if (prerequisites && Holds(negativeDefinite)) verdict = LyapunovVerdict.LocallyAsymptoticallyStable;
        else if (prerequisites && Holds(nonPositive)) verdict = LyapunovVerdict.Stable;
        return new([.. equilibrium], candidate, derivative, vt, vdot, definiteness, [.. conditions], verdict);
    }

    /// <summary>
    /// LaSalle's invariance argument on Ω = {V ≤ <paramref name="level"/>}. Ω is compact only when the candidate is positive definite and radially
    /// unbounded on the whole state space, and positively invariant only when V̇ ≤ 0 is proven there; otherwise the argument is not issued.
    /// The set E = {V̇ = 0} is cut down by successive orbital derivatives g₀ = V̇, g_{k+1} = L_F g_k: every trajectory that stays in E keeps every
    /// g_k at zero, so the largest invariant set M lies in {g₀ = … = g_k = 0} for each k. After each step the polynomial system is handed to the
    /// exact system solver; when its real solution set is finite, proven complete, and made of equilibria, M is exactly those equilibria inside Ω.
    /// Before the hand-off two exact reductions are applied to copies of the equations (the chain itself is never altered): a factor that is a
    /// monomial in strictly signed parameters is removed, since it never vanishes on the region; and an equation that has become a pure power of
    /// one state variable forces that variable to zero, which is then substituted into the other equations.
    /// </summary>
    internal static LaSalleCheck LaSalle(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, SparsePolynomial candidate, SignDomain region, Rational level,
        int chainCap = DefaultChainCap)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(chainCap, 1);
        var check = Check(field, equilibrium, candidate, region);
        var conditions = new List<DynamicsCondition>();
        void Add(string name) { if (check.Condition(name) is { } c) conditions.Add(c); }
        Add(LyapunovConditions.Equilibrium);
        Add(LyapunovConditions.WholeSpace);
        Add(LyapunovConditions.PositiveDefinite);

        conditions.Add(level.Numerator.Sign > 0
            ? Proven(LyapunovConditions.LevelPositive, "exact comparison", $"the level {Describe(level)} is positive")
            : new DynamicsCondition(LyapunovConditions.LevelPositive, DynamicsDisposition.Refused, AmpStatus.Exact, "exact comparison",
                $"the level {Describe(level)} is not positive, so the sublevel set is not a neighbourhood of the equilibrium"));

        var definiteness = check.Definiteness;
        conditions.Add(definiteness is { PositiveOffOrigin: true, RadiallyUnbounded: true } && region.IsUnrestricted(field.Variables)
            ? Proven(LyapunovConditions.SublevelCompact, definiteness.Route,
                "the candidate is positive definite and radially unbounded on the whole state space, so every sublevel set is compact", definiteness.Status)
            : new DynamicsCondition(LyapunovConditions.SublevelCompact, DynamicsDisposition.Unknown, AmpStatus.Formal, definiteness?.Route ?? "not reached",
                "no route established that the candidate is radially unbounded on the whole state space, so the sublevel set is not known to be compact"));

        if (check.Condition(LyapunovConditions.DerivativeNonPositive) is { } nonPositive)
            conditions.Add(nonPositive with
            {
                Name = LyapunovConditions.SublevelInvariant,
                Detail = nonPositive.IsProven ? $"V̇ ≤ 0 on the whole state space, which contains the sublevel set ({nonPositive.Detail})" : nonPositive.Detail,
            });

        var chain = new List<SparsePolynomial>();
        var blocking = conditions.FirstOrDefault(static c => !Holds(c));
        if (blocking is not null || check.TranslatedDerivative is not { } g0)
        {
            var reason = blocking is null ? "the orbital derivative was not formed" : $"the condition '{blocking.Name}' does not hold: {blocking.Detail}";
            var disposition = blocking?.Disposition switch
            {
                DynamicsDisposition.Failed => DynamicsDisposition.Failed,
                DynamicsDisposition.Refused => DynamicsDisposition.Refused,
                DynamicsDisposition.ProviderMissing => DynamicsDisposition.ProviderMissing,
                _ => DynamicsDisposition.Unknown,
            };
            return new(level, [.. conditions], disposition, LaSalleInvariantSet.Undetermined, [], [], false, "LaSalle's argument is not issued: " + reason);
        }

        var translatedField = field.TranslatedTo(equilibrium);
        var vt = check.TranslatedCandidate!;
        chain.Add(g0);
        if (g0.IsZero)
        {
            conditions.Add(Proven(LyapunovConditions.LargestInvariantSet, "identically zero",
                "V̇ vanishes identically, so V is conserved, every trajectory stays on its level set, and M is the whole sublevel set"));
            return new(level, [.. conditions], DynamicsDisposition.Proven, LaSalleInvariantSet.WholeSublevelSet, [], [.. chain], false,
                "M is the whole sublevel set, so LaSalle's argument gives no convergence to the equilibrium");
        }

        if (check.Condition(LyapunovConditions.DerivativeNegativeDefinite) is { } strict && Holds(strict))
        {
            // V̇ < 0 off the equilibrium means E = {V̇ = 0} is the equilibrium alone, so no system needs solving.
            conditions.Add(Proven(LyapunovConditions.LargestInvariantSet, strict.Route,
                $"V̇ is negative off the equilibrium, so E = {{V̇ = 0}} and M are the equilibrium {DescribePoint(equilibrium)} alone", strict.Status));
            return new(level, [.. conditions], DynamicsDisposition.Proven, LaSalleInvariantSet.Equilibria, [[.. equilibrium]], [.. chain], true,
                "M is the equilibrium alone, so every trajectory starting in the sublevel set converges to it and the equilibrium is asymptotically stable");
        }

        var lastIncomplete = (string?)null;
        for (var k = 0; k < chainCap; k++)
        {
            if (k > 0) chain.Add(translatedField.LieDerivative(chain[k - 1]));
            var outcome = SolveChain(chain, translatedField, region);
            if (outcome.Incomplete is { } incomplete) { lastIncomplete = incomplete; continue; }
            lastIncomplete = null;
            if (outcome.Points is not { } points) continue;
            if (!points.Any(static p => p.All(static c => c == Rational.Zero)))
            {
                conditions.Add(new(LyapunovConditions.LargestInvariantSet, DynamicsDisposition.Unknown, AmpStatus.Formal, "polynomial system solver",
                    "the solver's solution set omits the equilibrium, which always lies in E; the result is not trusted"));
                return new(level, [.. conditions], DynamicsDisposition.Unknown, LaSalleInvariantSet.Undetermined, [], [.. chain], false, "the invariant set could not be determined");
            }
            if (!points.All(p => IsEquilibrium(translatedField, p))) continue;

            var inside = new List<ImmutableArray<Rational>>();
            foreach (var point in points)
            {
                var membership = InsideSublevel(vt, translatedField.Point(point), level, region);
                if (membership is null)
                {
                    conditions.Add(new(LyapunovConditions.LargestInvariantSet, DynamicsDisposition.Unknown, AmpStatus.Formal, ExactSign.ExactRoutes,
                        $"whether the equilibrium {DescribePoint(Restore(point, equilibrium))} lies in the sublevel set could not be decided"));
                    return new(level, [.. conditions], DynamicsDisposition.Unknown, LaSalleInvariantSet.Undetermined, [], [.. chain], false, "the invariant set could not be determined");
                }
                if (membership.Value) inside.Add(Restore(point, equilibrium));
            }
            var onlyEquilibrium = inside.Count == 1 && inside[0].SequenceEqual(equilibrium);
            var listed = string.Join(", ", inside.Select(static p => DescribePoint(p)));
            conditions.Add(Proven(LyapunovConditions.LargestInvariantSet, "polynomial system solver",
                $"after {k + 1} orbital derivative(s) the common zeros of the chain are finitely many equilibria, proven complete; inside the sublevel set M = {{{listed}}}"));
            return new(level, [.. conditions], DynamicsDisposition.Proven, LaSalleInvariantSet.Equilibria, [.. inside], [.. chain], onlyEquilibrium,
                onlyEquilibrium
                    ? "M is the equilibrium alone, so every trajectory starting in the sublevel set converges to it and the equilibrium is asymptotically stable"
                    : "M contains more than the equilibrium, so asymptotic stability of the equilibrium is not claimed");
        }

        var limited = lastIncomplete is null;
        conditions.Add(new(LyapunovConditions.LargestInvariantSet, limited ? DynamicsDisposition.ResourceLimited : DynamicsDisposition.Unknown, AmpStatus.Formal,
            "polynomial system solver",
            limited
                ? $"the common zeros of the first {chainCap} orbital derivatives did not reduce to finitely many equilibria"
                : $"the last solver attempt was incomplete: {lastIncomplete}"));
        return new(level, [.. conditions], limited ? DynamicsDisposition.ResourceLimited : DynamicsDisposition.Unknown, LaSalleInvariantSet.Undetermined, [], [.. chain], false,
            "the invariant set could not be determined");
    }

    /// <summary>
    /// The quadratic candidate from the linearization: V = (x − x*)ᵀP(x − x*) with P the exact solution of AᵀP + PA = −Q, A the Jacobian at the
    /// equilibrium and Q symmetric positive definite (the identity by default). By Lyapunov's matrix theorem A is Hurwitz exactly when that P exists
    /// and is positive definite, so a singular equation or an indefinite P proves only that A is not Hurwitz, and no candidate is returned. When P is
    /// positive definite the candidate goes through <see cref="Check(PolynomialVectorField, IReadOnlyList{Rational}, SparsePolynomial, SignDomain)"/>
    /// as any supplied candidate would; separately, the translated derivative is verified to have no terms below degree 2 and quadratic part exactly
    /// −xᵀQx, which is negative definite, so V̇ is negative near the equilibrium and the equilibrium is locally asymptotically stable.
    /// </summary>
    internal static LyapunovConstruction LinearizationCandidate(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, ExactMatrix? q = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(equilibrium);
        if (equilibrium.Count != field.Dimension) throw new ArgumentException("The equilibrium needs one coordinate per state variable.", nameof(equilibrium));
        const string route = ExactMatrixEquations.LyapunovMethod;
        const string name = LyapunovConditions.LinearizationCandidate;
        var jacobian = field.JacobianAt(equilibrium);
        if (jacobian is null)
            return new(null, null, new(name, DynamicsDisposition.Refused, AmpStatus.Exact, route,
                $"the Jacobian at the equilibrium has free parameters ({string.Join(", ", field.Parameters)}); substitute rational values first"));
        if (field.EvaluateAt(equilibrium) is not { } value || value.Any(static v => v != Rational.Zero))
            return new(null, jacobian, new(name, DynamicsDisposition.Refused, AmpStatus.Exact, route, "the point is not an equilibrium: F does not vanish there"));
        q ??= ExactMatrix.Identity(field.Dimension);
        if (q.Rows != field.Dimension || q.Columns != field.Dimension || ExactDecompositions.Ldl(q) is null)
            return new(null, jacobian, new(name, DynamicsDisposition.Refused, AmpStatus.Exact, route,
                $"Q must be a symmetric positive definite {field.Dimension} x {field.Dimension} matrix"));

        var solved = ExactMatrixEquations.ContinuousLyapunov(jacobian, q);
        if (solved.Status == LinearStatus.ResourceLimit)
            return new(null, jacobian, new(name, DynamicsDisposition.ResourceLimited, AmpStatus.Exact, route, solved.Diagnostic ?? "size limit"));
        if (solved.Status == LinearStatus.Singular)
            return new(null, jacobian, new(name, DynamicsDisposition.Failed, AmpStatus.Exact, route,
                "AᵀP + PA = −Q has no unique solution, because two eigenvalues of A sum to zero; one of them has nonnegative real part, so A is not Hurwitz " +
                $"and the linearization gives no quadratic Lyapunov function ({solved.Diagnostic})"));
        if (!solved.IsOk || solved.Value is not { } p)
            return new(null, jacobian, new(name, DynamicsDisposition.Unknown, AmpStatus.Exact, route, solved.Diagnostic ?? "the matrix equation was not solved"));
        if (ExactDecompositions.Ldl(p) is null)
            return new(null, jacobian, new(name, DynamicsDisposition.Failed, AmpStatus.Exact, route,
                $"the unique solution P = {p} is not positive definite, so A is not Hurwitz and the linearization gives no quadratic Lyapunov function"), p);

        var negated = equilibrium.Select(static c => -c).ToArray();
        var candidate = field.Shift(QuadraticForm(p, field.Variables), negated);
        var check = Check(field, equilibrium, candidate, SignDomain.Everywhere);
        var condition = new DynamicsCondition(name, DynamicsDisposition.Proven, AmpStatus.Exact, route,
            $"P = {p} solves AᵀP + PA = −Q exactly and is positive definite (exact LDLᵀ with positive pivots)");

        const string decayRoute = "quadratic part of the translated derivative";
        DynamicsCondition decay;
        if (check.TranslatedDerivative is { } derivative)
        {
            var hasLowTerms = derivative.Terms.Keys.Any(static k => k.Exponents.Values.Sum() < 2);
            var quadratic = SparsePolynomial.Zero;
            foreach (var (monomial, coefficient) in derivative.Terms)
                if (monomial.Exponents.Values.Sum() == 2) quadratic = quadratic.Add(SparsePolynomial.FromTerm(monomial, coefficient));
            decay = !hasLowTerms && quadratic.Subtract(QuadraticForm(new Rational(-1, 1) * q, field.Variables)).IsZero
                ? new(LyapunovConditions.LinearizedDecay, DynamicsDisposition.Proven, AmpStatus.Exact, decayRoute,
                    "V̇ = −xᵀQx + O(|x|³) with Q positive definite, so V̇ < 0 on a punctured neighbourhood of the equilibrium")
                : new(LyapunovConditions.LinearizedDecay, DynamicsDisposition.Contradiction, AmpStatus.Exact, decayRoute,
                    "the translated derivative does not have quadratic part −xᵀQx, which contradicts the matrix equation");
        }
        else
        {
            decay = new(LyapunovConditions.LinearizedDecay, DynamicsDisposition.Unknown, AmpStatus.Exact, decayRoute, "the check did not produce the translated derivative");
        }
        var verdict = decay.IsProven && check.Verdict < LyapunovVerdict.LocallyAsymptoticallyStable ? LyapunovVerdict.LocallyAsymptoticallyStable : check.Verdict;
        return new(candidate, jacobian, condition, p, check, decay, verdict);
    }

    /// <summary>xᵀMx as a polynomial in the named variables.</summary>
    private static SparsePolynomial QuadraticForm(ExactMatrix m, IReadOnlyList<string> variables)
    {
        var result = SparsePolynomial.Zero;
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                if (m[i, j] != Rational.Zero)
                    result = result.Add(PolynomialVectorField.Variable(variables[i]).Multiply(PolynomialVectorField.Variable(variables[j])).Scale(m[i, j]));
        return result;
    }

    /// <summary>
    /// Searches for a polynomial Lyapunov function of the given degree on the whole state space. In the coordinates x − x* the candidate is
    /// V = Σ uₖ·mₖ over the monomials mₖ of degree 2 to <paramref name="degree"/>, so V and −V̇ = −L_F V are both linear in the unknown coefficients u.
    /// One joint semidefinite program asks for u making V − Σ εᵢₖ·xᵢ^(2k) and −V̇ − Σ δᵢₖ·xᵢ^(2k) sums of squares with positive margins on every state
    /// variable. Its rounded solutions are only suggestions: each rational candidate is shifted back to the caller's coordinates and passed through
    /// <see cref="Check(PolynomialVectorField, IReadOnlyList{Rational}, SparsePolynomial, SignDomain)"/>, which proves or refuses every condition on its own,
    /// and the strongest verdict any candidate reaches is returned. Failing to find a candidate does not show that no Lyapunov function exists.
    /// </summary>
    internal static LyapunovConstruction SumOfSquaresCandidate(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, int degree,
        SumOfSquaresProfile? profile = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(equilibrium);
        if (equilibrium.Count != field.Dimension) throw new ArgumentException("The equilibrium needs one coordinate per state variable.", nameof(equilibrium));
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 2);
        const string name = LyapunovConditions.SumOfSquaresCandidate;
        const string route = SumOfSquaresSearch.Route;
        if (field.Parameters.Length > 0)
            return new(null, null, new(name, DynamicsDisposition.Refused, AmpStatus.Exact, route,
                $"the field has free parameters ({string.Join(", ", field.Parameters)}); substitute rational values first"));
        if (field.EvaluateAt(equilibrium) is not { } value || value.Any(static v => v != Rational.Zero))
            return new(null, null, new(name, DynamicsDisposition.Refused, AmpStatus.Exact, route, "the point is not an equilibrium: F does not vanish there"));

        var translated = field.TranslatedTo(equilibrium);
        var monomials = Monomials(field.Variables, 2, degree);
        var candidateFamily = new LinearPolynomialFamily([.. monomials]);
        var derivativeFamily = new LinearPolynomialFamily([.. monomials.Select(m => translated.LieDerivative(m).Scale(-Rational.One))]);
        var search = SumOfSquaresSearch.SearchCoefficients([candidateFamily, derivativeFamily], field.Variables, profile);
        if (search.Outcome == CandidateSearchOutcome.ResourceLimited)
            return new(null, null, new(name, DynamicsDisposition.ResourceLimited, AmpStatus.Formal, route, search.Detail));
        if (search.Outcome == CandidateSearchOutcome.NotFound)
            return new(null, null, new(name, DynamicsDisposition.Unknown, AmpStatus.Formal, route,
                $"no degree-{degree} candidate was suggested ({search.Detail}); this does not show that no Lyapunov function exists"));

        var negated = equilibrium.Select(static c => -c).ToArray();
        LyapunovCheck? best = null;
        SparsePolynomial? bestCandidate = null;
        foreach (var coefficients in search.Candidates)
        {
            var vt = SparsePolynomial.Zero;
            for (var k = 0; k < monomials.Count; k++)
                if (coefficients[k] != Rational.Zero) vt = vt.Add(monomials[k].Scale(coefficients[k]));
            var candidate = field.Shift(vt, negated);
            var check = Check(field, equilibrium, candidate, SignDomain.Everywhere);
            if (best is null || check.Verdict > best.Verdict) (best, bestCandidate) = (check, candidate);
            if (check.Verdict == LyapunovVerdict.GloballyAsymptoticallyStable) break;
        }
        if (best is null || best.Verdict == LyapunovVerdict.None)
            return new(null, null, new(name, DynamicsDisposition.Unknown, AmpStatus.Formal, route,
                $"{search.Candidates.Length} rounded candidate(s) were suggested, but none passed the exact checks; this does not show that no Lyapunov function exists"));
        return new(bestCandidate, null, new(name, DynamicsDisposition.Proven, ConditionStatus(best), route,
            $"V = {Ui.ReadableMathFormatter.Format(bestCandidate!.ToDisplayExpression())} passed the ordinary check with verdict {best.Verdict}"), Check: best, Verdict: best.Verdict);
    }

    /// <summary>Certified when any condition behind the check's verdict rests on a sum-of-squares certificate, otherwise exact.</summary>
    private static AmpStatus ConditionStatus(LyapunovCheck check) =>
        check.Conditions.Any(static c => c.IsProven && c.Status == AmpStatus.Certified) ? AmpStatus.Certified : AmpStatus.Exact;

    /// <summary>Every monomial in the variables with total degree from <paramref name="low"/> to <paramref name="high"/>.</summary>
    private static List<SparsePolynomial> Monomials(IReadOnlyList<string> variables, int low, int high)
    {
        var result = new List<SparsePolynomial>();
        void Extend(int index, int remaining, Dictionary<string, int> exponents)
        {
            if (index == variables.Count - 1)
            {
                var full = new Dictionary<string, int>(exponents, StringComparer.OrdinalIgnoreCase);
                if (remaining > 0) full[variables[index]] = remaining;
                result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(full), Rational.One));
                return;
            }
            for (var power = remaining; power >= 0; power--)
            {
                var next = new Dictionary<string, int>(exponents, StringComparer.OrdinalIgnoreCase);
                if (power > 0) next[variables[index]] = power;
                Extend(index + 1, remaining - power, next);
            }
        }
        for (var total = low; total <= high; total++) Extend(0, total, new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase));
        return result;
    }

    // ---- conditions ----

    /// <summary>A condition holds when it is proven exactly or by a rational certificate that passed an exact check.</summary>
    private static bool Holds(DynamicsCondition condition) => condition.IsProven && condition.Status is AmpStatus.Exact or AmpStatus.Certified;

    private static DynamicsCondition Proven(string name, string route, string detail, AmpStatus status = AmpStatus.Exact) =>
        new(name, DynamicsDisposition.Proven, status, route, detail);

    private static DynamicsCondition EquilibriumCondition(PolynomialVectorField translated)
    {
        var origin = translated.Variables.ToDictionary(static s => s, static _ => Rational.Zero, StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < translated.Dimension; i++)
        {
            var value = PolynomialVectorField.Substitute(translated.Components[i], origin);
            if (!value.IsZero)
                return new(LyapunovConditions.Equilibrium, DynamicsDisposition.Refused, AmpStatus.Exact, "exact substitution",
                    $"component {i + 1} of the field is {value.ToExpression()} at the point, not zero for every parameter value, so the point is not an equilibrium");
        }
        return Proven(LyapunovConditions.Equilibrium, "exact substitution", "every component of the field vanishes identically at the point");
    }

    private static DynamicsCondition PositivityCondition(DefinitenessDecision decision) => decision.PositiveOffOrigin switch
    {
        true => Proven(LyapunovConditions.PositiveDefinite, decision.Route, decision.Detail, decision.Status),
        false => new(LyapunovConditions.PositiveDefinite, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route, decision.Detail),
        null => new(LyapunovConditions.PositiveDefinite, Undecided(decision.ResourceLimited), AmpStatus.Formal, decision.Route, decision.Detail),
    };

    private static DynamicsDisposition Undecided(bool resourceLimited) => resourceLimited ? DynamicsDisposition.ResourceLimited : DynamicsDisposition.Unknown;

    /// <summary>
    /// V̇ &lt; 0 off the equilibrium: −V̇ positive definite by <see cref="ExactSign.PositiveDefinite"/>. When that is undecided, one exact failure
    /// route remains: if V̇ restricted to a coordinate axis through the equilibrium is the zero polynomial, it vanishes at points other than the
    /// equilibrium, so strict negativity fails.
    /// </summary>
    private static DynamicsCondition NegativeDefiniteCondition(SparsePolynomial vdot, IReadOnlyList<string> state, SignDomain region)
    {
        var decision = ExactSign.PositiveDefinite(vdot.Scale(-Rational.One), state, region);
        if (decision.PositiveOffOrigin == true)
            return Proven(LyapunovConditions.DerivativeNegativeDefinite, decision.Route, "−V̇ is positive definite: " + decision.Detail, decision.Status);
        if (decision.PositiveOffOrigin == false)
            return new(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route, "−V̇ is not positive definite: " + decision.Detail);
        foreach (var axis in state)
        {
            var others = state.Where(s => !string.Equals(s, axis, StringComparison.OrdinalIgnoreCase)).ToList();
            // The axis lies in the region only when every other state variable may be zero there.
            if (others.Any(s => region[s] is VariableSign.Positive or VariableSign.Negative)) continue;
            var restricted = PolynomialVectorField.Substitute(vdot, others.ToDictionary(static s => s, static _ => Rational.Zero, StringComparer.OrdinalIgnoreCase));
            if (restricted.IsZero)
                return new(LyapunovConditions.DerivativeNegativeDefinite, DynamicsDisposition.Failed, AmpStatus.Exact, "restriction to an axis",
                    $"V̇ restricted to the {axis}-axis through the equilibrium is identically zero, so it vanishes at points other than the equilibrium");
        }
        return new(LyapunovConditions.DerivativeNegativeDefinite, Undecided(decision.ResourceLimited), AmpStatus.Formal, decision.Route,
            "−V̇ could not be shown positive definite: " + decision.Detail);
    }

    /// <summary>
    /// V̇ ≤ 0 on the region. The exact routes go first, then the implication from V̇ &lt; 0, then the exact failures. Only after those does the
    /// certificate route run, and it is used only to prove V̇ ≤ 0 (−V̇ a sum of squares, with or without a margin); it never proves a failure.
    /// </summary>
    private static DynamicsCondition NonPositiveCondition(SparsePolynomial vdot, SignDomain region, DynamicsCondition negativeDefinite)
    {
        var decision = ExactSign.Decide(vdot, region);
        if (decision.IsNonPositive) return Proven(LyapunovConditions.DerivativeNonPositive, decision.Route, $"V̇ is {decision.Class} on the region: {decision.Detail}");
        if (negativeDefinite.IsProven)
            return Proven(LyapunovConditions.DerivativeNonPositive, negativeDefinite.Route, "implied by V̇ < 0 off the equilibrium", negativeDefinite.Status);
        if (decision.Class is SignClass.Positive or SignClass.NonNegative or SignClass.Indefinite)
            return new(LyapunovConditions.DerivativeNonPositive, DynamicsDisposition.Failed, AmpStatus.Exact,
                decision.Route, $"V̇ is {decision.Class} on the region, so it is positive somewhere: {decision.Detail}");
        var certified = ExactSign.Decide(vdot, region, sumOfSquares: true);
        if (certified.IsNonPositive && certified.Status == AmpStatus.Certified)
            return Proven(LyapunovConditions.DerivativeNonPositive, certified.Route, $"V̇ ≤ 0 on the whole state space: {certified.Detail}", AmpStatus.Certified);
        return new(LyapunovConditions.DerivativeNonPositive, Undecided(certified.ResourceLimited), AmpStatus.Formal, certified.Route, certified.Detail);
    }

    // ---- LaSalle chain solving ----

    private sealed record ChainOutcome(IReadOnlyList<Rational[]>? Points, string? Incomplete);

    private static ChainOutcome SolveChain(IReadOnlyList<SparsePolynomial> chain, PolynomialVectorField field, SignDomain region)
    {
        var state = new HashSet<string>(field.Variables, StringComparer.OrdinalIgnoreCase);
        var forced = new List<string>();
        List<SparsePolynomial> equations;
        while (true)
        {
            var zeros = forced.ToDictionary(static s => s, static _ => Rational.Zero, StringComparer.OrdinalIgnoreCase);
            equations = [.. chain.Select(g => StripParameterContent(PolynomialVectorField.Substitute(g, zeros), state, region)).Where(static g => !g.IsZero)];
            var pure = equations.Select(g => PurePowerOf(g, state)).FirstOrDefault(static name => name is not null);
            if (pure is null) break;
            forced.Add(pure);
        }

        var system = forced.Select(PolynomialVectorField.Variable).Concat(equations).ToList();
        if (system.Count == 0) return new(null, null);
        var parameters = system.SelectMany(ExactSign.Symbols).Where(s => !state.Contains(s)).Distinct(StringComparer.OrdinalIgnoreCase).ToList();
        if (parameters.Count > 0)
            return new(null, $"the parameter(s) {string.Join(", ", parameters)} remain after the exact reductions, and the polynomial system solver does not accept parameters");

        ExpressionNode? relation = null;
        foreach (var equation in system)
        {
            var node = new BinaryExpression("=", equation.ToExpression(), LiteralExpression.Integer(0));
            relation = relation is null ? node : new BinaryExpression("and", relation, node);
        }
        var result = SystemSolver.Solve(new SolverRequest(relation!, field.Variables));
        switch (result.Status)
        {
            case SolveStatus.Partial:
                return new(null, "the polynomial system solver found only part of the solution set: " + (result.CompletenessNote ?? "no reason given"));
            case SolveStatus.ProviderUnavailable:
                return new(null, "the polynomial system solver needs " + (result.ProviderId ?? "an unregistered provider"));
            case SolveStatus.Unsupported:
                return new(null, "the polynomial system solver declined: " + (result.FallbackReason ?? "no reason given"));
        }
        if (!result.ClaimsAllSolutions) return new(null, "the polynomial system solver did not prove its solution set complete");
        switch (result.Solutions)
        {
            case EmptySolutionSet: return new([], null);
            case TupleSolutionSet tuples:
            {
                var points = new List<Rational[]>();
                foreach (var tuple in tuples.Tuples)
                {
                    var point = new Rational[tuple.Values.Length];
                    for (var i = 0; i < point.Length; i++)
                    {
                        if (TryRational(tuple.Values[i].Value, out var value)) point[i] = value;
                        else return new(null, "a common zero of the chain has an irrational coordinate, which is not decided exactly here");
                    }
                    points.Add(point);
                }
                return new(points, null);
            }
            default:
                return new(null, null);
        }
    }

    /// <summary>Removes a common factor that is a monomial in strictly signed parameters. That factor is nonzero everywhere on the region.</summary>
    private static SparsePolynomial StripParameterContent(SparsePolynomial polynomial, IReadOnlySet<string> state, SignDomain region)
    {
        if (polynomial.IsZero) return polynomial;
        var divisor = new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase);
        foreach (var name in ExactSign.Symbols(polynomial))
        {
            if (state.Contains(name) || region[name] is not (VariableSign.Positive or VariableSign.Negative)) continue;
            var least = polynomial.Terms.Keys.Min(m => m.Exponents.TryGetValue(name, out var e) ? e : 0);
            if (least > 0) divisor[name] = least;
        }
        if (divisor.Count == 0) return polynomial;
        var result = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var exponents = monomial.Exponents.ToDictionary(static p => p.Key, static p => p.Value, StringComparer.OrdinalIgnoreCase);
            foreach (var (name, power) in divisor)
                foreach (var key in exponents.Keys.Where(k => string.Equals(k, name, StringComparison.OrdinalIgnoreCase)).ToList()) exponents[key] -= power;
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), coefficient));
        }
        return result;
    }

    /// <summary>The state variable v when the polynomial is c·v^k with a nonzero rational c, so that it vanishes exactly when v does.</summary>
    private static string? PurePowerOf(SparsePolynomial polynomial, IReadOnlySet<string> state)
    {
        if (polynomial.Terms.Count != 1) return null;
        var monomial = polynomial.Terms.Keys.Single();
        return monomial.Exponents.Count == 1 && state.Contains(monomial.Exponents.Keys.Single()) ? monomial.Exponents.Keys.Single() : null;
    }

    private static bool IsEquilibrium(PolynomialVectorField field, Rational[] point)
    {
        var values = field.Point(point);
        return field.Components.All(c => PolynomialVectorField.Substitute(c, values).IsZero);
    }

    /// <summary>Whether V(point) ≤ level, decided exactly; parameters left in V(point) are decided on their declared signs. Null when undecided.</summary>
    private static bool? InsideSublevel(SparsePolynomial v, IReadOnlyDictionary<string, Rational> point, Rational level, SignDomain region)
    {
        var gap = PolynomialVectorField.Constant(level).Subtract(PolynomialVectorField.Substitute(v, point));
        var decision = ExactSign.Decide(gap, region);
        if (decision.IsNonNegative) return true;
        if (decision.Class == SignClass.Negative) return false;
        return null;
    }

    private static bool TryRational(ExpressionNode expression, out Rational value)
    {
        value = Rational.Zero;
        if (!SparsePolynomial.TryFromExpression(expression, out var polynomial)) return false;
        if (polynomial.IsZero) return true;
        if (polynomial.Terms.Count != 1 || polynomial.Terms.Keys.Single().Exponents.Count != 0) return false;
        value = polynomial.Terms.Values.Single();
        return true;
    }

    private static ImmutableArray<Rational> Restore(Rational[] point, IReadOnlyList<Rational> equilibrium) =>
        [.. point.Select((c, i) => c + equilibrium[i])];

    private static SparsePolynomial ShiftTo(SparsePolynomial polynomial, IReadOnlyList<string> variables, IReadOnlyList<Rational> point)
    {
        if (point.Count != variables.Count) throw new ArgumentException("The equilibrium needs one coordinate per state variable.", nameof(point));
        var shifted = polynomial;
        for (var i = 0; i < variables.Count; i++)
            if (point[i] != Rational.Zero)
                shifted = shifted.Compose(variables[i], PolynomialVectorField.Variable(variables[i]).Add(PolynomialVectorField.Constant(point[i])));
        return shifted;
    }

    private static string Describe(Rational value) => PolynomialRealRoots.Describe(value);

    private static string DescribePoint(IReadOnlyList<Rational> point) => "(" + string.Join(", ", point.Select(Describe)) + ")";
}
