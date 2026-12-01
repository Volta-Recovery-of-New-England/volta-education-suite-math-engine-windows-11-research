using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>The sign a symbol is declared to have on the region under study. Undeclared symbols range over all reals.</summary>
internal enum VariableSign { Any, Positive, Negative, NonNegative, NonPositive }

/// <summary>A sign-constrained region: an orthant-type set described by per-symbol sign declarations. It covers parameters as well as state variables.</summary>
internal sealed class SignDomain
{
    private readonly Dictionary<string, VariableSign> _signs;

    internal SignDomain(IReadOnlyDictionary<string, VariableSign>? signs = null) =>
        _signs = new(signs ?? new Dictionary<string, VariableSign>(), StringComparer.OrdinalIgnoreCase);

    internal static SignDomain Everywhere { get; } = new();

    internal VariableSign this[string symbol] => _signs.GetValueOrDefault(symbol, VariableSign.Any);

    internal IReadOnlyDictionary<string, VariableSign> Signs => _signs;

    internal bool IsUnrestricted(IEnumerable<string> symbols) => symbols.All(s => this[s] == VariableSign.Any);

    internal SignDomain With(string symbol, VariableSign sign)
    {
        var copy = new Dictionary<string, VariableSign>(_signs, StringComparer.OrdinalIgnoreCase) { [symbol] = sign };
        return new(copy);
    }

    public override string ToString() => _signs.Count == 0 ? "all reals" : string.Join(", ", _signs.Select(static p => $"{p.Key}: {p.Value}"));
}

internal enum SignClass { Zero, Positive, Negative, NonNegative, NonPositive, Indefinite, Undecided }

/// <summary>
/// The decided sign of an expression on a region, the route that decided it, and for <see cref="SignClass.Indefinite"/> a reason. <see cref="Status"/> is
/// <see cref="AmpStatus.Exact"/> for the exact routes and <see cref="AmpStatus.Certified"/> for a rational sum-of-squares certificate checked exactly.
/// <see cref="ResourceLimited"/> marks an undecided sign whose certificate search was beyond the resource profile.
/// </summary>
internal sealed record SignDecision(SignClass Class, string Route, string Detail, AmpStatus Status = AmpStatus.Exact, bool ResourceLimited = false)
{
    internal bool IsDecided => Class != SignClass.Undecided;
    internal bool IsNonPositive => Class is SignClass.Zero or SignClass.Negative or SignClass.NonPositive;
    internal bool IsNonNegative => Class is SignClass.Zero or SignClass.Positive or SignClass.NonNegative;
}

/// <summary>Whether a polynomial vanishes at the origin and is positive everywhere else on the region, with the status of the route that decided it.</summary>
internal sealed record DefinitenessDecision(bool? PositiveOffOrigin, bool RadiallyUnbounded, string Route, string Detail, AmpStatus Status = AmpStatus.Exact,
    bool ResourceLimited = false);

/// <summary>
/// Sign decisions for polynomials on sign-constrained regions. Three exact routes are tried: a constant, a term-by-term sign argument (every monomial
/// has a known sign on the region), and real-root isolation for polynomials in one symbol. On request a fourth route searches for a sum-of-squares
/// certificate; it proves a sign only through a rational certificate checked in exact arithmetic, and only on all reals, because a certificate for a
/// sign-restricted region would need Putinar or S-procedure multipliers, which are not implemented. No sampling is ever used.
/// </summary>
internal static class ExactSign
{
    internal const string ExactRoutes = "exact sign routes";

    internal const string RegionRefusal =
        "a sum-of-squares certificate proves a sign on all reals only; a claim on a sign-restricted region would need Putinar or S-procedure multipliers, which are not implemented";

    /// <summary>
    /// Decides the sign of <paramref name="polynomial"/> on <paramref name="domain"/>. With <paramref name="sumOfSquares"/> an undecided polynomial whose
    /// symbols are all unrestricted goes to the certificate search: p − ε or −p − ε a sum of squares for a rational ε &gt; 0 gives
    /// <see cref="SignClass.Positive"/> or <see cref="SignClass.Negative"/>, and p or −p a sum of squares gives <see cref="SignClass.NonNegative"/> or
    /// <see cref="SignClass.NonPositive"/>, which on this route means only ≥ 0 or ≤ 0, not that the polynomial vanishes somewhere. The option is off by
    /// default because callers read the weak classes from the exact routes as "vanishes somewhere". Without a certificate the sign stays undecided; a
    /// failed search never proves anything.
    /// </summary>
    internal static SignDecision Decide(SparsePolynomial polynomial, SignDomain domain, bool sumOfSquares = false)
    {
        if (polynomial.IsZero) return new(SignClass.Zero, "identically zero", "the polynomial is identically zero");
        var symbols = Symbols(polynomial);
        if (symbols.Count == 0)
        {
            var c = polynomial.Terms.Values.Single();
            return new(c.Numerator.Sign > 0 ? SignClass.Positive : SignClass.Negative, "constant", $"constant {c}");
        }

        if (Termwise(polynomial, domain) is { } termwise) return termwise;
        if (symbols.Count == 1 && Univariate(polynomial, symbols[0], domain[symbols[0]]) is { } univariate) return univariate;
        const string undecided = "no exact route decides the sign: the monomials have mixed signs on the region and the polynomial has more than one symbol";
        if (!sumOfSquares) return new(SignClass.Undecided, ExactRoutes, undecided);
        if (!domain.IsUnrestricted(symbols))
            return new(SignClass.Undecided, DynamicsProviders.RegionCertificate,
                $"{undecided}; the region restricts {string.Join(", ", symbols.Where(s => domain[s] != VariableSign.Any))}, and {RegionRefusal}");
        return CertifiedSign(polynomial, symbols, undecided);
    }

    /// <summary>
    /// The exact decision when it decides the sign; otherwise the certificate route's decision when it proves a class that <paramref name="accepted"/>
    /// admits. A certified class the caller does not admit is reported as undecided: on the certificate route the weak classes mean only ≥ 0 or ≤ 0,
    /// and a caller that would read them as "vanishes somewhere" must never see them.
    /// </summary>
    internal static SignDecision DecideOrCertify(SparsePolynomial polynomial, SignDomain domain, Func<SignClass, bool> accepted)
    {
        var exact = Decide(polynomial, domain);
        if (exact.IsDecided) return exact;
        var certified = Decide(polynomial, domain, sumOfSquares: true);
        if (!certified.IsDecided || accepted(certified.Class)) return certified;
        return new(SignClass.Undecided, certified.Route,
            $"a certificate proves only that the sign is {certified.Class}, which does not settle this condition: {certified.Detail}");
    }

    /// <summary>The certificate route of <see cref="Decide"/> on all reals: strict signs first (they need a constant term of that sign), then weak signs.</summary>
    private static SignDecision CertifiedSign(SparsePolynomial polynomial, List<string> symbols, string undecided)
    {
        var sign = 0;
        foreach (var (monomial, coefficient) in polynomial.Terms)
            if (monomial.Exponents.Values.All(static e => e == 0)) sign = coefficient.Numerator.Sign;
        var negated = polynomial.Scale(-Rational.One);
        var attempts = new List<(SparsePolynomial Target, SumOfSquaresMargin Margin, SignClass Class, string Claim)>();
        if (sign > 0) attempts.Add((polynomial, SumOfSquaresMargin.Constant, SignClass.Positive, "p − ε is a sum of squares with ε > 0 rational, so p ≥ ε > 0 everywhere"));
        if (sign < 0) attempts.Add((negated, SumOfSquaresMargin.Constant, SignClass.Negative, "−p − ε is a sum of squares with ε > 0 rational, so p ≤ −ε < 0 everywhere"));
        if (sign >= 0) attempts.Add((polynomial, SumOfSquaresMargin.None, SignClass.NonNegative, "p is a sum of squares, so p ≥ 0 everywhere"));
        if (sign <= 0) attempts.Add((negated, SumOfSquaresMargin.None, SignClass.NonPositive, "−p is a sum of squares, so p ≤ 0 everywhere"));
        var limited = false;
        var notes = new List<string>();
        foreach (var (target, margin, signClass, claim) in attempts)
        {
            var result = SumOfSquaresSearch.Certify(target, symbols, margin);
            if (result.Certified) return new(signClass, SumOfSquaresSearch.Route, $"{claim}: {result.Detail}", AmpStatus.Certified);
            limited |= result.Outcome == SumOfSquaresOutcome.ResourceLimited;
            notes.Add(result.Detail);
        }
        var reason = limited
            ? "the sum-of-squares search is beyond its resource profile"
            : "no sum-of-squares certificate for p or −p passed the exact check, which does not decide the sign";
        return new(SignClass.Undecided, SumOfSquaresSearch.Route, $"{undecided}; {reason} ({string.Join("; ", notes.Distinct())})", AmpStatus.Exact, limited);
    }

    /// <summary>
    /// Decides whether <paramref name="v"/> is zero at the origin and positive at every other point of the region in the state variables. Parameters
    /// keep the signs declared in <paramref name="domain"/>. Routes: an exact quadratic form through the dense exact definiteness classifier, or a
    /// term-by-term argument in which each state variable has its own positive pure power and every other monomial is nonnegative. When both leave it
    /// undecided and <paramref name="sumOfSquares"/> holds, the certificate search looks for v − Σᵢ Σₖ εᵢₖ·xᵢ^(2k) as a sum of squares in the state
    /// variables xᵢ and the parameters, with every εᵢₖ ≥ 0 rational and some εᵢₖ &gt; 0 for every state variable. Then v ≥ Σ εᵢₖ·xᵢ^(2k) &gt; 0 for
    /// x ≠ 0 at every parameter value, and v ≥ min over i of εᵢₖ·xᵢ^(2k) grows without bound, so v is radially unbounded. That route runs only when no
    /// symbol carries a sign declaration.
    /// </summary>
    internal static DefinitenessDecision PositiveDefinite(SparsePolynomial v, IReadOnlyList<string> state, SignDomain domain, bool sumOfSquares = true)
    {
        var origin = state.ToDictionary(static s => s, static _ => Rational.Zero, StringComparer.OrdinalIgnoreCase);
        var atOrigin = PolynomialVectorField.Substitute(v, origin);
        if (!atOrigin.IsZero)
            return new(false, false, "origin value", $"the function does not vanish at the origin (value {atOrigin.ToExpression()})");

        if (QuadraticForm(v, state) is { } matrix)
        {
            var kind = DenseSpectral.ClassifyExact(matrix);
            return kind switch
            {
                Definiteness.PositiveDefinite => new(true, true, "exact quadratic form", "the symmetric matrix of the quadratic form is positive definite"),
                Definiteness.Indefinite or Definiteness.NegativeDefinite or Definiteness.NegativeSemidefinite when domain.IsUnrestricted(state) =>
                    new(false, false, "exact quadratic form", $"the quadratic form is {kind}, so it is not positive off the origin"),
                Definiteness.PositiveSemidefinite when domain.IsUnrestricted(state) =>
                    new(false, false, "exact quadratic form", "the quadratic form is only semidefinite, so it vanishes off the origin"),
                _ => new(null, false, "exact quadratic form", $"the quadratic form is {kind} on all reals, which does not decide positivity on the declared region"),
            };
        }

        var stateSet = new HashSet<string>(state, StringComparer.OrdinalIgnoreCase);
        var covered = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        var evenCovered = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        foreach (var (monomial, coefficient) in v.Terms)
        {
            var sign = MonomialSign(monomial, coefficient, domain);
            if (sign is null || sign.Value.Sign < 0)
                return Certificate(v, state, domain, sumOfSquares,
                    $"the term {SparsePolynomial.FromTerm(monomial, coefficient).ToExpression()} has no known nonnegative sign on the region");
            var stateFactors = monomial.Exponents.Where(p => stateSet.Contains(p.Key)).ToList();
            var parametersStrict = monomial.Exponents.Where(p => !stateSet.Contains(p.Key)).All(p => IsStrict(domain[p.Key]));
            if (stateFactors.Count == 1 && parametersStrict && sign.Value.Sign > 0)
            {
                var (name, power) = stateFactors[0];
                if (power % 2 == 0 || IsStrict(domain[name])) covered.Add(name);
                if (power % 2 == 0) evenCovered.Add(name);
            }
        }
        if (state.All(covered.Contains))
            return new(true, state.All(evenCovered.Contains) && domain.IsUnrestricted(state), "termwise",
                "every monomial is nonnegative on the region and each state variable has its own positive pure power, so the function vanishes only at the origin");
        return Certificate(v, state, domain, sumOfSquares, "every monomial is nonnegative, but not every state variable has a positive pure power");
    }

    /// <summary>The certificate route of <see cref="PositiveDefinite"/>, reached only after the exact routes left positivity undecided.</summary>
    private static DefinitenessDecision Certificate(SparsePolynomial v, IReadOnlyList<string> state, SignDomain domain, bool sumOfSquares, string undecided)
    {
        if (!sumOfSquares) return new(null, false, "termwise", undecided);
        var symbols = state.Concat(Symbols(v)).Distinct(StringComparer.OrdinalIgnoreCase).ToList();
        if (!domain.IsUnrestricted(symbols))
            return new(null, false, SumOfSquaresSearch.Route,
                $"{undecided}; the region restricts {string.Join(", ", symbols.Where(s => domain[s] != VariableSign.Any))}, and {RegionRefusal}");
        var result = SumOfSquaresSearch.Certify(v, symbols, SumOfSquaresMargin.PerVariable, marginVariables: state);
        if (result.Certified)
            return new(true, true, SumOfSquaresSearch.Route,
                $"v − Σ εᵢₖ·xᵢ^(2k) is a sum of squares with a positive margin on every state variable, so v > 0 off the origin and v is radially unbounded: {result.Detail}",
                AmpStatus.Certified);
        var limited = result.Outcome == SumOfSquaresOutcome.ResourceLimited;
        var reason = limited ? "the sum-of-squares search is beyond its resource profile" : "no sum-of-squares certificate with a strict margin passed the exact check";
        return new(null, false, SumOfSquaresSearch.Route, $"{undecided}; {reason} ({result.Detail})", AmpStatus.Exact, limited);
    }

    /// <summary>The symmetric matrix of a homogeneous quadratic form in the state variables with rational coefficients, or null.</summary>
    internal static ExactMatrix? QuadraticForm(SparsePolynomial v, IReadOnlyList<string> state)
    {
        var n = state.Count;
        var entries = new Rational[n, n];
        // default(Rational) has a zero denominator, so every entry starts from an explicit zero.
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) entries[i, j] = Rational.Zero;
        foreach (var (monomial, coefficient) in v.Terms)
        {
            if (monomial.Exponents.Values.Sum() != 2) return null;
            if (monomial.Exponents.Keys.Any(k => !state.Contains(k, StringComparer.OrdinalIgnoreCase))) return null;
            var indices = monomial.Exponents.SelectMany(p => Enumerable.Repeat(IndexOf(state, p.Key), p.Value)).ToArray();
            if (indices[0] == indices[1]) entries[indices[0], indices[0]] += coefficient;
            else
            {
                var half = coefficient / new Rational(2, 1);
                entries[indices[0], indices[1]] += half;
                entries[indices[1], indices[0]] += half;
            }
        }
        var flat = new List<Rational>();
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) flat.Add(entries[i, j]);
        return new ExactMatrix(n, n, flat);
    }

    internal static List<string> Symbols(SparsePolynomial polynomial) =>
        [.. polynomial.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Distinct(StringComparer.OrdinalIgnoreCase)];

    private static int IndexOf(IReadOnlyList<string> state, string name)
    {
        for (var i = 0; i < state.Count; i++) if (string.Equals(state[i], name, StringComparison.OrdinalIgnoreCase)) return i;
        return -1;
    }

    private static bool IsStrict(VariableSign sign) => sign is VariableSign.Positive or VariableSign.Negative;

    /// <summary>The sign of one term on the region: (+1, strict) or (-1, strict) etc., or null when a factor has no known sign.</summary>
    private static (int Sign, bool Strict)? MonomialSign(PolynomialMonomial monomial, Rational coefficient, SignDomain domain)
    {
        var sign = coefficient.Numerator.Sign;
        var strict = true;
        foreach (var (name, power) in monomial.Exponents)
        {
            if (power == 0) continue;
            var declared = domain[name];
            if (power % 2 == 0)
            {
                if (!IsStrict(declared)) strict = false;
                continue;
            }
            switch (declared)
            {
                case VariableSign.Positive: break;
                case VariableSign.Negative: sign = -sign; break;
                case VariableSign.NonNegative: strict = false; break;
                case VariableSign.NonPositive: sign = -sign; strict = false; break;
                default: return null;
            }
        }
        return (sign, strict);
    }

    private static SignDecision? Termwise(SparsePolynomial polynomial, SignDomain domain)
    {
        var signs = new List<(int Sign, bool Strict)>();
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            if (MonomialSign(monomial, coefficient, domain) is not { } sign) return null;
            signs.Add(sign);
        }
        if (signs.All(static s => s.Sign > 0))
            return signs.Any(static s => s.Strict)
                ? new(SignClass.Positive, "termwise", "every term is nonnegative on the region and at least one is strictly positive")
                : new(SignClass.NonNegative, "termwise", "every term is nonnegative on the region");
        if (signs.All(static s => s.Sign < 0))
            return signs.Any(static s => s.Strict)
                ? new(SignClass.Negative, "termwise", "every term is nonpositive on the region and at least one is strictly negative")
                : new(SignClass.NonPositive, "termwise", "every term is nonpositive on the region");
        return null;
    }

    /// <summary>Sign of a polynomial in one symbol on its declared half-line or on all reals, from a complete real-root isolation.</summary>
    private static SignDecision? Univariate(SparsePolynomial polynomial, string symbol, VariableSign declared)
    {
        var analysis = PolynomialRealRoots.Analyze(polynomial, symbol, CasResourceProfile.Standard);
        if (!analysis.Complete) return null;
        var inside = new List<RealRoot>();
        foreach (var root in analysis.Roots)
        {
            var position = Position(root, declared);
            if (position is null) return null;
            if (position.Value) inside.Add(root);
        }
        var oddInside = inside.FirstOrDefault(static r => r.Multiplicity % 2 == 1);
        if (oddInside is not null)
            return new(SignClass.Indefinite, "real-root isolation", $"the polynomial changes sign at the root {oddInside.ToExpression()} inside the region");

        var sample = SamplePoint(analysis.Roots, declared);
        if (sample is null) return null;
        var value = PolynomialRealRoots.Evaluate(polynomial, symbol, sample.Value);
        if (value == Rational.Zero) return null;
        var positive = value.Numerator.Sign > 0;
        if (inside.Count == 0)
            return new(positive ? SignClass.Positive : SignClass.Negative, "real-root isolation", "no real root lies in the region");
        return new(positive ? SignClass.NonNegative : SignClass.NonPositive, "real-root isolation", "every root in the region has even multiplicity");
    }

    /// <summary>True when the root lies in the region, false when it lies outside or on an excluded boundary, null when undecided.</summary>
    private static bool? Position(RealRoot root, VariableSign declared)
    {
        if (declared == VariableSign.Any) return true;
        int sign;
        if (root.Rational is { } exact) sign = exact.Numerator.Sign;
        else
        {
            var number = root.Algebraic!;
            for (var i = 0; i < 200 && number.LowerBound.Numerator.Sign != number.UpperBound.Numerator.Sign; i++) number = number.Refined();
            if (number.LowerBound.Numerator.Sign != number.UpperBound.Numerator.Sign) return null;
            sign = number.LowerBound.Numerator.Sign != 0 ? number.LowerBound.Numerator.Sign : number.UpperBound.Numerator.Sign;
        }
        return declared switch
        {
            VariableSign.Positive => sign > 0,
            VariableSign.Negative => sign < 0,
            VariableSign.NonNegative => sign >= 0,
            VariableSign.NonPositive => sign <= 0,
            _ => true,
        };
    }

    /// <summary>A rational point of the region that is not a root, chosen beyond every root's bound on the side the region extends to.</summary>
    private static Rational? SamplePoint(IReadOnlyList<RealRoot> roots, VariableSign declared)
    {
        var bound = Rational.One;
        foreach (var root in roots)
        {
            var magnitude = root.Rational is { } r ? Abs(r) : Max(Abs(root.Algebraic!.LowerBound), Abs(root.Algebraic.UpperBound));
            if (magnitude >= bound) bound = magnitude + Rational.One;
        }
        return declared is VariableSign.Negative or VariableSign.NonPositive ? -bound : bound;
    }

    private static Rational Abs(Rational value) => value.Numerator.Sign < 0 ? -value : value;
    private static Rational Max(Rational a, Rational b) => a > b ? a : b;
}
