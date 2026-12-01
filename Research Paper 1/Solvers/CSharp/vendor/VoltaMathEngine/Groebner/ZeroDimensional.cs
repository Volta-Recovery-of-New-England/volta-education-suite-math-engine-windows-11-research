using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Groebner;

/// <summary>
/// K[x]/I for a zero-dimensional ideal: a reduced grevlex basis, its standard monomials as a vector-space basis, normal forms as coordinate vectors
/// and the matrices of multiplication by a polynomial.
/// </summary>
public sealed class QuotientAlgebra
{
    private readonly Dictionary<Monomial, int> _index;
    private readonly GroebnerBudget _budget;

    private QuotientAlgebra(GbRing ring, IReadOnlyList<GbPolynomial> basis, IReadOnlyList<Monomial> standard, GroebnerBudget budget)
    {
        Ring = ring;
        Basis = basis;
        Standard = standard;
        _budget = budget;
        _index = standard.Select((m, i) => (m, i)).ToDictionary(static p => p.m, static p => p.i);
    }

    public GbRing Ring { get; }
    public IReadOnlyList<GbPolynomial> Basis { get; }
    public IReadOnlyList<Monomial> Standard { get; }
    public int Dimension => Standard.Count;
    public bool IsEmpty => Basis.Count == 1 && Basis[0].IsConstant;

    /// <summary>The quotient algebra of ⟨F⟩, or a refusal when the ideal has positive dimension or too many standard monomials.</summary>
    public static QuotientAlgebra Of(GbRing grevlex, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget)
    {
        var basis = Buchberger.ReducedBasis(grevlex, generators, budget);
        return FromBasis(grevlex, basis, budget);
    }

    public static QuotientAlgebra FromBasis(GbRing grevlex, IReadOnlyList<GbPolynomial> basis, GroebnerBudget budget)
    {
        var report = IdealOperations.DimensionOf(grevlex, basis);
        if (report.Empty) return new(grevlex, basis, [], budget);
        if (!report.ZeroDimensional)
            throw new GroebnerRefusal(GroebnerCodes.PositiveDimension, $"the system has dimension {report.Dimension} (infinitely many complex solutions), so it has no finite solution list");
        if (report.EnumerationCapped || report.QuotientDimension > ZeroDimensional.MaximumQuotientDimension)
            throw new GroebnerRefusal(GroebnerCodes.EnumerationCapped, $"the quotient has more than {ZeroDimensional.MaximumQuotientDimension} standard monomials, above what the solver accepts");
        return new(grevlex, basis, report.StandardMonomials!, budget);
    }

    public Rational[] Vector(GbPolynomial p)
    {
        var r = Ring.Remainder(p, Basis, _budget);
        var v = Enumerable.Repeat(Rational.Zero, Dimension).ToArray();
        for (var i = 0; i < r.Length; i++) v[_index[r.Monomials[i]]] = r.Coefficients[i];
        return v;
    }

    /// <summary>The matrix of multiplication by t in the standard-monomial basis: column j is the normal form of t·bⱼ.</summary>
    public Rational[,] Multiplication(GbPolynomial t)
    {
        var m = new Rational[Dimension, Dimension];
        for (var j = 0; j < Dimension; j++)
        {
            var column = Vector(Ring.MulTerm(t, Rational.One, Standard[j]));
            for (var i = 0; i < Dimension; i++) m[i, j] = column[i];
        }
        return m;
    }
}

/// <summary>A point of V(I): its multiplicity, its parameter τ (a root of the factor of h it belongs to) and its coordinates xᵢ = gᵢ(τ).</summary>
public sealed record SolutionPoint(int Multiplicity, bool Real, Rational[] Factor, Rational? RationalParameter, (Rational Lo, Rational Hi)? ParameterInterval,
    IReadOnlyList<(Rational Lo, Rational Hi)>? Box, IReadOnlyList<Complex> Coordinates)
{
    public bool Certified => Real;
}

/// <summary>
/// The exact analysis of a zero-dimensional system: quotient dimension D, the radical by Seidenberg's lemma and its dimension N (the number of
/// distinct points), a separating linear form t, the univariate polynomial h(T) with xᵢ = gᵢ(T) mod h on V(I), the rational univariate
/// representation xᵢ = vᵢ(T)/h′(T), and multiplicities from the characteristic polynomial of multiplication by t on K[x]/I (Stickelberger).
/// </summary>
public sealed record ZeroDimensionalAnalysis(
    bool Empty,
    int QuotientDimension,
    int Distinct,
    bool Radical,
    IReadOnlyList<GbPolynomial> Basis,
    IReadOnlyList<GbPolynomial> RadicalBasis,
    IReadOnlyList<Rational[]> RadicalAdditions,
    Rational[] Form,
    IReadOnlyList<string> Attempts,
    Rational[] H,
    IReadOnlyList<Rational[]> Coordinates,
    IReadOnlyList<Rational[]> RurNumerators,
    Rational[] CharacteristicOnI,
    IReadOnlyList<(Rational[] Part, int Multiplicity)> Parts,
    bool ExactCheck);

public static class ZeroDimensional
{
    /// <summary>The largest quotient dimension the solver accepts (its linear algebra is cubic in it).</summary>
    public const int MaximumQuotientDimension = 400;

    /// <summary>The largest number of digits the floating-point (nonreal) coordinates can carry; more needs a multiprecision provider.</summary>
    public const int DoubleDigits = 15;

    /// <summary>The largest number of digits for certified real boxes (exact rational bisection).</summary>
    public const int MaximumCertifiedDigits = 40;

    public static ZeroDimensionalAnalysis Analyze(GbRing ring, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget)
    {
        if (!ring.Field.IsRational)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "solving works over the rationals; a prime modulus is not accepted here");
        var n = ring.Variables;
        var grevlex = ring.WithOrder(MonomialOrder.Grevlex(n));
        var inputs = generators.Select(grevlex.Reorder).ToList();
        var algebra = QuotientAlgebra.Of(grevlex, inputs, budget);
        if (algebra.IsEmpty)
            return new(true, 0, 0, true, algebra.Basis, algebra.Basis, [], [], [], [], [], [], [], [], true);
        var d = algebra.Dimension;

        // Seidenberg: χᵢ(xᵢ) ∈ I by Cayley–Hamilton, and I + ⟨squarefree part of χᵢ(xᵢ)⟩ is the radical of I.
        var additions = new List<Rational[]>();
        var radicalGenerators = new List<GbPolynomial>(algebra.Basis);
        for (var i = 0; i < n; i++)
        {
            var chi = ExactLinear.CharacteristicPolynomial(algebra.Multiplication(grevlex.FromExact(ExactPolynomial.Variable(n, i))), budget);
            var part = Univariate.SquareFreePart(chi);
            additions.Add(part);
            radicalGenerators.Add(InVariable(grevlex, part, i));
        }
        var radical = QuotientAlgebra.Of(grevlex, radicalGenerators, budget);
        var distinct = radical.Dimension;

        // A separating form: t = x1 + c·x2 + c²·x3 + … for c = 0, 1, 2, …; at most (n − 1)·N(N − 1)/2 values of c fail.
        var attempts = new List<string>();
        Rational[]? form = null;
        Rational[]? h = null;
        long bound = (long)(n - 1) * distinct * (distinct - 1) / 2;
        for (long c = 0; c <= bound; c++)
        {
            var coefficients = Enumerable.Range(0, n).Select(i => i == 0 ? Rational.One : Ex(c, i)).ToArray();
            var t = Linear(grevlex, coefficients);
            var chi = ExactLinear.CharacteristicPolynomial(radical.Multiplication(t), budget);
            var separates = Univariate.Degree(Univariate.Gcd(chi, Univariate.Derivative(chi))) == 0;
            attempts.Add($"t = {FormText(coefficients)}: {(separates ? "separates the points" : "does not separate the points (repeated eigenvalue)")}");
            if (!separates) continue;
            form = coefficients;
            h = Univariate.Monic(chi);
            break;
        }
        if (form is null || h is null)
            throw new InvalidOperationException("no separating linear form was found within the proven bound");

        // xᵢ = gᵢ(t) on K[x]/√I: solve Σ aₖ·NF(tᵏ) = NF(xᵢ); the powers 1, t, …, t^(N−1) are a basis since t has N distinct eigenvalues.
        var tPoly = Linear(grevlex, form);
        var powers = new List<Rational[]>();
        var power = grevlex.One;
        for (var k = 0; k < distinct; k++)
        {
            powers.Add(radical.Vector(power));
            power = grevlex.Multiply(power, tPoly);
        }
        var v = new Rational[distinct, distinct];
        for (var i = 0; i < distinct; i++) for (var k = 0; k < distinct; k++) v[i, k] = powers[k][i];
        var coordinates = new List<Rational[]>();
        for (var i = 0; i < n; i++)
        {
            var a = ExactLinear.Solve(v, radical.Vector(grevlex.FromExact(ExactPolynomial.Variable(n, i))))
                ?? throw new InvalidOperationException("the powers of a separating form are not a basis of the radical quotient");
            coordinates.Add(Univariate.Trim(a));
        }

        // Exact check: every input polynomial vanishes on the algebraic description, fⱼ(g₁(T), …, gₙ(T)) ≡ 0 mod h(T), and t(g(T)) ≡ T.
        var exact = generators.All(f => Compose(ring.ToExact(f), coordinates, h).Length == 0)
            && Univariate.Mod(Univariate.Sub(Enumerable.Range(0, n).Aggregate(Array.Empty<Rational>(), (s, i) => Univariate.Add(s, Univariate.Scale(coordinates[i], form[i]))), [Rational.Zero, Rational.One]), h).Length == 0;
        if (!exact)
            throw new InvalidOperationException("the algebraic description does not satisfy the system");

        var derivative = Univariate.Derivative(h);
        var rur = coordinates.Select(g => Univariate.Mod(Univariate.Multiply(g, derivative), h)).ToList();

        // Stickelberger: χ_t on K[x]/I is ∏ (T − t(p))^mult(p); t separates V(I), so its square-free decomposition gives every multiplicity.
        var chiI = Univariate.Monic(ExactLinear.CharacteristicPolynomial(algebra.Multiplication(tPoly), budget));
        var parts = Univariate.SquareFreeDecomposition(chiI);
        var total = parts.Sum(static p => Univariate.Degree(p.Part) * p.Multiplicity);
        var count = parts.Sum(static p => Univariate.Degree(p.Part));
        var product = parts.Aggregate(new[] { Rational.One }, (s, p) => Univariate.Multiply(s, p.Part));
        if (total != d || count != distinct || Univariate.Sub(Univariate.Monic(product), h).Length != 0)
            throw new GroebnerRefusal(GroebnerCodes.MultiplicityTotalMismatch,
                $"the multiplicities sum to {total} over {count} points, but the quotient dimension is {d} with {distinct} distinct points; the solutions are withheld");

        return new(false, d, distinct, d == distinct, algebra.Basis, radical.Basis, additions, form, attempts, h, coordinates, rur, chiI, parts, exact);
    }

    private static Rational Ex(long c, int i)
    {
        var r = Rational.One;
        for (var k = 0; k < i; k++) r *= new Rational(c, 1);
        return r;
    }

    internal static string FormText(Rational[] coefficients)
    {
        var parts = new List<string>();
        for (var i = 0; i < coefficients.Length; i++)
        {
            if (coefficients[i] == Rational.Zero) continue;
            var c = coefficients[i] == Rational.One ? "" : $"{coefficients[i]}·";
            parts.Add($"{c}x{i + 1}");
        }
        return string.Join(" + ", parts);
    }

    private static GbPolynomial Linear(GbRing ring, Rational[] coefficients)
    {
        var p = ExactPolynomial.Zero(ring.Variables);
        for (var i = 0; i < coefficients.Length; i++) p = p.Add(ExactPolynomial.Variable(ring.Variables, i).Scale(coefficients[i]));
        return ring.FromExact(p);
    }

    /// <summary>The univariate polynomial p (constant first) written in the variable xᵢ.</summary>
    internal static GbPolynomial InVariable(GbRing ring, Rational[] p, int i)
    {
        var n = ring.Variables;
        var terms = p.Select((c, k) => new KeyValuePair<Monomial, Rational>(new Monomial(Enumerable.Range(0, n).Select(j => j == i ? k : 0)), c));
        return ring.FromExact(new ExactPolynomial(n, terms));
    }

    /// <summary>f(g₁(T), …, gₙ(T)) mod h(T), exactly.</summary>
    internal static Rational[] Compose(ExactPolynomial f, IReadOnlyList<Rational[]> g, Rational[] h)
    {
        var result = Array.Empty<Rational>();
        var cache = new Dictionary<(int, int), Rational[]>();
        Rational[] Power(int i, int e)
        {
            if (e == 0) return [Rational.One];
            if (cache.TryGetValue((i, e), out var known)) return known;
            var value = Univariate.Mod(Univariate.Multiply(Power(i, e - 1), g[i]), h);
            cache[(i, e)] = value;
            return value;
        }
        foreach (var (m, c) in f.Terms)
        {
            Rational[] term = [c];
            for (var i = 0; i < f.Variables; i++)
                if (m[i] > 0) term = Univariate.Mod(Univariate.Multiply(term, Power(i, m[i])), h);
            result = Univariate.Add(result, term);
        }
        return Univariate.Mod(result, h);
    }

    // ---- points ------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The points of V(I) with multiplicities. Real parameters are isolated exactly and the coordinates enclosed in boxes narrower than 10^−digits
    /// (certified); nonreal parameters come from floating-point root finding (numerical). More than 15 digits for a nonreal point needs a
    /// multiprecision provider and is refused.
    /// </summary>
    public static IReadOnlyList<SolutionPoint> Points(ZeroDimensionalAnalysis analysis, int digits)
    {
        var points = new List<SolutionPoint>();
        if (analysis.Empty) return points;
        var width = new Rational(1, BigInteger.Pow(10, digits));
        foreach (var (part, multiplicity) in analysis.Parts)
        {
            var real = PolynomialRealRoots.Analyze(Univariate.ToSparse(part), Univariate.Variable, Symbolics.CasResourceProfile.Standard);
            if (!real.Complete)
                throw new InvalidOperationException($"real root isolation did not finish: {real.IncompleteReason}");
            foreach (var root in real.Roots)
            {
                if (root.Rational is { } r)
                {
                    var exactCoordinates = analysis.Coordinates.Select(g => Univariate.Evaluate(g, r)).ToList();
                    points.Add(new(multiplicity, true, part, r, (r, r), [.. exactCoordinates.Select(static x => (x, x))], [.. exactCoordinates.Select(static x => new Complex(x.ToDouble(), 0))]));
                    continue;
                }
                var number = root.Algebraic!;
                var box = analysis.Coordinates.Select(g => Univariate.Enclose(g, number.LowerBound, number.UpperBound)).ToList();
                var guard = 0;
                while (box.Any(b => b.Hi - b.Lo >= width) || number.UpperBound - number.LowerBound >= width)
                {
                    if (++guard > 20_000) throw new InvalidOperationException("the isolating interval did not narrow");
                    number = number.Refined();
                    box = [.. analysis.Coordinates.Select(g => Univariate.Enclose(g, number.LowerBound, number.UpperBound))];
                }
                points.Add(new(multiplicity, true, part, null, (number.LowerBound, number.UpperBound), box,
                    [.. box.Select(static b => new Complex(((b.Lo + b.Hi) / new Rational(2, 1)).ToDouble(), 0))]));
            }
            var nonreal = Univariate.Degree(part) - real.Roots.Length;
            if (nonreal == 0) continue;
            if (digits > DoubleDigits)
                throw new GroebnerRefusal(GroebnerCodes.MissingMultiprecision,
                    $"{nonreal} solution(s) are not real, and their floating-point coordinates carry about {DoubleDigits} digits; {digits} digits need a multiprecision provider, which is not registered");
            var roots = Univariate.NumericRoots(part).OrderByDescending(static z => Math.Abs(z.Imaginary)).Take(nonreal).OrderBy(static z => z.Real).ThenBy(static z => z.Imaginary);
            foreach (var tau in roots)
                points.Add(new(multiplicity, false, part, null, null, null, [.. analysis.Coordinates.Select(g => Univariate.Evaluate(g, tau))]));
        }
        return points;
    }
}
