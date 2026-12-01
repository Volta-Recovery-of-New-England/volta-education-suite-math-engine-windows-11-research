using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The outcome of one Lyapunov search: V (numeric, or exact with a certificate), the margin λ, the margin degree and the search shape.</summary>
public sealed record LyapunovResult(
    string Status,
    int Degree,
    bool Homogeneous,
    int MarginDegree,
    double? Lambda,
    ImmutableArray<double> Coefficients,
    ImmutableArray<Monomial> Monomials,
    ExactPolynomial? ExactV,
    Rational? ExactLambda,
    string Detail);

/// <summary>
/// Sum-of-squares Lyapunov functions for x' = f(x) with f(0) = 0 (Papachristodoulou and Prajna): V − ε(Σxᵢ²)^d′ SOS and −V' − λψ SOS with
/// ψ = (Σxᵢ²)ᵏ, 2k the lowest degree of V', maximizing λ. λ &gt; 0 with an exact identity proves global asymptotic stability (Lyapunov's theorem,
/// cited); failure at one degree is never evidence of instability.
/// </summary>
public static class Lyapunov
{
    public const double Epsilon = 1e-3;
    public const double CoefficientBound = 10;
    public const double LambdaTolerance = 1e-6;
    public const int GramCap = 300;

    public static LyapunovResult Search(ImmutableArray<ExactPolynomial> field, int degree, bool homogeneous)
    {
        var n = field.Length;
        if (n == 0 || field.Any(f => f.Variables != n))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the field needs one polynomial per variable");
        if (degree < 2 || degree % 2 == 1)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the degree of V must be even and at least 2");
        if (field.Any(f => f.ConstantTerm != Rational.Zero))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the origin must be an equilibrium: every component needs f(0) = 0");
        if (field.All(static f => f.IsZero))
            return None(degree, homogeneous, 0, null, "the field is zero, so no V has a negative definite derivative");

        var d = degree / 2;
        var monomials = (homogeneous ? Monomial.OfDegree(n, degree) : Monomial.UpTo(n, degree).Where(static m => m.Degree >= 2)).ToImmutableArray();
        var lowestV = homogeneous ? degree : 2;
        var fieldLow = field.Where(static f => !f.IsZero).Min(static f => f.LowestDegree);
        var fieldHigh = field.Max(static f => f.IsZero ? 0 : f.Degree);
        var lowDot = lowestV + fieldLow - 1;
        var highDot = degree + fieldHigh - 1;
        if (lowDot % 2 == 1)
            return None(degree, homogeneous, lowDot, null, $"the lowest degree of V' is {lowDot}, which is odd, so −V' cannot be positive definite near the origin with this V");
        var k = lowDot / 2;
        var squares = Enumerable.Range(0, n).Aggregate(ExactPolynomial.Zero(n), (s, i) => s.Add(ExactPolynomial.Variable(n, i).Power(2)));

        var unknowns = monomials.Length + 1;
        var lambdaIndex = monomials.Length;
        var zero = ExactPolynomial.Zero(n);
        var one = ExactPolynomial.Constant(n, Rational.One);

        // Normalization: the pure squares of lowest degree have coefficients summing to 1.
        var normal = monomials.Select(m => m.Degree == lowestV && Enumerable.Range(0, n).Count(i => m[i] > 0) == 1 ? one : zero).Append(zero).ToImmutableArray();
        var normalization = new GramIdentity(one.Negate(), normal, []);

        var vBasis = (homogeneous ? Monomial.OfDegree(n, d) : Monomial.UpTo(n, d).Where(static m => m.Degree >= 1)).ToImmutableArray();
        var positivity = new GramIdentity(squares.Power(lowestV / 2).Scale(-Rational.One / new Rational(1000, 1)),
            [.. monomials.Select(m => ExactPolynomial.Term(m, Rational.One)), zero], [new(one, vBasis)]);

        var derivatives = monomials.Select(m => Derivative(m, field)).ToImmutableArray();
        var dotBasis = Monomial.UpTo(n, highDot / 2).Where(m => m.Degree >= (lowDot + 1) / 2).ToImmutableArray();
        if (vBasis.Length > GramCap || dotBasis.Length > GramCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"the Gram bases have {vBasis.Length} and {dotBasis.Length} monomials; the cap is {GramCap}");
        var psi = squares.Power(k);
        var decrease = new GramIdentity(zero, [.. derivatives.Select(static v => v.Negate()), psi.Negate()], [new(one, dotBasis)]);

        var bounds = Enumerable.Range(0, monomials.Length).Select(i => new UnknownBound(i, new Rational(-10, 1), new Rational(10, 1))).ToImmutableArray();
        // λ is boxed too: an unstable or marginal field drives the optimum negative, and an unbounded direction there stalls the solver.
        var searchBounds = bounds.Add(new UnknownBound(lambdaIndex, new Rational(-10, 1), new Rational(10, 1)));
        var objective = Enumerable.Repeat(0.0, monomials.Length).Append(1.0).ToImmutableArray();
        var program = new GramProgram(n, unknowns, [normalization, positivity, decrease], objective, searchBounds, false);
        GramSolution solution;
        try
        {
            // An odd top degree of V' forces the top coefficients of V to vanish, which leaves zero Gram rows and no interior point.
            program = GramPrograms.DropForcedZeroRows(program);
            vBasis = program.Identities[1].Blocks[0].Basis;
            dotBasis = program.Identities[2].Blocks[0].Basis;
            positivity = program.Identities[1];
            solution = QuadraticModules.SolveLadder(program);
        }
        catch (PolynomialOptimizationRefusal refusal) when (refusal.Code == PolynomialOptimizationCodes.InfeasibleLinear)
        {
            return None(degree, homogeneous, 2 * k, null, $"coefficient matching has no solution: {refusal.Message}");
        }
        if (!solution.Converged)
            return new(PolynomialOptimizationCodes.NotConverged, degree, homogeneous, 2 * k, null, [], monomials, null, null,
                $"the semidefinite solver stopped with status {solution.Status}; no value is reported");
        var lambda = solution.Unknowns[lambdaIndex];
        var coefficients = solution.Unknowns.Take(monomials.Length).ToImmutableArray();
        var shape = $"{(homogeneous ? "homogeneous" : "mixed")} V of degree {degree}, margin ψ = (Σxᵢ²)^{k}";
        if (lambda > 0 && lambda <= LambdaTolerance)
            return new(PolynomialOptimizationCodes.LyapunovMarginSmall, degree, homogeneous, 2 * k, lambda, coefficients, monomials, null, null,
                $"the largest margin is λ = {lambda:G6}, positive but not above the tolerance {LambdaTolerance:G1}, for a {shape}; a margin this small is within the solver's accuracy, so V is not accepted. This is not evidence of instability");
        if (lambda <= LambdaTolerance)
            return None(degree, homogeneous, 2 * k, lambda, $"the largest margin is λ = {lambda:G6} ≤ {LambdaTolerance:G1} for a {shape}; this is not evidence of instability");

        // Exact step: fix a rational λ' below λ and look for a strictly feasible point with V free, then round every block and V together.
        foreach (var fraction in new[] { 0.999, 0.99, 0.9, 0.5 })
        {
            var exact = QuadraticModules.Floor(lambda * fraction);
            if (exact <= Rational.Zero) continue;
            var fixedDecrease = new GramIdentity(psi.Scale(-exact), [.. derivatives.Select(static v => v.Negate())], [new(one, dotBasis)]);
            var fixedProgram = new GramProgram(n, monomials.Length,
                [new(one.Negate(), [.. normal.Take(monomials.Length)], []), positivity with { Linear = [.. positivity.Linear.Take(monomials.Length)] }, fixedDecrease],
                [], [.. bounds], true);
            var outcome = SosCertificates.Certify(_ => fixedProgram, [], semidefiniteFallback: false);
            if (outcome.Certificate is { } certificate && GramPrograms.Verify(fixedProgram, certificate))
            {
                var v = monomials.Select((m, i) => ExactPolynomial.Term(m, certificate.Unknowns[i])).Aggregate(zero, static (s, t) => s.Add(t));
                return new(PolynomialOptimizationCodes.LyapunovExact, degree, homogeneous, 2 * k, lambda, coefficients, monomials, v, exact,
                    $"exact identities V − (1/1000)(Σxᵢ²)^{lowestV / 2} = σ₁ and −V' − {exact}·(Σxᵢ²)^{k} = σ₂ for a {shape}, so the origin is globally asymptotically stable (Lyapunov's theorem; V is radially unbounded); numeric λ = {lambda:G6}");
            }
        }
        return new(PolynomialOptimizationCodes.LyapunovNumeric, degree, homogeneous, 2 * k, lambda, coefficients, monomials, null, null,
            $"numeric margin λ = {lambda:G6} for a {shape}; no exact identity was recovered, so this is a numeric certificate only");
    }

    private static LyapunovResult None(int degree, bool homogeneous, int margin, double? lambda, string detail)
        => new(PolynomialOptimizationCodes.LyapunovNone, degree, homogeneous, margin, lambda, [], [], null, null, detail);

    /// <summary>∇(xᵐ)·f.</summary>
    internal static ExactPolynomial Derivative(Monomial m, IReadOnlyList<ExactPolynomial> field)
    {
        var n = field.Count;
        var result = ExactPolynomial.Zero(n);
        for (var i = 0; i < n; i++)
        {
            if (m[i] == 0) continue;
            var exponents = Enumerable.Range(0, n).Select(j => j == i ? m[j] - 1 : m[j]);
            result = result.Add(ExactPolynomial.Term(new Monomial(exponents), new Rational(m[i], 1)).Multiply(field[i]));
        }
        return result;
    }

    /// <summary>The largest number of sample points on the sphere in <see cref="Samples"/>.</summary>
    public const int SampleCap = 20000;

    /// <summary>
    /// min V and max V' over deterministic points on the sphere of the given radius: ±r for one variable, 4096 equally spaced angles on a circle,
    /// 4096 points of a Fibonacci lattice on a 2-sphere, and the nonzero points of a cube grid projected onto the sphere in higher dimension. The
    /// samples are a check independent of the sum-of-squares route and never a certificate.
    /// </summary>
    public static (double MinV, double[] MinPoint, double MaxDerivative, double[] MaxPoint, int Count) Samples(ExactPolynomial v, IReadOnlyList<ExactPolynomial> field, double radius)
    {
        var n = field.Count;
        var derivative = Derivative(v, field);
        var points = new List<double[]>();
        if (n == 1) { points.Add([radius]); points.Add([-radius]); }
        else if (n == 2)
            for (var k = 0; k < 4096; k++) { var a = 2 * Math.PI * k / 4096; points.Add([radius * Math.Cos(a), radius * Math.Sin(a)]); }
        else if (n == 3)
        {
            var golden = Math.PI * (3 - Math.Sqrt(5));
            for (var k = 0; k < 4096; k++)
            {
                var z = 1 - (2 * k + 1) / 4096.0;
                var rho = Math.Sqrt(1 - z * z);
                points.Add([radius * rho * Math.Cos(golden * k), radius * rho * Math.Sin(golden * k), radius * z]);
            }
        }
        else
        {
            var side = 1;
            while (Math.Pow(2 * side + 3, n) <= SampleCap) side++;
            var width = 2 * side + 1;
            var total = (long)Math.Pow(width, n);
            for (long code = 0; code < total; code++)
            {
                var x = new double[n];
                var c = code;
                for (var i = 0; i < n; i++) { x[i] = c % width - side; c /= width; }
                var norm = Math.Sqrt(x.Sum(static t => t * t));
                if (norm == 0) continue;
                points.Add([.. x.Select(t => radius * t / norm)]);
            }
        }
        double minV = double.PositiveInfinity, maxD = double.NegativeInfinity;
        double[] minPoint = points[0], maxPoint = points[0];
        foreach (var p in points)
        {
            var value = v.Evaluate(p);
            var rate = derivative.Evaluate(p);
            if (value < minV) { minV = value; minPoint = p; }
            if (rate > maxD) { maxD = rate; maxPoint = p; }
        }
        return (minV, minPoint, maxD, maxPoint, points.Count);
    }

    /// <summary>The derivative of a polynomial V along the field.</summary>
    public static ExactPolynomial Derivative(ExactPolynomial v, IReadOnlyList<ExactPolynomial> field)
        => v.Terms.Aggregate(ExactPolynomial.Zero(field.Count), (s, t) => s.Add(Derivative(t.Key, field).Scale(t.Value)));
}
