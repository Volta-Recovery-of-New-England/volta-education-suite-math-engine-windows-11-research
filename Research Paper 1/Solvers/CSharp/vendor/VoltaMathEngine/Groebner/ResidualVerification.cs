using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.Groebner;

/// <summary>A Gaussian rational a + b·i, for evaluating polynomials exactly at typed complex points.</summary>
public readonly record struct GaussianRational(Rational Re, Rational Im)
{
    public static GaussianRational Zero => new(Rational.Zero, Rational.Zero);
    public static GaussianRational One => new(Rational.One, Rational.Zero);
    public static GaussianRational operator +(GaussianRational a, GaussianRational b) => new(a.Re + b.Re, a.Im + b.Im);
    public static GaussianRational operator -(GaussianRational a, GaussianRational b) => new(a.Re - b.Re, a.Im - b.Im);
    public static GaussianRational operator -(GaussianRational a) => new(-a.Re, -a.Im);
    public static GaussianRational operator *(GaussianRational a, GaussianRational b) => new(a.Re * b.Re - a.Im * b.Im, a.Re * b.Im + a.Im * b.Re);
    public static GaussianRational operator /(GaussianRational a, GaussianRational b)
    {
        var d = b.Re * b.Re + b.Im * b.Im;
        if (d == Rational.Zero) throw new DivideByZeroException("division by zero");
        return new((a.Re * b.Re + a.Im * b.Im) / d, (a.Im * b.Re - a.Re * b.Im) / d);
    }
    public Rational ModulusSquared => Re * Re + Im * Im;
    public bool IsZero => Re == Rational.Zero && Im == Rational.Zero;
    public Complex ToComplex() => new(Re.ToDouble(), Im.ToDouble());
}

public sealed record PointResidual(int Index, Rational MaxModulusSquared, double MaxResidual, double Condition, bool Singular);

public sealed record ResidualReport(string Verdict, bool Certified, double MaxResidual, int Points, int Distinct, int QuotientDimension, bool CountOk,
    IReadOnlyList<PointResidual> PerPoint, int Digits);

/// <summary>
/// Residual verification of solutions of a polynomial system: every input polynomial evaluated at every point exactly (typed points are exact
/// Gaussian rationals; the engine's own solutions are checked on their exact algebraic description), the count of points against the number of
/// distinct solutions, and a Jacobian condition estimate per point.
/// </summary>
public static class ResidualVerification
{
    /// <summary>A singular value below this fraction of the largest counts as zero: the Jacobian is singular and the condition is infinite.</summary>
    public const double SingularThreshold = 1e-12;

    public static GaussianRational Evaluate(ExactPolynomial f, IReadOnlyList<GaussianRational> point)
    {
        var sum = GaussianRational.Zero;
        foreach (var (m, c) in f.Terms)
        {
            var term = new GaussianRational(c, Rational.Zero);
            for (var i = 0; i < f.Variables; i++)
                for (var e = 0; e < m[i]; e++) term *= point[i];
            sum += term;
        }
        return sum;
    }

    /// <summary>σmax/σmin of the Jacobian at a point; infinite when the smallest singular value is below the threshold (a multiple solution).</summary>
    public static (double Condition, bool Singular) Condition(IReadOnlyList<ExactPolynomial> system, IReadOnlyList<Complex> point)
    {
        var n = point.Count;
        var jacobian = new Complex[system.Count, n];
        var exactPoint = point.ToArray();
        for (var r = 0; r < system.Count; r++)
            for (var c = 0; c < n; c++) jacobian[r, c] = EvaluateDouble(system[r].Derivative(c), exactPoint);
        var singular = LinearAlgebra.Perturbation.ComplexSingularValues(jacobian);
        if (singular is null || singular.Length < n) return (double.PositiveInfinity, true);
        var largest = singular[0];
        var smallest = singular[n - 1];
        if (largest == 0 || smallest <= SingularThreshold * largest) return (double.PositiveInfinity, true);
        return (largest / smallest, false);
    }

    private static Complex EvaluateDouble(ExactPolynomial f, Complex[] point)
    {
        var sum = Complex.Zero;
        foreach (var (m, c) in f.Terms)
        {
            Complex term = c.ToDouble();
            for (var i = 0; i < f.Variables; i++) if (m[i] > 0) term *= Complex.Pow(point[i], m[i]);
            sum += term;
        }
        return sum;
    }

    /// <summary>
    /// Typed points: residuals are exact values at the typed coordinates. The verdict is residual-too-large when max |fᵢ(p)| > 10^−digits, then
    /// count-mismatch when the number of distinct points differs from the number of distinct solutions, then ill-conditioned when a finite
    /// condition estimate exceeds 10^digits (a residual of 10^−digits then says nothing about the distance to a solution); otherwise certified
    /// when every residual is exactly 0 and numerical when not. An infinite estimate (a multiple solution) is reported, not treated as a failure.
    /// </summary>
    public static ResidualReport VerifyPoints(IReadOnlyList<ExactPolynomial> system, IReadOnlyList<GaussianRational[]> points, ZeroDimensionalAnalysis analysis, int digits)
    {
        var threshold = new Rational(1, BigInteger.Pow(10, 2 * digits));
        var per = new List<PointResidual>();
        for (var p = 0; p < points.Count; p++)
        {
            var worst = system.Select(f => Evaluate(f, points[p]).ModulusSquared).DefaultIfEmpty(Rational.Zero).Max();
            var (condition, singular) = Condition(system, [.. points[p].Select(static z => z.ToComplex())]);
            per.Add(new(p + 1, worst, Math.Sqrt(worst.ToDouble()), condition, singular));
        }
        var distinctTyped = points.Select(static p => string.Join(";", p.Select(static z => $"{z.Re}|{z.Im}"))).Distinct(StringComparer.Ordinal).Count();
        var maxSquared = per.Select(static r => r.MaxModulusSquared).DefaultIfEmpty(Rational.Zero).Max();
        var countOk = distinctTyped == analysis.Distinct && distinctTyped == points.Count;
        var allZero = maxSquared == Rational.Zero;
        string verdict;
        if (maxSquared > threshold) verdict = GroebnerCodes.ResidualTooLarge;
        else if (!countOk) verdict = GroebnerCodes.CountMismatch;
        else if (per.Any(r => !r.Singular && r.Condition > Math.Pow(10, digits))) verdict = GroebnerCodes.IllConditioned;
        else verdict = allZero ? GroebnerCodes.Certified : GroebnerCodes.Numerical;
        return new(verdict, verdict == GroebnerCodes.Certified, Math.Sqrt(maxSquared.ToDouble()), points.Count, analysis.Distinct, analysis.QuotientDimension, countOk, per, digits);
    }

    /// <summary>
    /// The engine's own solutions: each input polynomial reduces to 0 modulo h(T) after substituting xᵢ = gᵢ(T), an exact identity, so every
    /// residual is exactly 0 and the verdict is certified; the count is N distinct points from h of degree N, checked against the quotient.
    /// </summary>
    public static ResidualReport VerifyAnalysis(IReadOnlyList<ExactPolynomial> system, ZeroDimensionalAnalysis analysis, IReadOnlyList<SolutionPoint> points)
    {
        var residualsZero = system.All(f => ZeroDimensional.Compose(f, analysis.Coordinates, analysis.H).Length == 0);
        var per = points.Select((p, i) =>
        {
            var (condition, singular) = Condition(system, p.Coordinates);
            return new PointResidual(i + 1, Rational.Zero, 0, condition, singular);
        }).ToList();
        var countOk = points.Count == analysis.Distinct && Univariate.Degree(analysis.H) == analysis.Distinct
            && points.Sum(static p => p.Multiplicity) == analysis.QuotientDimension;
        var verdict = !residualsZero ? GroebnerCodes.ResidualTooLarge : !countOk ? GroebnerCodes.CountMismatch : GroebnerCodes.Certified;
        return new(verdict, verdict == GroebnerCodes.Certified, 0, points.Count, analysis.Distinct, analysis.QuotientDimension, countOk, per, ZeroDimensional.MaximumCertifiedDigits);
    }
}
