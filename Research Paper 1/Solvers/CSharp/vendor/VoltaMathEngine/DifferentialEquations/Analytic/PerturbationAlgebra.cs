using System.Numerics;
using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Arrays of the exact number types start filled with zero: a default Rational has a zero denominator.</summary>
internal static class PerturbationFill
{
    internal static PerturbationGaussian[] Gaussians(int length)
    {
        var a = new PerturbationGaussian[length];
        Array.Fill(a, PerturbationGaussian.Zero);
        return a;
    }

    internal static Rational[] Rationals(int length)
    {
        var a = new Rational[length];
        Array.Fill(a, Rational.Zero);
        return a;
    }
}

/// <summary>An exact complex number with rational real and imaginary parts.</summary>
internal readonly record struct PerturbationGaussian(Rational Re, Rational Im)
{
    internal static PerturbationGaussian Zero => new(Rational.Zero, Rational.Zero);
    internal static PerturbationGaussian One => new(Rational.One, Rational.Zero);
    internal static PerturbationGaussian ImaginaryUnit => new(Rational.Zero, Rational.One);
    internal static PerturbationGaussian Of(Rational re) => new(re, Rational.Zero);
    internal static PerturbationGaussian Of(long n) => new(new Rational(n, 1), Rational.Zero);

    internal bool IsZero => Re == Rational.Zero && Im == Rational.Zero;
    internal bool IsReal => Im == Rational.Zero;

    public static PerturbationGaussian operator +(PerturbationGaussian a, PerturbationGaussian b) => new(a.Re + b.Re, a.Im + b.Im);
    public static PerturbationGaussian operator -(PerturbationGaussian a, PerturbationGaussian b) => new(a.Re - b.Re, a.Im - b.Im);
    public static PerturbationGaussian operator -(PerturbationGaussian a) => new(-a.Re, -a.Im);
    public static PerturbationGaussian operator *(PerturbationGaussian a, PerturbationGaussian b) => new(a.Re * b.Re - a.Im * b.Im, a.Re * b.Im + a.Im * b.Re);
    public static PerturbationGaussian operator *(PerturbationGaussian a, Rational k) => new(a.Re * k, a.Im * k);

    internal PerturbationGaussian Conjugate => new(Re, -Im);

    /// <summary>The reciprocal; the argument must be nonzero.</summary>
    internal PerturbationGaussian Reciprocal()
    {
        var norm = Re * Re + Im * Im;
        return new(Re / norm, -Im / norm);
    }

    public static PerturbationGaussian operator /(PerturbationGaussian a, PerturbationGaussian b) => a * b.Reciprocal();

    internal Complex ToComplex() => new(Re.ToDouble(), Im.ToDouble());

    public override string ToString() => Im == Rational.Zero ? Re.ToString() : $"({Re}+{Im}i)";
}

/// <summary>
/// The ring of exponential polynomials Σ p_λ(t)·e^{λt} with Gaussian-rational exponents λ and Gaussian-rational polynomial coefficients.
/// It is closed under sums, products and differentiation, and it holds every hierarchy solution of a constant-coefficient linear operator with
/// exponential, trigonometric or polynomial forcing.
/// </summary>
internal sealed class PerturbationExpPoly
{
    private readonly Dictionary<PerturbationGaussian, PerturbationGaussian[]> _terms;

    private PerturbationExpPoly(Dictionary<PerturbationGaussian, PerturbationGaussian[]> terms)
    {
        _terms = [];
        foreach (var (lambda, coefficients) in terms)
        {
            var length = coefficients.Length;
            while (length > 0 && coefficients[length - 1].IsZero) length--;
            if (length > 0) _terms[lambda] = coefficients[..length];
        }
    }

    internal static PerturbationExpPoly Zero { get; } = new([]);

    internal static PerturbationExpPoly Constant(PerturbationGaussian c) => Term(PerturbationGaussian.Zero, [c]);

    internal static PerturbationExpPoly Constant(Rational c) => Constant(PerturbationGaussian.Of(c));

    /// <summary>The single term p(t)·e^{λt} with coefficients lowest degree first.</summary>
    internal static PerturbationExpPoly Term(PerturbationGaussian lambda, PerturbationGaussian[] polynomial) => new(new() { [lambda] = polynomial });

    /// <summary>Re(c)·cos(kt) − Im(c)·sin(kt) written as (c/2)e^{ikt} + (c̄/2)e^{−ikt}, a real function.</summary>
    internal static PerturbationExpPoly Harmonic(int k, PerturbationGaussian c)
    {
        if (k == 0) return Constant(PerturbationGaussian.Of(c.Re));
        var half = new Rational(1, 2);
        return Term(new(Rational.Zero, new Rational(k, 1)), [c * half]).Add(Term(new(Rational.Zero, new Rational(-k, 1)), [c.Conjugate * half]));
    }

    internal bool IsZero => _terms.Count == 0;

    internal IReadOnlyDictionary<PerturbationGaussian, PerturbationGaussian[]> Terms => _terms;

    internal PerturbationGaussian Coefficient(PerturbationGaussian lambda, int degree) =>
        _terms.TryGetValue(lambda, out var c) && degree >= 0 && degree < c.Length ? c[degree] : PerturbationGaussian.Zero;

    internal PerturbationExpPoly Add(PerturbationExpPoly other)
    {
        var result = _terms.ToDictionary(kv => kv.Key, kv => kv.Value);
        foreach (var (lambda, c) in other._terms)
        {
            if (!result.TryGetValue(lambda, out var existing)) { result[lambda] = c; continue; }
            var sum = PerturbationFill.Gaussians(Math.Max(existing.Length, c.Length));
            for (var i = 0; i < sum.Length; i++)
                sum[i] = (i < existing.Length ? existing[i] : PerturbationGaussian.Zero) + (i < c.Length ? c[i] : PerturbationGaussian.Zero);
            result[lambda] = sum;
        }
        return new(result);
    }

    internal PerturbationExpPoly Negate() => Scale(PerturbationGaussian.Of(-1));

    internal PerturbationExpPoly Subtract(PerturbationExpPoly other) => Add(other.Negate());

    internal PerturbationExpPoly Scale(PerturbationGaussian k) =>
        new(_terms.ToDictionary(kv => kv.Key, kv => kv.Value.Select(c => c * k).ToArray()));

    internal PerturbationExpPoly Scale(Rational k) => Scale(PerturbationGaussian.Of(k));

    internal PerturbationExpPoly Multiply(PerturbationExpPoly other)
    {
        var result = new Dictionary<PerturbationGaussian, PerturbationGaussian[]>();
        foreach (var (l1, c1) in _terms)
            foreach (var (l2, c2) in other._terms)
            {
                var lambda = l1 + l2;
                if (!result.TryGetValue(lambda, out var acc)) result[lambda] = acc = PerturbationFill.Gaussians(c1.Length + c2.Length - 1);
                else if (acc.Length < c1.Length + c2.Length - 1)
                {
                    var grown = PerturbationFill.Gaussians(c1.Length + c2.Length - 1);
                    Array.Copy(acc, grown, acc.Length);
                    result[lambda] = acc = grown;
                }
                for (var i = 0; i < c1.Length; i++)
                    for (var j = 0; j < c2.Length; j++)
                        acc[i + j] += c1[i] * c2[j];
            }
        return new(result);
    }

    internal PerturbationExpPoly Derivative()
    {
        var result = new Dictionary<PerturbationGaussian, PerturbationGaussian[]>();
        foreach (var (lambda, c) in _terms)
        {
            // d/dt [p e^{λt}] = (p' + λp) e^{λt}.
            var d = PerturbationFill.Gaussians(c.Length);
            for (var i = 0; i < c.Length; i++)
            {
                d[i] = c[i] * lambda;
                if (i + 1 < c.Length) d[i] += c[i + 1] * new Rational(i + 1, 1);
            }
            result[lambda] = d;
        }
        return new(result);
    }

    /// <summary>Complex conjugate; a function is real exactly when it equals its conjugate.</summary>
    internal PerturbationExpPoly Conjugate() =>
        new(_terms.ToDictionary(kv => kv.Key.Conjugate, kv => kv.Value.Select(c => c.Conjugate).ToArray()));

    internal bool IsReal => SameAs(Conjugate());

    internal bool SameAs(PerturbationExpPoly other) => Subtract(other).IsZero;

    internal PerturbationGaussian ValueAtZero() => _terms.Values.Aggregate(PerturbationGaussian.Zero, (s, c) => s + c[0]);

    internal PerturbationGaussian DerivativeAtZero() => Derivative().ValueAtZero();

    /// <summary>The real part of the function at t, evaluated in double precision. A numerical view only.</summary>
    internal double EvaluateReal(double t)
    {
        var total = Complex.Zero;
        foreach (var (lambda, c) in _terms)
        {
            var poly = Complex.Zero;
            for (var i = c.Length - 1; i >= 0; i--) poly = poly * t + c[i].ToComplex();
            total += poly * Complex.Exp(lambda.ToComplex() * t);
        }
        return total.Real;
    }

    /// <summary>Whether any exponent is not real, that is, the function oscillates.</summary>
    internal bool Oscillates => _terms.Keys.Any(l => l.Im != Rational.Zero);

    /// <summary>The dominant large-t behaviour as (largest real exponent, polynomial degree there); larger compares as faster growth.</summary>
    internal (Rational Exponent, int Degree)? Growth()
    {
        if (_terms.Count == 0) return null;
        var top = _terms.Keys.Max(l => l.Re);
        var degree = _terms.Where(kv => kv.Key.Re == top).Max(kv => kv.Value.Length - 1);
        return (top, degree);
    }

    internal static int CompareGrowth((Rational Exponent, int Degree) a, (Rational Exponent, int Degree) b) =>
        a.Exponent != b.Exponent ? a.Exponent.CompareTo(b.Exponent) : a.Degree.CompareTo(b.Degree);

    /// <summary>The coefficient polynomial of the exponent λ, lowest degree first, or an empty array.</summary>
    internal PerturbationGaussian[] Polynomial(PerturbationGaussian lambda) => _terms.TryGetValue(lambda, out var c) ? c : [];

    public override string ToString()
    {
        if (_terms.Count == 0) return "0";
        var sb = new StringBuilder();
        foreach (var (lambda, c) in _terms.OrderBy(kv => kv.Key.Re).ThenBy(kv => kv.Key.Im))
        {
            if (sb.Length > 0) sb.Append(" + ");
            sb.Append('[').Append(string.Join(",", c.Select(x => x.ToString()))).Append("]e^(").Append(lambda).Append("t)");
        }
        return sb.ToString();
    }
}

/// <summary>A polynomial in two variables y and y′ with exact rational coefficients, used as the weakly nonlinear term.</summary>
internal sealed class PerturbationNonlinearity
{
    private readonly List<(int PowerY, int PowerDy, Rational Coefficient)> _terms;

    internal PerturbationNonlinearity(IEnumerable<(int PowerY, int PowerDy, Rational Coefficient)> terms)
    {
        var merged = new Dictionary<(int, int), Rational>();
        foreach (var (i, j, c) in terms)
        {
            if (i < 0 || j < 0) throw new ArgumentException("Exponents must be nonnegative.", nameof(terms));
            merged[(i, j)] = merged.TryGetValue((i, j), out var existing) ? existing + c : c;
        }
        _terms = [.. merged.Where(kv => kv.Value != Rational.Zero).OrderBy(kv => kv.Key.Item1).ThenBy(kv => kv.Key.Item2).Select(kv => (kv.Key.Item1, kv.Key.Item2, kv.Value))];
    }

    internal static PerturbationNonlinearity None { get; } = new([]);

    internal IReadOnlyList<(int PowerY, int PowerDy, Rational Coefficient)> Terms => _terms;

    internal bool IsZero => _terms.Count == 0;

    internal int TotalDegree => _terms.Count == 0 ? 0 : _terms.Max(t => t.PowerY + t.PowerDy);
}

/// <summary>Truncated power series in the small parameter whose coefficients are exponential polynomials.</summary>
internal static class PerturbationSeries
{
    internal static PerturbationExpPoly[] Multiply(PerturbationExpPoly[] a, PerturbationExpPoly[] b, int length)
    {
        var result = Enumerable.Repeat(PerturbationExpPoly.Zero, length).ToArray();
        for (var i = 0; i < Math.Min(a.Length, length); i++)
            for (var j = 0; i + j < length && j < b.Length; j++)
                result[i + j] = result[i + j].Add(a[i].Multiply(b[j]));
        return result;
    }

    internal static PerturbationExpPoly[] One(int length)
    {
        var result = Enumerable.Repeat(PerturbationExpPoly.Zero, length).ToArray();
        if (length > 0) result[0] = PerturbationExpPoly.Constant(Rational.One);
        return result;
    }

    /// <summary>The first length coefficients of f(y, y′) for series y and y′ (each given by its own first coefficients).</summary>
    internal static PerturbationExpPoly[] Evaluate(PerturbationNonlinearity f, PerturbationExpPoly[] y, PerturbationExpPoly[] dy, int length)
    {
        var result = Enumerable.Repeat(PerturbationExpPoly.Zero, length).ToArray();
        if (length == 0 || f.IsZero) return result;
        var maxY = f.Terms.Max(t => t.PowerY);
        var maxDy = f.Terms.Max(t => t.PowerDy);
        var powersY = new List<PerturbationExpPoly[]> { One(length) };
        for (var k = 1; k <= maxY; k++) powersY.Add(Multiply(powersY[^1], y, length));
        var powersDy = new List<PerturbationExpPoly[]> { One(length) };
        for (var k = 1; k <= maxDy; k++) powersDy.Add(Multiply(powersDy[^1], dy, length));
        foreach (var (i, j, c) in f.Terms)
        {
            var product = Multiply(powersY[i], powersDy[j], length);
            for (var m = 0; m < length; m++) result[m] = result[m].Add(product[m].Scale(c));
        }
        return result;
    }
}

/// <summary>The constant-coefficient linear operator p2·D² + p1·D + p0 acting on functions of one variable, with exact solution of its forced equations.</summary>
internal sealed class PerturbationLinearOperator
{
    internal PerturbationLinearOperator(Rational p0, Rational p1, Rational p2)
    {
        P0 = p0;
        P1 = p1;
        P2 = p2;
    }

    internal Rational P0 { get; }
    internal Rational P1 { get; }
    internal Rational P2 { get; }

    internal int Order => P2 != Rational.Zero ? 2 : P1 != Rational.Zero ? 1 : 0;

    internal PerturbationExpPoly Apply(PerturbationExpPoly y)
    {
        var result = y.Scale(P0);
        if (P1 != Rational.Zero || P2 != Rational.Zero) result = result.Add(y.Derivative().Scale(P1));
        if (P2 != Rational.Zero) result = result.Add(y.Derivative().Derivative().Scale(P2));
        return result;
    }

    /// <summary>The characteristic roots with multiplicity, or a reason when they are not Gaussian rationals.</summary>
    internal bool TryRoots(out List<(PerturbationGaussian Root, int Multiplicity)> roots, out string reason)
    {
        roots = [];
        reason = "";
        switch (Order)
        {
            case 0:
                reason = "unsupported:operator-has-no-homogeneous-solutions";
                return false;
            case 1:
                roots.Add((PerturbationGaussian.Of(-P0 / P1), 1));
                return true;
        }
        var disc = P1 * P1 - new Rational(4, 1) * P2 * P0;
        var twoA = new Rational(2, 1) * P2;
        if (disc == Rational.Zero) { roots.Add((PerturbationGaussian.Of(-P1 / twoA), 2)); return true; }
        var magnitude = disc < Rational.Zero ? -disc : disc;
        if (!PolynomialFactoring.TryRationalSquareRoot(magnitude, out var root))
        {
            reason = "unsupported:characteristic-roots-not-gaussian-rational";
            return false;
        }
        if (disc > Rational.Zero)
        {
            roots.Add((PerturbationGaussian.Of((-P1 + root) / twoA), 1));
            roots.Add((PerturbationGaussian.Of((-P1 - root) / twoA), 1));
        }
        else
        {
            roots.Add((new(-P1 / twoA, root / twoA), 1));
            roots.Add((new(-P1 / twoA, -root / twoA), 1));
        }
        return true;
    }

    /// <summary>
    /// A particular solution of L y = rhs, term by term. For a term p(t)e^{λt} the substitution y = q(t)e^{λt} gives L(λ+D)q = p, solved by a downward
    /// recurrence on the coefficients; when λ is a characteristic root of multiplicity m the answer gains m extra degrees (resonance).
    /// </summary>
    internal PerturbationExpPoly Particular(PerturbationExpPoly rhs)
    {
        var result = PerturbationExpPoly.Zero;
        foreach (var (lambda, p) in rhs.Terms)
        {
            var c = new[]
            {
                PerturbationGaussian.Of(P0) + PerturbationGaussian.Of(P1) * lambda + PerturbationGaussian.Of(P2) * (lambda * lambda),
                PerturbationGaussian.Of(P1) + PerturbationGaussian.Of(P2 * new Rational(2, 1)) * lambda,
                PerturbationGaussian.Of(P2),
            };
            var m = 0;
            while (c[m].IsZero) m++;
            var u = PerturbationFill.Gaussians(p.Length);
            for (var k = p.Length - 1; k >= 0; k--)
            {
                var sum = p[k];
                for (var j = 1; m + j <= 2; j++)
                {
                    if (k + j >= p.Length) continue;
                    sum -= c[m + j] * u[k + j] * FallingFactorialRatio(k, j);
                }
                u[k] = sum / c[m];
            }
            var q = u;
            for (var repeat = 0; repeat < m; repeat++)
            {
                var integral = PerturbationFill.Gaussians(q.Length + 1);
                for (var i = 0; i < q.Length; i++) integral[i + 1] = q[i] * new Rational(1, i + 1);
                q = integral;
            }
            result = result.Add(PerturbationExpPoly.Term(lambda, q));
        }
        return result;
    }

    /// <summary>(k+j)!/k!, the factor produced by differentiating t^{k+j} j times and reading the t^k coefficient.</summary>
    private static Rational FallingFactorialRatio(int k, int j)
    {
        var value = Rational.One;
        for (var i = 1; i <= j; i++) value = value * new Rational(k + i, 1);
        return value;
    }

    /// <summary>
    /// The solution of L y = rhs with y(0) = value and (for a second-order operator) y′(0) = slope: a particular solution plus the homogeneous
    /// combination fitted to the data. The reason is set when the characteristic roots are not exactly representable.
    /// </summary>
    internal PerturbationExpPoly? Solve(PerturbationExpPoly rhs, PerturbationGaussian value, PerturbationGaussian slope, out string reason)
    {
        reason = "";
        if (!TryRoots(out var roots, out reason)) return null;
        var particular = Particular(rhs);
        var basis = new List<PerturbationExpPoly>();
        foreach (var (root, multiplicity) in roots)
            for (var k = 0; k < multiplicity; k++)
            {
                var poly = PerturbationFill.Gaussians(k + 1);
                poly[k] = PerturbationGaussian.One;
                basis.Add(PerturbationExpPoly.Term(root, poly));
            }
        var targetValue = value - particular.ValueAtZero();
        if (basis.Count == 1)
            return particular.Add(basis[0].Scale(targetValue / basis[0].ValueAtZero()));
        var targetSlope = slope - particular.DerivativeAtZero();
        var a = basis[0].ValueAtZero();
        var b = basis[1].ValueAtZero();
        var cc = basis[0].DerivativeAtZero();
        var d = basis[1].DerivativeAtZero();
        var det = a * d - b * cc;
        var x = (targetValue * d - b * targetSlope) / det;
        var y = (a * targetSlope - cc * targetValue) / det;
        return particular.Add(basis[0].Scale(x)).Add(basis[1].Scale(y));
    }
}
