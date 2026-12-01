using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>A distinct zero of a denominator with its multiplicity. <see cref="Exact"/> is set when the zero is a Gaussian rational that was verified exactly.</summary>
internal sealed record Pole(Complex Value, ComplexRational? Exact, int Order);

/// <summary>
/// The distinct zeros of a polynomial with Gaussian-rational coefficients and their multiplicities. The multiplicities come from an exact square-free
/// decomposition, so each square-free part has simple zeros that the iteration can separate. A zero that is a Gaussian rational is recognised from continued
/// fraction convergents of the floating-point root and kept only when the polynomial vanishes there in exact arithmetic.
/// </summary>
internal static class PoleFinder
{
    private const int IterationLimit = 2000;
    private const long MaxDenominator = 1_000_000;

    /// <summary>The zeros, or null when the iteration did not converge for some square-free part.</summary>
    internal static List<Pole>? Find(ComplexPoly q)
    {
        var poles = new List<Pole>();
        foreach (var (factor, multiplicity) in ComplexPolyAlgebra.SquareFreeFactors(q))
        {
            var part = factor;
            if (part[0] == ComplexRational.Zero)
            {
                poles.Add(new Pole(Complex.Zero, ComplexRational.Zero, multiplicity));
                part = ComplexPolyAlgebra.DivRem(part, ComplexPolyAlgebra.Monomial(1)).Quotient;
            }
            if (part.Degree < 1) continue;
            var roots = Roots(part);
            if (roots is null) return null;
            foreach (var root in roots) poles.Add(new Pole(root, Rationalize(part, root), multiplicity));
        }
        return poles;
    }

    private static Complex[]? Roots(ComplexPoly p)
    {
        var n = p.Degree;
        var coefficients = Enumerable.Range(0, n + 1).Select(i => ComplexPoly.ToComplex(p[i])).ToArray();
        if (n == 1) return [-coefficients[0] / coefficients[1]];
        var monic = coefficients.Select(c => c / coefficients[n]).ToArray();
        var radius = 1 + monic.Take(n).Max(Complex.Abs);
        var z = Enumerable.Range(0, n).Select(k => Complex.FromPolarCoordinates(radius * 0.5, 2 * Math.PI * k / n + 0.4)).ToArray();
        var converged = false;
        for (var iteration = 0; iteration < IterationLimit && !converged; iteration++)
        {
            var change = 0.0;
            for (var i = 0; i < n; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < n; j++) if (j != i) denominator *= z[i] - z[j];
                if (denominator == Complex.Zero) denominator = new Complex(1e-300, 0);
                var step = Horner(monic, z[i]) / denominator;
                z[i] -= step;
                change = Math.Max(change, Complex.Abs(step));
            }
            converged = change <= 1e-15 * radius;
        }
        if (!converged) return null;
        var derivative = Enumerable.Range(1, n).Select(k => monic[k] * k).ToArray();
        for (var i = 0; i < n; i++)
            for (var k = 0; k < 3; k++)
            {
                var d = Horner(derivative, z[i]);
                if (d == Complex.Zero) break;
                var step = Horner(monic, z[i]) / d;
                if (!Complex.IsFinite(step)) break;
                z[i] -= step;
            }
        return z;
    }

    internal static Complex Horner(Complex[] c, Complex x)
    {
        var r = Complex.Zero;
        for (var i = c.Length - 1; i >= 0; i--) r = r * x + c[i];
        return r;
    }

    private static ComplexRational? Rationalize(ComplexPoly p, Complex root)
    {
        foreach (var re in Convergents(root.Real))
            foreach (var im in Convergents(root.Imaginary))
            {
                var candidate = new ComplexRational(re, im);
                // A convergent can be an exact zero of p that is a different root: 1 is the first convergent of √2, and i is a zero of (x² + 1)(x² + 2).
                // Only a candidate that is this root, to the accuracy of the polished approximation, may stand for it.
                if (Complex.Abs(ComplexPoly.ToComplex(candidate) - root) > 1e-9 * (1 + Complex.Abs(root))) continue;
                var shifted = p.Compose(candidate, Rational.One);
                if (shifted[0] == ComplexRational.Zero) return candidate;
            }
        return null;
    }

    /// <summary>Continued-fraction convergents of x with denominators up to a million, simplest first.</summary>
    private static IEnumerable<Rational> Convergents(double x)
    {
        if (!double.IsFinite(x)) yield break;
        BigInteger h0 = 1, h1 = (BigInteger)Math.Floor(x), k0 = 0, k1 = 1;
        var fraction = x - Math.Floor(x);
        yield return new Rational(h1, k1);
        for (var step = 0; step < 24 && fraction > 1e-12; step++)
        {
            var inverse = 1 / fraction;
            var a = (BigInteger)Math.Floor(inverse);
            fraction = inverse - Math.Floor(inverse);
            var h2 = a * h1 + h0;
            var k2 = a * k1 + k0;
            if (k2 > MaxDenominator) yield break;
            h0 = h1; h1 = h2; k0 = k1; k1 = k2;
            yield return new Rational(h1, k1);
        }
    }
}

/// <summary>Residues of a quotient of polynomials at a pole of known order, from Taylor shifts and a truncated power-series quotient.</summary>
internal static class PoleResidues
{
    /// <summary>The coefficients of w ↦ c(p + w), by repeated synthetic division.</summary>
    internal static Complex[] TaylorShift(Complex[] c, Complex p)
    {
        var a = (Complex[])c.Clone();
        var n = a.Length - 1;
        for (var i = 0; i < n; i++)
            for (var j = n - 1; j >= i; j--) a[j] += p * a[j + 1];
        return a;
    }

    internal static Complex[] Coefficients(ComplexPoly p) => Enumerable.Range(0, p.Degree + 1).Select(i => ComplexPoly.ToComplex(p[i])).ToArray();

    /// <summary>
    /// The residue at <paramref name="pole"/> of (num/den)·E, where E is an analytic factor given by its Taylor coefficients about the pole (null for none).
    /// den vanishes to order <c>pole.Order</c> there.
    /// </summary>
    internal static Complex Residue(ComplexPoly num, ComplexPoly den, Pole pole, Complex[]? analytic = null)
    {
        var m = pole.Order;
        var n = TaylorShift(Coefficients(num), pole.Value);
        var dAll = TaylorShift(Coefficients(den), pole.Value);
        var d = dAll.Skip(m).ToArray();
        if (d.Length == 0 || d[0] == Complex.Zero) return Complex.NaN;
        var q = new Complex[m];
        for (var k = 0; k < m; k++)
        {
            var s = k < n.Length ? n[k] : Complex.Zero;
            for (var j = 1; j <= k && j < d.Length; j++) s -= d[j] * q[k - j];
            q[k] = s / d[0];
        }
        if (analytic is null) return q[m - 1];
        var total = Complex.Zero;
        for (var k = 0; k < m; k++) total += q[k] * (m - 1 - k < analytic.Length ? analytic[m - 1 - k] : Complex.Zero);
        return total;
    }

    /// <summary>The exact residue of num/den at an exact pole, in Gaussian-rational arithmetic.</summary>
    internal static ComplexRational ResidueExact(ComplexPoly num, ComplexPoly den, ComplexRational centre, int order)
    {
        var n = num.Compose(centre, Rational.One);
        var d = den.Compose(centre, Rational.One);
        var series = GaussianSeries.Divide(n.Coefficients, d.Coefficients.Skip(order).ToArray(), order);
        return series[order - 1];
    }

    /// <summary>The first <paramref name="count"/> Taylor coefficients of e^{i a z} about p.</summary>
    internal static Complex[] ExponentialSeries(double a, Complex p, int count)
    {
        var scale = Complex.Exp(Complex.ImaginaryOne * a * p);
        var r = new Complex[count];
        var term = Complex.One;
        for (var k = 0; k < count; k++)
        {
            r[k] = scale * term;
            term *= Complex.ImaginaryOne * a / (k + 1);
        }
        return r;
    }

    /// <summary>The argument of p in [0, 2π).</summary>
    internal static double ArgumentTwoPi(Complex p)
    {
        var a = Math.Atan2(p.Imaginary, p.Real);
        return a < 0 ? a + 2 * Math.PI : a;
    }

    /// <summary>Taylor coefficients about p of z^(β) with the argument of z in (0, 2π), up to <paramref name="count"/> terms.</summary>
    internal static Complex[] PowerSeries(double beta, Complex p, int count)
    {
        var lead = Complex.Exp(beta * new Complex(Math.Log(Complex.Abs(p)), ArgumentTwoPi(p)));
        var r = new Complex[count];
        var binomial = 1.0;
        var pk = Complex.One;
        for (var k = 0; k < count; k++)
        {
            r[k] = lead * binomial / pk;
            binomial *= (beta - k) / (k + 1);
            pk *= p;
        }
        return r;
    }

    /// <summary>Taylor coefficients about p of (log z)^power, with the argument of z in (0, 2π), for power 1 or 2.</summary>
    internal static Complex[] LogSeries(Complex p, int power, int count)
    {
        var log = new Complex[count];
        log[0] = new Complex(Math.Log(Complex.Abs(p)), ArgumentTwoPi(p));
        var pk = Complex.One;
        for (var k = 1; k < count; k++)
        {
            pk *= p;
            log[k] = (k % 2 == 1 ? 1.0 : -1.0) / (k * pk);
        }
        if (power == 1) return log;
        var square = new Complex[count];
        for (var i = 0; i < count; i++)
            for (var j = 0; i + j < count; j++) square[i + j] += log[i] * log[j];
        return square;
    }
}
