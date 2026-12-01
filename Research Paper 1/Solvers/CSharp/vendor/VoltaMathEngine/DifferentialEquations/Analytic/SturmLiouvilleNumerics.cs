using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Exact-to-double conversion and double-precision evaluators for exact rational data.</summary>
internal static class SturmLiouvilleNumerics
{
    /// <summary>Converts without overflowing on large numerators or denominators by shifting both down together.</summary>
    internal static double ToDouble(Rational r)
    {
        var n = r.Numerator;
        var d = r.Denominator;
        var bits = Math.Max(n.GetBitLength(), d.GetBitLength());
        if (bits > 1000)
        {
            var shift = (int)(bits - 1000);
            n >>= shift;
            d >>= shift;
            if (d.IsZero) return n.Sign >= 0 ? double.PositiveInfinity : double.NegativeInfinity;
        }
        return (double)n / (double)d;
    }

    /// <summary>A rational function evaluated in double precision by Horner's rule on both polynomials.</summary>
    internal static Func<double, double> Evaluator(RFunc f)
    {
        var num = f.Num.Coefficients.Select(ToDouble).ToArray();
        var den = f.Den.Coefficients.Select(ToDouble).ToArray();
        return x =>
        {
            var a = 0.0;
            for (var i = num.Length - 1; i >= 0; i--) a = a * x + num[i];
            var b = 0.0;
            for (var i = den.Length - 1; i >= 0; i--) b = b * x + den[i];
            return a / b;
        };
    }

    internal static Func<double, double> Evaluator(RPoly f) => Evaluator(RFunc.FromPoly(f));

    /// <summary>True when the rational function is a constant; the constant is returned.</summary>
    internal static bool TryConstant(RFunc f, out Rational value)
    {
        value = Rational.Zero;
        if (f.Den.Degree > 0 || f.Num.Degree > 0) return false;
        value = f.Num.IsZero ? Rational.Zero : f.Num[0] / f.Den[0];
        return true;
    }
}

/// <summary>Exact counting of distinct real roots of a rational polynomial by a Sturm sequence.</summary>
internal static class SturmLiouvilleRealRoots
{
    /// <summary>The number of distinct real roots of a nonzero polynomial in the closed interval [lo, hi].</summary>
    internal static int CountDistinctRoots(RPoly f, Rational lo, Rational hi)
    {
        if (f.IsZero) throw new ArgumentException("The zero polynomial has every point as a root.", nameof(f));
        if (f.Degree == 0) return 0;
        var g = RPoly.Gcd(f, f.Derivative());
        var squareFree = g.Degree > 0 ? f.DivRem(g).Quotient : f;
        var seq = new List<RPoly> { squareFree, squareFree.Derivative() };
        while (true)
        {
            var rem = seq[^2].DivRem(seq[^1]).Remainder;
            if (rem.IsZero) break;
            seq.Add(rem.Neg());
        }
        var atLo = squareFree.Evaluate(lo) == Rational.Zero ? 1 : 0;
        return atLo + Variations(seq, lo) - Variations(seq, hi);
    }

    /// <summary>The number of distinct real roots strictly inside (lo, hi).</summary>
    internal static int CountInterior(RPoly f, Rational lo, Rational hi)
    {
        if (f.IsZero) throw new ArgumentException("The zero polynomial has every point as a root.", nameof(f));
        var total = CountDistinctRoots(f, lo, hi);
        if (f.Evaluate(lo) == Rational.Zero) total--;
        if (f.Evaluate(hi) == Rational.Zero) total--;
        return total;
    }

    private static int Variations(List<RPoly> seq, Rational x)
    {
        var count = 0;
        var previous = 0;
        foreach (var s in seq)
        {
            var sign = s.Evaluate(x).Numerator.Sign;
            if (sign == 0) continue;
            if (previous != 0 && sign != previous) count++;
            previous = sign;
        }
        return count;
    }
}

/// <summary>Outcome of one adaptive integration: the final state and honest accounting of the work and the local error estimates.</summary>
internal sealed record SturmLiouvilleIntegration(double[] State, double ErrorEstimate, int AcceptedSteps, int RejectedSteps, bool Converged);

/// <summary>
/// An adaptive embedded Runge-Kutta integrator (Dormand-Prince fifth order with an embedded fourth-order estimate and local extrapolation).
/// The accumulated local error estimate is a heuristic indicator of accuracy, not a verified bound.
/// </summary>
internal static class SturmLiouvilleIntegrator
{
    private static readonly double[] C = [0, 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9, 1, 1];
    private static readonly double[][] A =
    [
        [],
        [1.0 / 5],
        [3.0 / 40, 9.0 / 40],
        [44.0 / 45, -56.0 / 15, 32.0 / 9],
        [19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729],
        [9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656],
        [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84],
    ];
    private static readonly double[] B5 = [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84, 0];
    private static readonly double[] B4 = [5179.0 / 57600, 0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100, 1.0 / 40];

    /// <summary>Integrates y' = f(x, y) from x0 to x1 (either direction). The observer sees every accepted step.</summary>
    internal static SturmLiouvilleIntegration Integrate(
        Func<double, double[], double[]> f, double x0, double[] y0, double x1, double relativeTolerance, double absoluteTolerance,
        Action<double, double[]>? onStep = null, int maxSteps = 4_000_000)
    {
        var n = y0.Length;
        var y = (double[])y0.Clone();
        var x = x0;
        var direction = Math.Sign(x1 - x0);
        if (direction == 0) return new(y, 0, 0, 0, true);
        var h = (x1 - x0) / 200;
        var accepted = 0;
        var rejected = 0;
        var accumulated = 0.0;
        var k = new double[7][];
        while (direction * (x1 - x) > 0)
        {
            if (accepted + rejected > maxSteps) return new(y, accumulated, accepted, rejected, false);
            if (direction * (x + h - x1) > 0) h = x1 - x;
            k[0] = f(x, y);
            for (var s = 1; s < 7; s++)
            {
                var ys = new double[n];
                for (var i = 0; i < n; i++)
                {
                    var sum = 0.0;
                    for (var j = 0; j < s; j++) sum += A[s][j] * k[j][i];
                    ys[i] = y[i] + h * sum;
                }
                k[s] = f(x + C[s] * h, ys);
            }
            var next = new double[n];
            var errorNorm = 0.0;
            var errorAbs = 0.0;
            for (var i = 0; i < n; i++)
            {
                var s5 = 0.0;
                var s4 = 0.0;
                for (var j = 0; j < 7; j++) { s5 += B5[j] * k[j][i]; s4 += B4[j] * k[j][i]; }
                next[i] = y[i] + h * s5;
                var e = Math.Abs(h * (s5 - s4));
                var scale = absoluteTolerance + relativeTolerance * Math.Max(Math.Abs(y[i]), Math.Abs(next[i]));
                errorNorm = Math.Max(errorNorm, e / scale);
                errorAbs = Math.Max(errorAbs, e);
            }
            if (double.IsNaN(errorNorm) || double.IsInfinity(errorNorm)) return new(y, double.PositiveInfinity, accepted, rejected, false);
            if (errorNorm <= 1)
            {
                x += h;
                y = next;
                accumulated += errorAbs;
                accepted++;
                onStep?.Invoke(x, y);
                var grow = errorNorm == 0 ? 5.0 : Math.Min(5.0, 0.9 * Math.Pow(errorNorm, -0.2));
                h *= grow;
            }
            else
            {
                rejected++;
                h *= Math.Max(0.2, 0.9 * Math.Pow(errorNorm, -0.2));
                if (Math.Abs(h) < 1e-16 * Math.Max(1, Math.Abs(x))) return new(y, accumulated, accepted, rejected, false);
            }
        }
        return new(y, accumulated, accepted, rejected, true);
    }
}

/// <summary>Bracketed root finding for monotone or sign-changing scalar functions.</summary>
internal static class SturmLiouvilleRootFinder
{
    /// <summary>Brent's method on a bracket whose end values have opposite signs.</summary>
    internal static (double Root, int Iterations, bool Converged) Brent(Func<double, double> f, double lo, double hi, double flo, double fhi, double tolerance, int maxIterations = 300)
    {
        var a = lo; var b = hi; var fa = flo; var fb = fhi;
        if (fa * fb > 0) return (double.NaN, 0, false);
        var c = a; var fc = fa; var d = b - a; var e = d;
        for (var iteration = 1; iteration <= maxIterations; iteration++)
        {
            if (fb * fc > 0) { c = a; fc = fa; d = b - a; e = d; }
            if (Math.Abs(fc) < Math.Abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
            var tol = 2 * double.Epsilon + 2 * 1e-16 * Math.Abs(b) + 0.5 * tolerance;
            var m = 0.5 * (c - b);
            if (Math.Abs(m) <= tol || fb == 0) return (b, iteration, true);
            if (Math.Abs(e) < tol || Math.Abs(fa) <= Math.Abs(fb)) { d = m; e = m; }
            else
            {
                var s = fb / fa;
                double p, q;
                if (a == c) { p = 2 * m * s; q = 1 - s; }
                else
                {
                    var qq = fa / fc; var r = fb / fc;
                    p = s * (2 * m * qq * (qq - r) - (b - a) * (r - 1));
                    q = (qq - 1) * (r - 1) * (s - 1);
                }
                if (p > 0) q = -q; else p = -p;
                if (2 * p < Math.Min(3 * m * q - Math.Abs(tol * q), Math.Abs(e * q))) { e = d; d = p / q; }
                else { d = m; e = m; }
            }
            a = b; fa = fb;
            b += Math.Abs(d) > tol ? d : (m > 0 ? tol : -tol);
            fb = f(b);
        }
        return (b, maxIterations, false);
    }
}
