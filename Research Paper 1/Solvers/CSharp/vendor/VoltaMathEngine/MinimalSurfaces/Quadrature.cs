using System.Collections.Concurrent;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>Gauss–Legendre rules and small numerical helpers shared by the minimal surface calls.</summary>
internal static class Quadrature
{
    private static readonly ConcurrentDictionary<int, (double[] X, double[] W)> Rules = new();

    /// <summary>The n-point Gauss–Legendre rule on [−1, 1], from Newton's method on the Legendre recurrence.</summary>
    internal static (double[] X, double[] W) Rule(int n) => Rules.GetOrAdd(n, static n =>
    {
        var x = new double[n];
        var w = new double[n];
        for (var i = 0; i < (n + 1) / 2; i++)
        {
            var t = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
            double derivative = 0;
            for (var iteration = 0; iteration < 100; iteration++)
            {
                double p0 = 1, p1 = t;
                for (var k = 2; k <= n; k++) { var p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
                if (n == 1) { p1 = t; p0 = 1; }
                derivative = n * (t * p1 - p0) / (t * t - 1);
                var step = p1 / derivative;
                t -= step;
                if (Math.Abs(step) < 1e-16) break;
            }
            x[i] = -t; x[n - 1 - i] = t;
            w[i] = w[n - 1 - i] = 2 / ((1 - t * t) * derivative * derivative);
        }
        return (x, w);
    });

    /// <summary>Composite Gauss–Legendre on [a, b] with the given panels and points per panel.</summary>
    internal static double Integrate(Func<double, double> f, double a, double b, int panels, int points)
    {
        var (x, w) = Rule(points);
        var h = (b - a) / panels;
        double sum = 0;
        for (var p = 0; p < panels; p++)
        {
            var mid = a + (p + 0.5) * h;
            for (var k = 0; k < points; k++) sum += w[k] * f(mid + 0.5 * h * x[k]);
        }
        return sum * 0.5 * h;
    }

    /// <summary>The nearest Gaussian rational with denominators up to <paramref name="maxDenominator"/>, by continued fractions on each part.</summary>
    internal static Qi Nearest(Complex z, int maxDenominator = 64) => new(NearestRational(z.Real, maxDenominator), NearestRational(z.Imaginary, maxDenominator));

    internal static Rational NearestRational(double x, int maxDenominator)
    {
        if (Math.Abs(x) < 1e-13) return Rational.Zero;
        BigInteger h0 = 0, h1 = 1, k0 = 1, k1 = 0;
        var value = x;
        for (var step = 0; step < 40; step++)
        {
            var a = Math.Floor(value);
            if (Math.Abs(a) > 1e15) break;
            var ai = (BigInteger)a;
            var h2 = ai * h1 + h0; var k2 = ai * k1 + k0;
            if (k2 > maxDenominator) break;
            h0 = h1; h1 = h2; k0 = k1; k1 = k2;
            var frac = value - a;
            if (Math.Abs(frac) < 1e-12) break;
            value = 1 / frac;
        }
        return k1.IsZero ? new Rational((BigInteger)Math.Round(x), 1) : new Rational(h1, k1);
    }

    /// <summary>The distance from the point p to the segment [a, b] of the complex plane.</summary>
    internal static double SegmentDistance(Complex p, Complex a, Complex b)
    {
        var d = b - a;
        var length = d.Magnitude * d.Magnitude;
        if (length == 0) return (p - a).Magnitude;
        var t = Math.Clamp(((p - a) * Complex.Conjugate(d)).Real / length, 0, 1);
        return (p - (a + t * d)).Magnitude;
    }
}
