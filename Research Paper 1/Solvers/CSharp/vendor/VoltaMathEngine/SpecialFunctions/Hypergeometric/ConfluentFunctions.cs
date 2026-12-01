using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Named;

namespace VoltaMathEngine.SpecialFunctions.Hypergeometric;

/// <summary>Kummer's M and Tricomi's U (DLMF 13.2), and the Whittaker functions M and W (DLMF 13.14), on the principal branch.</summary>
internal static class ConfluentFunctions
{
    internal static HypergeometricValue KummerM(Complex a, Complex c, Complex z, bool regularized = false)
        => Hypergeometric.Evaluate([a], [c], z, regularized);

    /// <summary>The logarithm of z on the principal branch, taking the side given when z is on the negative real axis.</summary>
    internal static Complex? Logarithm(Complex z, CutSide side)
    {
        if (z.Imaginary == 0 && z.Real < 0)
        {
            if (side == CutSide.None) return null;
            return new Complex(Math.Log(-z.Real), side == CutSide.Above ? Math.PI : -Math.PI);
        }
        return ComplexLog.Log(z);
    }

    private static HypergeometricValue Ambiguous(string name)
        => HypergeometricValue.Refuse(HypergeometricCodes.AmbiguousSide, $"z lies on the negative real axis, the branch cut of {name}; say whether the value is the limit from above or from below.");

    private const double LogMax = 709.782712893384;
    private const double LogMin = -708.3964185322641;
    private const double Epsilon = 2.220446049250313e-16;
    private const double Shift = 460.51701859880916; // ln(1e200)
    private const long MaxSteps = 100_000_000;

    /// <summary>A value Mantissa * e^Log with the route's relative error figure, so that a route can reach magnitudes beyond the double range.</summary>
    private readonly record struct Scaled(Complex Mantissa, double Log, double Relative, ApproximationStatus Status, string Route, string? Detail, string[] Labels)
    {
        internal double LogAbs => Mantissa == Complex.Zero ? double.NegativeInfinity : Log + Math.Log(Complex.Abs(Mantissa));

        internal Scaled Times(Complex logFactor) => this with { Mantissa = Mantissa * Complex.Exp(new Complex(0, logFactor.Imaginary)), Log = Log + logFactor.Real };
    }

    /// <summary>A sum of terms m e^L kept on a common scale.</summary>
    private sealed class Accumulator
    {
        internal Complex Sum;
        internal double Abs;
        internal double Log = double.NegativeInfinity;

        internal void Add(Complex mantissa, double log)
        {
            if (mantissa == Complex.Zero) return;
            if (log > Log)
            {
                var f = double.IsNegativeInfinity(Log) ? 0 : Math.Exp(Log - log);
                Sum *= f;
                Abs *= f;
                Log = log;
            }
            var g = Math.Exp(log - Log);
            Sum += mantissa * g;
            Abs += Complex.Abs(mantissa) * g;
        }
    }

    /// <summary>
    /// Tricomi's U(a, b, z) on the principal branch, for every a and b. A non-positive integer a, or a - b + 1, makes U a polynomial (times z^(1 - b)); an integer
    /// b below 1 is moved above 1 by Kummer's transformation. Otherwise the best of these routes is taken, judged by its own relative error figure: the
    /// asymptotic expansion for large |z| (DLMF 13.7.3, optimally truncated, with an error figure from the bound of DLMF 13.7.5); the connection formula in
    /// terms of M (DLMF 13.2.42) for b not an integer, or the logarithmic series (DLMF 13.2.9) for an integer b; the Meijer G integral (DLMF 13.4.18) when
    /// a and a - b + 1 have positive real parts; and otherwise the recurrence in a (DLMF 13.3.7) run down from where the integral applies.
    /// </summary>
    internal static HypergeometricValue TricomiU(Complex a, Complex b, Complex z, CutSide side)
    {
        foreach (var v in new[] { a, b, z })
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return HypergeometricValue.Refuse(HypergeometricCodes.Invalid, "Every parameter and the argument must be a finite number.");
        var c = a - b + 1;
        if (HypergeometricGamma.IsPole(a))
        {
            if (-a.Real > MaxSteps) return TooLong(-a.Real);
            return Finish(Polynomial((long)-a.Real, b, z, Complex.Zero, "terminating polynomial (DLMF 13.2.7)"));
        }
        if (HypergeometricGamma.IsPole(c))
        {
            // DLMF 13.2.8: U(a, b, z) = z^(1 - b) U(-m, 2 - b, z) when a - b + 1 = -m.
            if (-c.Real > MaxSteps) return TooLong(-c.Real);
            if (z == Complex.Zero)
            {
                if (b.Real < 1) return Finish(new Scaled(Complex.Zero, 0, 0, ApproximationStatus.Exact, "z^(1 - b) times a polynomial, zero at z = 0 (DLMF 13.2.8)", null, ["terminating"]));
                return HypergeometricValue.Refuse(HypergeometricCodes.Pole, "U(a, b, z) = z^(1 - b) times a polynomial that does not vanish at 0, which is singular at z = 0 when Re b >= 1.");
            }
            Complex logPower;
            if (HypergeometricGamma.IsInteger(b)) logPower = (1 - b) * ComplexLog.Log(z); // an integer power has no cut
            else
            {
                var l = Logarithm(z, side);
                if (l is null) return Ambiguous("U");
                logPower = (1 - b) * l.Value;
            }
            return Finish(Polynomial((long)-c.Real, 2 - b, z, logPower, "z^(1 - b) times a terminating polynomial (DLMF 13.2.8)"));
        }
        if (z == Complex.Zero)
        {
            // DLMF 13.2.18 to 13.2.22: U(a, b, z) tends to Gamma(1 - b) / Gamma(a - b + 1) when Re b < 1, and is unbounded when Re b >= 1.
            if (b.Real < 1)
            {
                var lead = HypergeometricGamma.LogGamma(1 - b);
                var tail = HypergeometricGamma.LogGamma(c);
                // Each log-gamma carries a few rounding errors of its own size, and they pass into the value as a relative error.
                var rel0 = 32 * Epsilon * (1 + Complex.Abs(lead) + Complex.Abs(tail));
                return Finish(new Scaled(Complex.One, 0, rel0, ApproximationStatus.Numerical, "limit at z = 0, Gamma(1 - b) / Gamma(a - b + 1) (DLMF 13.2.18)", null, []).Times(lead - tail));
            }
            return HypergeometricValue.Refuse(HypergeometricCodes.Pole, "U(a, b, z) is unbounded as z -> 0 when Re b >= 1 (DLMF 13.2.16 to 13.2.19).");
        }
        var log = Logarithm(z, side);
        if (log is null) return Ambiguous("U");
        var logZ = log.Value;
        if (HypergeometricGamma.IsInteger(b) && b.Real < 1)
        {
            // DLMF 13.2.40: U(a, b, z) = z^(1 - b) U(a - b + 1, 2 - b, z), which moves an integer b below 1 above 1.
            var inner = General(c, 2 - b, z, logZ);
            return Finish(inner is { } v ? v.Times((1 - b) * logZ) with { Route = v.Route + ", with Kummer's transformation (DLMF 13.2.40)" } : null);
        }
        return Finish(General(a, b, z, logZ));
    }

    private static HypergeometricValue TooLong(double n) =>
        HypergeometricValue.Refuse(HypergeometricCodes.SizeLimit, $"The polynomial has degree {n:G6}, above the {MaxSteps:G3} terms that are summed.");

    private static HypergeometricValue Finish(Scaled? result)
    {
        if (result is not { } s || !double.IsFinite(s.Mantissa.Real) || !double.IsFinite(s.Mantissa.Imaginary) || double.IsNaN(s.Log))
            return HypergeometricValue.Refuse(HypergeometricCodes.ResourceLimited, "No route for U settled for these parameters.");
        if (s.Mantissa == Complex.Zero) return new(Complex.Zero, 0, s.Status, s.Route, null, s.Detail, s.Labels);
        var logAbs = s.LogAbs;
        if (logAbs > LogMax) return HypergeometricValue.Refuse(HypergeometricCodes.Overflow, $"|U| is about e^{logAbs:G6}, beyond the largest double.");
        if (logAbs < LogMin) return HypergeometricValue.Refuse(HypergeometricCodes.Underflow, $"|U| is about e^{logAbs:G6}, below the smallest normal double.");
        var value = s.Mantissa / Complex.Abs(s.Mantissa) * Math.Exp(logAbs);
        // The scale and log|U| are rounded relative to their own size, and an absolute error in the exponent is a relative error in the value.
        var relative = s.Relative + 2 * Epsilon * (Math.Abs(s.Log) + Math.Abs(logAbs));
        var status = s.Status;
        if (status == ApproximationStatus.Numerical && relative > 1e-10) status = ApproximationStatus.Estimate;
        return new(value, relative * Complex.Abs(value), status, s.Route, null, s.Detail, s.Labels);
    }

    /// <summary>U(-n, b, z) e^logFront, where U(-n, b, z) = (-1)^n sum_k C(n, k) (b + k)_(n - k) (-z)^k (DLMF 13.2.7).</summary>
    private static Scaled Polynomial(long n, Complex b, Complex z, Complex logFront, string route)
    {
        var sign = (n & 1) == 0 ? 1 : -1;
        if (z == Complex.Zero)
        {
            // Only the k = 0 term, (b)_n, survives.
            var product = Complex.One;
            var offset = 0.0;
            for (long k = 0; k < n; k++)
            {
                product *= b + k;
                if (Complex.Abs(product) > 1e200) { product *= 1e-200; offset += Shift; }
            }
            return new Scaled(sign * product, offset, (4 + Math.Sqrt(n)) * Epsilon, ApproximationStatus.Numerical, route, null, ["terminating"]).Times(logFront);
        }
        // Sum (-z)^n tau_k with tau_n = 1 and tau_k = tau_(k+1) (k + 1)(b + k) / ((n - k)(-z)), from the top term down.
        var minusZ = -z;
        var sum = new Accumulator();
        var tau = Complex.One;
        var shift = 0.0;
        sum.Add(tau, shift);
        for (var k = n - 1; k >= 0; k--)
        {
            tau *= (k + 1) * (b + k) / (n - k) / minusZ;
            if (tau == Complex.Zero) break; // b + k = 0: every lower term has the same zero factor
            var size = Complex.Abs(tau);
            if (size > 1e200) { tau *= 1e-200; shift += Shift; }
            else if (size < 1e-200) { tau *= 1e200; shift -= Shift; }
            sum.Add(tau, shift);
        }
        var relative = sum.Sum == Complex.Zero ? double.PositiveInfinity : (4 + Math.Sqrt(n)) * Epsilon * sum.Abs / Complex.Abs(sum.Sum);
        var logPower = n * ComplexLog.Log(minusZ);
        var direct = new Scaled(sign * sum.Sum, sum.Log, relative, ApproximationStatus.Numerical, route, null, ["terminating"]).Times(logPower + logFront);
        if (relative <= 1e-13 || n < 2) return direct;
        // The sum cancels: run the recurrence of DLMF 13.3.7 from U(0, b, z) = 1 and U(-1, b, z) = z - b instead, which is stable for the polynomials.
        var u1 = Complex.One;
        var u0 = z - b;
        var scale = 0.0;
        var largest = u0 == Complex.Zero ? 0 : Math.Max(0, Math.Log(Complex.Abs(u0)));
        for (long j = -1; j > -n; j--)
        {
            var next = -(b - 2.0 * j - z) * u0 - j * (j - b + 1) * u1;
            u1 = u0;
            u0 = next;
            var size = Complex.Abs(u0);
            if (size > 1e200) { u0 *= 1e-200; u1 *= 1e-200; scale += Shift; }
            else if (size < 1e-200 && Complex.Abs(u1) < 1e-200 && size > 0) { u0 *= 1e200; u1 *= 1e200; scale -= Shift; }
            if (u0 != Complex.Zero) largest = Math.Max(largest, scale + Math.Log(Complex.Abs(u0)));
        }
        if (u0 == Complex.Zero || !Complex.IsFinite(u0)) return direct;
        var recurrenceRelative = 4 * n * Epsilon * Math.Exp(largest - scale - Math.Log(Complex.Abs(u0)));
        if (recurrenceRelative >= relative) return direct;
        return new Scaled(u0, scale, recurrenceRelative, ApproximationStatus.Numerical, route + ", summed by the recurrence of DLMF 13.3.7", null, ["terminating"]).Times(logFront);
    }

    // a and a - b + 1 are not non-positive integers, z is not 0 and b is not an integer below 1.
    private static Scaled? General(Complex a, Complex b, Complex z, Complex logZ)
    {
        Scaled? best = null;
        void Consider(Scaled? candidate)
        {
            if (candidate is { } s && double.IsFinite(s.Relative) && double.IsFinite(s.Log) && Complex.IsFinite(s.Mantissa) && s.Mantissa != Complex.Zero && (best is null || s.Relative < best.Value.Relative))
                best = s;
        }
        var c = a - b + 1;
        var r = Complex.Abs(z);
        if (r > 3 && Complex.Abs(b - 2 * a) <= r / 2) Consider(Asymptotic(a, b, z, logZ));
        if (best is null || best.Value.Relative > 1e-15)
            Consider(HypergeometricGamma.IsInteger(b) ? LogarithmicSeries(a, b, z, logZ) : Connection(a, b, z, logZ));
        if (best is null || best.Value.Relative > 1e-13)
            Consider(a.Real > 0 && c.Real > 0 ? Integral(a, b, logZ) : Recurrence(a, b, z, logZ));
        return best;
    }

    /// <summary>DLMF 13.7.3, U ~ z^(-a) sum (a)_s (a - b + 1)_s / s! (-z)^(-s), cut at its smallest term, with the factor of the bound DLMF 13.7.5.</summary>
    private static Scaled? Asymptotic(Complex a, Complex b, Complex z, Complex logZ)
    {
        var c = a - b + 1;
        var r = Complex.Abs(z);
        var sigma = Complex.Abs(b - 2 * a) / r;
        if (sigma >= 1) return null;
        var sum = Complex.One;
        var term = Complex.One;
        var abs = 1.0;
        var bestSum = Complex.One;
        var bestTerm = double.PositiveInfinity;
        var bestIndex = 0;
        var bestAbs = 1.0;
        var cap = (int)Math.Min(100_000, 2 * r + Complex.Abs(a) + Complex.Abs(c) + 50);
        var converged = false;
        for (var s = 0; s < cap; s++)
        {
            term *= (a + s) * (c + s) / (s + 1) / -z;
            var size = Complex.Abs(term);
            if (size < bestTerm) { bestTerm = size; bestSum = sum; bestIndex = s + 1; bestAbs = abs; }
            if (size <= 1e-17 * Complex.Abs(sum)) { sum += term; abs += size; bestSum = sum; bestAbs = abs; bestTerm = 0; converged = true; break; }
            sum += term;
            abs += size;
        }
        // DLMF 13.7.5: |remainder| <= 2 alpha C_n |first omitted term| exp(2 alpha rho C_1 / |z|), with chi(n) = pi Gamma(n/2 + 1) / Gamma(n/2 + 1/2) taken for C_n.
        var alpha = 1 / (1 - sigma);
        var rho = 0.5 * Complex.Abs(2 * a * a - 2 * a * b + b) + sigma * (1 + sigma / 4) / ((1 - sigma) * (1 - sigma));
        static double Chi(int n) => Math.PI * Math.Exp(HypergeometricGamma.LogGamma(n / 2.0 + 1).Real - HypergeometricGamma.LogGamma(n / 2.0 + 0.5).Real);
        var remainder = converged ? 0 : 2 * alpha * Chi(bestIndex) * bestTerm * Math.Exp(Math.Min(700, 2 * alpha * rho * Chi(1) / r));
        if (bestSum == Complex.Zero) return null;
        var relative = (remainder + 4 * Epsilon * bestAbs) / Complex.Abs(bestSum);
        return new Scaled(bestSum, 0, relative, ApproximationStatus.Estimate, "asymptotic expansion for large |z| (DLMF 13.7.3) with the error factor of DLMF 13.7.5", null, []).Times(-a * logZ);
    }

    /// <summary>DLMF 13.2.42: U = Gamma(1 - b)/Gamma(a - b + 1) M(a, b, z) + Gamma(b - 1)/Gamma(a) z^(1 - b) M(a - b + 1, 2 - b, z), for b not an integer.</summary>
    private static Scaled? Connection(Complex a, Complex b, Complex z, Complex logZ)
    {
        var first = Hypergeometric.Evaluate([a], [b], z);
        var second = Hypergeometric.Evaluate([a - b + 1], [2 - b], z);
        if (first.Refused || second.Refused) return null;
        var c1 = HypergeometricGamma.Gamma(1 - b) * HypergeometricGamma.ReciprocalGamma(a - b + 1);
        var c2 = HypergeometricGamma.Gamma(b - 1) * HypergeometricGamma.ReciprocalGamma(a) * Complex.Exp((1 - b) * logZ);
        var t1 = c1 * first.Value;
        var t2 = c2 * second.Value;
        var value = t1 + t2;
        if (!Complex.IsFinite(value) || value == Complex.Zero) return null;
        var error = Complex.Abs(c1) * first.Error + Complex.Abs(c2) * second.Error + 4 * Epsilon * (Complex.Abs(t1) + Complex.Abs(t2));
        var status = ApproximationStatuses.Weakest(ApproximationStatus.Numerical, first.Status, second.Status);
        return new Scaled(value, 0, error / Complex.Abs(value), status, "connection formula for U in terms of M (DLMF 13.2.42)", null, ["connection-formula"]);
    }

    /// <summary>
    /// DLMF 13.2.9 for b = n + 1, n = 0, 1, 2, ...: U(a, n + 1, z) = (-1)^(n+1) / (n! Gamma(a - n)) sum_k (a)_k z^k / ((n + 1)_k k!) [ln z + psi(a + k) - psi(1 + k)
    /// - psi(n + k + 1)] + 1/Gamma(a) sum_(k=1..n) (k - 1)! (1 - a + k)_(n - k) / (n - k)! z^(-k).
    /// </summary>
    private static Scaled? LogarithmicSeries(Complex a, Complex b, Complex z, Complex logZ)
    {
        if (b.Real - 1 > 100_000 || Complex.Abs(z) > 650) return null;
        var n = (int)(b.Real - 1);
        // The logarithmic sum, with psi(1 + k) + psi(n + k + 1) = -2 gamma + H_k + H_(n+k).
        var psi = Digamma(a);
        var harmonicN = 0.0;
        for (var j = 1; j <= n; j++) harmonicN += 1.0 / j;
        var hk = 0.0;
        var hnk = harmonicN;
        var t = Complex.One;
        var sum = Complex.Zero;
        var abs = 0.0;
        var r = Complex.Abs(z);
        var done = false;
        for (var k = 0; k < 400_000; k++)
        {
            var bracket = logZ + psi + 2 * EulerGamma - hk - hnk;
            var piece = t * bracket;
            sum += piece;
            var size = Complex.Abs(t) * (Complex.Abs(logZ) + Complex.Abs(psi) + 2 * EulerGamma + hk + hnk);
            abs += size;
            if (k > r && size <= 1e-17 * Complex.Abs(sum)) { done = true; break; }
            psi += 1 / (a + k);
            hk += 1.0 / (k + 1);
            hnk += 1.0 / (n + k + 1);
            t *= (a + k) * z / ((n + 1 + k) * (k + 1.0));
        }
        if (!done) return null;
        var front = ((n & 1) == 0 ? -1 : 1) * Complex.Exp(-HypergeometricGamma.LogGamma(n + 1.0)) * HypergeometricGamma.ReciprocalGamma(a - n);
        // The finite sum, from its top term (n - 1)! z^(-n) down: f_k = f_(k+1) z (1 - a + k) / (k (n - k)).
        var finite = new Accumulator();
        if (n >= 1)
        {
            var top = HypergeometricGamma.LogGamma(n) - n * logZ;
            var f = Complex.Exp(new Complex(0, top.Imaginary));
            var shift = top.Real;
            finite.Add(f, shift);
            for (var k = n - 1; k >= 1; k--)
            {
                f *= z * (1 - a + k) / (k * (double)(n - k));
                if (f == Complex.Zero) break;
                var size = Complex.Abs(f);
                if (size > 1e200) { f *= 1e-200; shift += Shift; }
                else if (size < 1e-200) { f *= 1e200; shift -= Shift; }
                finite.Add(f, shift);
            }
        }
        var acc = new Accumulator();
        var first = front * sum;
        if (first != Complex.Zero) acc.Add(first, 0);
        var recip = HypergeometricGamma.ReciprocalGamma(a);
        if (finite.Sum != Complex.Zero && recip != Complex.Zero) acc.Add(recip * finite.Sum, finite.Log);
        if (acc.Sum == Complex.Zero || !Complex.IsFinite(acc.Sum)) return null;
        var absAll = new Accumulator();
        absAll.Add(Complex.Abs(front) * abs, 0);
        absAll.Add(Complex.Abs(recip) * finite.Abs * (4 + Math.Sqrt(n)), finite.Log);
        var relative = 4 * Epsilon * absAll.Sum.Real * Math.Exp(absAll.Log - acc.Log) / Complex.Abs(acc.Sum);
        if (!double.IsFinite(relative)) return null;
        return new Scaled(acc.Sum, acc.Log, relative, ApproximationStatus.Numerical, "logarithmic series for an integer b (DLMF 13.2.9)", null, []);
    }

    /// <summary>DLMF 13.4.18: U(a, b, z) = z^(-a) / (Gamma(a) Gamma(a - b + 1)) G^{1,2}_{2,1}(1/z | 1 - a, b - a; 0), for Re a &gt; 0 and Re(a - b + 1) &gt; 0.</summary>
    private static Scaled? Integral(Complex a, Complex b, Complex logZ)
    {
        var g = MeijerG.VerticalLine(1, 2, [1 - a, b - a], [Complex.Zero], -logZ);
        if (g.Refused || g.Value == Complex.Zero || !Complex.IsFinite(g.Value)) return null;
        var front = -a * logZ - HypergeometricGamma.LogGamma(a) - HypergeometricGamma.LogGamma(a - b + 1);
        return new Scaled(g.Value, 0, g.Error / Complex.Abs(g.Value), g.Status, $"Mellin-Barnes integral by Meijer G ({g.Route})", g.Detail, []).Times(front);
    }

    /// <summary>
    /// The recurrence U(a - 1, b, z) + (b - 2a - z) U(a, b, z) + a(a - b + 1) U(a + 1, b, z) = 0 (DLMF 13.3.7), run down to a from a + N and a + N + 1 where the
    /// integral applies. U is the minimal solution as a grows, so the recurrence is run in its stable direction.
    /// </summary>
    private static Scaled? Recurrence(Complex a, Complex b, Complex z, Complex logZ)
    {
        var c = a - b + 1;
        var steps = Math.Ceiling(Math.Max(0.5 - a.Real, 0.5 - c.Real));
        if (steps < 1 || steps > MaxSteps) return null;
        var n = (long)steps;
        Scaled? Start(Complex x)
        {
            var best = Integral(x, b, logZ);
            var r = Complex.Abs(z);
            if (r > 3 && Complex.Abs(b - 2 * x) <= r / 2 && Asymptotic(x, b, z, logZ) is { } s && (best is null || s.Relative < best.Value.Relative)) best = s;
            return best;
        }
        if (Start(a + n) is not { } top || Start(a + n + 1) is not { } above) return null;
        if (above.Log - top.Log > 600 || top.Log - above.Log > 600) return null;
        var scale = top.Log;
        var u0 = top.Mantissa;
        var u1 = above.Mantissa * Math.Exp(above.Log - top.Log);
        var largest = top.LogAbs;
        for (var j = n; j >= 1; j--)
        {
            var x = a + j;
            var next = -(b - 2 * x - z) * u0 - x * (x - b + 1) * u1;
            u1 = u0;
            u0 = next;
            var size = Complex.Abs(u0);
            if (size > 1e200) { u0 *= 1e-200; u1 *= 1e-200; scale += Shift; }
            else if (size < 1e-200 && Complex.Abs(u1) < 1e-200) { u0 *= 1e200; u1 *= 1e200; scale -= Shift; }
            if (u0 != Complex.Zero) largest = Math.Max(largest, scale + Math.Log(Complex.Abs(u0)));
        }
        if (u0 == Complex.Zero || !Complex.IsFinite(u0)) return null;
        var final = scale + Math.Log(Complex.Abs(u0));
        var relative = (Math.Max(top.Relative, above.Relative) + 4 * n * Epsilon) * Math.Exp(largest - final);
        var status = ApproximationStatuses.Weakest(ApproximationStatus.Estimate, top.Status, above.Status);
        return new Scaled(u0, scale, relative, status, $"recurrence in a (DLMF 13.3.7) over {n} steps from {top.Route}", top.Detail, []);
    }

    private const double EulerGamma = 0.57721566490153286061;

    /// <summary>The digamma function of a complex argument that is not a non-positive integer.</summary>
    private static Complex Digamma(Complex x)
    {
        if (x.Real < 0.5)
        {
            // psi(x) = psi(1 - x) - pi cot(pi x), with the cotangent written so that it does not overflow far from the real axis.
            var w = Math.PI * x;
            Complex cot;
            if (w.Imaginary >= 0) { var p = Complex.Exp(2 * Complex.ImaginaryOne * w); cot = Complex.ImaginaryOne * (p + 1) / (p - 1); }
            else { var q = Complex.Exp(-2 * Complex.ImaginaryOne * w); cot = Complex.ImaginaryOne * (1 + q) / (1 - q); }
            return Digamma(1 - x) - Math.PI * cot;
        }
        var shift = Complex.Zero;
        while (x.Real < 12) { shift -= 1 / x; x += 1; }
        var inverse = 1 / x;
        var square = inverse * inverse;
        // psi(x) ~ ln x - 1/(2x) - sum B_2k / (2k x^2k).
        var series = square * (1.0 / 12 - square * (1.0 / 120 - square * (1.0 / 252 - square * (1.0 / 240 - square * (1.0 / 132 - square * (691.0 / 32760 - square / 12))))));
        return shift + Complex.Log(x) - 0.5 * inverse - series;
    }

    private static HypergeometricValue Whittaker(Complex kappa, Complex mu, Complex z, CutSide side, bool second)
    {
        var log = Logarithm(z, side);
        if (log is null) return Ambiguous(second ? "W" : "M");
        var a = 0.5 + mu - kappa;
        var b = 1 + 2 * mu;
        var inner = second ? TricomiU(a, b, z, side) : KummerM(a, b, z);
        if (inner.Refused) return inner;
        var front = Complex.Exp(-z / 2 + (mu + 0.5) * log.Value);
        return inner with { Value = front * inner.Value, Error = inner.Error * Complex.Abs(front) };
    }

    internal static HypergeometricValue WhittakerM(Complex kappa, Complex mu, Complex z, CutSide side = CutSide.None) => Whittaker(kappa, mu, z, side, false);

    internal static HypergeometricValue WhittakerW(Complex kappa, Complex mu, Complex z, CutSide side = CutSide.None) => Whittaker(kappa, mu, z, side, true);
}

/// <summary>The exact coefficients of a terminating hypergeometric series with rational parameters.</summary>
internal static class HypergeometricExact
{
    /// <summary>
    /// The coefficients c_0 .. c_m of the polynomial in z when some upper parameter is -m, or null when no exact polynomial exists: the series does not stop,
    /// a lower parameter ends it first (unregularized), or a regularized form has a lower parameter that is not an integer.
    /// </summary>
    internal static Rational[]? Coefficients(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, bool regularized)
    {
        var ends = a.Where(static x => x.Denominator.IsOne && x.Numerator.Sign <= 0).Select(static x => (int)(-x.Numerator)).ToList();
        if (ends.Count == 0) return null;
        var m = ends.Min();
        if (m > 100000) return null;
        if (regularized && b.Any(static x => !x.Denominator.IsOne)) return null;
        var result = new Rational[m + 1];
        var coefficient = Rational.One;
        for (var k = 0; k <= m; k++)
        {
            Rational value;
            if (regularized)
            {
                value = coefficient;
                foreach (var y in b)
                {
                    var arg = y + new Rational(k, 1);
                    if (arg.Numerator.Sign <= 0) { value = Rational.Zero; break; }
                    var factorial = System.Numerics.BigInteger.One;
                    for (var i = 2; i < (int)arg.Numerator; i++) factorial *= i;
                    value /= new Rational(factorial, 1);
                }
            }
            else
            {
                value = coefficient;
                foreach (var y in b) if (HypergeometricPolePast(y, k)) return null;
                // coefficient holds (a)_k / (k! (b)_k), built up at the end of each pass.
            }
            result[k] = value;
            // Next coefficient: times (a + k) / ((b + k) (k + 1)), or without the lower factor when regularized (the gamma is divided out above).
            var step = Rational.One;
            foreach (var x in a) step *= x + new Rational(k, 1);
            if (!regularized)
                foreach (var y in b)
                {
                    var d = y + new Rational(k, 1);
                    if (d.Numerator.IsZero) { step = Rational.Zero; break; }
                    step /= d;
                }
            coefficient *= step / new Rational(k + 1, 1);
        }
        return result;
    }

    private static bool HypergeometricPolePast(Rational b, int k) => b.Denominator.IsOne && b.Numerator.Sign <= 0 && -(int)b.Numerator < k;
}
