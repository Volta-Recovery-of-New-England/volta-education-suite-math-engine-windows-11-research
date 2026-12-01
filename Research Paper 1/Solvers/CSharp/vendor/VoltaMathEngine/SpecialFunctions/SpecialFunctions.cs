using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.SpecialFunctions;

/// <summary>Which Hermite polynomials are meant. Both are standard and they differ by scaling of the argument, so the choice is a setting rather than a guess.</summary>
public enum HermiteConvention
{
    /// <summary>H_n with weight exp(-x^2): H_1 = 2x.</summary>
    Physicists,
    /// <summary>He_n with weight exp(-x^2/2): He_1 = x.</summary>
    Probabilists
}

/// <summary>The convention choices behind the special function operations.</summary>
public sealed record SpecialFunctionSettings(HermiteConvention Hermite)
{
    public static SpecialFunctionSettings Default { get; } = new(HermiteConvention.Physicists);

    private static SpecialFunctionSettings _active = Default;

    public static SpecialFunctionSettings Active
    {
        get => Volatile.Read(ref _active);
        set
        {
            ArgumentNullException.ThrowIfNull(value);
            if (!Enum.IsDefined(value.Hermite)) throw new ArgumentException("Unknown Hermite convention.", nameof(value));
            Volatile.Write(ref _active, value);
        }
    }
}

/// <summary>
/// Real-argument special functions in double precision, each implemented here from its own series, continued fraction or recurrence rather than
/// by calling another library, so tests can compare them to an independent reference. A result of NaN means the argument is outside the
/// domain (a pole, or a value the method does not cover); it is never a silent substitute.
/// </summary>
public static partial class RealSpecialFunctions
{
    private static readonly double[] Lanczos =
    [
        0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
        -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
    ];

    public static double Gamma(double x)
    {
        if (double.IsNaN(x) || double.IsInfinity(x)) return double.NaN;
        if (x <= 0 && x == Math.Floor(x)) return double.NaN;
        if (x == Math.Floor(x) && x <= 171)
        {
            var product = 1.0;
            for (var k = 2; k < (int)x; k++) product *= k;
            return product;
        }
        if (x < 0.5) return Math.PI / (Math.Sin(Math.PI * x) * Gamma(1 - x));
        if (x > 171.7) return double.PositiveInfinity;
        return Math.Exp(LogGammaPositive(x));
    }

    /// <summary>ln |Gamma(x)|. Poles are NaN. The reflection formula covers negative arguments.</summary>
    public static double LogGamma(double x)
    {
        if (double.IsNaN(x) || double.IsInfinity(x)) return double.NaN;
        if (x <= 0 && x == Math.Floor(x)) return double.NaN;
        if (x < 0.5) return Math.Log(Math.PI / Math.Abs(Math.Sin(Math.PI * x))) - LogGamma(1 - x);
        return LogGammaPositive(x);
    }

    private static double LogGammaPositive(double x)
    {
        if (x >= 15)
        {
            // Stirling series with enough Bernoulli terms for double precision at x >= 15.
            var x2 = x * x;
            var series = 1 / (12 * x) - 1 / (360 * x * x2) + 1 / (1260 * x2 * x2 * x) - 1 / (1680 * x2 * x2 * x2 * x);
            return (x - 0.5) * Math.Log(x) - x + 0.5 * Math.Log(2 * Math.PI) + series;
        }
        var z = x - 1;
        var sum = Lanczos[0];
        for (var i = 1; i < Lanczos.Length; i++) sum += Lanczos[i] / (z + i);
        var t = z + 7.5;
        return 0.5 * Math.Log(2 * Math.PI) + (z + 0.5) * Math.Log(t) - t + Math.Log(sum);
    }

    /// <summary>
    /// B(a, b) = Gamma(a) Gamma(b) / Gamma(a + b) for all real a and b where it is defined, including the branches between the poles at negative arguments.
    /// A positive integer argument m gives the exact rational form (m-1)! / (x (x+1) ... (x+m-1)); otherwise the gammas are combined in log space with their
    /// signs. B is 0 where only a + b is a pole, and NaN at a pole of a or b.
    /// </summary>
    public static double Beta(double a, double b)
    {
        if (!double.IsFinite(a) || !double.IsFinite(b)) return double.NaN;
        if (a > 0 && b > 0) return Math.Exp(LogGamma(a) + LogGamma(b) - LogGamma(a + b));
        static bool PositiveInteger(double v) => v >= 1 && v <= 170 && v == Math.Floor(v);
        static bool Pole(double v) => v <= 0 && v == Math.Floor(v);
        if (PositiveInteger(b) || PositiveInteger(a))
        {
            var (x, m) = PositiveInteger(b) ? (a, (int)b) : (b, (int)a);
            var value = 1.0;
            for (var k = 0; k < m; k++)
            {
                var factor = x + k;
                if (factor == 0) return double.NaN;
                value *= (k == 0 ? 1 : k) / factor;
            }
            return value;
        }
        if (Pole(a) || Pole(b)) return double.NaN;
        if (Pole(a + b)) return 0;
        static int Sign(double v) => v > 0 ? 1 : ((int)Math.Floor(-v) % 2 == 0 ? -1 : 1);
        return Sign(a) * Sign(b) * Sign(a + b) * Math.Exp(LogGamma(a) + LogGamma(b) - LogGamma(a + b));
    }

    /// <summary>erf by the all-positive series exp(-x^2) * sum 2^n x^(2n+1) / (1*3*...*(2n+1)) for moderate |x|, and by erfc beyond.</summary>
    public static double Erf(double x)
    {
        if (double.IsNaN(x)) return double.NaN;
        var ax = Math.Abs(x);
        if (ax > 3) return Math.Sign(x) * (1 - ErfcPositive(ax));
        var term = ax;
        var sum = ax;
        for (var n = 1; n < 200; n++)
        {
            term *= 2 * ax * ax / (2 * n + 1);
            sum += term;
            if (term < 1e-18 * sum) break;
        }
        return Math.Sign(x) * 2 / Math.Sqrt(Math.PI) * Math.Exp(-ax * ax) * sum;
    }

    public static double Erfc(double x)
    {
        if (double.IsNaN(x)) return double.NaN;
        if (x < 0) return 2 - Erfc(-x);
        return x < 1 ? 1 - Erf(x) : ErfcPositive(x);
    }

    /// <summary>erfc for x of at least 1 by the Lentz continued fraction, which keeps relative precision where 1 - erf would cancel.</summary>
    private static double ErfcPositive(double x)
    {
        const double tiny = 1e-300;
        var f = x;
        if (f == 0) f = tiny;
        var c = f;
        var d = 0.0;
        for (var k = 1; k < 4000; k++)
        {
            var a = k / 2.0;
            d = x + a * d;
            if (d == 0) d = tiny;
            c = x + a / c;
            if (c == 0) c = tiny;
            d = 1 / d;
            var delta = c * d;
            f *= delta;
            if (Math.Abs(delta - 1) < 1e-16) break;
        }
        return Math.Exp(-x * x) / (Math.Sqrt(Math.PI) * f);
    }

    public static double Digamma(double x)
    {
        if (double.IsNaN(x) || double.IsInfinity(x)) return double.NaN;
        if (x <= 0 && x == Math.Floor(x)) return double.NaN;
        if (x < 0) return Digamma(1 - x) - Math.PI / Math.Tan(Math.PI * x);
        var result = 0.0;
        while (x < 12) { result -= 1 / x; x += 1; }
        var inv = 1 / x;
        var inv2 = inv * inv;
        result += Math.Log(x) - 0.5 * inv - inv2 * (1.0 / 12 - inv2 * (1.0 / 120 - inv2 * (1.0 / 252 - inv2 * (1.0 / 240 - inv2 * (1.0 / 132)))));
        return result;
    }

    /// <summary>Regularized lower incomplete gamma P(a, x) = (1/Gamma(a)) times the integral of t^(a-1) exp(-t) from 0 to x.</summary>
    public static double RegularizedGammaP(double a, double x)
    {
        if (!(a > 0) || x < 0 || double.IsNaN(x)) return double.NaN;
        if (x == 0) return 0;
        if (double.IsPositiveInfinity(x)) return 1;
        return x < a + 1 ? GammaSeries(a, x) : 1 - GammaContinuedFraction(a, x);
    }

    public static double RegularizedGammaQ(double a, double x)
    {
        if (!(a > 0) || x < 0 || double.IsNaN(x)) return double.NaN;
        if (x == 0) return 1;
        if (double.IsPositiveInfinity(x)) return 0;
        return x < a + 1 ? 1 - GammaSeries(a, x) : GammaContinuedFraction(a, x);
    }

    private static double GammaSeries(double a, double x)
    {
        var term = 1 / a;
        var sum = term;
        for (var n = 1; n < 10_000; n++)
        {
            term *= x / (a + n);
            sum += term;
            if (Math.Abs(term) < Math.Abs(sum) * 1e-17) break;
        }
        return sum * Math.Exp(-x + a * Math.Log(x) - LogGamma(a));
    }

    private static double GammaContinuedFraction(double a, double x)
    {
        const double tiny = 1e-300;
        var b = x + 1 - a;
        var c = 1 / tiny;
        var d = 1 / b;
        var h = d;
        for (var i = 1; i < 10_000; i++)
        {
            var an = -i * (i - a);
            b += 2;
            d = an * d + b;
            if (Math.Abs(d) < tiny) d = tiny;
            c = b + an / c;
            if (Math.Abs(c) < tiny) c = tiny;
            d = 1 / d;
            var delta = d * c;
            h *= delta;
            if (Math.Abs(delta - 1) < 1e-16) break;
        }
        return Math.Exp(-x + a * Math.Log(x) - LogGamma(a)) * h;
    }

    /// <summary>Largest half-integer order magnitude and largest series argument supported by <see cref="BesselJHalfInteger"/>.</summary>
    public const double MaxHalfIntegerOrder = 10.5;
    private const double HalfIntegerSeriesLimit = 12.0;

    /// <summary>
    /// Bessel function of the first kind and half-integer order nu = m + 1/2 for x &gt; 0, |nu| &lt;= 10.5. The orders +-1/2 use their closed forms. Otherwise, below x = 12 the power series is summed with
    /// Gamma at half-integers (relative accuracy about 1e-11 near x = 12 from cancellation); above, the closed forms for J(+-1/2) start the three-term recurrence, which is stable because x exceeds the order.
    /// Outside that domain the result is NaN, never an extrapolation.
    /// </summary>
    public static double BesselJHalfInteger(double nu, double x)
    {
        if (!double.IsFinite(x) || x <= 0 || Math.Abs(nu) > MaxHalfIntegerOrder || Math.Abs(nu - Math.Floor(nu) - 0.5) > 1e-12) return double.NaN;
        if (nu == 0.5) return Math.Sqrt(2 / (Math.PI * x)) * Math.Sin(x);
        if (nu == -0.5) return Math.Sqrt(2 / (Math.PI * x)) * Math.Cos(x);
        if (x <= HalfIntegerSeriesLimit)
        {
            var half = x / 2;
            var term = Math.Pow(half, nu) / Gamma(nu + 1);
            var sum = term;
            for (var k = 1; k < 200; k++)
            {
                term *= -half * half / (k * (k + nu));
                sum += term;
                if (Math.Abs(term) < 1e-18 * Math.Abs(sum)) break;
            }
            return sum;
        }
        var scale = Math.Sqrt(2 / (Math.PI * x));
        var minusHalf = scale * Math.Cos(x);
        var plusHalf = scale * Math.Sin(x);
        var target = (int)Math.Floor(nu);
        if (target == 0) return plusHalf;
        if (target == -1) return minusHalf;
        if (target > 0)
        {
            double lower = minusHalf, current = plusHalf;
            for (var m = 0; m < target; m++) (lower, current) = (current, (2 * (m + 0.5) / x) * current - lower);
            return current;
        }
        double upper = plusHalf, now = minusHalf;
        for (var m = -1; m > target; m--) (upper, now) = (now, (2 * (m + 0.5) / x) * now - upper);
        return now;
    }

    /// <summary>
    /// The power series of J_n for an argument with |x| &lt; 2 sqrt(n + 1). Every term after the first is smaller than the one before and they alternate,
    /// so nothing cancels and the result keeps full relative precision however small it is, which the trapezoid form (absolute error near 1e-16) cannot do.
    /// The leading factor (x/2)^n / n! is formed in log space so it cannot underflow before the sum is applied.
    /// </summary>
    private static double BesselJSeries(int order, int n, double x)
    {
        if (x == 0) return 0;
        var half = Math.Abs(x) / 2;
        var sum = 1.0;
        var term = 1.0;
        for (var m = 1; m < 400; m++)
        {
            term *= -(half * half) / (m * (double)(m + n));
            sum += term;
            if (Math.Abs(term) < 1e-18 * Math.Abs(sum)) break;
        }
        var magnitude = Math.Exp(n * Math.Log(half) - LogGamma(n + 1.0)) * sum;
        var sign = (x < 0 && n % 2 != 0 ? -1 : 1) * (order < 0 && n % 2 != 0 ? -1 : 1);
        return sign * magnitude;
    }

    public const int MaxPolygammaOrder = 20;
    private static readonly double[] BernoulliEven = [1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730, 7.0 / 6, -3617.0 / 510, 43867.0 / 798, -174611.0 / 330];

    /// <summary>
    /// Polygamma of integer order m from 1 to 20. The argument is shifted up by the recurrence psi(m, x) = psi(m, x+1) - (-1)^m m! / x^(m+1)
    /// until the asymptotic series is accurate, so negative non-integers work and poles are NaN.
    /// </summary>
    public static double Polygamma(int m, double x)
    {
        if (m < 1 || m > MaxPolygammaOrder || !double.IsFinite(x) || Math.Abs(x) > 10_000) return double.NaN;
        if (x <= 0 && x == Math.Floor(x)) return double.NaN;
        var sign = m % 2 == 0 ? -1.0 : 1.0;                 // (-1)^(m+1)
        var factorial = 1.0;
        for (var i = 2; i <= m; i++) factorial *= i;
        var threshold = 30 + 3.0 * m;
        var tail = 0.0;
        while (x < threshold) { tail += 1 / Math.Pow(x, m + 1); x += 1; }
        var series = 0.0;
        // (m-1)!/x^m + m!/(2 x^(m+1)) + sum B_2k (2k+m-1)!/((2k)! x^(2k+m))
        var lead = factorial / m / Math.Pow(x, m) + factorial / (2 * Math.Pow(x, m + 1));
        var ratio = factorial / m;                           // (m-1)!
        var previous = double.MaxValue;
        for (var k = 1; k <= BernoulliEven.Length; k++)
        {
            ratio *= (2.0 * k + m - 1) * (2.0 * k + m - 2) / ((2.0 * k) * (2.0 * k - 1));
            var term = BernoulliEven[k - 1] * ratio / Math.Pow(x, 2 * k + m);
            if (Math.Abs(term) >= previous) break;
            previous = Math.Abs(term);
            series += term;
            if (previous < 1e-18 * Math.Abs(lead)) break;
        }
        return sign * (lead + series + factorial * tail);
    }

    /// <summary>Regularized incomplete beta I_x(a, b) by the Lentz continued fraction, using the symmetry I_x(a,b) = 1 - I_(1-x)(b,a) where it converges faster.</summary>
    public static double RegularizedBeta(double a, double b, double x)
    {
        if (!(a > 0 && b > 0) || double.IsNaN(x) || x < 0 || x > 1) return double.NaN;
        if (x == 0) return 0;
        if (x == 1) return 1;
        var front = Math.Exp(LogGamma(a + b) - LogGamma(a) - LogGamma(b) + a * Math.Log(x) + b * Math.Log(1 - x));
        return x < (a + 1) / (a + b + 2) ? front * BetaFraction(a, b, x) / a : 1 - front * BetaFraction(b, a, 1 - x) / b;
    }

    private static double BetaFraction(double a, double b, double x)
    {
        const double tiny = 1e-300;
        var qab = a + b; var qap = a + 1; var qam = a - 1;
        var c = 1.0;
        var d = 1 - qab * x / qap;
        if (Math.Abs(d) < tiny) d = tiny;
        d = 1 / d;
        var h = d;
        for (var m = 1; m < 20_000; m++)
        {
            var m2 = 2 * m;
            var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
            d = 1 + aa * d; if (Math.Abs(d) < tiny) d = tiny;
            c = 1 + aa / c; if (Math.Abs(c) < tiny) c = tiny;
            d = 1 / d; h *= d * c;
            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
            d = 1 + aa * d; if (Math.Abs(d) < tiny) d = tiny;
            c = 1 + aa / c; if (Math.Abs(c) < tiny) c = tiny;
            d = 1 / d;
            var delta = d * c;
            h *= delta;
            if (Math.Abs(delta - 1) < 1e-16) break;
        }
        return h;
    }

    /// <summary>Inverse of erfc on (0, 2). The endpoints are infinite, so they are NaN rather than a number.</summary>
    public static double ErfcInv(double p)
    {
        if (double.IsNaN(p) || p <= 0 || p >= 2) return double.NaN;
        if (p == 1) return 0;
        if (p > 1) return -ErfcInv(2 - p);
        var t = Math.Sqrt(-2 * Math.Log(p / 2));
        var x = (t - (2.30753 + 0.27061 * t) / (1 + t * (0.99229 + 0.04481 * t))) / Math.Sqrt(2);
        for (var i = 0; i < 6; i++)
        {
            var f = Erfc(x) - p;
            var derivative = -2 / Math.Sqrt(Math.PI) * Math.Exp(-x * x);
            if (derivative == 0) break;
            var step = f / derivative;
            x -= step / (1 + x * step);
            if (Math.Abs(step) < 1e-16 * Math.Abs(x)) break;
        }
        return x;
    }

    /// <summary>Inverse of erf on (-1, 1).</summary>
    public static double ErfInv(double y)
    {
        if (double.IsNaN(y) || y <= -1 || y >= 1) return double.NaN;
        if (y == 0) return 0;
        if (Math.Abs(y) > 0.5) return y > 0 ? ErfcInv(1 - y) : -ErfcInv(1 + y);
        var x = Math.Sqrt(Math.PI) / 2 * y * (1 + Math.PI * y * y / 12);
        for (var i = 0; i < 6; i++)
        {
            var f = Erf(x) - y;
            var derivative = 2 / Math.Sqrt(Math.PI) * Math.Exp(-x * x);
            var step = f / derivative;
            x -= step / (1 - x * step);
            if (Math.Abs(step) < 1e-16 * Math.Abs(x)) break;
        }
        return x;
    }

    private static readonly (double[] Nodes, double[] Weights) Gauss = GaussLegendre(20);

    private static (double[], double[]) GaussLegendre(int n)
    {
        var nodes = new double[n]; var weights = new double[n];
        for (var i = 0; i < n; i++)
        {
            var z = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
            double derivative = 1;
            for (var iteration = 0; iteration < 100; iteration++)
            {
                double p1 = 1, p2 = 0;
                for (var j = 0; j < n; j++) { var p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); }
                derivative = n * (z * p1 - p2) / (z * z - 1);
                var next = z - p1 / derivative;
                if (Math.Abs(next - z) < 1e-15) { z = next; break; }
                z = next;
            }
            nodes[i] = z; weights[i] = 2 / ((1 - z * z) * derivative * derivative);
        }
        return (nodes, weights);
    }

    private static double Integrate(Func<double, double> f, double a, double b, int panels)
    {
        var total = 0.0;
        var width = (b - a) / panels;
        for (var p = 0; p < panels; p++)
        {
            var mid = a + (p + 0.5) * width;
            var half = width / 2;
            var panel = 0.0;
            for (var i = 0; i < Gauss.Nodes.Length; i++) panel += Gauss.Weights[i] * f(mid + half * Gauss.Nodes[i]);
            total += panel * half;
        }
        return total;
    }

    /// <summary>Modified Bessel I of integer order, by the trapezoid rule on (1/pi) times the integral of exp(x cos t) cos(n t) from 0 to pi, which is exponentially convergent. Refused beyond |x| = 700, where it overflows.</summary>
    public static double BesselI(int order, double x)
    {
        if (!double.IsFinite(x) || Math.Abs(x) > 700) return double.NaN;
        var n = Math.Abs(order);
        var points = (int)Math.Min(100_000, 2 * (Math.Abs(x) + n) + 64);
        var sum = 0.0;
        for (var k = 0; k <= points; k++)
        {
            var tau = Math.PI * k / points;
            var value = Math.Exp(x * Math.Cos(tau)) * Math.Cos(n * tau);
            sum += k == 0 || k == points ? 0.5 * value : value;
        }
        return sum / points;
    }

    /// <summary>Modified Bessel K of real order for x &gt; 0, from the integral of exp(-x cosh t) cosh(nu t) from 0 to infinity, cut where the integrand is below 1e-300 relative.</summary>
    public static double BesselK(double order, double x)
    {
        if (!double.IsFinite(x) || x <= 0 || x > 700 || !double.IsFinite(order) || Math.Abs(order) > 200) return double.NaN;
        var nu = Math.Abs(order);
        // exponent of the integrand: nu t - x cosh t + x (the factor exp(-x) is applied after), found by stepping out until it falls below -745.
        double Exponent(double t) => nu * t - x * (Math.Cosh(t) - 1);
        var upper = 1.0;
        while (Exponent(upper) > -745) upper += 0.5;
        var panels = (int)Math.Ceiling(upper * 4 + x * upper / 8) + 2;
        var integral = Integrate(t => Math.Exp(Exponent(t) - 0) * (1 + Math.Exp(-2 * nu * t)) / 2, 0, upper, panels);
        var result = integral * Math.Exp(-x);
        return result;
    }

    /// <summary>Bessel Y of integer order for 0 &lt; x &lt;= 5000, from Y_n(x) = (1/pi) int_0^pi sin(x sin t - n t) dt - (1/pi) int_0^inf (e^(nt) + (-1)^n e^(-nt)) e^(-x sinh t) dt.</summary>
    public static double BesselY(int order, double x)
    {
        if (!double.IsFinite(x) || x <= 0 || x > 5000) return double.NaN;
        var n = Math.Abs(order);
        var first = Integrate(t => Math.Sin(x * Math.Sin(t) - n * t), 0, Math.PI, (int)Math.Ceiling((x + n) / 2) + 8) / Math.PI;
        var sign = n % 2 == 0 ? 1.0 : -1.0;
        double Exponent(double t) => n * t - x * Math.Sinh(t);
        var upper = 0.5;
        while (Exponent(upper) > -745) upper += 0.5;
        var panels = (int)Math.Ceiling(upper * 4 + x * Math.Sinh(Math.Min(upper, 1)) * 2) + 4;
        var second = Integrate(t => (Math.Exp(n * t - x * Math.Sinh(t)) + sign * Math.Exp(-n * t - x * Math.Sinh(t))), 0, upper, panels) / Math.PI;
        var value = first - second;
        return order < 0 && n % 2 != 0 ? -value : value;
    }

    /// <summary>Largest order magnitude and argument supported by the real-order Bessel functions J, Y and I.</summary>
    public const double MaxRealOrder = 100;

    private static bool RealOrderDomain(double nu, double x, double maxX)
        => double.IsFinite(nu) && double.IsFinite(x) && x > 0 && x <= maxX && Math.Abs(nu) <= MaxRealOrder;

    /// <summary>The integral of exp(exponent(t)) from 0 until the exponent is below -745 (the double underflow), by Gauss-Legendre panels.</summary>
    private static double DecayingIntegral(Func<double, double> exponent, double scaleX)
    {
        var upper = 0.5;
        while (exponent(upper) > -745) upper += 0.5;
        var panels = (int)Math.Ceiling(upper * 4 + scaleX * Math.Sinh(Math.Min(upper, 1)) * 2) + 4;
        return Integrate(t => Math.Exp(exponent(t)), 0, upper, panels);
    }

    /// <summary>The leading factor (x/2)^nu / Gamma(nu + 1) of the Bessel series, with the sign of Gamma at a negative argument.</summary>
    private static double SeriesPrefactor(double nu, double half)
    {
        var y = nu + 1;
        var sign = y > 0 ? 1.0 : Math.Sign(Math.Sin(Math.PI * y));
        return sign * Math.Exp(nu * Math.Log(half) - LogGamma(y));
    }

    /// <summary>
    /// J of any real order for x &gt; 0, |order| &lt;= 100, x &lt;= 5000. Below x = 2 sqrt(|order| + 1) the power series (no cancellation there); above, Schlaefli's integral
    /// J = (1/pi) int_0^pi cos(nu t - x sin t) dt - (sin(nu pi)/pi) int_0^inf exp(-x sinh t - nu t) dt. Integer orders go to the trapezoid form.
    /// </summary>
    public static double BesselJReal(double nu, double x)
    {
        if (!RealOrderDomain(nu, x, 5000)) return double.NaN;
        if (nu == Math.Floor(nu)) return BesselJ((int)nu, x);
        if (x < 2 * Math.Sqrt(Math.Abs(nu) + 1))
        {
            var half = x / 2;
            var term = SeriesPrefactor(nu, half);
            var sum = term;
            for (var k = 1; k < 400; k++)
            {
                term *= -half * half / (k * (k + nu));
                sum += term;
                if (Math.Abs(term) < 1e-18 * Math.Abs(sum)) break;
            }
            return double.IsFinite(sum) ? sum : double.NaN;
        }
        var first = Integrate(t => Math.Cos(nu * t - x * Math.Sin(t)), 0, Math.PI, (int)Math.Ceiling((x + Math.Abs(nu)) / 2) + 8) / Math.PI;
        var tail = DecayingIntegral(t => -x * Math.Sinh(t) - nu * t, x);
        return first - Math.Sin(nu * Math.PI) / Math.PI * tail;
    }

    /// <summary>Y of any real order for 0 &lt; x &lt;= 5000 and |order| &lt;= 100, from Y = (1/pi) int_0^pi sin(x sin t - nu t) dt - (1/pi) int_0^inf (exp(nu t) + exp(-nu t) cos(nu pi)) exp(-x sinh t) dt. Integer orders go to the integer routine.</summary>
    public static double BesselYReal(double nu, double x)
    {
        if (!RealOrderDomain(nu, x, 5000)) return double.NaN;
        if (nu == Math.Floor(nu)) return BesselY((int)nu, x);
        var first = Integrate(t => Math.Sin(x * Math.Sin(t) - nu * t), 0, Math.PI, (int)Math.Ceiling((x + Math.Abs(nu)) / 2) + 8) / Math.PI;
        var cosine = Math.Cos(nu * Math.PI);
        double Exponent(double t) => Math.Abs(nu) * t - x * Math.Sinh(t);
        var upper = 0.5;
        while (Exponent(upper) > -745) upper += 0.5;
        var panels = (int)Math.Ceiling(upper * 4 + x * Math.Sinh(Math.Min(upper, 1)) * 2) + 4;
        var second = Integrate(t => Math.Exp(nu * t - x * Math.Sinh(t)) + cosine * Math.Exp(-nu * t - x * Math.Sinh(t)), 0, upper, panels) / Math.PI;
        var value = first - second;
        return double.IsFinite(value) ? value : double.NaN;
    }

    /// <summary>
    /// I of any real order for 0 &lt; x &lt;= 700 and |order| &lt;= 100. For a non-negative order and x up to 30 the power series, whose terms are all positive; otherwise
    /// I = (1/pi) int_0^pi exp(x cos t) cos(nu t) dt - (sin(nu pi)/pi) int_0^inf exp(-x cosh t - nu t) dt. Integer orders go to the trapezoid form.
    /// </summary>
    public static double BesselIReal(double nu, double x)
    {
        if (!RealOrderDomain(nu, x, 700)) return double.NaN;
        if (nu == Math.Floor(nu)) return BesselI((int)nu, x);
        if (nu >= 0 && x <= 30)
        {
            var half = x / 2;
            var term = SeriesPrefactor(nu, half);
            var sum = term;
            for (var k = 1; k < 600; k++)
            {
                term *= half * half / (k * (k + nu));
                sum += term;
                if (Math.Abs(term) < 1e-18 * Math.Abs(sum)) break;
            }
            return double.IsFinite(sum) ? sum : double.NaN;
        }
        var first = Integrate(t => Math.Exp(x * Math.Cos(t)) * Math.Cos(nu * t), 0, Math.PI, (int)Math.Ceiling((x + Math.Abs(nu)) / 2) + 8) / Math.PI;
        var tail = DecayingIntegral(t => -x * Math.Cosh(t) - nu * t, x);
        var result = first - Math.Sin(nu * Math.PI) / Math.PI * tail;
        return double.IsFinite(result) ? result : double.NaN;
    }

    /// <summary>Bessel function of the first kind and integer order, by the trapezoid rule on its integral form, which converges exponentially for this periodic integrand.</summary>
    public static double BesselJ(int order, double x)
    {
        if (double.IsNaN(x) || double.IsInfinity(x)) return double.NaN;
        var n = Math.Abs(order);
        if (n > 0 && Math.Abs(x) < 2 * Math.Sqrt(n + 1.0)) return BesselJSeries(order, n, x);
        var points = (int)Math.Min(100_000, 2 * (Math.Abs(x) + n) + 64);
        var sum = 0.0;
        for (var k = 0; k <= points; k++)
        {
            var tau = Math.PI * k / points;
            var value = Math.Cos(n * tau - x * Math.Sin(tau));
            sum += k == 0 || k == points ? 0.5 * value : value;
        }
        var result = sum / points;
        return order < 0 && order % 2 != 0 ? -result : result;
    }
}

/// <summary>
/// Orthogonal polynomial families by their three-term recurrences, run in exact rational arithmetic so a rational argument gives an exact value.
/// The recurrence is the definition used here; value tests compare to closed forms written out by hand, not to the same recurrence.
/// </summary>
public static class OrthogonalPolynomials
{
    private static readonly Rational Two = new(2, 1);

    public static Rational Legendre(int n, Rational x)
        => Recur(n, Rational.One, x, (k, p0, p1) => (new Rational(2 * k + 1, k + 1)) * x * p1 - new Rational(k, k + 1) * p0);

    public static Rational ChebyshevT(int n, Rational x)
        => Recur(n, Rational.One, x, (_, p0, p1) => Two * x * p1 - p0);

    public static Rational ChebyshevU(int n, Rational x)
        => Recur(n, Rational.One, Two * x, (_, p0, p1) => Two * x * p1 - p0);

    public static Rational Hermite(int n, Rational x, HermiteConvention convention)
        => convention == HermiteConvention.Physicists
            ? Recur(n, Rational.One, Two * x, (k, p0, p1) => Two * x * p1 - new Rational(2 * k, 1) * p0)
            : Recur(n, Rational.One, x, (k, p0, p1) => x * p1 - new Rational(k, 1) * p0);

    public static Rational Laguerre(int n, Rational x)
        => Recur(n, Rational.One, Rational.One - x, (k, p0, p1) => (new Rational(2 * k + 1, k + 1) - x / new Rational(k + 1, 1)) * p1 - new Rational(k, k + 1) * p0);

    /// <summary>Runs p_{k+1} = step(k, p_{k-1}, p_k) from p_0 and p_1 up to degree n.</summary>
    private static Rational Recur(int n, Rational p0, Rational p1, Func<int, Rational, Rational, Rational> step)
    {
        if (n < 0) throw new ArgumentOutOfRangeException(nameof(n), "The degree must not be negative.");
        if (n == 0) return p0;
        var (a, b) = (p0, p1);
        for (var k = 1; k < n; k++) (a, b) = (b, step(k, a, b));
        return b;
    }
}
