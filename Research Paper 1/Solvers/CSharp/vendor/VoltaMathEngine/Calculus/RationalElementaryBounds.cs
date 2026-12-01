using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Certified rational enclosures of exp, ln, sqrt, sin and cos over rational intervals, and of π, e and ln 2. Each value is a truncated Taylor or atanh series
/// summed in fixed point at 2^−128, where every term is one exact integer division (error below one unit, never propagated), plus the series' Lagrange or
/// geometric remainder. Results are rounded outward to the grid 2^−64. Arguments are rounded outward to that grid before evaluation, which is sound because
/// each function is evaluated only on pieces where it is monotone, and the exact points 0 (and 1 for ln) give exact values.
/// No floating-point arithmetic is used in any bound.
/// </summary>
internal static class RationalElementaryBounds
{
    private const int FixedBits = 128;
    private const int GridBits = 64;
    private static readonly BigInteger Unit = BigInteger.One << FixedBits;
    private static readonly Rational Half = new(1, 2);

    /// <summary>Arguments of exp above this are refused: the result would exceed about 10^304.</summary>
    internal static readonly Rational ExpLimit = new(700, 1);

    /// <summary>Arguments of sin and cos beyond this magnitude are refused, so the reduction by 2kπ stays a small multiple of π's enclosure width.</summary>
    internal static readonly Rational PeriodicLimit = new(1_000_000, 1);

    internal static CertifiedEnclosure Pi { get; } = ComputePi();
    internal static CertifiedEnclosure Ln2 { get; } = ComputeLn2();
    internal static CertifiedEnclosure E { get; } = ExpPoint(Rational.One)!;

    internal static Rational FloorToGrid(Rational x) => new(FloorDiv(x.Numerator << GridBits, x.Denominator), BigInteger.One << GridBits);

    internal static Rational CeilToGrid(Rational x) => -FloorToGrid(-x);

    private static CertifiedEnclosure Outward(Rational low, Rational high) => new(FloorToGrid(low), CeilToGrid(high));

    private static BigInteger FloorDiv(BigInteger n, BigInteger d)
    {
        var q = BigInteger.DivRem(n, d, out var r);
        return r.Sign != 0 && (r.Sign < 0) != (d.Sign < 0) ? q - 1 : q;
    }

    /// <summary>A fixed-point value A·2^−128 with an absolute error of at most Error·2^−128 plus <paramref name="remainder"/>, as an outward-rounded enclosure.</summary>
    private static CertifiedEnclosure FromFixed(BigInteger value, BigInteger error, Rational remainder)
    {
        var centre = new Rational(value, Unit);
        var radius = new Rational(error, Unit) + remainder;
        return Outward(centre - radius, centre + radius);
    }

    /// <summary>trunc(p^k · 2^128 / (q^k · m)) for p/q in lowest terms, the fixed-point value of (p/q)^k / m to within one unit.</summary>
    private static BigInteger FixedTerm(BigInteger pk, BigInteger qk, BigInteger m) => BigInteger.Divide(pk << FixedBits, qk * m);

    // ---- constants ----

    /// <summary>π = 16 atan(1/5) − 4 atan(1/239), each arctangent an alternating series whose error is below its first omitted term.</summary>
    private static CertifiedEnclosure ComputePi()
    {
        var (a5, e5) = AtanReciprocal(5, 70);
        var (a239, e239) = AtanReciprocal(239, 25);
        var value = 16 * a5 - 4 * a239;
        var error = 16 * e5 + 4 * e239;
        return FromFixed(value, error, Rational.Zero);
    }

    /// <summary>Σ_{k=0}^{K−1} (−1)^k / ((2k+1) n^{2k+1}) in fixed point, with an error bound in units that includes the first omitted term.</summary>
    private static (BigInteger Value, BigInteger Error) AtanReciprocal(int n, int terms)
    {
        BigInteger total = 0;
        BigInteger power = n; // n^{2k+1}
        for (var k = 0; k < terms; k++)
        {
            var term = BigInteger.Divide(Unit, power * (2 * k + 1));
            total += k % 2 == 0 ? term : -term;
            power *= n * n;
        }
        var omitted = BigInteger.Divide(Unit, power * (2 * terms + 1)) + 1;
        return (total, terms + omitted);
    }

    /// <summary>ln 2 = 2 atanh(1/3).</summary>
    private static CertifiedEnclosure ComputeLn2()
    {
        var (value, error, remainder) = AtanhSeries(BigInteger.One, new BigInteger(3), 60);
        return FromFixed(2 * value, 2 * error, remainder * new Rational(2, 1));
    }

    /// <summary>
    /// Σ_{k=0}^{K−1} s^{2k+1}/(2k+1) for s = p/q in [0, 1/2], with the tail bound s^{2K+1} / ((2K+1)(1 − s²)) ≤ (4/3) s^{2K+1}/(2K+1).
    /// </summary>
    private static (BigInteger Value, BigInteger Error, Rational Remainder) AtanhSeries(BigInteger p, BigInteger q, int terms)
    {
        BigInteger total = 0;
        BigInteger pk = p, qk = q;
        var square = p * p;
        var qSquare = q * q;
        for (var k = 0; k < terms; k++)
        {
            total += FixedTerm(pk, qk, 2 * k + 1);
            pk *= square;
            qk *= qSquare;
        }
        var remainder = new Rational(pk * 4, qk * 3 * (2 * terms + 1));
        return (total, terms, remainder);
    }

    // ---- exp ----

    /// <summary>exp over [low, high]; null above <see cref="ExpLimit"/>.</summary>
    internal static CertifiedEnclosure? Exp(CertifiedEnclosure x)
    {
        if (x.Upper > ExpLimit) return null;
        var low = ExpPoint(FloorToGrid(x.Lower));
        var high = ExpPoint(CeilToGrid(x.Upper));
        if (low is null || high is null) return null;
        return new(low.Lower, high.Upper);
    }

    /// <summary>exp(x) for a rational x: x = n + r with |r| ≤ 1/2, exp(r) by Taylor with remainder 2|r|^{N+1}/(N+1)!, times e^n by repeated outward squaring.</summary>
    private static CertifiedEnclosure? ExpPoint(Rational x)
    {
        if (x == Rational.Zero) return CertifiedEnclosure.Exact(Rational.One);
        if (x == Rational.One) return TaylorExp(Rational.One, true);
        if (x > ExpLimit) return null;
        // A very negative argument underflows: enclose by [0, exp(−700)].
        if (x < -ExpLimit) return new(Rational.Zero, ExpPoint(-ExpLimit)!.Upper);
        var n = FloorDiv(2 * x.Numerator + x.Denominator, 2 * x.Denominator); // the nearest integer, so |x − n| ≤ 1/2
        var reduced = TaylorExp(x - new Rational(n, BigInteger.One), false);
        return n.IsZero ? reduced : Multiply(reduced, PositivePower(E, (int)n));
    }

    /// <summary>Σ_{i=0}^{N} r^i / i! with the remainder bound c·|r|^{N+1}/(N+1)!, c = e^{1/2} ≤ 2 for |r| ≤ 1/2 or c = 3 for r = 1.</summary>
    private static CertifiedEnclosure TaylorExp(Rational r, bool isOne)
    {
        const int N = 40;
        BigInteger total = 0;
        BigInteger pk = 1, qk = 1, factorial = 1;
        for (var i = 0; i <= N; i++)
        {
            if (i > 0) { pk *= r.Numerator; qk *= r.Denominator; factorial *= i; }
            var term = FixedTerm(BigInteger.Abs(pk), qk, factorial);
            total += pk.Sign < 0 ? -term : term;
        }
        var absR = r < Rational.Zero ? -r : r;
        var bound = isOne ? new Rational(3, 1) : new Rational(2, 1);
        var remainder = bound * Pow(absR, N + 1) / new Rational(factorial * (N + 1), BigInteger.One);
        return FromFixed(total, N + 1, remainder);
    }

    // ---- ln ----

    /// <summary>ln over [low, high]; null unless low &gt; 0.</summary>
    internal static CertifiedEnclosure? Ln(CertifiedEnclosure x)
    {
        if (x.Lower <= Rational.Zero) return null;
        var lowArgument = FloorToGrid(x.Lower);
        if (lowArgument <= Rational.Zero) lowArgument = x.Lower;
        return new(LnPoint(lowArgument).Lower, LnPoint(CeilToGrid(x.Upper)).Upper);
    }

    /// <summary>ln(x) = k ln 2 + 2 atanh((m − 1)/(m + 1)) with x = 2^k m, m in [1, 2), so the atanh argument is in [0, 1/3).</summary>
    private static CertifiedEnclosure LnPoint(Rational x)
    {
        if (x == Rational.One) return CertifiedEnclosure.Exact(Rational.Zero);
        var k = (int)(x.Numerator.GetBitLength() - x.Denominator.GetBitLength());
        var m = k >= 0 ? x / new Rational(BigInteger.One << k, BigInteger.One) : x * new Rational(BigInteger.One << -k, BigInteger.One);
        if (m < Rational.One) { m *= new Rational(2, 1); k--; }
        else if (m >= new Rational(2, 1)) { m /= new Rational(2, 1); k++; }
        var s = (m - Rational.One) / (m + Rational.One);
        var (value, error, remainder) = AtanhSeries(s.Numerator, s.Denominator, 45);
        var atanh = FromFixed(2 * value, 2 * error, remainder * new Rational(2, 1));
        var scaled = Multiply(Ln2, CertifiedEnclosure.Exact(new Rational(k, 1)));
        var sum = atanh.Add(scaled);
        return Outward(sum.Lower, sum.Upper);
    }

    // ---- sqrt ----

    /// <summary>sqrt over [low, high]; null when low &lt; 0. Exact at squares of grid points.</summary>
    internal static CertifiedEnclosure? Sqrt(CertifiedEnclosure x)
    {
        if (x.Lower < Rational.Zero) return null;
        return new(SqrtBound(x.Lower, false), SqrtBound(x.Upper, true));
    }

    private static Rational SqrtBound(Rational x, bool upper)
    {
        if (x.Numerator.IsZero) return Rational.Zero;
        var scaled = x.Numerator << (2 * GridBits);
        var n = upper ? -FloorDiv(-scaled, x.Denominator) : FloorDiv(scaled, x.Denominator);
        var root = IntegerSqrt(n);
        // root² ≤ floor(x·2^128) ≤ x·2^128 for the lower bound; after the step, root² ≥ ceil(x·2^128) ≥ x·2^128 for the upper.
        if (upper && root * root < n) root += 1;
        return new Rational(root, BigInteger.One << GridBits);
    }

    private static BigInteger IntegerSqrt(BigInteger n)
    {
        if (n.Sign <= 0) return BigInteger.Zero;
        var x = BigInteger.One << (int)((n.GetBitLength() + 1) / 2);
        while (true)
        {
            var y = (x + n / x) >> 1;
            if (y >= x) return x;
            x = y;
        }
    }

    // ---- sin and cos ----

    /// <summary>sin over [low, high]: the unit interval when the width is at least 1, otherwise the range after reduction to [−4, 4].</summary>
    internal static CertifiedEnclosure? Sin(CertifiedEnclosure x) => Periodic(x, true);

    internal static CertifiedEnclosure? Cos(CertifiedEnclosure x) => Periodic(x, false);

    private static CertifiedEnclosure? Periodic(CertifiedEnclosure x, bool sine)
    {
        if (Abs(x.Lower) > PeriodicLimit || Abs(x.Upper) > PeriodicLimit) return null;
        if (x.Lower == x.Upper && x.Lower == Rational.Zero) return CertifiedEnclosure.Exact(sine ? Rational.Zero : Rational.One);
        if (x.Width >= Rational.One) return new(-Rational.One, Rational.One);
        // Reduce by t = 2kπ with k nearest to the midpoint over 2π. The set {x − t'} for t' in t's enclosure contains the true reduced interval, and sin and
        // cos are 2π-periodic, so the range over it contains the true range.
        var mid = (x.Lower + x.Upper) * Half;
        var twoPiApprox = new Rational(2, 1) * Pi.Lower;
        var k = FloorDiv(2 * mid.Numerator * twoPiApprox.Denominator + twoPiApprox.Numerator * mid.Denominator, 2 * twoPiApprox.Numerator * mid.Denominator);
        var low = x.Lower;
        var high = x.Upper;
        if (!k.IsZero)
        {
            var shift = Multiply(Pi, CertifiedEnclosure.Exact(new Rational(2 * k, BigInteger.One)));
            low = FloorToGrid(x.Lower - shift.Upper);
            high = CeilToGrid(x.Upper - shift.Lower);
        }
        // Now [low, high] lies in [−4, 4]. Critical points there: sin has a maximum at π/2 and a minimum at −π/2; cos a maximum at 0 and minima at ±π.
        var halfPi = new CertifiedEnclosure(Pi.Lower * Half, Pi.Upper * Half);
        bool MayContain(CertifiedEnclosure point) => point.Lower <= high && point.Upper >= low;
        var atLow = TaylorPeriodic(low, sine);
        var atHigh = TaylorPeriodic(high, sine);
        var min = Min(atLow.Lower, atHigh.Lower);
        var max = Max(atLow.Upper, atHigh.Upper);
        if (sine)
        {
            if (MayContain(halfPi)) max = Rational.One;
            if (MayContain(new(-halfPi.Upper, -halfPi.Lower))) min = -Rational.One;
        }
        else
        {
            if (low <= Rational.Zero && high >= Rational.Zero) max = Rational.One;
            if (MayContain(Pi) || MayContain(new(-Pi.Upper, -Pi.Lower))) min = -Rational.One;
        }
        return new(Max(min, -Rational.One), Min(max, Rational.One));
    }

    /// <summary>sin(x) or cos(x) for a rational |x| ≤ 4 by Taylor to degree 2N+1 (sine) or 2N (cosine), with the Lagrange remainder |x|^{d+1}/(d+1)!.</summary>
    private static CertifiedEnclosure TaylorPeriodic(Rational x, bool sine)
    {
        if (x == Rational.Zero) return CertifiedEnclosure.Exact(sine ? Rational.Zero : Rational.One);
        const int N = 34;
        var degree = sine ? 2 * N + 1 : 2 * N;
        BigInteger total = 0;
        var p = BigInteger.Abs(x.Numerator);
        var q = x.Denominator;
        BigInteger pk = 1, qk = 1, factorial = 1;
        var terms = 0;
        for (var i = 0; i <= degree; i++)
        {
            if (i > 0) { pk *= p; qk *= q; factorial *= i; }
            if (sine ? i % 2 == 0 : i % 2 == 1) continue;
            var term = FixedTerm(pk, qk, factorial);
            total += (i / 2) % 2 == 1 ? -term : term;
            terms++;
        }
        if (sine && x.Numerator.Sign < 0) total = -total;
        var remainder = Pow(Abs(x), degree + 1) / new Rational(factorial * (degree + 1), BigInteger.One);
        return FromFixed(total, terms, remainder);
    }

    // ---- interval helpers ----

    internal static CertifiedEnclosure Multiply(CertifiedEnclosure a, CertifiedEnclosure b)
    {
        var product = a.Multiply(b);
        return Outward(product.Lower, product.Upper);
    }

    /// <summary>a^n for an interval of positive numbers and an integer n, by repeated outward-rounded squaring (monotone, so endpoint-wise).</summary>
    private static CertifiedEnclosure PositivePower(CertifiedEnclosure a, int n)
    {
        if (n < 0)
        {
            var positive = PositivePower(a, -n);
            return Outward(Rational.One / positive.Upper, Rational.One / positive.Lower);
        }
        var result = CertifiedEnclosure.Exact(Rational.One);
        var b = a;
        var e = n;
        while (e > 0)
        {
            if ((e & 1) == 1) result = Multiply(result, b);
            e >>= 1;
            if (e > 0) b = Multiply(b, b);
        }
        return result;
    }

    /// <summary>a^n exactly for an integer n ≥ 0: monotone for odd n; for even n the range of |a|^n, which starts at 0 when a contains 0.</summary>
    internal static CertifiedEnclosure ExactPower(CertifiedEnclosure a, int n)
    {
        if (n == 0) return CertifiedEnclosure.Exact(Rational.One);
        var low = Pow(a.Lower, n);
        var high = Pow(a.Upper, n);
        if (n % 2 == 1) return new(low, high);
        if (a.Lower <= Rational.Zero && a.Upper >= Rational.Zero) return new(Rational.Zero, Max(low, high));
        return new(Min(low, high), Max(low, high));
    }

    private static Rational Pow(Rational x, int n)
    {
        var result = Rational.One;
        for (var i = 0; i < n; i++) result *= x;
        return result;
    }

    private static Rational Abs(Rational x) => x < Rational.Zero ? -x : x;

    private static Rational Min(Rational a, Rational b) => a < b ? a : b;

    private static Rational Max(Rational a, Rational b) => a > b ? a : b;
}
