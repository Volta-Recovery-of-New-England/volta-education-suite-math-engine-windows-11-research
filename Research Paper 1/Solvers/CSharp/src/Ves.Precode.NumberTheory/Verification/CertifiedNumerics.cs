using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.NumberTheory.Verification;

/// <summary>Q.V6 status taxonomy for every non-exact numerical output (Q.V6 section 1).</summary>
public enum NumericLabel
{
    /// <summary>The enclosure has zero width: the value is an exact rational.</summary>
    Exact,

    /// <summary>A rigorous enclosure that meets the requested width.</summary>
    CertifiedApproximate,

    /// <summary>A rigorous enclosure wider than requested, because a manifest limit was reached.</summary>
    PrecisionLimited,

    /// <summary>An observation with no containment guarantee about any constant (histograms, fitted constants, ratios).</summary>
    Empirical,
}

/// <summary>
/// A Q.V6 numerical result. The enclosure is the V2027 engine's <see cref="CertifiedEnclosure"/> (rational endpoints).
/// <see cref="Label"/> is computed from the enclosure and the requested width, so it cannot be mislabeled; an empirical
/// value carries no enclosure.
/// </summary>
public sealed record NumericResult(CertifiedEnclosure? Enclosure, Rational? RequestedWidth, double? Observation, string Source)
{
    public NumericLabel Label =>
        Enclosure is null ? NumericLabel.Empirical
        : Enclosure.Width == Rational.Zero ? NumericLabel.Exact
        : RequestedWidth is { } w && Enclosure.Width <= w ? NumericLabel.CertifiedApproximate
        : RequestedWidth is null ? NumericLabel.CertifiedApproximate
        : NumericLabel.PrecisionLimited;

    public static NumericResult Empirical(double observation, string source) => new(null, null, observation, source);

    /// <summary>Display that never shows an unqualified decimal: an interval with its label.</summary>
    public override string ToString() => Enclosure is null
        ? $"{Observation} (empirical: {Source})"
        : $"[{CertifiedNumerics.Decimal(Enclosure.Lower, 20, false)}, {CertifiedNumerics.Decimal(Enclosure.Upper, 20, true)}] ({Label})";
}

/// <summary>
/// Arbitrary-precision certified elementary functions returning engine <see cref="CertifiedEnclosure"/> values (Q.V6
/// through the I2.4 contract). The engine's own RationalElementaryBounds is internal and fixed at 64 grid bits, so the
/// precode provides these routines. Every enclosure comes from explicit series remainders, and endpoints are rounded
/// outward to a dyadic grid of the working precision.
/// </summary>
public static class CertifiedNumerics
{
    private static Rational R(BigInteger n, BigInteger d) => new(n, d);
    private static Rational R(long n) => new(n, 1);

    private static BigInteger FloorDiv(BigInteger a, BigInteger b)
    {
        BigInteger q = BigInteger.DivRem(a, b, out BigInteger r);
        return !r.IsZero && (r.Sign < 0) != (b.Sign < 0) ? q - 1 : q;
    }

    public static Rational Down(Rational x, int bits) => R(FloorDiv(x.Numerator << bits, x.Denominator), BigInteger.One << bits);

    public static Rational Up(Rational x, int bits) => -Down(-x, bits);

    private static CertifiedEnclosure Outward(Rational lo, Rational hi, int bits) => new(Down(lo, bits), Up(hi, bits));

    private static Rational Abs(Rational x) => x < Rational.Zero ? -x : x;

    /// <summary>exp(x) for rational x: x = t 2^m with |t| &lt;= 1/2; Taylor with remainder 2|t|^n/n!; then square m times.</summary>
    public static CertifiedEnclosure Exp(Rational x, int bits)
    {
        int m = 0;
        Rational t = x;
        while (Abs(t) > R(1, 2))
        {
            t = t / R(2);
            m++;
        }

        int work = bits + m + 16;
        Rational sum = Rational.Zero, term = Rational.One;
        int n = 0;
        Rational tol = R(BigInteger.One, BigInteger.One << work);
        while (true)
        {
            sum += term;
            n++;
            term = term * t / R(n);
            Rational rem = R(2) * Abs(term);
            if (rem < tol)
            {
                break;
            }
        }

        Rational remBound = R(2) * Abs(term);
        Rational lo = Down(sum - remBound, work), hi = Up(sum + remBound, work);
        for (int i = 0; i < m; i++)
        {
            lo = Down(lo * lo, work);
            hi = Up(hi * hi, work);
        }

        return Outward(lo, hi, bits);
    }

    /// <summary>exp over an enclosure (monotone): [exp(lo).Lower, exp(hi).Upper].</summary>
    public static CertifiedEnclosure Exp(CertifiedEnclosure x, int bits) => new(Exp(x.Lower, bits).Lower, Exp(x.Upper, bits).Upper);

    /// <summary>2 atanh(z) = 2 sum z^(2j+1)/(2j+1) for |z| &lt; 1, remainder 2|z|^(2n+1)/((2n+1)(1 - z^2)).</summary>
    private static CertifiedEnclosure TwoAtanh(Rational z, int work)
    {
        Rational z2 = z * z, power = z, sum = Rational.Zero;
        Rational tol = R(BigInteger.One, BigInteger.One << (work + 4));
        int j = 0;
        while (true)
        {
            sum += power / R((2 * j) + 1);
            j++;
            power *= z2;
            Rational rem = R(2) * Abs(power) / (R((2 * j) + 1) * (Rational.One - z2));
            if (rem < tol)
            {
                return new CertifiedEnclosure((R(2) * sum) - rem, (R(2) * sum) + rem);
            }
        }
    }

    /// <summary>ln 2 = 2 atanh(1/3).</summary>
    public static CertifiedEnclosure Ln2(int bits)
    {
        var e = TwoAtanh(R(1, 3), bits + 8);
        return Outward(e.Lower, e.Upper, bits);
    }

    /// <summary>ln(x) for rational x &gt; 0: x = 2^k y with y in [2/3, 4/3], ln x = k ln 2 + 2 atanh((y-1)/(y+1)).</summary>
    public static CertifiedEnclosure Ln(Rational x, int bits)
    {
        if (x <= Rational.Zero)
        {
            throw new ArgumentOutOfRangeException(nameof(x), "ln needs x > 0.");
        }

        int k = 0;
        Rational y = x;
        while (y > R(4, 3))
        {
            y = y / R(2);
            k++;
        }

        while (y < R(2, 3))
        {
            y = y * R(2);
            k--;
        }

        int work = bits + 16 + (int)Math.Ceiling(Math.Log2(Math.Abs(k) + 1));
        var a = TwoAtanh((y - Rational.One) / (y + Rational.One), work);
        var l2 = Ln2(work);
        Rational kl = R(k);
        var kLn2 = k >= 0 ? new CertifiedEnclosure(kl * l2.Lower, kl * l2.Upper) : new CertifiedEnclosure(kl * l2.Upper, kl * l2.Lower);
        var s = kLn2.Add(a);
        return Outward(s.Lower, s.Upper, bits);
    }

    public static CertifiedEnclosure Ln(CertifiedEnclosure x, int bits) => new(Ln(x.Lower, bits).Lower, Ln(x.Upper, bits).Upper);

    /// <summary>sqrt(x) for rational x &gt;= 0 by integer square roots of the scaled numerator and denominator.</summary>
    public static CertifiedEnclosure Sqrt(Rational x, int bits)
    {
        if (x < Rational.Zero)
        {
            throw new ArgumentOutOfRangeException(nameof(x));
        }

        BigInteger scaled = FloorDiv(x.Numerator << (2 * bits), x.Denominator);
        BigInteger s = ISqrt(scaled);
        Rational lo = R(s, BigInteger.One << bits);
        Rational hi = R(s + 1, BigInteger.One << bits);
        if (s * s == scaled && R(scaled, BigInteger.One << (2 * bits)) == x)
        {
            hi = lo;
        }

        return new CertifiedEnclosure(lo, hi);
    }

    private static BigInteger ISqrt(BigInteger x)
    {
        if (x.Sign <= 0)
        {
            return BigInteger.Zero;
        }

        BigInteger r = BigInteger.One << (int)((x.GetBitLength() + 1) / 2);
        while (true)
        {
            BigInteger next = (r + (x / r)) >> 1;
            if (next >= r)
            {
                break;
            }

            r = next;
        }

        while (r * r > x)
        {
            r--;
        }

        while ((r + 1) * (r + 1) <= x)
        {
            r++;
        }

        return r;
    }

    /// <summary>atan(1/q) by the alternating series; partial sums bracket the value.</summary>
    private static CertifiedEnclosure AtanInv(int q, int work)
    {
        Rational x = R(1, q), x2 = x * x, power = x, sum = Rational.Zero;
        Rational tol = R(BigInteger.One, BigInteger.One << (work + 4));
        for (int j = 0; ; j++)
        {
            Rational term = power / R((2 * j) + 1);
            Rational next = j % 2 == 0 ? sum + term : sum - term;
            if (term < tol)
            {
                return sum <= next ? new CertifiedEnclosure(sum, next) : new CertifiedEnclosure(next, sum);
            }

            sum = next;
            power *= x2;
        }
    }

    /// <summary>pi = 16 atan(1/5) - 4 atan(1/239) (Machin).</summary>
    public static CertifiedEnclosure Pi(int bits)
    {
        int work = bits + 10;
        var a = AtanInv(5, work);
        var b = AtanInv(239, work);
        Rational lo = (R(16) * a.Lower) - (R(4) * b.Upper), hi = (R(16) * a.Upper) - (R(4) * b.Lower);
        return Outward(lo, hi, bits);
    }

    /// <summary>pi by a second, independent route: Machin-like 4 atan(1/2) + 4 atan(1/3) (Euler); used for cross-route checks.</summary>
    public static CertifiedEnclosure PiEuler(int bits)
    {
        int work = bits + 10;
        var a = AtanInv(2, work);
        var b = AtanInv(3, work);
        return Outward(R(4) * (a.Lower + b.Lower), R(4) * (a.Upper + b.Upper), bits);
    }

    /// <summary>x^y = exp(y ln x) for rational x &gt; 0 and rational y.</summary>
    public static CertifiedEnclosure Pow(Rational x, Rational y, int bits)
    {
        if (y.Denominator.IsOne && BigInteger.Abs(y.Numerator) < 4096)
        {
            Rational v = Rational.One;
            int e = (int)BigInteger.Abs(y.Numerator);
            for (int i = 0; i < e; i++)
            {
                v *= x;
            }

            return CertifiedEnclosure.Exact(y.Numerator.Sign < 0 ? Rational.One / v : v);
        }

        int work = bits + 32;
        var l = Ln(x, work);
        var yl = y >= Rational.Zero ? new CertifiedEnclosure(y * l.Lower, y * l.Upper) : new CertifiedEnclosure(y * l.Upper, y * l.Lower);
        var r = Exp(yl, work);
        return Outward(r.Lower, r.Upper, bits);
    }

    /// <summary>
    /// zeta(s) for rational s &gt; 1 by Euler-Maclaurin with N terms and p Bernoulli corrections. The integrand x^-s is
    /// completely monotone, so the remainder after the B_2p term lies between 0 and the first omitted term (Olver,
    /// Asymptotics and Special Functions, ch. 8, section 6; cited theorem). The enclosure is therefore the hull of the
    /// p- and (p+1)-term sums, widened by the enclosure widths of the individual powers.
    /// </summary>
    public static CertifiedEnclosure Zeta(Rational s, int bits, int n = 40, int p = 12)
    {
        if (s <= Rational.One)
        {
            throw new ArgumentOutOfRangeException(nameof(s), "Real s > 1 required.");
        }

        int work = bits + 32;
        var acc = CertifiedEnclosure.Exact(Rational.Zero);
        for (int k = 1; k < n; k++)
        {
            acc = acc.Add(Pow(R(k), -s, work));
        }

        Rational nn = R(n);
        var nPowMinusS = Pow(nn, -s, work);
        // N^(1-s)/(s-1) + N^-s / 2
        var head = acc.Add(new CertifiedEnclosure(nPowMinusS.Lower * nn / (s - Rational.One), nPowMinusS.Upper * nn / (s - Rational.One)))
                      .Add(new CertifiedEnclosure(nPowMinusS.Lower / R(2), nPowMinusS.Upper / R(2)));
        Rational[] bern = Bernoulli2k(p + 1);
        CertifiedEnclosure sumP = head;
        CertifiedEnclosure? sumPrev = null;
        Rational rising = s;                    // s (s+1) ... (s + 2k - 2)
        Rational fact = R(2);                   // (2k)!
        var power = new CertifiedEnclosure(nPowMinusS.Lower / nn, nPowMinusS.Upper / nn);   // N^(-s-1)
        for (int k = 1; k <= p + 1; k++)
        {
            Rational coef = bern[k] / fact * rising;
            var term = coef >= Rational.Zero ? new CertifiedEnclosure(coef * power.Lower, coef * power.Upper) : new CertifiedEnclosure(coef * power.Upper, coef * power.Lower);
            sumPrev = sumP;
            sumP = sumP.Add(term);
            rising *= (s + R((2 * k) - 1)) * (s + R(2 * k));
            fact *= R(((2 * k) + 1) * ((2 * k) + 2));
            power = new CertifiedEnclosure(power.Lower / (nn * nn), power.Upper / (nn * nn));
        }

        Rational lo = sumPrev!.Lower < sumP.Lower ? sumPrev.Lower : sumP.Lower;
        Rational hi = sumPrev.Upper > sumP.Upper ? sumPrev.Upper : sumP.Upper;
        return Outward(lo, hi, bits);
    }

    /// <summary>B_2, B_4, ..., B_2k (index 1..k) by the Akiyama-Tanigawa algorithm (exact).</summary>
    public static Rational[] Bernoulli2k(int k)
    {
        int nmax = 2 * k;
        var a = new Rational[nmax + 1];
        var b = new Rational[nmax + 1];
        for (int m = 0; m <= nmax; m++)
        {
            a[m] = R(1, m + 1);
            for (int j = m; j >= 1; j--)
            {
                a[j - 1] = R(j) * (a[j - 1] - a[j]);
            }

            b[m] = a[0];   // B_m with B_1 = +1/2
        }

        var outp = new Rational[k + 1];
        outp[0] = Rational.One;
        for (int i = 1; i <= k; i++)
        {
            outp[i] = b[2 * i];
        }

        return outp;
    }

    /// <summary>
    /// Isolates a discrete value from an enclosure (Q.V6 section 1): returns the unique integer in the enclosure, or null
    /// when the enclosure contains zero or several integers. A cited discreteness theorem must justify the use.
    /// </summary>
    public static BigInteger? IsolateInteger(CertifiedEnclosure e)
    {
        ArgumentNullException.ThrowIfNull(e);
        BigInteger lo = -FloorDiv(-e.Lower.Numerator, e.Lower.Denominator);   // ceil
        BigInteger hi = FloorDiv(e.Upper.Numerator, e.Upper.Denominator);
        return lo == hi ? lo : null;
    }

    /// <summary>Decimal string of a rational, rounded down (or up) at the given digits.</summary>
    public static string Decimal(Rational x, int digits, bool roundUp)
    {
        BigInteger scale = BigInteger.Pow(10, digits);
        BigInteger v = roundUp ? -FloorDiv(-x.Numerator * scale, x.Denominator) : FloorDiv(x.Numerator * scale, x.Denominator);
        string sign = v.Sign < 0 ? "-" : string.Empty;
        string s = BigInteger.Abs(v).ToString(System.Globalization.CultureInfo.InvariantCulture).PadLeft(digits + 1, '0');
        return sign + s[..^digits] + "." + s[^digits..];
    }

    /// <summary>Width as a power of two: number of correct bits (floor of -log2 width), or int.MaxValue for exact.</summary>
    public static int CorrectBits(CertifiedEnclosure e)
    {
        ArgumentNullException.ThrowIfNull(e);
        if (e.Width == Rational.Zero)
        {
            return int.MaxValue;
        }

        return (int)Math.Floor(-(BigInteger.Log(e.Width.Numerator, 2) - BigInteger.Log(e.Width.Denominator, 2)));
    }
}
