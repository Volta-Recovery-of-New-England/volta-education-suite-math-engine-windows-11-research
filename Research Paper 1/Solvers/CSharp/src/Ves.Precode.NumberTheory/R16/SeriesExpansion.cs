using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R16;

/// <summary>Greedy-type series expansions of x in (0, 1] (R16.1).</summary>
public enum ExpansionKind
{
    /// <summary>x = 1/q1 + 1/(q1 q2) + ..., q_{n+1} &gt;= q_n &gt;= 2; digit q = ceil(1/x), map T x = q x - 1.</summary>
    Engel,

    /// <summary>
    /// Pierce = first Ostrogradsky series (R16 second pass): x = 1/q1 - 1/(q1 q2) + ..., 1 &lt;= q1 &lt; q2 &lt; ...;
    /// digit q = floor(1/x), map T x = 1 - q x.
    /// </summary>
    Pierce,

    /// <summary>
    /// Second Ostrogradsky series (Albeverio-Pratsiovyta-Torbin, arXiv:1506.04353, eq. (2)):
    /// x = 1/q1 - 1/q2 + 1/q3 - ..., q_{n+1} &gt;= q_n (q_n + 1); greedy digit q = floor(1/x), map x -&gt; 1/q - x
    /// (the greedy algorithm is derived, not transcribed from the paper).
    /// </summary>
    SecondOstrogradsky,
}

/// <summary>
/// R16.1 parameterized expansion engine. Rational inputs use exact arithmetic; real inputs are handled through
/// rational enclosures with certified digit decisions. No digit is ever decided in floating point.
/// Convention for x = 1 (R16.1 section 7): every kind gives the single digit 1 (Engel digit 1 is the recorded exception
/// to q &gt;= 2).
/// </summary>
public static class SeriesExpansion
{
    public const string GreedySecondOstrogradskyLabel =
        "greedy digit algorithm for the second Ostrogradsky series: " + SpecLabels.DerivedReviewerCheck;

    /// <summary>Digit of x under the given kind (x in (0, 1]).</summary>
    public static BigInteger Digit(BigRational x, ExpansionKind kind)
    {
        if (x.Sign <= 0 || x > BigRational.One)
        {
            throw new ArgumentOutOfRangeException(nameof(x), "x must lie in (0, 1].");
        }

        BigRational inv = BigRational.One / x;
        return kind == ExpansionKind.Engel ? inv.Ceiling() : inv.Floor();
    }

    /// <summary>The digit map T applied to x with its digit q.</summary>
    public static BigRational Step(BigRational x, BigInteger q, ExpansionKind kind) => kind switch
    {
        ExpansionKind.Engel => (q * x) - BigRational.One,
        ExpansionKind.Pierce => BigRational.One - (q * x),
        _ => new BigRational(BigInteger.One, q) - x,
    };

    /// <summary>Finite expansion of a rational x in (0, 1] (terminates for every rational; capped at maxDigits).</summary>
    public static ResearchResult<IReadOnlyList<BigInteger>> Expand(BigRational x, ExpansionKind kind, int maxDigits = 100_000)
    {
        var digits = new List<BigInteger>();
        while (x.Sign != 0)
        {
            if (digits.Count >= maxDigits)
            {
                return ResearchResult<IReadOnlyList<BigInteger>>.Limited($"{kind} expansion exceeded {maxDigits} digits");
            }

            BigInteger q = Digit(x, kind);
            digits.Add(q);
            x = Step(x, q, kind);
        }

        var result = ResearchResult<IReadOnlyList<BigInteger>>.Exact(digits, $"{kind} expansion (exact rational arithmetic)");
        return kind == ExpansionKind.SecondOstrogradsky
            ? result with { Conditions = new[] { GreedySecondOstrogradskyLabel } }
            : result;
    }

    /// <summary>First maxDigits digits of a rational (no termination requirement).</summary>
    public static IReadOnlyList<BigInteger> Prefix(BigRational x, ExpansionKind kind, int maxDigits)
    {
        var digits = new List<BigInteger>();
        while (x.Sign != 0 && digits.Count < maxDigits)
        {
            BigInteger q = Digit(x, kind);
            digits.Add(q);
            x = Step(x, q, kind);
        }

        return digits;
    }

    /// <summary>Exact partial sum S_N of the first N digits (all digits if N is null).</summary>
    public static BigRational Reconstruct(IReadOnlyList<BigInteger> digits, ExpansionKind kind, int? count = null)
    {
        ArgumentNullException.ThrowIfNull(digits);
        int n = count ?? digits.Count;
        BigRational s = BigRational.Zero;
        BigInteger product = BigInteger.One;
        for (int i = 0; i < n; i++)
        {
            BigRational term;
            if (kind == ExpansionKind.SecondOstrogradsky)
            {
                term = new BigRational(BigInteger.One, digits[i]);
            }
            else
            {
                product *= digits[i];
                term = new BigRational(BigInteger.One, product);
            }

            s += (kind == ExpansionKind.Engel || i % 2 == 0) ? term : -term;
        }

        return s;
    }

    /// <summary>Admissibility of a digit word (R16.1 definitions; the final Engel digit 1 is allowed only for x = 1).</summary>
    public static bool IsAdmissible(IReadOnlyList<BigInteger> digits, ExpansionKind kind)
    {
        ArgumentNullException.ThrowIfNull(digits);
        if (digits.Count == 0)
        {
            return true;
        }

        switch (kind)
        {
            case ExpansionKind.Engel:
                if (digits.Count == 1 && digits[0].IsOne)
                {
                    return true;
                }

                if (digits[0] < 2)
                {
                    return false;
                }

                for (int i = 0; i + 1 < digits.Count; i++)
                {
                    if (digits[i + 1] < digits[i])
                    {
                        return false;
                    }
                }

                return true;
            case ExpansionKind.Pierce:
                if (digits[0] < 1)
                {
                    return false;
                }

                for (int i = 0; i + 1 < digits.Count; i++)
                {
                    if (digits[i + 1] <= digits[i])
                    {
                        return false;
                    }
                }

                return true;
            default:
                if (digits[0] < 1)
                {
                    return false;
                }

                for (int i = 0; i + 1 < digits.Count; i++)
                {
                    if (digits[i + 1] < digits[i] * (digits[i] + 1))
                    {
                        return false;
                    }
                }

                return true;
        }
    }

    /// <summary>
    /// Independent-increment symbols of the second Ostrogradsky expansion (1506.04353, eq. (3)):
    /// d_1 = q_1, d_{k+1} = q_{k+1} - q_k (q_k + 1) + 1 (each &gt;= 1 for admissible words).
    /// </summary>
    public static IReadOnlyList<BigInteger> SecondOstrogradskyDifferences(IReadOnlyList<BigInteger> q)
    {
        ArgumentNullException.ThrowIfNull(q);
        var d = new List<BigInteger>(q.Count);
        for (int k = 0; k < q.Count; k++)
        {
            d.Add(k == 0 ? q[0] : q[k] - (q[k - 1] * (q[k - 1] + 1)) + 1);
        }

        return d;
    }

    /// <summary>Pierce digits of a/b by Ahn's iteration r -&gt; b mod r from r = a (arXiv:2610.26594 section 1), 1 &lt;= a &lt;= b.</summary>
    public static IReadOnlyList<BigInteger> PierceByRemainders(BigInteger a, BigInteger b)
    {
        if (a.Sign <= 0 || a > b)
        {
            throw new ArgumentOutOfRangeException(nameof(a), "1 <= a <= b required.");
        }

        var digits = new List<BigInteger>();
        BigInteger r = a;
        while (!r.IsZero)
        {
            digits.Add(BigInteger.DivRem(b, r, out BigInteger rem));
            r = rem;
        }

        return digits;
    }

    /// <summary>
    /// Certified digits of a real x known only through a rational enclosure lo &lt;= x &lt;= hi in (0, 1]: a digit is
    /// emitted only when both endpoints give it. The digit function is monotone, so it is then constant on the whole
    /// interval, and the affine map T carries the enclosure to an enclosure. Stops at the first undecided digit.
    /// </summary>
    public static ResearchResult<IReadOnlyList<BigInteger>> CertifiedDigits(BigRational lo, BigRational hi, ExpansionKind kind, int maxDigits)
    {
        if (lo > hi || lo.Sign <= 0 || hi > BigRational.One)
        {
            throw new ArgumentOutOfRangeException(nameof(lo), "Enclosure must satisfy 0 < lo <= hi <= 1.");
        }

        var digits = new List<BigInteger>();
        while (digits.Count < maxDigits)
        {
            BigInteger dl = Digit(lo, kind), dh = Digit(hi, kind);
            if (dl != dh)
            {
                break;
            }

            digits.Add(dl);
            BigRational a = Step(lo, dl, kind), b = Step(hi, dl, kind);
            (lo, hi) = a <= b ? (a, b) : (b, a);
            if (lo.Sign <= 0)
            {
                break;   // the enclosure touches the cylinder boundary: the next digit is not decidable
            }
        }

        // The returned prefix is certified either way; the provenance says whether the requested count was reached.
        return new ResearchResult<IReadOnlyList<BigInteger>>(digits, ResearchStatus.Proven,
            digits.Count == maxDigits
                ? $"{digits.Count} digits certified from a rational enclosure"
                : $"{digits.Count} of {maxDigits} requested digits certified; the enclosure cannot decide the next digit",
            kind == ExpansionKind.SecondOstrogradsky ? new[] { GreedySecondOstrogradskyLabel } : Array.Empty<string>());
    }
}

/// <summary>Rigorous rational enclosures of classical constants used as R16.1 fixtures.</summary>
public static class ConstantEnclosures
{
    /// <summary>e - 2 in [S_n - 2, S_n - 2 + 2/(n+1)!], S_n = sum_{k &lt;= n} 1/k! (tail sum_{k &gt; n} 1/k! &lt; 2/(n+1)!).</summary>
    public static (BigRational Lo, BigRational Hi) EMinus2(int n)
    {
        BigRational s = BigRational.Zero;
        for (int k = 0; k <= n; k++)
        {
            s += new BigRational(BigInteger.One, ClassicalSequences.Factorial(k));
        }

        BigRational lo = s - 2;
        return (lo, lo + new BigRational(2, ClassicalSequences.Factorial(n + 1)));
    }

    /// <summary>1 - 1/e = sum_{k &gt;= 1} (-1)^(k-1)/k!: lies between consecutive partial sums T_n and T_{n+1} (alternating series).</summary>
    public static (BigRational Lo, BigRational Hi) OneMinusInverseE(int n)
    {
        BigRational t = BigRational.Zero;
        for (int k = 1; k <= n; k++)
        {
            var term = new BigRational(BigInteger.One, ClassicalSequences.Factorial(k));
            t += (k % 2 == 1) ? term : -term;
        }

        var next = new BigRational((n % 2 == 0) ? BigInteger.One : BigInteger.MinusOne, ClassicalSequences.Factorial(n + 1));
        BigRational u = t + next;
        return t <= u ? (t, u) : (u, t);
    }
}
