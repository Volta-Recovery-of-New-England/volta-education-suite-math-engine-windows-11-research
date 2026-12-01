using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>
/// The exponent signature of n: its prime exponents sorted non-increasingly (R13 cross-feature "signature principle").
/// f(n) and H(n) depend only on the signature, so every R13 computation is memoized by signature.
/// </summary>
public sealed class ExponentSignature : IEquatable<ExponentSignature>
{
    private readonly int[] _exponents;

    public ExponentSignature(IEnumerable<int> exponents)
    {
        _exponents = exponents.Where(e => e != 0).OrderByDescending(e => e).ToArray();
        if (_exponents.Any(e => e < 0))
        {
            throw new ArgumentException("Exponents must be non-negative.", nameof(exponents));
        }
    }

    public static ExponentSignature Empty { get; } = new(Array.Empty<int>());

    public IReadOnlyList<int> Exponents => _exponents;

    /// <summary>omega(n): number of distinct primes.</summary>
    public int Length => _exponents.Length;

    /// <summary>Omega(n): number of prime factors with multiplicity.</summary>
    public int Weight => _exponents.Sum();

    /// <summary>Signature of n, using the Q2 stand-in factorizer.</summary>
    public static ExponentSignature Of(ulong n) =>
        new(IntegerFactorizer.Factorize(n).Select(pe => pe.Exponent));

    /// <summary>The smallest integer with this signature: exponents placed on 2, 3, 5, ... in order.</summary>
    public BigInteger SmallestRepresentative()
    {
        int[] primes = PrimeSieve.FirstPrimes(Math.Max(1, Length));
        BigInteger n = BigInteger.One;
        for (int i = 0; i < Length; i++)
        {
            n *= BigInteger.Pow(primes[i], _exponents[i]);
        }

        return n;
    }

    /// <summary>Number of points of the exponent box prod (e_i + 1).</summary>
    public long BoxVolume()
    {
        long v = 1;
        foreach (int e in _exponents)
        {
            v = checked(v * (e + 1));
        }

        return v;
    }

    public bool Equals(ExponentSignature? other) => other is not null && _exponents.AsSpan().SequenceEqual(other._exponents);
    public override bool Equals(object? obj) => Equals(obj as ExponentSignature);

    public override int GetHashCode()
    {
        var h = new HashCode();
        foreach (int e in _exponents)
        {
            h.Add(e);
        }

        return h.ToHashCode();
    }

    public override string ToString() => "(" + string.Join(", ", _exponents) + ")";
}

/// <summary>Mixed-radix indexing of the exponent box [0, e_1] x ... x [0, e_r] (last coordinate fastest).</summary>
internal sealed class ExponentBox
{
    public ExponentBox(IReadOnlyList<int> exponents)
    {
        Exponents = exponents.ToArray();
        Strides = new int[Exponents.Length];
        int stride = 1;
        for (int i = Exponents.Length - 1; i >= 0; i--)
        {
            Strides[i] = stride;
            stride = checked(stride * (Exponents[i] + 1));
        }

        Volume = stride;
    }

    public int[] Exponents { get; }
    public int[] Strides { get; }
    public int Volume { get; }
    public int Rank => Exponents.Length;

    public int Index(ReadOnlySpan<int> x)
    {
        int idx = 0;
        for (int i = 0; i < x.Length; i++)
        {
            idx += x[i] * Strides[i];
        }

        return idx;
    }

    public int[] Coordinates(int index)
    {
        var x = new int[Rank];
        for (int i = 0; i < Rank; i++)
        {
            x[i] = index / Strides[i];
            index %= Strides[i];
        }

        return x;
    }

    /// <summary>Linear indices of all x with lower &lt;= x &lt;= Exponents, in increasing (lexicographic) order.</summary>
    public IEnumerable<int> UpperSubBox(int[] lower)
    {
        var x = (int[])lower.Clone();
        while (true)
        {
            yield return Index(x);
            int i = Rank - 1;
            while (i >= 0 && x[i] == Exponents[i])
            {
                x[i] = lower[i];
                i--;
            }

            if (i < 0)
            {
                yield break;
            }

            x[i]++;
        }
    }
}
