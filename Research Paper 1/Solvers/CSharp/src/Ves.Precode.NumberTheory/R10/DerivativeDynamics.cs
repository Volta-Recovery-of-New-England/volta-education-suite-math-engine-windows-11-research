using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R10;

/// <summary>R10.2 section 3 trajectory classes.</summary>
public enum TrajectoryClass
{
    /// <summary>The iterates reach 0.</summary>
    Zero,

    /// <summary>The iterates reach p^p (a fixed point, Ufnarovski-Ahlander Theorem 6).</summary>
    Fixed,

    /// <summary>The iterates reach m p^p with m &gt; 1 and then grow (Ufnarovski-Ahlander Theorem 4).</summary>
    PPGrow,

    /// <summary>A cycle of length &gt;= 2 (none is known; Ufnarovski-Ahlander Conjecture 3 says none exists).</summary>
    Cycle,

    /// <summary>Undecided within the size cap, step limit or factorization budget.</summary>
    Unknown,
}

/// <summary>Classification of one trajectory. StepsToZero is set only for <see cref="TrajectoryClass.Zero"/> (A099307).</summary>
public sealed record TrajectoryOutcome(TrajectoryClass Class, int? StepsToZero, int Steps, BigInteger LastValue);

/// <summary>
/// R10.2: iterated arithmetic derivatives. The classifier stops at 0, at a value divisible by some p^p (whose fate is
/// known: fixed if equal to p^p, growing otherwise), at a repeated value (cycle), or at the cap (UNKNOWN, "resource-limited").
/// Decided classes are "proven" given certified factorizations.
/// </summary>
public static class DerivativeDynamics
{
    private static readonly BigInteger[] PrimePowers = PrimeSieve.PrimesUpTo(60).Select(p => BigInteger.Pow(p, p)).ToArray();

    /// <summary>The p^p dividing n (smallest p), or null.</summary>
    public static BigInteger? PrimePowerDivisor(BigInteger n)
    {
        foreach (BigInteger q in PrimePowers)
        {
            if (q > n)
            {
                break;
            }

            if ((n % q).IsZero)
            {
                return q;
            }
        }

        return null;
    }

    public static ResearchResult<TrajectoryOutcome> Classify(BigInteger n, BigInteger cap, int maxSteps = 500)
    {
        if (n.Sign < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(n), "Trajectories are classified over N.");
        }

        if (cap >= PrimePowers[^1])
        {
            throw new ArgumentOutOfRangeException(nameof(cap), "Cap exceeds the p^p table.");
        }

        var seen = new HashSet<BigInteger>();
        var conditions = new List<string>();
        BigInteger x = n;
        for (int k = 0; k <= maxSteps; k++)
        {
            if (x.IsZero)
            {
                return Done(new TrajectoryOutcome(TrajectoryClass.Zero, k, k, x));
            }

            BigInteger? q = PrimePowerDivisor(x);
            if (q is not null)
            {
                var cls = x == q.Value ? TrajectoryClass.Fixed : TrajectoryClass.PPGrow;
                return Done(new TrajectoryOutcome(cls, null, k, x));
            }

            if (!seen.Add(x))
            {
                return Done(new TrajectoryOutcome(TrajectoryClass.Cycle, null, k, x));
            }

            if (x > cap || k == maxSteps)
            {
                break;
            }

            var d = ArithmeticDerivative.Derivative(x);
            if (!d.HasValue)
            {
                break;
            }

            conditions.AddRange(d.Conditions);
            x = d.Value;
        }

        return new ResearchResult<TrajectoryOutcome>(new TrajectoryOutcome(TrajectoryClass.Unknown, null, -1, x), ResearchStatus.ResourceLimited,
            "R10.2 classifier: cap, step limit or factorization budget reached", conditions.Distinct().ToArray());

        ResearchResult<TrajectoryOutcome> Done(TrajectoryOutcome o) =>
            new(o, ResearchStatus.Proven, "R10.2 classifier", conditions.Distinct().ToArray());
    }
}
