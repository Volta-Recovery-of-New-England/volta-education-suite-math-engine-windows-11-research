using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// Two points a ≠ b of the domain and the sign of the chord gap (f(a) + f(b))/2 − f((a + b)/2) at their midpoint. A negative gap is a violated chord
/// inequality, so f is not convex. A gap that is exactly zero, for an f already proven convex, means f equals its chord along the whole segment, so f is
/// not strictly convex. <see cref="Status"/> is exact when the gap evaluates to a rational and certified when its sign comes from an enclosure.
/// </summary>
internal sealed record ChordWitness(ImmutableDictionary<string, Rational> A, ImmutableDictionary<string, Rational> B, Sign Gap, AmpStatus Status);

/// <summary>
/// The chord route of convexity: a search over pairs of rational points inside the domain for a violated chord inequality, which refutes convexity, or
/// for a chord that f meets at its midpoint, which refutes strict convexity of a convex f. The midpoint of two points of a convex domain is in the domain.
/// This route only finds witnesses; it never proves convexity, because finitely many chords cannot. Every witness is checked again by
/// <see cref="Check"/> before it is used.
/// </summary>
internal static class ChordInequality
{
    private const int MaximumPoints = 40;

    /// <summary>A pair whose midpoint lies strictly above the chord, or null when none of the pairs tried has one.</summary>
    internal static ChordWitness? Violation(ExpressionNode f, ConvexDomain domain) =>
        Pairs(domain).Select(p => Gap(f, domain, p.A, p.B)).FirstOrDefault(static w => w is { Gap.IsNegative: true });

    /// <summary>A pair whose midpoint lies exactly on the chord, or null when none of the pairs tried has one. Only an exact zero counts.</summary>
    internal static ChordWitness? Equality(ExpressionNode f, ConvexDomain domain) =>
        Pairs(domain).Select(p => Gap(f, domain, p.A, p.B)).FirstOrDefault(static w => w is { Status: AmpStatus.Exact, Gap: { Zero: true, Negative: false, Positive: false } });

    /// <summary>Whether a witness is what it claims: both points inside the domain, distinct, and the gap recomputed with the same sign and status.</summary>
    internal static bool Check(ExpressionNode f, ConvexDomain domain, ChordWitness witness)
    {
        if (!SignProver.Inside(domain, witness.A) || !SignProver.Inside(domain, witness.B)) return false;
        if (domain.Variables.All(v => witness.A[v] == witness.B[v])) return false;
        return Gap(f, domain, witness.A, witness.B) is { } again && again.Gap == witness.Gap && again.Status == witness.Status;
    }

    /// <summary>The witness in words. With <paramref name="concave"/>, the witness was found for −f and is described as a statement about f and concavity.</summary>
    internal static string Describe(ConvexDomain domain, ChordWitness witness, bool concave = false)
    {
        var m = Midpoint(domain, witness.A, witness.B);
        var where = $"for a = ({ConvexText.Point(domain.Variables, witness.A)}) and b = ({ConvexText.Point(domain.Variables, witness.B)}), with midpoint ({ConvexText.Point(domain.Variables, m)})";
        if (witness.Gap.IsNegative)
            return $"the chord inequality fails {where}: f at the midpoint is {(concave ? "less" : "greater")} than (f(a) + f(b))/2";
        return $"the function meets its chord at the midpoint {where}; a {(concave ? "concave" : "convex")} function that meets a chord at an interior point equals it along the whole segment, so f is affine there";
    }

    private static IEnumerable<(ImmutableDictionary<string, Rational> A, ImmutableDictionary<string, Rational> B)> Pairs(ConvexDomain domain)
    {
        var points = SignProver.InteriorPoints(domain).Take(MaximumPoints).ToList();
        for (var i = 0; i < points.Count; i++)
            for (var j = i + 1; j < points.Count; j++)
                yield return (points[i], points[j]);
    }

    internal static ImmutableDictionary<string, Rational> Midpoint(ConvexDomain domain, IReadOnlyDictionary<string, Rational> a, IReadOnlyDictionary<string, Rational> b) =>
        domain.Variables.ToImmutableDictionary(static v => v, v => (a[v] + b[v]) / new Rational(2, 1), StringComparer.Ordinal);

    private static ChordWitness? Gap(ExpressionNode f, ConvexDomain domain, ImmutableDictionary<string, Rational> a, ImmutableDictionary<string, Rational> b)
    {
        var m = Midpoint(domain, a, b);
        var gap = Ex.Sub(Ex.Mul(Ex.Rat(new Rational(1, 2)), Ex.Add(SignProver.Substitute(f, domain, a), SignProver.Substitute(f, domain, b))), SignProver.Substitute(f, domain, m));
        var value = VariationalAlgebra.Simplify(gap);
        if (Ex.TryRational(value, out var exact)) return new(a, b, Sign.Of(exact), AmpStatus.Exact);
        var (sign, status) = DisciplinedConvexity.ConstantSign(value);
        // An enclosure proves a strict sign, never a zero.
        return sign.IsNegative || sign.IsPositive ? new(a, b, sign, status) : null;
    }
}
