using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Whether a perturbation result stands, was refused as outside the supported set, or was blocked by a failed order check.</summary>
internal enum PerturbationDisposition { Accepted, Unsupported, Blocked }

/// <summary>The method a nonuniform expansion should be redone with.</summary>
internal enum PerturbationMethod { None, PoincareLindstedt, MultipleScales, MatchedAsymptotics }

/// <summary>An exact substitution check: coefficients of the small parameter that vanish identically and the first one that does not.</summary>
internal sealed record PerturbationResidual(int VanishesThroughOrder, int? LeadingOrder, bool Exact)
{
    /// <summary>True when the residual is O(ε^(N+1)) for the stated truncation order N.</summary>
    internal bool IsOrder(int truncationOrder) => VanishesThroughOrder >= truncationOrder;
}

/// <summary>Secular growth in a regular expansion: the order at which a correction first outgrows the leading term, and what to use instead.</summary>
internal sealed record PerturbationSecular(int Order, string Growth, PerturbationMethod Recommended);

/// <summary>The outcome of comparing an observed error order with the order a result claims.</summary>
internal sealed record PerturbationOrderVerdict(PerturbationDisposition Disposition, double ObservedOrder, double ClaimedOrder, AmpStatus Status, string Detail)
{
    internal bool Blocked => Disposition == PerturbationDisposition.Blocked;
}

internal static class PerturbationOrderCheck
{
    /// <summary>Default allowed distance between the observed and the claimed order.</summary>
    internal const double DefaultTolerance = 0.25;

    /// <summary>
    /// Compares the claimed error order with the order observed over a decreasing sequence of small parameters. The observed order is the log-log slope
    /// between the two smallest parameters, so the pre-asymptotic part of the sequence is allowed. A better-than-claimed order blocks as well as a worse one,
    /// because a claim that is not the true order is not what was derived. The check never throws: bad input is itself a blocked verdict.
    /// </summary>
    internal static PerturbationOrderVerdict Evaluate(IReadOnlyList<double> epsilons, IReadOnlyList<double> errors, double claimedOrder, double tolerance = DefaultTolerance)
    {
        PerturbationOrderVerdict Block(string detail, double observed = double.NaN) => new(PerturbationDisposition.Blocked, observed, claimedOrder, AmpStatus.Formal, detail);
        if (epsilons.Count != errors.Count || epsilons.Count < 3) return Block("order-check-needs-at-least-three-matched-samples");
        for (var i = 0; i < epsilons.Count; i++)
        {
            if (!(epsilons[i] > 0) || double.IsInfinity(epsilons[i])) return Block("order-check-epsilon-not-positive-finite");
            if (i > 0 && !(epsilons[i] < epsilons[i - 1])) return Block("order-check-epsilons-must-strictly-decrease");
            if (double.IsNaN(errors[i]) || double.IsInfinity(errors[i]) || errors[i] < 0) return Block("order-check-error-not-finite");
            if (errors[i] == 0) return Block("order-check-error-is-zero-order-unobservable");
        }
        var n = epsilons.Count;
        var observed = Math.Log(errors[n - 2] / errors[n - 1]) / Math.Log(epsilons[n - 2] / epsilons[n - 1]);
        if (Math.Abs(observed - claimedOrder) > tolerance)
            return Block($"observed-order-{observed.ToString("F3", CultureInfo.InvariantCulture)}-differs-from-claimed-{claimedOrder.ToString("F3", CultureInfo.InvariantCulture)}", observed);
        return new(PerturbationDisposition.Accepted, observed, claimedOrder, AmpStatus.Numerical, "observed-order-matches-claim");
    }

    /// <summary>Evaluates the error function over the sequence and compares the order.</summary>
    internal static PerturbationOrderVerdict Evaluate(Func<double, double> error, IReadOnlyList<double> epsilons, double claimedOrder, double tolerance = DefaultTolerance)
        => Evaluate(epsilons, epsilons.Select(e => Math.Abs(error(e))).ToList(), claimedOrder, tolerance);
}

/// <summary>Exact real-root counting and isolation for polynomials with rational coefficients, by Sturm sequences.</summary>
internal static class PerturbationRoots
{
    internal static RPoly SquareFreePart(RPoly p)
    {
        if (p.Degree < 1) return p;
        var g = RPoly.Gcd(p, p.Derivative());
        return g.Degree > 0 ? AmpPoly.ExactDivide(p, g) : p;
    }

    private static List<RPoly> Chain(RPoly p)
    {
        var chain = new List<RPoly> { p, p.Derivative() };
        while (!chain[^1].IsZero)
        {
            var remainder = chain[^2].DivRem(chain[^1]).Remainder;
            if (remainder.IsZero) break;
            chain.Add(remainder.Neg());
        }
        return chain;
    }

    private static int SignChanges(List<RPoly> chain, Rational x)
    {
        var count = 0;
        var previous = 0;
        foreach (var poly in chain)
        {
            var value = poly.Evaluate(x);
            var sign = value > Rational.Zero ? 1 : value < Rational.Zero ? -1 : 0;
            if (sign == 0) continue;
            if (previous != 0 && sign != previous) count++;
            previous = sign;
        }
        return count;
    }

    /// <summary>The number of distinct real roots strictly inside (lo, hi), for a square-free polynomial that does not vanish at either end.</summary>
    private static int CountOpen(RPoly squareFree, Rational lo, Rational hi)
    {
        if (squareFree.Degree < 1) return 0;
        var chain = Chain(squareFree);
        return SignChanges(chain, lo) - SignChanges(chain, hi);
    }

    private static RPoly RemoveRoot(RPoly p, Rational root)
    {
        var (q, _) = p.DivRem(new RPoly([-root, Rational.One]));
        return q;
    }

    /// <summary>The number of distinct real roots of p in the closed interval [lo, hi]; p must be nonzero.</summary>
    internal static int CountDistinct(RPoly p, Rational lo, Rational hi)
    {
        if (p.IsZero) throw new ArgumentException("The zero polynomial has every point as a root.", nameof(p));
        if (hi < lo) return 0;
        var s = SquareFreePart(p);
        var endpointRoots = 0;
        if (s.Evaluate(lo) == Rational.Zero) { s = RemoveRoot(s, lo); endpointRoots++; }
        if (hi != lo && s.Evaluate(hi) == Rational.Zero) { s = RemoveRoot(s, hi); endpointRoots++; }
        if (hi == lo) return endpointRoots;
        return endpointRoots + CountOpen(s, lo, hi);
    }

    /// <summary>Disjoint intervals each holding exactly one distinct real root of p in [lo, hi]; an interval of zero width is an exact rational root.</summary>
    internal static List<(Rational Low, Rational High)> Isolate(RPoly p, Rational lo, Rational hi)
    {
        var result = new List<(Rational, Rational)>();
        var s = SquareFreePart(p);
        if (s.Evaluate(lo) == Rational.Zero) { result.Add((lo, lo)); s = RemoveRoot(s, lo); }
        var endHigh = false;
        if (hi != lo && s.Evaluate(hi) == Rational.Zero) { endHigh = true; s = RemoveRoot(s, hi); }
        if (hi > lo) Split(s, lo, hi, result, 0);
        if (endHigh) result.Add((hi, hi));
        return [.. result.OrderBy(r => r.Item1)];
    }

    private static void Split(RPoly s, Rational lo, Rational hi, List<(Rational, Rational)> result, int depth)
    {
        var count = CountOpen(s, lo, hi);
        if (count == 0) return;
        if (count == 1) { result.Add((lo, hi)); return; }
        if (depth > 400) throw new InvalidOperationException("Root isolation did not separate the roots.");
        var mid = (lo + hi) / new Rational(2, 1);
        if (s.Evaluate(mid) == Rational.Zero)
        {
            result.Add((mid, mid));
            var reduced = RemoveRoot(s, mid);
            Split(reduced, lo, mid, result, depth + 1);
            Split(reduced, mid, hi, result, depth + 1);
            return;
        }
        Split(s, lo, mid, result, depth + 1);
        Split(s, mid, hi, result, depth + 1);
    }

    /// <summary>Narrows an isolating interval of a square-free polynomial until its width is at most the given width.</summary>
    internal static (Rational Low, Rational High) Refine(RPoly p, (Rational Low, Rational High) interval, Rational width)
    {
        var s = SquareFreePart(p);
        var (lo, hi) = interval;
        while (hi - lo > width)
        {
            var mid = (lo + hi) / new Rational(2, 1);
            var value = s.Evaluate(mid);
            if (value == Rational.Zero) return (mid, mid);
            // The root is in the half where the sign differs between its ends.
            if (s.Evaluate(lo) > Rational.Zero == value > Rational.Zero) lo = mid; else hi = mid;
        }
        return (lo, hi);
    }

    /// <summary>The rational of smallest denominator in the closed interval [low, high] with 0 ≤ low ≤ high (continued-fraction descent).</summary>
    internal static Rational SimplestRational(Rational low, Rational high)
    {
        if (low <= Rational.Zero) return Rational.Zero;
        var floor = new Rational(System.Numerics.BigInteger.Divide(low.Numerator, low.Denominator), 1);
        if (floor == low) return floor;
        var next = floor + Rational.One;
        if (next <= high) return next;
        var inner = SimplestRational(Rational.One / (high - floor), Rational.One / (low - floor));
        return floor + Rational.One / inner;
    }

    /// <summary>An upper bound for the absolute value of every real root (Cauchy).</summary>
    internal static Rational CauchyBound(RPoly p)
    {
        var lead = p.Lead;
        var best = Rational.Zero;
        for (var i = 0; i < p.Degree; i++)
        {
            var ratio = p[i] / lead;
            if (ratio < Rational.Zero) ratio = -ratio;
            if (ratio > best) best = ratio;
        }
        return best + Rational.One;
    }
}
