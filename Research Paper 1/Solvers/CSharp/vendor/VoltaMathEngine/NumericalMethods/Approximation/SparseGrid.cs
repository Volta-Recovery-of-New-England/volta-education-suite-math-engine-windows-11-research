using System.Collections.Immutable;
using System.Globalization;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>A sparse grid rule on a box: the merged nodes (one row per node), their weights, and the sum of |w| against the box volume.</summary>
public sealed record SparseGridRule(
    int Dimension,
    int Level,
    ImmutableArray<double[]> Nodes,
    ImmutableArray<double> Weights,
    double AbsoluteWeightSum,
    double Volume,
    string? Refusal,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// A sparse grid integral. <see cref="ErrorEstimate"/> is |Q_ℓ − Q_{ℓ−1}|, the change from the previous level, which is an estimate and not a bound; at
/// level 0 there is no previous level and it is NaN.
/// </summary>
public sealed record SparseGridIntegral(
    double Value,
    double ErrorEstimate,
    double PreviousLevelValue,
    int Dimension,
    int Level,
    int Points,
    int Evaluations,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Smolyak sparse grids on a box built from nested Clenshaw–Curtis rules by the combination technique. One-dimensional level 1 is the midpoint and level
/// i ≥ 2 is the Clenshaw–Curtis rule with 2^(i−1) + 1 nodes, so each level contains the one before. The level-ℓ rule in d dimensions is
/// Σ (−1)^(L−|i|) C(d − 1, L − |i|) Q_{i₁} ⊗ … ⊗ Q_{i_d} over multi-indices i ≥ 1 with L − d + 1 ≤ |i| ≤ L, where L = ℓ + d. Nodes shared between
/// tensor grids are merged by their integer position on the finest one-dimensional grid, so the merge is exact. Some weights are negative, and the sum of
/// |w| against the volume is reported as a stability measure. The rule integrates exactly every polynomial of total degree at most 2ℓ + 1.
/// </summary>
public static class SparseGrid
{
    /// <summary>The largest dimension accepted.</summary>
    public const int MaximumDimension = 100;

    /// <summary>The largest one-dimensional level accepted, which bounds the finest grid at 2^(MaximumLevel) + 1 points.</summary>
    public const int MaximumLevel = 20;

    /// <summary>The largest number of merged nodes a rule may have.</summary>
    public const int MaximumPoints = 2_000_000;

    /// <summary>The number of sparse grid nodes, counted from the new nodes each one-dimensional level adds (1, 2, then 2^(i−2)) without building the grid.</summary>
    public static long CountPoints(int dimension, int level)
    {
        if (dimension < 1 || level < 0) return 0;
        static long Added(int i) => i == 1 ? 1 : i == 2 ? 2 : 1L << (i - 2);
        long total = 0;
        foreach (var index in MultiIndices(dimension, dimension, level + dimension))
        {
            long product = 1;
            foreach (var i in index) product *= Added(i);
            total += product;
            if (total > long.MaxValue / 4) return long.MaxValue;
        }
        return total;
    }

    /// <summary>The level-ℓ sparse grid rule on the box [lower, upper].</summary>
    public static SparseGridRule Rule(IReadOnlyList<double> lower, IReadOnlyList<double> upper, int level)
    {
        ArgumentNullException.ThrowIfNull(lower);
        ArgumentNullException.ThrowIfNull(upper);
        var d = lower.Count;
        string? problem = null;
        if (d < 1 || d > MaximumDimension || upper.Count != d)
            problem = string.Create(CultureInfo.InvariantCulture, $"The box needs matching lower and upper corners in 1 to {MaximumDimension} dimensions.");
        else if (Enumerable.Range(0, d).Any(k => !double.IsFinite(lower[k]) || !double.IsFinite(upper[k]) || lower[k] >= upper[k]))
            problem = "Every side of the box must be finite with lower < upper.";
        if (problem is not null) return new(d, level, [], [], 0, 0, ApproximationCodes.InvalidArgument, problem);
        if (level < 0 || level + 1 > MaximumLevel)
            return new(d, level, [], [], 0, 0, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"The level must be between 0 and {MaximumLevel - 1}."));
        var count = CountPoints(d, level);
        if (count > MaximumPoints)
            return new(d, level, [], [], 0, 0, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture,
                $"The level-{level} grid in {d} dimensions has {count} nodes, more than the limit of {MaximumPoints}."));

        var topLevel = level + 1;
        var finest = topLevel == 1 ? 2 : 1 << (topLevel - 1);
        // One-dimensional rules on [−1, 1] by level, with node positions on the finest grid of finest + 1 points.
        var oneD = new (int[] Position, double[] Weight)[topLevel + 1];
        for (var i = 1; i <= topLevel; i++)
        {
            if (i == 1) { oneD[i] = ([finest / 2], [2.0]); continue; }
            var n = 1 << (i - 1);
            var rule = QuadratureRules.ClenshawCurtis(n);
            if (rule.Refusal is not null) return new(d, level, [], [], 0, 0, ApproximationCodes.SizeLimit, rule.Message);
            oneD[i] = (Enumerable.Range(0, n + 1).Select(j => j * (finest / n)).ToArray(), [.. rule.Weights]);
        }

        var accumulated = new Dictionary<PositionKey, double>();
        var L = level + d;
        foreach (var index in MultiIndices(d, Math.Max(d, L - d + 1), L))
        {
            var sum = index.Sum();
            var coefficient = ((L - sum) % 2 == 0 ? 1 : -1) * Binomial(d - 1, L - sum);
            if (coefficient == 0) continue;
            var position = new int[d];
            var counters = new int[d];
            while (true)
            {
                var w = (double)coefficient;
                for (var k = 0; k < d; k++)
                {
                    var (pos, wt) = oneD[index[k]];
                    position[k] = pos[counters[k]];
                    w *= wt[counters[k]];
                }
                var key = new PositionKey([.. position]);
                accumulated[key] = accumulated.GetValueOrDefault(key) + w;
                var k2 = 0;
                while (k2 < d && ++counters[k2] == oneD[index[k2]].Position.Length) counters[k2++] = 0;
                if (k2 == d) break;
            }
        }

        var volume = 1.0;
        for (var k = 0; k < d; k++) volume *= (upper[k] - lower[k]) / 2;
        var canonical = QuadratureRules.ClenshawCurtis(finest).Nodes;
        var nodes = ImmutableArray.CreateBuilder<double[]>(accumulated.Count);
        var weights = ImmutableArray.CreateBuilder<double>(accumulated.Count);
        foreach (var (key, w) in accumulated.OrderBy(static p => p.Key))
        {
            var x = new double[d];
            for (var k = 0; k < d; k++)
            {
                var t = finest == 2 && key.Positions[k] == 1 ? 0.0 : canonical[key.Positions[k]];
                x[k] = (lower[k] + upper[k]) / 2 + (upper[k] - lower[k]) / 2 * t;
            }
            nodes.Add(x);
            weights.Add(w * volume);
        }
        var boxVolume = volume * Math.Pow(2, d);
        var absolute = weights.Sum(Math.Abs);
        return new(d, level, nodes.MoveToImmutable(), weights.MoveToImmutable(), absolute, boxVolume, null,
            string.Create(CultureInfo.InvariantCulture,
                $"Smolyak sparse grid of level {level} in {d} dimensions from nested Clenshaw–Curtis rules: {accumulated.Count} nodes, exact for total degree {2 * level + 1}; Σ|w| / volume = {absolute / boxVolume:G6}."));
    }

    /// <summary>Integrates f over the box with the level-ℓ rule, and with the level ℓ − 1 rule for the change between levels.</summary>
    public static SparseGridIntegral Integrate(Func<double[], double> f, IReadOnlyList<double> lower, IReadOnlyList<double> upper, int level)
    {
        ArgumentNullException.ThrowIfNull(f);
        var rule = Rule(lower, upper, level);
        if (rule.IsRefused) return new(double.NaN, double.NaN, double.NaN, rule.Dimension, level, 0, 0, ApproximationStatus.Unverified, rule.Refusal, rule.Message);
        var cache = new Dictionary<PositionlessKey, double>();
        var evaluations = 0;
        double Apply(SparseGridRule r, out string? bad)
        {
            bad = null;
            double total = 0, compensation = 0;
            for (var i = 0; i < r.Nodes.Length; i++)
            {
                var key = new PositionlessKey(r.Nodes[i]);
                if (!cache.TryGetValue(key, out var v))
                {
                    v = f((double[])r.Nodes[i].Clone());
                    evaluations++;
                    cache[key] = v;
                }
                if (!double.IsFinite(v))
                {
                    bad = string.Create(CultureInfo.InvariantCulture, $"f is not finite at ({string.Join(", ", r.Nodes[i].Select(static c => c.ToString("G10", CultureInfo.InvariantCulture)))}).");
                    return double.NaN;
                }
                // Kahan summation: the weights alternate in sign.
                var y = r.Weights[i] * v - compensation;
                var t = total + y;
                compensation = t - total - y;
                total = t;
            }
            return total;
        }

        var value = Apply(rule, out var problem);
        if (problem is not null) return new(double.NaN, double.NaN, double.NaN, rule.Dimension, level, rule.Nodes.Length, evaluations, ApproximationStatus.Unverified, ApproximationCodes.NonFiniteValue, problem);
        if (level == 0)
            return new(value, double.NaN, double.NaN, rule.Dimension, 0, rule.Nodes.Length, evaluations, ApproximationStatus.Unverified, null,
                rule.Message + " Level 0 has no previous level, so there is no error estimate.");
        var previous = Apply(Rule(lower, upper, level - 1), out problem);
        if (problem is not null) return new(double.NaN, double.NaN, double.NaN, rule.Dimension, level, rule.Nodes.Length, evaluations, ApproximationStatus.Unverified, ApproximationCodes.NonFiniteValue, problem);
        var estimate = Math.Abs(value - previous);
        return new(value, estimate, previous, rule.Dimension, level, rule.Nodes.Length, evaluations, ApproximationStatus.Estimate, null,
            rule.Message + string.Create(CultureInfo.InvariantCulture,
                $" The change from level {level - 1} is {estimate:G3}; it is an estimate of the error, not a bound, and can be small while the error is large for a function the grid does not resolve."));
    }

    /// <summary>Multi-indices i ∈ ℕ^d with every iₖ ≥ 1 and minimum ≤ |i| ≤ maximum, in lexicographic order.</summary>
    private static IEnumerable<int[]> MultiIndices(int d, int minimum, int maximum)
    {
        var index = new int[d];
        Array.Fill(index, 1);
        if (d > maximum) yield break;
        while (true)
        {
            var sum = index.Sum();
            if (sum >= minimum) yield return (int[])index.Clone();
            // Increase the last coordinate that can grow without passing the maximum; reset the ones after it.
            var k = d - 1;
            while (k >= 0)
            {
                index[k]++;
                if (index.Sum() <= maximum) break;
                index[k] = 1;
                k--;
            }
            if (k < 0) yield break;
        }
    }

    private static long Binomial(int n, int k)
    {
        if (k < 0 || k > n) return 0;
        long result = 1;
        for (var i = 1; i <= k; i++) result = result * (n - k + i) / i;
        return result;
    }

    private readonly struct PositionKey(int[] positions) : IEquatable<PositionKey>, IComparable<PositionKey>
    {
        public int[] Positions { get; } = positions;
        public bool Equals(PositionKey other) => Positions.AsSpan().SequenceEqual(other.Positions);
        public override bool Equals(object? obj) => obj is PositionKey other && Equals(other);
        public override int GetHashCode()
        {
            var hash = new HashCode();
            foreach (var p in Positions) hash.Add(p);
            return hash.ToHashCode();
        }
        public int CompareTo(PositionKey other) => Positions.AsSpan().SequenceCompareTo(other.Positions);
    }

    private readonly struct PositionlessKey(double[] x) : IEquatable<PositionlessKey>
    {
        private readonly double[] _x = x;
        public bool Equals(PositionlessKey other) => _x.AsSpan().SequenceEqual(other._x);
        public override bool Equals(object? obj) => obj is PositionlessKey other && Equals(other);
        public override int GetHashCode()
        {
            var hash = new HashCode();
            foreach (var v in _x) hash.Add(v);
            return hash.ToHashCode();
        }
    }
}
