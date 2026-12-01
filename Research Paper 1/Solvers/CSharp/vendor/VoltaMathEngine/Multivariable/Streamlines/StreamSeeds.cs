using System.Collections.Immutable;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// A set of seeds and what happened to the rest of the lattice: how many points were asked for, how many fell outside the domain or where the field is
/// undefined, how many sat on an equilibrium, which kept seeds lie on the boundary, and whether the cap cut the lattice short. The positions are exact
/// in the sense that each is the stated lattice formula evaluated once in floating point.
/// </summary>
public sealed record SeedSet(
    string Kind,
    ImmutableArray<StreamSeed> Seeds,
    ImmutableArray<bool> OnBoundary,
    int Requested,
    int Discarded,
    int NearEquilibrium,
    bool Truncated,
    int Cap,
    string Status,
    string? Diagnostic);

/// <summary>
/// Seed placement: one point, n evenly spaced points on a segment (ends included), an n by m lattice on a parallelogram in a plane, or a regular
/// lattice over a box. Points outside the domain are discarded and counted; with a field, points where it is undefined are discarded too, and
/// points whose speed is below the threshold are dropped and counted separately, since a line from an equilibrium is a single point.
/// A line of seeds across the flow sweeps a stream surface; a line along the flow gives coincident streamlines.
/// </summary>
public static class StreamSeeds
{
    public const int DefaultCap = 4096;

    public sealed record Placement(FieldBox? Domain = null, StreamField? Field = null, double? EquilibriumSpeed = null, int Cap = DefaultCap,
        SeedDirection Direction = SeedDirection.Forward, LineParametrization Parametrization = LineParametrization.PseudoTime, double Budget = 10);

    public static SeedSet Point(IReadOnlyList<double> point, Placement placement) => Build("point", 1, _ => point.ToArray(), placement);

    public static SeedSet Line(IReadOnlyList<double> from, IReadOnlyList<double> to, int count, Placement placement)
    {
        if (count < 1) return Refused("line", placement, "The number of seeds on a line must be at least one.");
        if (from.Count != to.Count) return Refused("line", placement, "Both ends of the line need the same number of coordinates.");
        return Build("line", count, k => count == 1 ? from.ToArray() : [.. from.Select((a, i) => a + (to[i] - a) * k / (count - 1))], placement);
    }

    /// <summary>origin + (i/(n−1))·a + (j/(m−1))·b for i below n and j below m: a lattice on the parallelogram spanned by a and b.</summary>
    public static SeedSet Plane(IReadOnlyList<double> origin, IReadOnlyList<double> a, IReadOnlyList<double> b, int n, int m, Placement placement)
    {
        if (n < 1 || m < 1) return Refused("plane", placement, "A plane lattice needs at least one point in each direction.");
        if (a.Count != origin.Count || b.Count != origin.Count) return Refused("plane", placement, "The origin and both edge vectors need the same number of coordinates.");
        return Build("plane", checked(n * m), k =>
        {
            var (i, j) = (k / m, k % m);
            var si = n == 1 ? 0.0 : (double)i / (n - 1);
            var sj = m == 1 ? 0.0 : (double)j / (m - 1);
            return [.. origin.Select((o, d) => o + si * a[d] + sj * b[d])];
        }, placement);
    }

    /// <summary>A regular lattice over a box with the given number of points along each axis, faces included.</summary>
    public static SeedSet Grid(FieldBox box, IReadOnlyList<int> counts, Placement placement)
    {
        if (!box.IsValid || counts.Count != box.Dimension || counts.Any(static c => c < 1)) return Refused("grid", placement, "A grid needs a valid box and at least one point along each of its axes.");
        long total = 1;
        foreach (var c in counts) total = Math.Min(total * c, int.MaxValue);
        var placed = placement with { Domain = placement.Domain ?? box };
        return Build("grid", (int)total, k =>
        {
            var point = new double[box.Dimension];
            var rest = k;
            for (var d = box.Dimension - 1; d >= 0; d--)
            {
                var index = rest % counts[d];
                rest /= counts[d];
                point[d] = counts[d] == 1 ? 0.5 * (box.Lower[d] + box.Upper[d]) : box.Lower[d] + (box.Upper[d] - box.Lower[d]) * index / (counts[d] - 1);
            }
            return point;
        }, placed);
    }

    private static SeedSet Build(string kind, int requested, Func<int, double[]> at, Placement placement)
    {
        var seeds = ImmutableArray.CreateBuilder<StreamSeed>();
        var boundary = ImmutableArray.CreateBuilder<bool>();
        var discarded = 0;
        var equilibrium = 0;
        var generated = Math.Min(requested, placement.Cap);
        for (var k = 0; k < generated; k++)
        {
            var point = at(k);
            if (point.Any(static c => !double.IsFinite(c)) || placement.Domain is { } box && (box.Dimension != point.Length || !box.Contains(point))) { discarded++; continue; }
            if (placement.Field is { } field)
            {
                if (field.Dimension != point.Length) { discarded++; continue; }
                var speed = field.Speed(point);
                if (!double.IsFinite(speed)) { discarded++; continue; }
                if (placement.EquilibriumSpeed is { } eps && speed < eps) { equilibrium++; continue; }
            }
            seeds.Add(new([.. point], placement.Direction, placement.Parametrization, placement.Budget));
            boundary.Add(placement.Domain?.OnBoundary(point) ?? false);
        }
        var truncated = requested > placement.Cap;
        var diagnostic = truncated
            ? $"The lattice asks for {requested} seeds but the cap is {placement.Cap}; only the first {placement.Cap} in lattice order were placed."
            : null;
        return new(kind, seeds.ToImmutable(), boundary.ToImmutable(), requested, discarded, equilibrium, truncated, placement.Cap,
            truncated ? StreamlineStatus.ResourceLimited : StreamlineStatus.Exact, diagnostic);
    }

    private static SeedSet Refused(string kind, Placement placement, string message)
        => new(kind, [], [], 0, 0, 0, false, placement.Cap, StreamlineStatus.Seed, $"{StreamlineStatus.Seed}: {message}");
}
