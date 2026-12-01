namespace VoltaMathEngine.Graphing;

/// <summary>
/// Several colours on one 2D entry: each branch of the entry takes the next colour of its list, cycling when there are more branches than colours.
/// A branch of an explicit or parametric plot is one of its continuous runs (the pieces either side of a pole or a jump); a branch of an implicit
/// relation is one connected component of its contour, so the two halves of a hyperbola differ while a circle stays one colour.
/// </summary>
public static class GraphBranchColoring
{
    /// <summary>Colours chosen to stay distinct for common colour-vision deficiencies; the entry's own colour comes first.</summary>
    public static readonly IReadOnlyList<string> Palette = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"];

    /// <summary>The entry's colour followed by the palette colours that differ from it.</summary>
    public static IReadOnlyList<string> Default(string? first) =>
        first is null ? Palette : [first, .. Palette.Where(hex => !string.Equals(hex, first, StringComparison.OrdinalIgnoreCase))];

    /// <summary>The colour of branch <paramref name="branch"/>, or null when the entry has a single colour.</summary>
    public static string? ColorFor(GraphPresentationMetadata? presentation, int branch)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(branch);
        return presentation?.BranchColorHexes is { Count: > 0 } colors ? colors[branch % colors.Count] : null;
    }

    /// <summary>
    /// The connected component of each contour segment, numbered 0, 1, … in order of first appearance. Two segments are connected when an endpoint of
    /// one lies within <paramref name="tolerance"/> of an endpoint of the other; contour segments from adjacent cells share endpoints exactly or nearly.
    /// </summary>
    public static int[] Components(IReadOnlyList<GraphSegment> segments, double tolerance)
    {
        ArgumentNullException.ThrowIfNull(segments);
        if (!(tolerance > 0) || !double.IsFinite(tolerance)) throw new ArgumentOutOfRangeException(nameof(tolerance), "The tolerance must be positive and finite.");
        var parent = Enumerable.Range(0, segments.Count).ToArray();
        int Find(int i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; }
        void Union(int a, int b) { a = Find(a); b = Find(b); if (a != b) parent[Math.Max(a, b)] = Math.Min(a, b); }
        // Endpoints are bucketed on a grid of the tolerance; a match can only be in the same or a neighbouring cell.
        var cells = new Dictionary<(long, long), List<(GraphCoordinate Point, int Segment)>>();
        (long, long) Cell(GraphCoordinate p) => ((long)Math.Floor(p.X / tolerance), (long)Math.Floor(p.Y / tolerance));
        for (var index = 0; index < segments.Count; index++)
            foreach (var point in new[] { segments[index].Start, segments[index].End })
            {
                if (!point.IsFinite) continue;
                var (cx, cy) = Cell(point);
                for (var dx = -1L; dx <= 1; dx++)
                    for (var dy = -1L; dy <= 1; dy++)
                        if (cells.TryGetValue((cx + dx, cy + dy), out var near))
                            foreach (var (other, segment) in near)
                                if (Math.Abs(other.X - point.X) <= tolerance && Math.Abs(other.Y - point.Y) <= tolerance) Union(index, segment);
                if (!cells.TryGetValue((cx, cy), out var bucket)) cells[(cx, cy)] = bucket = [];
                bucket.Add((point, index));
            }
        var numbers = new Dictionary<int, int>();
        var result = new int[segments.Count];
        for (var index = 0; index < segments.Count; index++)
        {
            var root = Find(index);
            if (!numbers.TryGetValue(root, out var number)) numbers[root] = number = numbers.Count;
            result[index] = number;
        }
        return result;
    }
}
