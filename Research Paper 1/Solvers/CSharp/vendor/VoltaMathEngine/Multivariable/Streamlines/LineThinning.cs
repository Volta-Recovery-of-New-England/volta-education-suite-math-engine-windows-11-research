using System.Collections.Immutable;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// Display points chosen from a traced line: the indices kept (a subset of the stored points, in order), their points and parameters, the chord
/// tolerance asked for, the largest distance from a kept chord to the curve it replaces, and the largest such distance the stored points already
/// had between neighbours, which thinning can only remove points above and never go below. The source line is kept unchanged.
/// </summary>
public sealed record ThinnedLine(
    FieldLine Source,
    ImmutableArray<int> Indices,
    ImmutableArray<double[]> Points,
    ImmutableArray<double> Parameters,
    double Tolerance,
    double MaximumDeviation,
    double StoredDeviation,
    string Status,
    string? Note);

/// <summary>
/// Curvature-based thinning of a line's points for display. A run of stored points is replaced by its chord while every stored point of the run,
/// and the curve halfway between each pair of neighbours (integrated afresh from the stored point before it), lies within the tolerance of the
/// chord. The distance from a chord of length L to an arc of curvature κ is about κL²/8, so the kept points are about √(8·tol/κ) apart: dense where
/// the line bends and sparse where it is straight. Both ends (each the point of a stop) and the seed are always kept. Thinning is for display only;
/// the unthinned line stays the line.
/// </summary>
public static class LineThinning
{
    public static ThinnedLine Thin(FieldLine line, double tolerance)
    {
        if (!(tolerance > 0) || !double.IsFinite(tolerance)) throw new ArgumentOutOfRangeException(nameof(tolerance), "The chord tolerance must be a positive number.");
        var points = line.Points;
        var n = points.Length;
        if (n <= 2)
            return new(line, [.. Enumerable.Range(0, n)], points, line.Parameters, tolerance, 0, 0, line.Status, null);

        // The curve halfway (in parameter) between each pair of stored neighbours; the chord between neighbours already misses it by this much.
        var middles = new double[n - 1][];
        var stored = 0.0;
        for (var i = 0; i + 1 < n; i++)
        {
            middles[i] = line.TryEvaluate(0.5 * (line.Parameters[i] + line.Parameters[i + 1]), out var middle) ? middle : Midpoint(points[i], points[i + 1]);
            stored = Math.Max(stored, ChordDistance(middles[i], points[i], points[i + 1]));
        }

        var required = new SortedSet<int> { 0, n - 1 };
        var seed = line.Parameters.IndexOf(0);
        if (seed > 0) required.Add(seed);

        // Largest distance from the chord a→b to the stored points strictly between them and to the halfway points of every pair in a..b.
        double Deviation(int a, int b)
        {
            var worst = 0.0;
            for (var i = a; i < b; i++)
            {
                if (i > a) worst = Math.Max(worst, ChordDistance(points[i], points[a], points[b]));
                worst = Math.Max(worst, ChordDistance(middles[i], points[a], points[b]));
            }
            return worst;
        }

        var kept = new List<int> { 0 };
        var maximum = 0.0;
        var anchor = 0;
        while (anchor < n - 1)
        {
            var limit = required.GetViewBetween(anchor + 1, n - 1).Min;
            var end = anchor + 1;
            var deviation = Deviation(anchor, end);
            while (end < limit)
            {
                var next = Deviation(anchor, end + 1);
                if (next > tolerance) break;
                end++;
                deviation = next;
            }
            kept.Add(end);
            maximum = Math.Max(maximum, deviation);
            anchor = end;
        }

        var note = stored > tolerance
            ? $"The stored points are already up to {stored:G4} from the curve between neighbours, above the tolerance {tolerance:G4}; thinning keeps every such pair and cannot go below that."
            : null;
        return new(line, [.. kept], [.. kept.Select(i => points[i])], [.. kept.Select(i => line.Parameters[i])], tolerance, maximum, stored, line.Status, note);
    }

    /// <summary>The distance from p to the segment a–b in any dimension; the distance to a when the segment has no length (a closed orbit's ends).</summary>
    internal static double ChordDistance(double[] p, double[] a, double[] b)
    {
        double length = 0, along = 0;
        for (var i = 0; i < p.Length; i++)
        {
            var d = b[i] - a[i];
            length += d * d;
            along += (p[i] - a[i]) * d;
        }
        var t = length == 0 ? 0 : Math.Clamp(along / length, 0, 1);
        var sum = 0.0;
        for (var i = 0; i < p.Length; i++)
        {
            var c = a[i] + t * (b[i] - a[i]) - p[i];
            sum += c * c;
        }
        return Math.Sqrt(sum);
    }

    private static double[] Midpoint(double[] a, double[] b) => [.. a.Select((v, i) => 0.5 * (v + b[i]))];
}
