using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// Evenly spaced streamlines in a planar box: the lines, the separation distance d_sep, the test distance d_test = ratio·d_sep, and the smallest
/// distance between two different lines measured from the returned polylines (point to segment), which is +∞ when no two lines come within d_sep.
/// </summary>
public sealed record EvenStreamlines(
    ImmutableArray<FieldLine> Lines,
    FieldBox Domain,
    double SeparationDistance,
    double TestDistance,
    double Ratio,
    double SampleSpacing,
    double MinimumSpacing,
    int CandidatesTried,
    string Status,
    string? Diagnostic);

/// <summary>
/// Separation-distance placement of planar streamlines. Each line is traced both ways by arclength, resampled every d_test/4, and cut at the first
/// sample closer than d_test to another line (or to an earlier part of itself, ignoring the 3·d_test of arclength around the sample, unless the line
/// closed on itself). New seeds are taken at distance d_sep on either side of every sample of every line, and kept only where no line is closer
/// than d_sep. Distances are in field coordinates and found through a hash grid of cell d_sep, so each test looks at a bounded neighbourhood.
/// Near an equilibrium lines crowd together until the speed stop ends them. Nothing here is optimal or guaranteed to cover the box.
/// </summary>
public static class EvenStreamlinePlacement
{
    public const int DefaultMaximumLines = 300;
    public const int MaximumSamples = 200_000;

    public static EvenStreamlines Place(StreamField field, FieldBox box, double separation, double ratio = 0.5, IReadOnlyList<double>? firstSeed = null,
        StopRules? rules = null, NumericalTolerance? tolerance = null, int maximumLines = DefaultMaximumLines)
    {
        if (field.Dimension != 2) return Refused(box, separation, ratio, StreamlineStatus.Dimension, "even spacing is for planar fields.");
        if (!box.IsValid || box.Dimension != 2) return Refused(box, separation, ratio, StreamlineStatus.Seed, "the box needs xmin below xmax and ymin below ymax.");
        if (!(separation > 0) || !double.IsFinite(separation) || separation >= box.Diagonal) return Refused(box, separation, ratio, StreamlineStatus.Seed, "the separation distance must be positive and smaller than the box.");
        if (!(ratio > 0 && ratio <= 1)) return Refused(box, separation, ratio, StreamlineStatus.Seed, "the ratio d_test/d_sep must lie in (0, 1].");
        var cellsPerSide = Math.Max(box.Upper[0] - box.Lower[0], box.Upper[1] - box.Lower[1]) / separation;
        if (cellsPerSide > 2000) return Refused(box, separation, ratio, StreamlineStatus.ResourceLimited, "the separation distance is too small for the box; at most 2000 separations per side.");

        var test = ratio * separation;
        var delta = test / 4;
        var active = (rules ?? StopRules.Default) with { Domain = box };
        var budget = 20 * box.Diagonal;
        var state = new Placement(separation, test, delta);
        var lines = new List<FieldLine>();
        var tried = 0;
        string? limit = null;

        bool TryAdd(double[] seed)
        {
            tried++;
            var raw = StreamlineTracer.Trace(field, new([.. seed], SeedDirection.Both, LineParametrization.Arclength, budget), active, tolerance);
            if (StreamlineStatus.IsRefusal(raw.Status) || raw.Points.Length < 2) return false;
            var line = state.Cut(raw, lines.Count);
            if (line is null) return false;
            lines.Add(line);
            state.Insert(line, lines.Count - 1);
            return true;
        }

        var start = firstSeed?.ToArray() ?? DefaultSeed(field, box, active.SpeedThreshold);
        if (start is null || start.Length != 2 || !box.Contains(start))
            return Refused(box, separation, ratio, StreamlineStatus.Seed, "no first seed with a defined, nonzero field was found in the box.");
        TryAdd(start);

        for (var index = 0; index < lines.Count && limit is null; index++)
        {
            var line = lines[index];
            foreach (var p in line.Points)
            {
                if (lines.Count >= maximumLines) { limit = $"The cap of {maximumLines} lines was reached."; break; }
                if (state.SampleCount >= MaximumSamples) { limit = $"The cap of {MaximumSamples} samples was reached."; break; }
                var v = field.Evaluate(p);
                if (v is null) continue;
                var speed = StreamField.Norm(v);
                if (speed < active.SpeedThreshold) continue;
                var normal = new[] { -v[1] / speed, v[0] / speed };
                foreach (var side in new[] { 1.0, -1.0 })
                {
                    var candidate = new[] { p[0] + side * separation * normal[0], p[1] + side * separation * normal[1] };
                    if (!box.Contains(candidate)) continue;
                    var cv = field.Speed(candidate);
                    if (!double.IsFinite(cv) || cv < active.SpeedThreshold) continue;
                    if (state.Nearest(candidate, -1, 0, separation) < separation * (1 - 1e-6)) continue;
                    TryAdd(candidate);
                }
            }
        }

        var minimum = state.MinimumSpacing(lines);
        var status = limit is null ? StreamlineStatus.Numerical : StreamlineStatus.ResourceLimited;
        foreach (var l in lines) status = StreamlineStatus.Weakest(status, l.Status);
        return new([.. lines], box, separation, test, ratio, delta, minimum, tried, status, limit);
    }

    private static double[]? DefaultSeed(StreamField field, FieldBox box, double threshold)
    {
        var center = new[] { 0.5 * (box.Lower[0] + box.Upper[0]), 0.5 * (box.Lower[1] + box.Upper[1]) };
        var candidates = new List<double[]>();
        for (var i = 0; i <= 8; i++)
            for (var j = 0; j <= 8; j++)
                candidates.Add([box.Lower[0] + (box.Upper[0] - box.Lower[0]) * (0.5 + i) / 9.0,box.Lower[1] + (box.Upper[1] - box.Lower[1]) * (0.5 + j) / 9.0]);
        candidates.Insert(0, center);
        return candidates.OrderBy(c => FieldLine.Distance(c, center)).FirstOrDefault(c => field.Speed(c) is var s && double.IsFinite(s) && s >= threshold);
    }

    private static EvenStreamlines Refused(FieldBox box, double separation, double ratio, string status, string message)
        => new([], box, separation, ratio * separation, ratio, 0, double.PositiveInfinity, 0, status, $"{status}: {message}");

    private sealed class Placement(double separation, double test, double delta)
    {
        private readonly Dictionary<(long, long), List<(int Line, int Index)>> _cells = [];
        private readonly List<FieldLine> _lines = [];

        public int SampleCount { get; private set; }

        private (long, long) Cell(double[] p) => ((long)Math.Floor(p[0] / separation), (long)Math.Floor(p[1] / separation));

        public void Insert(FieldLine line, int index)
        {
            while (_lines.Count <= index) _lines.Add(line);
            _lines[index] = line;
            for (var i = 0; i < line.Points.Length; i++)
            {
                var key = Cell(line.Points[i]);
                if (!_cells.TryGetValue(key, out var bucket)) _cells[key] = bucket = [];
                bucket.Add((index, i));
            }
            SampleCount += line.Points.Length;
        }

        /// <summary>The distance from p to the nearest segment of the stored lines within one cell, skipping line <paramref name="skip"/>; +∞ when none is that close.</summary>
        public double Nearest(double[] p, int skip, int _, double reach)
        {
            var (cx, cy) = Cell(p);
            var best = double.PositiveInfinity;
            for (var dx = -1; dx <= 1; dx++)
                for (var dy = -1; dy <= 1; dy++)
                {
                    if (!_cells.TryGetValue((cx + dx, cy + dy), out var bucket)) continue;
                    foreach (var (lineIndex, i) in bucket)
                    {
                        if (lineIndex == skip) continue;
                        var points = _lines[lineIndex].Points;
                        if (i + 1 < points.Length) best = Math.Min(best, SegmentDistance(p, points[i], points[i + 1]));
                        if (i > 0) best = Math.Min(best, SegmentDistance(p, points[i - 1], points[i]));
                        if (points.Length == 1) best = Math.Min(best, FieldLine.Distance(p, points[0]));
                    }
                }
            return best <= reach ? best : double.PositiveInfinity;
        }

        /// <summary>Resamples a traced line every delta of arclength and cuts each half at the first sample within d_test of another line or of itself.</summary>
        public FieldLine? Cut(FieldLine raw, int index)
        {
            var closed = raw.StopReason == StopReasons.ClosedOrbit;
            var own = new Dictionary<(long, long), List<(double S, double[] P)>>();
            bool TooCloseToSelf(double[] p, double s)
            {
                if (closed) return false;
                var (cx, cy) = Cell(p);
                for (var dx = -1; dx <= 1; dx++)
                    for (var dy = -1; dy <= 1; dy++)
                        if (own.TryGetValue((cx + dx, cy + dy), out var bucket))
                            foreach (var (os, op) in bucket)
                                if (Math.Abs(os - s) > 3 * test && FieldLine.Distance(op, p) < test) return true;
                return false;
            }
            void Remember(double[] p, double s)
            {
                var key = Cell(p);
                if (!own.TryGetValue(key, out var bucket)) own[key] = bucket = [];
                bucket.Add((s, p));
            }

            (List<double[]> Points, List<double> S, bool Cut) Walk(double end, int sign)
            {
                var points = new List<double[]>();
                var parameters = new List<double>();
                var steps = (int)Math.Ceiling(Math.Abs(end) / delta);
                for (var k = 0; k <= steps; k++)
                {
                    var s = sign * Math.Min(k * delta, Math.Abs(end));
                    if (!raw.TryEvaluate(s, out var p)) break;
                    if (k > 0 && (Nearest(p, index, 0, test) < test || TooCloseToSelf(p, s))) return (points, parameters, true);
                    points.Add(p);
                    parameters.Add(s);
                    Remember(p, s);
                }
                return (points, parameters, false);
            }

            var forward = Walk(raw.Parameters[^1], +1);
            var backward = raw.Parameters[0] < 0 ? Walk(raw.Parameters[0], -1) : (Points: new List<double[]>(), S: new List<double>(), Cut: false);
            var all = new List<double[]>();
            var s = new List<double>();
            for (var i = backward.Points.Count - 1; i >= 1; i--) { all.Add(backward.Points[i]); s.Add(backward.S[i]); }
            all.AddRange(forward.Points);
            s.AddRange(forward.S);
            if (all.Count < 2) return null;
            return new([.. all], [.. s], [.. s], forward.Cut ? StopReasons.Spacing : raw.StopReason,
                raw.Parameters[0] < 0 ? (backward.Cut ? StopReasons.Spacing : raw.BackwardStopReason) : raw.BackwardStopReason,
                raw.Status, LineParametrization.Arclength, raw.Tolerance, raw.Rules, raw.Steps, raw.Evaluations, raw.Diagnostic)
            {
                // The raw line is traced by arclength from the same seed, so its integrator gives the curve between the resampled points of the cut copy.
                Forward = raw.Forward,
                Backward = raw.Backward,
                ForwardEnd = s[^1],
                BackwardEnd = -s[0],
            };
        }

        /// <summary>The smallest point-to-segment distance between two different lines, over pairs within d_sep; +∞ when there are none.</summary>
        public double MinimumSpacing(List<FieldLine> lines)
        {
            var best = double.PositiveInfinity;
            for (var l = 0; l < lines.Count; l++)
                foreach (var p in lines[l].Points) best = Math.Min(best, Nearest(p, l, 0, separation));
            return best;
        }
    }

    internal static double SegmentDistance(double[] p, double[] a, double[] b)
    {
        var abx = b[0] - a[0];
        var aby = b[1] - a[1];
        var length = abx * abx + aby * aby;
        var t = length == 0 ? 0 : Math.Clamp(((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / length, 0, 1);
        var x = a[0] + t * abx - p[0];
        var y = a[1] + t * aby - p[1];
        return Math.Sqrt(x * x + y * y);
    }
}
