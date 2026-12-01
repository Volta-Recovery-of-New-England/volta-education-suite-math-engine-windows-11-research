using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable.Streamlines;
using VoltaMathEngine.Polytopes;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Streamlines, stream tubes and stream ribbons on the 3D graph page, from the same calls the calculator answers. <c>streamline</c>, <c>streamlen</c>,
/// <c>streamstop</c>, <c>streambox</c>, <c>streamrake</c>, <c>streamgrid</c> and <c>streamplane</c> draw their lines as curves (a planar field's lines
/// in the plane z = 0); <c>streamtube</c> and <c>streamribbon</c> draw their surface as a mesh. Each line is drawn to a chord tolerance of a
/// thousandth of the size of the drawing: thinned where it is straight, keeping both ends and the seed, and refined by integration where the steps
/// are farther apart than the tolerance allows. The note gives the calculator's text, so the status, stop reasons and checks are the same, and says
/// how many points were drawn and how far the drawn chords are from the curve.
/// </summary>
public static class StreamlineVisual3D
{
    public const string SourceId = "stream-surface";

    /// <summary>The chord tolerance of the drawn lines as a fraction of the diagonal of the box around every traced point.</summary>
    public const double RelativeThinningTolerance = 1e-3;

    public const string Shape = "Write it as streamline(F, p, T), streamrake(F, p, q, n, T), streamgrid(F, xmin, xmax, ymin, ymax, zmin, zmax, n, T), streamplane(F, origin, a, b, n, T), streamtube(F, c, r, T) or streamribbon(F, p, w, T), with F = vector(f1, f2, f3) in x, y and z, for example streamtube(vector(-y, x, 1), vector(1, 0, 0), 0.2, 6).";

    /// <summary>A call whose lines this page draws as curves.</summary>
    public static bool IsLines(string? text) => Name(text) is { } name && StreamlineOperations.IsLineCall(name);

    /// <summary>A tube or ribbon call, drawn as a surface mesh.</summary>
    public static bool IsSurface(string? text) => Name(text) is { } name && StreamlineOperations.IsSurfaceCall(name);

    public static OdeTrajectoryResult TryBuildLines(string text)
    {
        if (Parse(text) is not { } call || !StreamlineOperations.IsLineCall(call.Name)) return new(null, Shape, null);
        var (traced, error) = StreamlineOperations.TraceLines(call);
        if (traced is null) return new(null, error, null);
        var drawn = traced.Lines.Where(static l => l.Points.Length >= 2).ToList();
        if (drawn.Count == 0) return new(null, "No line moved away from its seed, so there is nothing to draw. " + traced.Text, null);

        var tolerance = RelativeThinningTolerance * Diagonal(drawn.SelectMany(static l => l.Points));
        if (!(tolerance > 0)) tolerance = 1e-12;
        var segments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var tally = new DrawTally();
        foreach (var line in drawn)
        {
            var shown = Draw(line, tolerance, tally);
            segments.Add([.. shown.Points.Select((p, i) => new Graph3DMeshVertex(new Graph3DPoint(p[0], p[1], p.Length == 3 ? p[2] : 0), Parameter: shown.Parameters[i], SourceId: "streamline"))]);
        }
        var diagnostics = drawn.Where(static l => l.Status == StreamlineStatus.ResourceLimited)
            .Select(static _ => new GraphDiagnostic(GraphDiagnosticKind.BudgetExhausted, "streamline.resource-limited", "This line was cut short by a resource limit.")).ToList();
        var note = traced.Text + " " + tally.Note(tolerance);
        if (traced.Field.Dimension == 2) note += " The planar lines are drawn in the plane z = 0.";
        return new(new Graph3DPolyline([.. segments.SelectMany(static s => s)], diagnostics, 0, segments), null, note);
    }

    /// <summary>The mesh of a tube or ribbon call, or null when the text is not one; a refused call comes back with a null mesh and the reason.</summary>
    public static PolyhedronSceneResult? TryBuildSurface(string? text)
    {
        if (!IsSurface(text) || Parse(text!) is not { } call) return null;
        var (built, error) = StreamlineOperations.BuildSurface(call);
        if (built is null) return new(null, error ?? Shape, []);
        var mesh = built.Surface.ToMesh();
        return mesh.Triangles.Count == 0
            ? new(null, "The surface has no triangles to draw. " + built.Text, [])
            : new(mesh, built.Text, []);
    }

    /// <summary>The deepest a drawn chord is halved when the curve between its ends is farther from it than the tolerance.</summary>
    public const int MaximumRefinementDepth = 10;

    /// <summary>Counts over every line drawn for one graph: traced points, points kept by thinning, points integrated between them, and the worst chord.</summary>
    internal sealed class DrawTally
    {
        public int Stored;
        public int Kept;
        public int Added;
        public double Deviation;

        public string Note(double tolerance)
        {
            var drawn = Kept + Added;
            var note = Added == 0
                ? $"Drawn with {drawn} of the {Stored} traced points"
                : $"Drawn with {drawn} points: {Kept} of the {Stored} traced points and {Added} more integrated between them where the traced points were too far apart";
            note += Deviation <= tolerance
                ? $"; every drawn chord stays within {StreamlineOperations.G(tolerance)} of the curve at the points checked, the traced points and the curve halfway along each chord (largest measured {StreamlineOperations.G(Deviation)})."
                : $"; a drawn chord is {StreamlineOperations.G(Deviation)} from the curve, more than the tolerance {StreamlineOperations.G(tolerance)}, after halving it {MaximumRefinementDepth} times or where the curve between its ends could not be integrated.";
            return note;
        }
    }

    internal sealed record DrawnLine(IReadOnlyList<double[]> Points, IReadOnlyList<double> Parameters);

    /// <summary>
    /// The points drawn for a line: thinned to the chord tolerance, then each drawn chord checked against the traced points it skips and the curve
    /// halfway along it (integrated afresh from the stored point before it); a chord farther than the tolerance is halved at that point, up to
    /// <see cref="MaximumRefinementDepth"/> times. Thinning only removes points, so where the integrator's own steps are already farther apart than
    /// the tolerance allows, the halving is what keeps the drawing within it.
    /// </summary>
    internal static DrawnLine Draw(FieldLine line, double tolerance, DrawTally tally)
    {
        var thinned = LineThinning.Thin(line, tolerance);
        var points = new List<double[]> { thinned.Points[0] };
        var parameters = new List<double> { thinned.Parameters[0] };
        var added = 0;
        var deviation = 0.0;

        // lo..hi-1 are the stored points strictly inside the chord from ta to tb.
        void Refine(double ta, double[] pa, double tb, double[] pb, int lo, int hi, int depth)
        {
            var d = 0.0;
            for (var i = lo; i < hi; i++) d = Math.Max(d, LineThinning.ChordDistance(line.Points[i], pa, pb));
            var tm = 0.5 * (ta + tb);
            var pm = Array.Empty<double>();
            var probed = tm > ta && tm < tb && line.TryEvaluate(tm, out pm);
            if (probed) d = Math.Max(d, LineThinning.ChordDistance(pm, pa, pb));
            if (d <= tolerance || !probed || depth >= MaximumRefinementDepth)
            {
                deviation = Math.Max(deviation, d);
                return;
            }
            var split = lo;
            while (split < hi && line.Parameters[split] < tm) split++;
            Refine(ta, pa, tm, pm, lo, split, depth + 1);
            points.Add(pm);
            parameters.Add(tm);
            added++;
            var right = split < hi && line.Parameters[split] == tm ? split + 1 : split;
            Refine(tm, pm, tb, pb, right, hi, depth + 1);
        }

        for (var k = 0; k + 1 < thinned.Indices.Length; k++)
        {
            var a = thinned.Indices[k];
            var b = thinned.Indices[k + 1];
            Refine(line.Parameters[a], line.Points[a], line.Parameters[b], line.Points[b], a + 1, b, 0);
            points.Add(line.Points[b]);
            parameters.Add(line.Parameters[b]);
        }
        tally.Stored += line.Points.Length;
        tally.Kept += thinned.Points.Length;
        tally.Added += added;
        tally.Deviation = Math.Max(tally.Deviation, deviation);
        return new(points, parameters);
    }

    internal static double Diagonal(IEnumerable<double[]> points)
    {
        double[]? lower = null, upper = null;
        foreach (var p in points)
        {
            lower ??= (double[])p.Clone();
            upper ??= (double[])p.Clone();
            for (var i = 0; i < p.Length; i++) { lower[i] = Math.Min(lower[i], p[i]); upper[i] = Math.Max(upper[i], p[i]); }
        }
        if (lower is null) return 0;
        return Math.Sqrt(lower.Select((l, i) => (upper![i] - l) * (upper[i] - l)).Sum());
    }

    private static string? Name(string? text)
    {
        var trimmed = text?.TrimStart();
        if (string.IsNullOrEmpty(trimmed)) return null;
        var open = trimmed.IndexOf('(');
        return open > 0 ? trimmed[..open].TrimEnd() : null;
    }

    private static FunctionExpression? Parse(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is FunctionExpression call ? call : null;
    }
}
