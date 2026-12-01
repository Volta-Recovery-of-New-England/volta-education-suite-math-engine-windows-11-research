using System.Collections.Immutable;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Multivariable.Streamlines;

public sealed record SurfaceWarning(string Code, string Message, int? Line = null, double? Time = null);

/// <summary>
/// The flux of the field through each cross-section of a stream tube. The tube's walls are streamlines, so v·n = 0 on them, and with div v = 0 the
/// flux through every cross-section equals the flux through the first; with div v ≠ 0 it changes by d/dt Φ = ∫ (div v) v·dA over the section and
/// no conservation is claimed. Each section is the closed polygon of the bounding lines at one time, spanned by a fan of triangles from its
/// centroid, each split four ways twice and summed by the centroid rule, which is exact for a field linear on the triangle.
/// </summary>
public sealed record FluxCheck(
    ImmutableArray<double> Times,
    ImmutableArray<double> Fluxes,
    ImmutableArray<double> Areas,
    ImmutableArray<double> CenterSpeeds,
    double MaximumRelativeDeviation,
    double AreaSpeedVariation,
    double Tolerance,
    string Divergence,
    bool? Passed,
    string Status,
    string Note);

/// <summary>
/// The twist of a stream ribbon about its first bounding line. Measured: the angle of the ribbon's cross vector (second line minus first, projected
/// normal to the flow) against a rotation-minimizing frame carried along the first line by double reflection. Predicted: the integral of
/// ½ (∇×v)·v̂ dt, half the streamwise vorticity, which is the rotation rate of the fluid about the streamline. Strain also turns a finite ribbon,
/// so the two agree for a rigid rotation and can differ otherwise; both are reported, never one in place of the other.
/// </summary>
public sealed record RibbonTwist(ImmutableArray<double> Times, ImmutableArray<double> Measured, ImmutableArray<double> Predicted, string Formula, string Status, string? Note);

/// <summary>
/// A stream surface: the bounding lines traced from the seed curve, the vertex grid (line i at time t_k, absent once the line has stopped), the
/// triangles joining neighbouring lines, warnings, and for a tube the flux check and for a ribbon the twist. Every vertex is a point of a traced line
/// taken from its dense output.
/// </summary>
public sealed record StreamSurface(
    string Kind,
    ImmutableArray<FieldLine> Lines,
    ImmutableArray<double> SeedParameters,
    ImmutableArray<double> Times,
    ImmutableArray<ImmutableArray<double[]?>> Vertices,
    ImmutableArray<(int A, int B, int C)> Triangles,
    ImmutableArray<SurfaceWarning> Warnings,
    FluxCheck? Flux,
    RibbonTwist? Twist,
    string Status,
    string? Diagnostic)
{
    /// <summary>The largest gap between neighbouring seed lines as first placed, against which refinement measures separation.</summary>
    public double ReferenceGap { get; init; }

    /// <summary>The largest gap between neighbouring lines at a common time after refinement, measured on the vertices.</summary>
    public double LargestGap { get; init; }

    /// <summary>The surface as a 3D graph mesh; vertex U is the seed-curve parameter and V the pseudo-time.</summary>
    public Graph3DMesh ToMesh(long revision = 0)
    {
        var flat = new List<Graph3DMeshVertex>();
        var index = new Dictionary<(int, int), int>();
        for (var i = 0; i < Vertices.Length; i++)
            for (var k = 0; k < Vertices[i].Length; k++)
                if (Vertices[i][k] is { } p)
                {
                    index[(i, k)] = flat.Count;
                    flat.Add(new(new(p[0], p[1], p[2]), SeedParameters[i], Times[k], Times[k], "stream-surface"));
                }
        var diagnostics = Warnings.Select(w => new GraphDiagnostic(GraphDiagnosticKind.InsufficientConfidence, w.Code, w.Message, w.Time)).ToList();
        return new(flat, [.. Triangles], [], diagnostics, revision);
    }
}

/// <summary>
/// Stream tubes and ribbons in spatial fields. A ribbon starts from the segment p to p + w, a tube from the circle of radius r about c in the plane
/// normal to the flow at c. Lines are traced forward in pseudo-time, so a row of vertices is a time line of the surface. Where neighbouring lines
/// come apart by more than a factor times the largest starting gap of the seed lines a line is added from the midpoint of the seed curve between
/// them, up to a cap, so each added line halves the gap it splits; separation left
/// after that, a seed curve tangent to the flow, and lines cut by a stop rule are warned about. The surface is not claimed smooth through a singular
/// point or past widely diverging lines.
/// </summary>
public static class StreamSurfaces
{
    public const int DefaultRows = 64;
    public const int MaximumLines = 64;
    public const double SeparationFactor = 4;
    public const double TangentSine = 0.05;
    public const double DefaultFluxTolerance = 1e-4;

    public static StreamSurface Ribbon(StreamField field, IReadOnlyList<double> p, IReadOnlyList<double> w, double time, NumericalTolerance? tolerance = null, StopRules? rules = null)
    {
        if (field.Dimension != 3) return Refused("ribbon", StreamlineStatus.Dimension, "ribbons are built in spatial fields.");
        if (p.Count != 3 || w.Count != 3 || StreamField.Norm([.. w]) == 0) return Refused("ribbon", StreamlineStatus.Seed, "a ribbon needs a point and a nonzero offset vector in space.");
        double[] At(double sigma) => [p[0] + sigma * w[0], p[1] + sigma * w[1], p[2] + sigma * w[2]];
        double[] Tangent(double _) => [.. w];
        return Build("ribbon", field, At, Tangent, closed: false, [0.0, 1.0], time, tolerance, rules);
    }

    public static StreamSurface Tube(StreamField field, IReadOnlyList<double> center, double radius, double time, int seeds = 16, NumericalTolerance? tolerance = null, StopRules? rules = null)
    {
        if (field.Dimension != 3) return Refused("tube", StreamlineStatus.Dimension, "tubes are built in spatial fields.");
        if (center.Count != 3 || !(radius > 0) || seeds < 3) return Refused("tube", StreamlineStatus.Seed, "a tube needs a centre in space, a positive radius and at least three seeds.");
        var v = field.Evaluate(center);
        if (v is null || StreamField.Norm(v) < (rules ?? StopRules.Default).SpeedThreshold) return Refused("tube", StreamlineStatus.Seed, "the field must be defined and nonzero at the centre of the tube.");
        var n = v.Select(c => c / StreamField.Norm(v)).ToArray();
        var helper = Math.Abs(n[0]) < 0.9 ? new[] { 1.0, 0, 0 } : [0, 1.0, 0];
        var e1 = Normalize(Cross(n, helper));
        var e2 = Cross(n, e1);
        double[] At(double sigma)
        {
            var angle = 2 * Math.PI * sigma;
            return [.. Enumerable.Range(0, 3).Select(i => center[i] + radius * (Math.Cos(angle) * e1[i] + Math.Sin(angle) * e2[i]))];
        }
        double[] Tangent(double sigma)
        {
            var angle = 2 * Math.PI * sigma;
            return [.. Enumerable.Range(0, 3).Select(i => -Math.Sin(angle) * e1[i] + Math.Cos(angle) * e2[i])];
        }
        return Build("tube", field, At, Tangent, closed: true, [.. Enumerable.Range(0, seeds).Select(k => (double)k / seeds)], time, tolerance, rules);
    }

    private static StreamSurface Build(string kind, StreamField field, Func<double, double[]> at, Func<double, double[]> tangent, bool closed, List<double> sigmas,
        double time, NumericalTolerance? tolerance, StopRules? rules)
    {
        if (!(time > 0) || !double.IsFinite(time)) return Refused(kind, StreamlineStatus.Seed, "the time must be positive.");
        var times = Enumerable.Range(0, DefaultRows + 1).Select(k => time * k / DefaultRows).ToArray();
        var lines = new List<FieldLine>();
        var warnings = new List<SurfaceWarning>();
        FieldLine Trace(double sigma) => StreamlineTracer.Trace(field, new([.. at(sigma)], SeedDirection.Forward, LineParametrization.PseudoTime, time), rules, tolerance);
        foreach (var s in sigmas)
        {
            var line = Trace(s);
            if (StreamlineStatus.IsRefusal(line.Status)) return Refused(kind, line.Status, line.Diagnostic ?? "a seed could not be traced.");
            lines.Add(line);
        }

        double[]?[] Row(FieldLine line) => [.. times.Select(t => line.TryEvaluate(t, out var p) ? p : null)];
        var rows = lines.Select(Row).ToList();

        // The largest gap between two neighbouring lines at a common time.
        double MaxGap(int i, int j)
        {
            var worst = 0.0;
            for (var k = 0; k < times.Length; k++)
                if (rows[i][k] is { } p && rows[j][k] is { } q) worst = Math.Max(worst, FieldLine.Distance(p, q));
            return worst;
        }

        // The reference gap is the largest neighbouring gap of the seed lines as first placed, fixed before any refinement. Measuring each pair against
        // its own starting gap would leave the ratio unchanged under a uniform stretch, where a midpoint line halves the gap and its starting gap alike.
        var initialPairs = lines.Count - (closed ? 0 : 1);
        var reference = 0.0;
        for (var i = 0; i < initialPairs; i++)
            if (rows[i][0] is { } a && rows[(i + 1) % lines.Count][0] is { } b) reference = Math.Max(reference, FieldLine.Distance(a, b));
        var bound = SeparationFactor * reference;

        // Refinement: add the seed-curve midpoint between neighbours whose gap grows past the factor times the reference gap.
        var changed = reference > 0;
        while (changed && lines.Count < MaximumLines)
        {
            changed = false;
            var count = lines.Count;
            for (var i = count - (closed ? 1 : 2); i >= 0 && lines.Count < MaximumLines; i--)
            {
                var j = (i + 1) % count;
                if (MaxGap(i, j) <= bound) continue;
                var upper = j == 0 ? 1.0 : sigmas[j];
                var mid = 0.5 * (sigmas[i] + upper);
                var line = Trace(mid);
                if (StreamlineStatus.IsRefusal(line.Status)) continue;
                sigmas.Insert(i + 1, mid);
                lines.Insert(i + 1, line);
                rows.Insert(i + 1, Row(line));
                changed = true;
            }
        }
        var pairs = lines.Count - (closed ? 0 : 1);
        var largestGap = 0.0;
        for (var i = 0; i < pairs; i++)
        {
            var j = (i + 1) % lines.Count;
            var gap = MaxGap(i, j);
            largestGap = Math.Max(largestGap, gap);
            if (gap > bound)
                warnings.Add(new("separation", $"Lines {i} and {j} come {gap:G4} apart, {gap / reference:G4} times the starting gap {reference:G4} and past the bound {bound:G4}, with {lines.Count} lines (at most {MaximumLines}); the surface between them is coarse.", i));
        }
        for (var i = 0; i < lines.Count; i++)
        {
            var v = field.Evaluate(lines[i].Points[0]);
            if (v is null) continue;
            var t = tangent(sigmas[i]);
            var sine = StreamField.Norm(Cross(v, t)) / (StreamField.Norm(v) * StreamField.Norm(t));
            if (sine < TangentSine) warnings.Add(new("seed-tangent", $"The seed curve is nearly tangent to the flow at line {i} (sine {sine:G3}); a stream surface needs a seed curve across the flow.", i));
            if (lines[i].StopReason != StopReasons.Budget)
                warnings.Add(new("cut", $"Line {i} stopped early ({lines[i].StopReason}) at t = {lines[i].Parameters[^1]:G6}; the surface is cut there.", i, lines[i].Parameters[^1]));
        }

        var triangles = new List<(int, int, int)>();
        var flatIndex = new Dictionary<(int, int), int>();
        var counter = 0;
        for (var i = 0; i < rows.Count; i++)
            for (var k = 0; k < times.Length; k++)
                if (rows[i][k] is not null) flatIndex[(i, k)] = counter++;
        for (var i = 0; i < pairs; i++)
        {
            var j = (i + 1) % rows.Count;
            for (var k = 0; k + 1 < times.Length; k++)
                if (flatIndex.TryGetValue((i, k), out var a) && flatIndex.TryGetValue((j, k), out var b) && flatIndex.TryGetValue((j, k + 1), out var c) && flatIndex.TryGetValue((i, k + 1), out var d))
                {
                    triangles.Add((a, b, c));
                    triangles.Add((a, c, d));
                }
        }

        var status = StreamlineStatus.Numerical;
        foreach (var l in lines) status = StreamlineStatus.Weakest(status, l.Status);
        FluxCheck? flux = closed ? Flux(field, rows, times, DefaultFluxTolerance) : null;
        RibbonTwist? twist = closed ? null : Twist(field, lines[0], lines[^1], time);
        if (flux is not null && flux.Passed is null) status = StreamlineStatus.Weakest(status, StreamlineStatus.Unverified);
        if (flux is { Passed: false }) status = StreamlineStatus.Weakest(status, StreamlineStatus.Unverified);
        if (!closed) status = StreamlineStatus.Weakest(status, StreamlineStatus.Unverified);
        var verticesOut = rows.Select(r => r.ToImmutableArray()).ToImmutableArray();
        return new(kind, [.. lines], [.. sigmas], [.. times], verticesOut, [.. triangles], [.. warnings], flux, twist, status,
            closed ? null : "No flux check runs on a ribbon, so the ribbon is unverified.")
        {
            ReferenceGap = reference,
            LargestGap = largestGap,
        };
    }

    private static FluxCheck Flux(StreamField field, List<double[]?[]> rows, double[] times, double tolerance)
    {
        var divergence = new VectorFieldOperator().Divergence(field.Field);
        var divText = divergence.Expression is null ? "unknown" : divergence.Zero.IsProven ? "0" : divergence.Expression.CanonicalForm;
        var rowTimes = new List<double>();
        var fluxes = new List<double>();
        var areas = new List<double>();
        var speeds = new List<double>();
        for (var k = 0; k < times.Length; k++)
        {
            if (rows.Any(r => r[k] is null)) break;
            var polygon = rows.Select(r => r[k]!).ToList();
            var centroid = new double[3];
            foreach (var p in polygon) for (var d = 0; d < 3; d++) centroid[d] += p[d] / polygon.Count;
            var total = 0.0;
            var areaVector = new double[3];
            for (var i = 0; i < polygon.Count; i++)
            {
                var a = polygon[i];
                var b = polygon[(i + 1) % polygon.Count];
                total += TriangleFlux(field, centroid, a, b, 2);
                var cross = Cross(Sub(a, centroid), Sub(b, centroid));
                for (var d = 0; d < 3; d++) areaVector[d] += 0.5 * cross[d];
            }
            rowTimes.Add(times[k]);
            fluxes.Add(total);
            areas.Add(StreamField.Norm(areaVector));
            speeds.Add(field.Speed(centroid));
        }
        var reference = fluxes.Count > 0 ? fluxes[0] : double.NaN;
        var deviation = fluxes.Count < 2 || reference == 0 ? double.NaN : fluxes.Max(f => Math.Abs(f - reference)) / Math.Abs(reference);
        var products = areas.Zip(speeds, static (a, s) => a * s).ToList();
        var areaSpeed = products.Count < 2 || products[0] == 0 ? double.NaN : products.Max(x => Math.Abs(x - products[0])) / Math.Abs(products[0]);
        bool? passed = divText == "0" && double.IsFinite(deviation) ? deviation <= tolerance : null;
        var status = passed == true ? StreamlineStatus.Numerical : StreamlineStatus.Unverified;
        var note = divText == "0"
            ? $"The field is divergence-free, so the flux through every cross-section should equal the first; the largest relative change is {deviation:G4} against the tolerance {tolerance:G3}."
            : divText == "unknown"
                ? "The divergence could not be found symbolically, so no conservation is claimed."
                : $"The divergence is {divText}, not zero, so the flux is not conserved along the tube and no conservation check applies; the fluxes are reported as measured.";
        note += " The area times centre speed is the thin-tube approximation A·|v| ≈ constant; with an appreciable change of cross-section use the integrated flux instead.";
        return new([.. rowTimes], [.. fluxes], [.. areas], [.. speeds], deviation, areaSpeed, tolerance, divText, passed, status, note);
    }

    private static double TriangleFlux(StreamField field, double[] a, double[] b, double[] c, int depth)
    {
        if (depth == 0)
        {
            var centroid = new double[3];
            for (var d = 0; d < 3; d++) centroid[d] = (a[d] + b[d] + c[d]) / 3;
            var v = field.Evaluate(centroid);
            if (v is null) return double.NaN;
            var normal = Cross(Sub(b, a), Sub(c, a));
            return 0.5 * (v[0] * normal[0] + v[1] * normal[1] + v[2] * normal[2]);
        }
        var ab = Mid(a, b);
        var bc = Mid(b, c);
        var ca = Mid(c, a);
        return TriangleFlux(field, a, ab, ca, depth - 1) + TriangleFlux(field, ab, b, bc, depth - 1) + TriangleFlux(field, ca, bc, c, depth - 1) + TriangleFlux(field, ab, bc, ca, depth - 1);
    }

    private static RibbonTwist Twist(StreamField field, FieldLine first, FieldLine second, double time)
    {
        const int Samples = 1024;
        var curl = LineScalars.Derivatives.Curl(field);
        var end = Math.Min(first.Parameters[^1], second.Parameters[^1]);
        var times = new List<double>();
        var measured = new List<double>();
        var predicted = new List<double>();
        double[]? frame = null;
        double[]? previousPoint = null;
        double[]? previousTangent = null;
        var angle = 0.0;
        var previousAngle = 0.0;
        var integral = 0.0;
        var previousRate = double.NaN;
        for (var k = 0; k <= Samples; k++)
        {
            var t = time * k / Samples;
            if (t > end || !first.TryEvaluate(t, out var p) || !second.TryEvaluate(t, out var q)) break;
            var v = field.Evaluate(p);
            if (v is null) break;
            var tangent = Normalize(v);
            var cross = Sub(q, p);
            var normalPart = Sub(cross, Scale(tangent, Dot(cross, tangent)));
            if (StreamField.Norm(normalPart) == 0) break;
            if (frame is null) frame = Normalize(normalPart);
            else
            {
                // Double reflection (Wang, Jüttler, Zheng and Liu 2008): carries the frame from the previous point to this one with no twist about the curve.
                var v1 = Sub(p, previousPoint!);
                var c1 = Dot(v1, v1);
                var rl = c1 == 0 ? frame : Sub(frame, Scale(v1, 2 * Dot(v1, frame) / c1));
                var tl = c1 == 0 ? previousTangent! : Sub(previousTangent!, Scale(v1, 2 * Dot(v1, previousTangent!) / c1));
                var v2 = Sub(tangent, tl);
                var c2 = Dot(v2, v2);
                frame = Normalize(c2 == 0 ? rl : Sub(rl, Scale(v2, 2 * Dot(v2, rl) / c2)));
            }
            var raw = Math.Atan2(Dot(Cross(frame, normalPart), tangent), Dot(frame, normalPart));
            if (k > 0)
            {
                var step = raw - previousAngle;
                while (step > Math.PI) step -= 2 * Math.PI;
                while (step < -Math.PI) step += 2 * Math.PI;
                angle += step;
            }
            previousAngle = raw;
            var rate = curl is null ? double.NaN : 0.5 * Dot([.. curl.Select(f => f(p))], tangent);
            if (k > 0) integral += 0.5 * (previousRate + rate) * (time / Samples);
            previousRate = rate;
            times.Add(t);
            measured.Add(angle);
            predicted.Add(integral);
            previousPoint = p;
            previousTangent = tangent;
        }
        var note = curl is null ? "The curl could not be found symbolically, so no predicted twist is given." : null;
        return new([.. times], [.. measured], [.. predicted], "predicted twist rate = ½ (∇×v)·v̂ per unit pseudo-time; measured against a rotation-minimizing frame on the first line",
            StreamlineStatus.Numerical, note);
    }

    private static StreamSurface Refused(string kind, string status, string message)
        => new(kind, [], [], [], [], [], [], null, null, status, message.StartsWith(status, StringComparison.Ordinal) ? message : $"{status}: {message}");

    internal static double[] Cross(double[] a, double[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    private static double[] Sub(double[] a, double[] b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    private static double[] Mid(double[] a, double[] b) => [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
    private static double[] Scale(double[] a, double s) => [a[0] * s, a[1] * s, a[2] * s];
    private static double Dot(double[] a, double[] b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    private static double[] Normalize(double[] a) { var n = StreamField.Norm(a); return [a[0] / n, a[1] / n, a[2] / n]; }
}
