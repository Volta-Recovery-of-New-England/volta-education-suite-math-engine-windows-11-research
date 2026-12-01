using VoltaMathEngine.Calculus;
using VoltaMathEngine.CrossDimensional;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Drawn analyses on the 2D page whose numbers come from an existing calculator owner: conservation-law wave diagrams (riemann with a flux and a
/// state variable, breaktime), and the other analysis views listed in <see cref="Prefixes"/>. Each view is plain line geometry: solid strokes,
/// dashed strokes cut into pieces, and small marker shapes, so the page draws it with its ordinary path renderer. The note of every view states the
/// status of what it shows.
/// </summary>
public static class AnalysisRoutes2D
{
    private static readonly string[] Prefixes = ["breaktime(", "bifurcdiag(", "familycrit(", "seriesdiag(", "padepoles(", "fouriergibbs(", "stirlingtrunc(", "cxzeropole(", "cxwinding(", "cxcontinue(", "phasegeom(", "pdetype("];

    /// <summary>True for a call this router draws. A riemann call is taken only in its Riemann-problem form (see <see cref="IsRiemannProblem"/>).</summary>
    public static bool IsRoute(string? text)
    {
        var start = text?.TrimStart();
        if (string.IsNullOrEmpty(start)) return false;
        if (start.StartsWith("riemann(", StringComparison.OrdinalIgnoreCase)) return IsRiemannProblem(start);
        if (start.StartsWith("boundarylayer(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("wkbconnect(", StringComparison.OrdinalIgnoreCase))
            return Parse(start) is { } asymptotic && AsymptoticPictures2D.Owns(asymptotic);
        return Prefixes.Any(p => start.StartsWith(p, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// riemann(…) names two things: the midpoint Riemann sum riemann(f(x), a, b, n), and the Riemann problem riemann(f, u, uL, uR) for
    /// u_t + f(u)_x = 0. They are told apart by the second argument: the Riemann problem gives the state variable there, a plain name that is not a
    /// constant and that the flux uses; the sum gives a number there.
    /// </summary>
    public static bool IsRiemannProblem(string? text)
    {
        if (Parse(text) is not { Name: var name } call || !name.Equals("riemann", StringComparison.OrdinalIgnoreCase) || call.Arguments.Length != 4) return false;
        return call.Arguments[1] is SymbolExpression { Name: var u } && u is not ("pi" or "π" or "e" or "i") && Ex.FreeSymbols(call.Arguments[0]).Contains(u);
    }

    public static OdeCurveResult TryBuild(string text, Graph2DDetailProfile? profile = null)
    {
        profile ??= Graph2DDetailProfile.Balanced;
        if (Parse(text) is not { } call) return new(null, "The call could not be read.", null);
        switch (call.Name.ToLowerInvariant())
        {
            case "riemann":
            {
                var (diagram, error) = CrossDimensionalOperations.RiemannDiagram(Lower(call), CharacteristicCount(profile), profile.ScaleCurve(9));
                return diagram is null ? new(null, error, null) : Draw(diagram, "Riemann problem in the (x, t) plane");
            }
            case "breaktime":
            {
                var (diagram, error) = CrossDimensionalOperations.BreakingDiagram(Lower(call), CharacteristicCount(profile), profile.AnalysisSamples);
                return diagram is null ? new(null, error, null) : Draw(diagram, "Burgers characteristics in the (x, t) plane");
            }
            case "bifurcdiag":
            case "familycrit":
                return DrawAnalysis(call, profile);
            case "seriesdiag":
            case "padepoles":
            case "fouriergibbs":
            case "stirlingtrunc":
                return DrawSeries(Lower(call), profile);
            case "cxzeropole":
            case "cxwinding":
            case "cxcontinue":
                return DrawComplex(Lower(call), profile);
            case "phasegeom":
                return DrawPhase(Lower(call), profile);
            case "pdetype":
                return DrawPdeType(Lower(call), profile);
            case "boundarylayer" when AsymptoticPictures2D.Owns(call):
                return AsymptoticPictures2D.DrawLayer(call, SeriesSamples(profile));
            case "wkbconnect" when AsymptoticPictures2D.Owns(call):
                return AsymptoticPictures2D.DrawWkb(call, SeriesSamples(profile));
        }
        return new(null, "This call is not drawn on the 2D page.", null);
    }

    /// <summary>Characteristics drawn per diagram: 24 at Balanced, scaled with the level and kept between 6 and 400 so the lines stay apart.</summary>
    private static int CharacteristicCount(Graph2DDetailProfile profile) => Math.Clamp(profile.ScaleCurve(24), 6, 400);

    /// <summary>Grid side for traced zero sets: 128 at Balanced, scaled with the level's grid resolution.</summary>
    internal static int PictureGrid(Graph2DDetailProfile profile) => profile.ScaleGrid(128);

    /// <summary>Samples per drawn series curve: 400 at Balanced, scaled with the level.</summary>
    internal static int SeriesSamples(Graph2DDetailProfile profile) => profile.ScaleCurve(400);

    /// <summary>
    /// Basin grid side: 48 at Balanced, scaled with the level's grid resolution and kept between 8 and 192. Each cell is one followed trajectory, so the
    /// cost grows with the square of the side; 192 (Extreme) takes some seconds and the larger levels would take minutes, so they stop there.
    /// </summary>
    internal static int BasinSide(Graph2DDetailProfile profile) => Math.Clamp(profile.ScaleGrid(48), 8, 192);

    /// <summary>
    /// The phase portrait: separatrices and closed orbits solid, basin boundaries solid along grid-cell edges, Poincaré sections dashed; sinks
    /// circled, sources as squares, saddles crossed, nonhyperbolic or undecided equilibria as diamonds, and section returns as small crosses.
    /// </summary>
    private static OdeCurveResult DrawPhase(FunctionExpression call, Graph2DDetailProfile profile)
    {
        if (call.Arguments.Length is < 2 or > 3) return new(null, "Write it as phasegeom(vector(f, g), vector(x, y)) or with a separatrix length as a third argument.", null);
        try
        {
            var picture = CrossDimensionalOperations.PhasePictureOf(call, BasinSide(profile), profile.ScaleCurve(24), profile.ScaleCurve(12), profile.ScaleCurve(600));
            var (x0, x1, y0, y1) = picture.Window;
            var size = LinePen.MarkerSize([(x0, y0), (x1, y1)]);
            var pen = new LinePen();
            foreach (var curve in picture.Curves) pen.Stroke(curve);
            foreach (var s in picture.Boundaries) pen.Line(s.X0, s.Y0, s.X1, s.Y1);
            foreach (var s in picture.Sections) pen.Dashed(s.X0, s.Y0, s.X1, s.Y1, size);
            foreach (var ((x, y), kind) in picture.Points)
            {
                switch (kind)
                {
                    case "sink": pen.Circle(x, y, size); break;
                    case "source": pen.Square(x, y, size); break;
                    case "saddle": pen.Cross(x, y, size); break;
                    case "return": pen.Cross(x, y, size / 2); break;
                    default: pen.Diamond(x, y, size); break;
                }
            }
            if (pen.Samples.Count < 2) return new(null, "Nothing to draw. " + string.Join(" ", picture.Notes), null);
            return new(pen.Samples, null, $"Phase portrait, status {ApproximationStatuses.Word(picture.Status)}. " + string.Join(" ", picture.Notes));
        }
        catch (CrossDimensionalRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return new(null, ex.Message, null); }
    }

    /// <summary>The type of a second-order linear PDE over the plane: the parabolic curve solid, crosses where hyperbolic and circles where elliptic.</summary>
    private static OdeCurveResult DrawPdeType(FunctionExpression call, Graph2DDetailProfile profile)
    {
        if (call.Arguments.Length is < 4 or > 5) return new(null, "Write it as pdetype(A, B, C, vector(x, y)) or with a point vector(x0, y0) as a fifth argument.", null);
        try
        {
            var (curve, points, window, notes) = CrossDimensionalOperations.PdeTypePicture(call, PictureGrid(profile), Math.Max(2, profile.ScaleGrid(12)));
            var size = LinePen.MarkerSize([(window.XLo, window.YLo), (window.XHi, window.YHi)]);
            var pen = new LinePen();
            foreach (var s in curve) pen.Line(s.X0, s.Y0, s.X1, s.Y1);
            foreach (var ((x, y), kind) in points)
            {
                switch (kind)
                {
                    case "hyperbolic": pen.Cross(x, y, size / 2); break;
                    case "elliptic": pen.Circle(x, y, size / 2); break;
                    default: pen.Diamond(x, y, size); break;
                }
            }
            return new(pen.Samples, null, "PDE type, status exact for the classification, numerical for the traced curve. " + string.Join(" ", notes));
        }
        catch (CrossDimensionalRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return new(null, ex.Message, null); }
    }

    /// <summary>The complex-function overlays in the z-plane (real part across, imaginary part up).</summary>
    private static OdeCurveResult DrawComplex(FunctionExpression call, Graph2DDetailProfile profile)
    {
        if (call.Arguments.Length != 4) return new(null, $"Write it as {call.Name}(f, z, …) with four arguments.", null);
        try
        {
            var grid = profile.GridResolution;
            var circle = Math.Clamp(profile.ScaleCurve(256), 16, 20_000);
            var overlay = call.Name switch
            {
                "cxzeropole" => CrossDimensionalOperations.ZeroPoleOverlay(call, grid),
                "cxwinding" => CrossDimensionalOperations.WindingOverlay(call, grid, circle),
                _ => CrossDimensionalOperations.ContinuationOverlay(call, grid, circle),
            };
            var pen = new LinePen();
            var extent = overlay.Contour.Concat(overlay.Cuts).SelectMany(s => new[] { (s.X0, s.Y0), (s.X1, s.Y1) }).Concat(overlay.Points.Select(p => (p.Location.Real, p.Location.Imaginary))).ToList();
            if (call.Name == "cxzeropole" && call.Arguments[2] is FunctionExpression { Arguments.Length: 2 } xr && call.Arguments[3] is FunctionExpression { Arguments.Length: 2 } yr
                && NumericalMethods.NumericalOperations.TryConstant(xr.Arguments[0], out var x0) && NumericalMethods.NumericalOperations.TryConstant(xr.Arguments[1], out var x1)
                && NumericalMethods.NumericalOperations.TryConstant(yr.Arguments[0], out var y0) && NumericalMethods.NumericalOperations.TryConstant(yr.Arguments[1], out var y1))
                extent.AddRange([(x0, y0), (x1, y1)]);
            var size = LinePen.MarkerSize(extent);
            foreach (var s in overlay.Contour) pen.Line(s.X0, s.Y0, s.X1, s.Y1);
            // Each traced cut piece is one grid cell long; drawing its first half makes the cut read as dashed.
            foreach (var s in overlay.Cuts) pen.Line(s.X0, s.Y0, (s.X0 + s.X1) / 2, (s.Y0 + s.Y1) / 2);
            foreach (var (location, kind) in overlay.Points)
            {
                var (x, y) = (location.Real, location.Imaginary);
                switch (kind)
                {
                    case "pole" or "crossing": pen.Cross(x, y, size); break;
                    case "branch": pen.Diamond(x, y, size); break;
                    default: pen.Circle(x, y, size); break;
                }
            }
            return new(pen.Samples, null, $"Complex plane, status {ApproximationStatuses.Word(overlay.Status)}. " + string.Join(" ", overlay.Notes));
        }
        catch (CrossDimensionalRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return new(null, ex.Message, null); }
    }

    /// <summary>The series views: curves solid or dashed, and marked points shaped by kind. The fractional-derivative view is not drawn.</summary>
    private static OdeCurveResult DrawSeries(FunctionExpression call, Graph2DDetailProfile profile)
    {
        try
        {
            var pen = new LinePen();
            if (call.Name == "fouriergibbs")
            {
                var (view, error) = Spectral.FourierSeriesOperations.GibbsPicture(call, SeriesSamples(profile));
                if (view is null) return new(null, error, null);
                pen.Stroke(view.Function);
                pen.Stroke(view.PartialSum);
                var size = LinePen.MarkerSize(view.PartialSum);
                foreach (var peak in view.Peaks)
                {
                    pen.Circle(peak.X, peak.Extreme, size);
                    pen.Dashed(peak.JumpX, peak.Limit, peak.X + (peak.X - peak.JumpX), peak.Limit, size / 2);
                }
                return new(pen.Samples, null, $"Gibbs view, status {ApproximationStatuses.Word(view.Status)}: f and the partial sum S_N solid, the extreme of S_N after each jump circled, and the level it tends to as N grows dashed. " + string.Join(" ", view.Notes));
            }
            var picture = call.Name switch
            {
                "seriesdiag" when call.Arguments.Length == 4 => Analysis.GraphAnalysisOperations.SeriesPictureOf(call, SeriesSamples(profile)),
                "padepoles" when call.Arguments.Length == 4 => Analysis.GraphAnalysisOperations.PadePicturesOf(call),
                "stirlingtrunc" when call.Arguments.Length == 1 && Ex.TryRational(call.Arguments[0], out var n) && n.Denominator.IsOne && n.Numerator <= 1000
                    => Analysis.GraphAnalysisOperations.StirlingTruncation((int)n.Numerator),
                _ => null,
            };
            if (picture is null)
                return new(null, call.Name switch { "seriesdiag" => "Write it as seriesdiag(f, x, a, n).", "padepoles" => "Write it as padepoles(f, x, m, n).", _ => "Write it as stirlingtrunc(n) with n a whole number." }, null);
            foreach (var curve in picture.Curves)
            {
                if (!curve.Dashed) { pen.Stroke(curve.Points); continue; }
                // A straight dashed line is cut into dashes; a sampled dashed curve draws every other sample interval.
                if (curve.Points.Count == 2)
                    pen.Dashed(curve.Points[0].X, curve.Points[0].Y, curve.Points[1].X, curve.Points[1].Y, LinePen.MarkerSize(picture.Curves.SelectMany(c => c.Points)));
                else
                    for (var i = 0; i + 1 < curve.Points.Count; i += 2) pen.Line(curve.Points[i].X, curve.Points[i].Y, curve.Points[i + 1].X, curve.Points[i + 1].Y);
            }
            var all = picture.Curves.SelectMany(c => c.Points).Concat(picture.Points.Select(p => (p.X, p.Y))).ToList();
            var markerSize = LinePen.MarkerSize(all);
            foreach (var p in picture.Points)
            {
                switch (p.Kind)
                {
                    case "singular" or "radius-bound": pen.Cross(p.X, p.Y, markerSize); break;
                    case "branchcut": pen.Diamond(p.X, p.Y, markerSize); break;
                    case "artificial": pen.Square(p.X, p.Y, markerSize); break;
                    default: pen.Circle(p.X, p.Y, markerSize); break;
                }
            }
            return new(pen.Samples, null, $"Status {ApproximationStatuses.Word(picture.Status)}. " + string.Join(" ", picture.Notes));
        }
        catch (Analysis.GraphAnalysisRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return new(null, ex.Message, null); }
    }

    /// <summary>bifurcdiag and familycrit drawn: zero sets as strokes (unstable branches and envelopes dashed) and marked points from the owner.</summary>
    private static OdeCurveResult DrawAnalysis(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var lowered = Lower(call);
        var grid = PictureGrid(profile);
        try
        {
            var pen = new LinePen();
            switch (lowered.Name)
            {
                case "bifurcdiag" when lowered.Arguments.Length == 3 && lowered.Arguments[2] is FunctionExpression { Name: "vector" }:
                {
                    var picture = Analysis.GraphAnalysisOperations.CatastropheOf(lowered, grid, (-3, 3, -3, 3));
                    foreach (var s in picture.Fold) pen.Line(s.X0, s.Y0, s.X1, s.Y1);
                    var size = 0.015 * 6;
                    foreach (var p in picture.Cusps) pen.Circle(p.X, p.Y, size);
                    return new(pen.Samples, null, "Catastrophe set in the control plane: fold curve solid (traced numerically on the exact fold polynomial), cusp points circled (exact). " + string.Join(" ", picture.Notes));
                }
                case "bifurcdiag" when lowered.Arguments.Length == 3:
                {
                    var picture = Analysis.GraphAnalysisOperations.BifurcationPictureOf(lowered, grid);
                    var size = 0.015 * Math.Max(picture.MaxX - picture.MinX, picture.MaxY - picture.MinY);
                    foreach (var s in picture.Branches)
                    {
                        // An unstable piece is drawn as its first half only, so neighbouring grid pieces read as a dashed line.
                        if (s.Stable == false) pen.Line(s.X0, s.Y0, (s.X0 + s.X1) / 2, (s.Y0 + s.Y1) / 2);
                        else pen.Line(s.X0, s.Y0, s.X1, s.Y1);
                    }
                    foreach (var p in picture.Points) pen.Circle(p.X, p.Y, size);
                    return new(pen.Samples, null, "Bifurcation diagram, branches numerical and bifurcation points exact (circled). " + string.Join(" ", picture.Notes));
                }
                case "familycrit" when lowered.Arguments.Length == 4:
                {
                    var picture = Analysis.GraphAnalysisOperations.FamilyPictureOf(lowered, grid, (-3, 3, -3, 3));
                    foreach (var s in picture.Members) pen.Line(s.X0, s.Y0, s.X1, s.Y1);
                    foreach (var s in picture.Envelope) pen.Line(s.X0, s.Y0, (s.X0 + s.X1) / 2, (s.Y0 + s.Y1) / 2);
                    return new(pen.Samples, null, "Critical members and envelope of the family. " + string.Join(" ", picture.Notes));
                }
            }
            return new(null, lowered.Name == "familycrit" ? "Write it as familycrit(F, x, y, c)." : "Write it as bifurcdiag(f, x, λ), or bifurcdiag(f, x, vector(a, b)) for the catastrophe set of two controls.", null);
        }
        catch (Analysis.GraphAnalysisRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return new(null, ex.Message, null); }
    }

    private static FunctionExpression? Parse(string? text)
    {
        if (string.IsNullOrWhiteSpace(text)) return null;
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is FunctionExpression call ? call : null;
    }

    private static FunctionExpression Lower(FunctionExpression call) => call.Name == call.Name.ToLowerInvariant() ? call : new FunctionExpression(call.Name.ToLowerInvariant(), call.Arguments);

    private static OdeCurveResult Draw(CrossDimensionalOperations.ConservationWaveDiagram diagram, string title)
    {
        var pen = new LinePen();
        foreach (var s in diagram.Shocks) pen.Line(s.X0, s.T0, s.X1, s.T1);
        foreach (var f in diagram.FanRays) pen.Line(f.X0, f.T0, f.X1, f.T1);
        var all = diagram.Shocks.Concat(diagram.FanRays).Concat(diagram.Characteristics).ToList();
        var size = LinePen.MarkerSize(all.SelectMany(l => new[] { (l.X0, l.T0), (l.X1, l.T1) }));
        foreach (var c in diagram.Characteristics) pen.Dashed(c.X0, c.T0, c.X1, c.T1, size);
        foreach (var e in diagram.Events)
        {
            if (e.Kind == "merge") pen.Circle(e.X, e.T, size);
            else pen.Cross(e.X, e.T, size);
        }
        var note = $"{title}, status {ApproximationStatuses.Word(diagram.Status)}: shocks and fan rays solid, characteristics dashed, merges circled, breaking and stop points crossed. "
            + string.Join(" ", diagram.Notes);
        return new(pen.Samples, null, note);
    }
}

/// <summary>Collects strokes for the 2D path renderer: each stroke starts with a segment break, so separate pieces never join.</summary>
internal sealed class LinePen
{
    public List<GraphPathSample> Samples { get; } = [];

    public void Stroke(IEnumerable<(double X, double Y)> points)
    {
        var first = true;
        foreach (var (x, y) in points)
        {
            if (!double.IsFinite(x) || !double.IsFinite(y)) { first = true; continue; }
            Samples.Add(new(Samples.Count, new GraphCoordinate(x, y), IsSegmentBreak: first));
            first = false;
        }
    }

    public void Line(double x0, double y0, double x1, double y1) => Stroke([(x0, y0), (x1, y1)]);

    /// <summary>A dashed line: dashes of length <paramref name="dash"/> with equal gaps, each dash its own stroke.</summary>
    public void Dashed(double x0, double y0, double x1, double y1, double dash)
    {
        var length = Math.Sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0));
        if (!(length > 0) || !(dash > 0)) return;
        var pieces = Math.Max(1, (int)Math.Ceiling(length / (2 * dash)));
        for (var k = 0; k < pieces; k++)
        {
            var a = 2.0 * k / (2 * pieces - 1); var b = Math.Min(1, (2.0 * k + 1) / (2 * pieces - 1));
            Line(x0 + (x1 - x0) * a, y0 + (y1 - y0) * a, x0 + (x1 - x0) * b, y0 + (y1 - y0) * b);
        }
    }

    public void Cross(double x, double y, double size)
    {
        Line(x - size, y - size, x + size, y + size);
        Line(x - size, y + size, x + size, y - size);
    }

    public void Circle(double x, double y, double radius, int points = 24) => Stroke(Enumerable.Range(0, points + 1).Select(k => (x + radius * Math.Cos(2 * Math.PI * k / points), y + radius * Math.Sin(2 * Math.PI * k / points))));

    public void Diamond(double x, double y, double size) => Stroke([(x + size, y), (x, y + size), (x - size, y), (x, y - size), (x + size, y)]);

    public void Square(double x, double y, double size) => Stroke([(x - size, y - size), (x + size, y - size), (x + size, y + size), (x - size, y + size), (x - size, y - size)]);

    /// <summary>A marker size of 1.5% of the larger side of the drawn extent, so markers read at any zoom the view opens at.</summary>
    public static double MarkerSize(IEnumerable<(double X, double Y)> points)
    {
        double minX = double.PositiveInfinity, maxX = double.NegativeInfinity, minY = double.PositiveInfinity, maxY = double.NegativeInfinity;
        foreach (var (x, y) in points)
        {
            if (!double.IsFinite(x) || !double.IsFinite(y)) continue;
            minX = Math.Min(minX, x); maxX = Math.Max(maxX, x); minY = Math.Min(minY, y); maxY = Math.Max(maxY, y);
        }
        var side = Math.Max(maxX - minX, maxY - minY);
        return double.IsFinite(side) && side > 0 ? 0.015 * side : 0.05;
    }
}
