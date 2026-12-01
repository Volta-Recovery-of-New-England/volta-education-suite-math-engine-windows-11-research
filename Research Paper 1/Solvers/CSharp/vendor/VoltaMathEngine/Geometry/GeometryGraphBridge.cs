using System.Globalization;
using System.Text.RegularExpressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Geometry;

public enum GeometryGraphRepresentation { Cartesian, Implicit, Parametric, Unsupported }
public enum GeometryGraphLinkStatus { Resolved, Broken }

public sealed record GeometryGraphLink(string LinkId, string SourceId, GeometryGraphLinkStatus Status, GeometryGraphExport? Export, string? Diagnostic, long SourceRevision)
{
    public GeometryGraphLink Validate()
    {
        if (string.IsNullOrWhiteSpace(LinkId) || string.IsNullOrWhiteSpace(SourceId) || SourceRevision < 0)
            throw new ArgumentException("A geometry graph link requires stable identity and revision.");
        if (Status == GeometryGraphLinkStatus.Resolved && (Export is null || Export.SourceId != SourceId))
            throw new ArgumentException("A resolved geometry graph link requires a matching export.");
        if (Status == GeometryGraphLinkStatus.Broken && string.IsNullOrWhiteSpace(Diagnostic))
            throw new ArgumentException("A broken geometry graph link requires a diagnostic.");
        Export?.Validate();
        return this;
    }
}
public sealed record GeometryGraphExport(string SourceId, GeometryGraphRepresentation Representation, string Source, string Provenance, IReadOnlyList<string> Dependencies, long Revision, GraphDomainInterval? Domain = null, GraphDomainInterval? XDomain = null, GraphDomainInterval? YDomain = null)
{
    public GeometryGraphExport Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || string.IsNullOrWhiteSpace(Source) || string.IsNullOrWhiteSpace(Provenance) || Dependencies is null || Revision < 0) throw new ArgumentException("A geometry graph export is incomplete."); Domain?.Validate(); XDomain?.Validate(); YDomain?.Validate();
        return this;
    }
}
public sealed record GeometryResultHandoff(string SourceId, string PayloadKind, string Source, Exactness Exactness, string Provenance, IReadOnlyDictionary<string, string> Metadata)
{
    public GeometryResultHandoff Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || string.IsNullOrWhiteSpace(PayloadKind) || string.IsNullOrWhiteSpace(Source) || string.IsNullOrWhiteSpace(Provenance) || Metadata is null) throw new ArgumentException("A geometry result handoff is incomplete.");
        return this;
    }
}

public sealed class GeometryGraphExportService
{
    public GeometryGraphExport Export(GeometryLine line, long revision = 0)
    {
        line.Validate(); var invariant = line.B == 0 ? $"x = {Format(-line.C / line.A)}" : $"y = {Format(-line.A / line.B)}*x + {Format(-line.C / line.B)}"; return new GeometryGraphExport(line.Id, GeometryGraphRepresentation.Cartesian, invariant, $"geometry-line:{line.Id}", Array.Empty<string>(), revision).Validate();
    }
    public GeometryGraphExport Export(GeometryCircle circle, long revision = 0)
    {
        circle.Validate(); var center = circle.Center.Coordinate; var source = $"(x - {Format(center.X)})^2 + (y - {Format(center.Y)})^2 = {Format(circle.Radius * circle.Radius)}"; return new GeometryGraphExport(circle.Id, GeometryGraphRepresentation.Implicit, source, $"geometry-circle:{circle.Id}", new[] { circle.Center.Id }, revision).Validate();
    }
    public GeometryGraphExport Export(GeometryEllipse ellipse, long revision = 0)
    {
        ellipse.Validate(); var center = ellipse.Center.Coordinate; var source = $"ellipse(center=({Format(center.X)},{Format(center.Y)}),a={Format(ellipse.SemiMajorAxis)},b={Format(ellipse.SemiMinorAxis)},rotation={Format(ellipse.RotationRadians)})"; return new GeometryGraphExport(ellipse.Id, GeometryGraphRepresentation.Parametric, source, $"geometry-ellipse:{ellipse.Id}", new[] { ellipse.Center.Id }, revision).Validate();
    }
    public GeometryGraphExport Export(GeometryLocus locus, long revision = 0) => new GeometryGraphExport(locus.Id, GeometryGraphRepresentation.Parametric, locus.Definition, locus.Provenance, Array.Empty<string>(), revision).Validate();
    public GeometryGraphExport Export(GeometryQuadraticConic conic, long revision = 0)
    {
        conic.Validate();
        var source = $"{Format(conic.A)}x^2 + {Format(conic.B)}xy + {Format(conic.C)}y^2 + {Format(conic.D)}x + {Format(conic.E)}y + {Format(conic.F)} = 0";
        return new GeometryGraphExport(conic.SourceExpression, GeometryGraphRepresentation.Implicit, source, "geometry-quadratic-conic", Array.Empty<string>(), revision).Validate();
    }

    public GeometryGraphExport Export(GeometryParabola parabola, long revision = 0)
    {
        parabola.Validate();
        var focus = parabola.Focus.Coordinate;
        var source = $"parabola(focus=({Format(focus.X)},{Format(focus.Y)}),directrix={Format(parabola.Directrix.A)}x + {Format(parabola.Directrix.B)}y + {Format(parabola.Directrix.C)} = 0)";
        return new GeometryGraphExport(parabola.Id, GeometryGraphRepresentation.Parametric, source, $"geometry-parabola:{parabola.Id}", new[] { parabola.Focus.Id, parabola.Directrix.Id }, revision).Validate();
    }

    public GeometryGraphExport Export(GeometryHyperbola hyperbola, long revision = 0)
    {
        hyperbola.Validate();
        var center = hyperbola.Center.Coordinate;
        var source = $"hyperbola(center=({Format(center.X)},{Format(center.Y)}),a={Format(hyperbola.TransverseAxis)},b={Format(hyperbola.ConjugateAxis)},rotation={Format(hyperbola.RotationRadians)})";
        return new GeometryGraphExport(hyperbola.Id, GeometryGraphRepresentation.Parametric, source, $"geometry-hyperbola:{hyperbola.Id}", new[] { hyperbola.Center.Id }, revision).Validate();
    }
    public GeometryResultHandoff Coordinate(string sourceId, GeometryCoordinate coordinate, string provenance)
    {
        coordinate.Validate(); var source = $"({Format(coordinate.X)},{Format(coordinate.Y)})"; return new GeometryResultHandoff(sourceId, "coordinate", source, coordinate.Exactness, provenance, new Dictionary<string, string> { ["x"] = Format(coordinate.X), ["y"] = Format(coordinate.Y) }).Validate();
    }
    public GeometryResultHandoff Measurement(GeometryMeasurement measurement) { measurement.Validate(); return new GeometryResultHandoff(measurement.Id, "measurement", measurement.Expression, measurement.Exactness, measurement.Provenance, new Dictionary<string, string> { ["value"] = measurement.ApproximateValue?.ToString("G17", CultureInfo.InvariantCulture) ?? "unavailable" }).Validate(); }
    private static string Format(double value) => value.ToString("G17", CultureInfo.InvariantCulture);
}

public sealed class GeometryGraphImportService
{
    public GeometryAnalyticResult<GeometryLine> TryParseCartesianLine(string sourceId, string source)
    {
        if (string.IsNullOrWhiteSpace(sourceId) || string.IsNullOrWhiteSpace(source)) return GeometryAnalyticResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-line-source-invalid", "A Cartesian line import requires a source identity and equation."));
        var compact = source.Trim().Replace(" ", string.Empty, StringComparison.Ordinal);
        if (compact.StartsWith("x=", StringComparison.OrdinalIgnoreCase) && double.TryParse(compact[2..], NumberStyles.Float, CultureInfo.InvariantCulture, out var xIntercept))
            return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(sourceId, 1, 0, -xIntercept).Validate());
        if (!compact.StartsWith("y=", StringComparison.OrdinalIgnoreCase)) return GeometryAnalyticResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-cartesian-line-unsupported", "The Cartesian source is not a supported line equation.", new[] { sourceId }));
        var right = compact[2..];
        var xIndex = right.IndexOf('x');
        if (xIndex < 0 && double.TryParse(right, NumberStyles.Float, CultureInfo.InvariantCulture, out var constantY))
            return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(sourceId, 0, -1, constantY).Validate());
        if (xIndex < 0) return GeometryAnalyticResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-cartesian-line-unsupported", "The Cartesian source is not a supported line equation.", new[] { sourceId }));
        var coefficientText = right[..xIndex].TrimEnd('*');
        var slope = coefficientText switch { "" or "+" => 1, "-" => -1, _ when double.TryParse(coefficientText, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsedSlope) => parsedSlope, _ => double.NaN };
        var interceptText = right[(xIndex + 1)..];
        var intercept = string.IsNullOrEmpty(interceptText) ? 0 : double.TryParse(interceptText, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsedIntercept) ? parsedIntercept : double.NaN;
        if (!double.IsFinite(slope) || !double.IsFinite(intercept)) return GeometryAnalyticResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-cartesian-line-unsupported", "The Cartesian source is not a supported line equation.", new[] { sourceId }));
        return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(sourceId, slope, -1, intercept).Validate());
    }
    public GeometryGraphExport ImportCartesian(string sourceId, string source, CartesianOrientation orientation = CartesianOrientation.YFromX, IReadOnlyList<string>? dependencies = null, long revision = 0, GraphDomainInterval? xDomain = null, GraphDomainInterval? yDomain = null)
    {
        if (string.IsNullOrWhiteSpace(sourceId) || string.IsNullOrWhiteSpace(source)) throw new ArgumentException("A graph import requires identity and canonical source.");
        return new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Cartesian, source, $"graph-to-geometry:{sourceId}", dependencies ?? Array.Empty<string>(), revision, XDomain: xDomain, YDomain: yDomain).Validate();
    }
    public GeometryAnalyticResult<GeometryQuadraticConic> TryParseImplicitQuadratic(string sourceId, string source)
    {
        if (string.IsNullOrWhiteSpace(sourceId) || string.IsNullOrWhiteSpace(source))
            return GeometryAnalyticResult<GeometryQuadraticConic>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-quadratic-source-invalid", "An implicit quadratic import requires a source identity and equation."));
        const string number = @"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
        var pattern = $@"^\s*(?<a>{number})\s*x\^2\s*\+\s*(?<b>{number})\s*xy\s*\+\s*(?<c>{number})\s*y\^2\s*\+\s*(?<d>{number})\s*x\s*\+\s*(?<e>{number})\s*y\s*\+\s*(?<f>{number})\s*=\s*0\s*$";
        var match = Regex.Match(source, pattern, RegexOptions.CultureInvariant);
        if (!match.Success || !TryRead(match, "a", out var a) || !TryRead(match, "b", out var b) || !TryRead(match, "c", out var c) || !TryRead(match, "d", out var d) || !TryRead(match, "e", out var e) || !TryRead(match, "f", out var f))
            return GeometryAnalyticResult<GeometryQuadraticConic>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-implicit-quadratic-unsupported", "The implicit source is not a supported canonical quadratic equation.", new[] { sourceId }));
        try { return GeometryAnalyticResult<GeometryQuadraticConic>.Success(new GeometryQuadraticConic(a, b, c, d, e, f, source.Trim()).Validate()); }
        catch (ArgumentException exception) { return GeometryAnalyticResult<GeometryQuadraticConic>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-implicit-quadratic-invalid", exception.Message, new[] { sourceId })); }
    }
    public GeometryAnalyticResult<GeometryCircle> TryParseImplicitCircle(string sourceId, string source)
    {
        if (string.IsNullOrWhiteSpace(sourceId) || string.IsNullOrWhiteSpace(source)) return GeometryAnalyticResult<GeometryCircle>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-circle-source-invalid", "An implicit circle import requires a source identity and equation."));
        const string number = @"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
        var pattern = $@"^\(x\s*-\s*(?<cx>{number})\)\^2\s*\+\s*\(y\s*-\s*(?<cy>{number})\)\^2\s*=\s*(?<r2>{number})$";
        var match = Regex.Match(source.Trim(), pattern, RegexOptions.CultureInvariant);
        if (!match.Success || !TryRead(match, "cx", out var cx) || !TryRead(match, "cy", out var cy) || !TryRead(match, "r2", out var radiusSquared) || radiusSquared <= 0)
            return GeometryAnalyticResult<GeometryCircle>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-implicit-circle-unsupported", "The implicit source is not a supported positive-radius circle equation.", new[] { sourceId }));
        return GeometryAnalyticResult<GeometryCircle>.Success(new GeometryCircle(sourceId, new GeometryPoint($"{sourceId}:center", GeometryCoordinate.Approximate(cx, cy)), Math.Sqrt(radiusSquared)).Validate());
    }

    public GeometryAnalyticResult<GeometryEllipse> TryParseParametricEllipse(string sourceId, string source)
    {
        const string number = @"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
        var pattern = $@"^ellipse\(center=\((?<cx>{number}),(?<cy>{number})\),a=(?<a>{number}),b=(?<b>{number}),rotation=(?<rotation>{number})\)$";
        var match = Regex.Match(source.Trim(), pattern, RegexOptions.CultureInvariant);
        if (!match.Success || !TryRead(match, "cx", out var cx) || !TryRead(match, "cy", out var cy) || !TryRead(match, "a", out var a) || !TryRead(match, "b", out var b) || !TryRead(match, "rotation", out var rotation))
            return GeometryAnalyticResult<GeometryEllipse>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-parametric-ellipse-unsupported", "The parametric source is not a supported ellipse definition.", new[] { sourceId }));
        return GeometryAnalyticResult<GeometryEllipse>.Success(new GeometryEllipse(sourceId, new GeometryPoint($"{sourceId}:center", GeometryCoordinate.Approximate(cx, cy)), a, b, rotation).Validate());
    }

    public GeometryAnalyticResult<GeometryParabola> TryParseParametricParabola(string sourceId, string source)
    {
        const string number = @"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
        var pattern = $@"^parabola\(focus=\((?<fx>{number}),(?<fy>{number})\),directrix=(?<a>{number})x\s*\+\s*(?<b>{number})y\s*\+\s*(?<c>{number})\s*=\s*0\)$";
        var match = Regex.Match(source.Trim(), pattern, RegexOptions.CultureInvariant);
        if (!match.Success || !TryRead(match, "fx", out var fx) || !TryRead(match, "fy", out var fy) || !TryRead(match, "a", out var a) || !TryRead(match, "b", out var b) || !TryRead(match, "c", out var c))
            return GeometryAnalyticResult<GeometryParabola>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-parametric-parabola-unsupported", "The parametric source is not a supported parabola definition.", new[] { sourceId }));
        try { return GeometryAnalyticResult<GeometryParabola>.Success(new GeometryParabola(sourceId, new GeometryPoint($"{sourceId}:focus", GeometryCoordinate.Approximate(fx, fy)), new GeometryLine($"{sourceId}:directrix", a, b, c)).Validate()); }
        catch (ArgumentException exception) { return GeometryAnalyticResult<GeometryParabola>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-parametric-parabola-invalid", exception.Message, new[] { sourceId })); }
    }

    public GeometryAnalyticResult<GeometryHyperbola> TryParseParametricHyperbola(string sourceId, string source)
    {
        const string number = @"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?";
        var pattern = $@"^hyperbola\(center=\((?<cx>{number}),(?<cy>{number})\),a=(?<a>{number}),b=(?<b>{number}),rotation=(?<rotation>{number})\)$";
        var match = Regex.Match(source.Trim(), pattern, RegexOptions.CultureInvariant);
        if (!match.Success || !TryRead(match, "cx", out var cx) || !TryRead(match, "cy", out var cy) || !TryRead(match, "a", out var a) || !TryRead(match, "b", out var b) || !TryRead(match, "rotation", out var rotation))
            return GeometryAnalyticResult<GeometryHyperbola>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-parametric-hyperbola-unsupported", "The parametric source is not a supported hyperbola definition.", new[] { sourceId }));
        return GeometryAnalyticResult<GeometryHyperbola>.Success(new GeometryHyperbola(sourceId, new GeometryPoint($"{sourceId}:center", GeometryCoordinate.Approximate(cx, cy)), a, b, rotation).Validate());
    }

    private static bool TryRead(Match match, string name, out double value) => double.TryParse(match.Groups[name].Value, NumberStyles.Float, CultureInfo.InvariantCulture, out value) && double.IsFinite(value);
    public GeometryGraphExport ImportParametric(string sourceId, string source, IReadOnlyList<string>? dependencies = null, long revision = 0, GraphDomainInterval? domain = null) => new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Parametric, source, $"graph-to-geometry:parametric:{sourceId}", dependencies ?? Array.Empty<string>(), revision, Domain: domain).Validate();
    public GeometryGraphExport ImportUnsupported(string sourceId, string source, string reason, long revision = 0) => new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Unsupported, source, $"graph-to-geometry:unsupported:{reason}", Array.Empty<string>(), revision).Validate();
}
