using System.Collections.ObjectModel;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using System.Text.RegularExpressions;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Graphing;

[JsonPolymorphic(TypeDiscriminatorPropertyName = "$type")]
[JsonDerivedType(typeof(ParametricCurveObject), "parametric")]
[JsonDerivedType(typeof(PolarCurveObject), "polar")]
[JsonDerivedType(typeof(OdeCurveObject), "ode")]
public abstract record GraphPathObject(string Id, string Source, GraphDomainInterval ParameterDomain, GraphPresentationMetadata? Presentation = null)
{
    [JsonIgnore]
    public SymbolTable? Symbols { get; init; }
    public GraphPathObject Validate() { if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Source)) throw new ArgumentException("Graph path identity and source are required."); ParameterDomain.Validate(); Presentation?.Validate(); return this; }
}

public sealed record GraphParameterDomain(IReadOnlyList<GraphDomainInterval> Intervals, int Direction = 1)
{
    public GraphParameterDomain Validate()
    {
        if (Intervals is null || Intervals.Count == 0 || Direction is not (-1 or 1)) throw new ArgumentException("A parameter domain requires at least one interval and a valid direction.");
        foreach (var interval in Intervals) interval.Validate(); return this;
    }
    public IEnumerable<double> Sample(int count)
    {
        Validate(); if (count < 2 || count < Intervals.Count) throw new ArgumentOutOfRangeException(nameof(count), "The sample count must provide at least one sample for every interval.");
        var ordered = (Direction > 0 ? Intervals : Intervals.Reverse()).ToArray();
        var allocations = new int[ordered.Length];
        var baseCount = count / ordered.Length;
        var remainder = count % ordered.Length;
        for (var intervalIndex = 0; intervalIndex < ordered.Length; intervalIndex++) allocations[intervalIndex] = Math.Max(1, baseCount + (intervalIndex < remainder ? 1 : 0));
        foreach (var (interval, intervalIndex) in ordered.Select((interval, index) => (interval, index)))
        {
            var local = allocations[intervalIndex];
            var includeStart = Direction > 0 ? interval.IncludeMinimum : interval.IncludeMaximum;
            var includeEnd = Direction > 0 ? interval.IncludeMaximum : interval.IncludeMinimum;
            for (var index = 0; index < local; index++)
            {
                var ratio = local == 1
                    ? .5
                    : (double)(index + (includeStart ? 0 : 1)) / (local - 1 + (includeStart ? 0 : 1) + (includeEnd ? 0 : 1));
                yield return Direction > 0 ? interval.Minimum + ratio * (interval.Maximum - interval.Minimum) : interval.Maximum - ratio * (interval.Maximum - interval.Minimum);
            }
        }
    }
}

public sealed record ParametricCurveObject(string Id, string XSource, string YSource, GraphDomainInterval ParameterDomain, GraphPresentationMetadata? Presentation = null, GraphParameterDomain? DomainSemantics = null, EvaluationContext? Context = null)
    : GraphPathObject(Id, $"({XSource},{YSource})", ParameterDomain, Presentation)
{
    public string ParameterName { get; init; } = "t";
    public new ParametricCurveObject Validate() { base.Validate(); if (string.IsNullOrWhiteSpace(ParameterName) || ParameterName.Any(char.IsWhiteSpace)) throw new ArgumentException("A parametric curve requires a valid parameter symbol."); Context?.Validate(); return this; }
}

public sealed record PolarCurveObject(string Id, string RadiusSource, GraphDomainInterval ParameterDomain, GraphPresentationMetadata? Presentation = null, GraphParameterDomain? DomainSemantics = null, EvaluationContext? Context = null)
    : GraphPathObject(Id, RadiusSource, ParameterDomain, Presentation)
{
    public string ParameterName { get; init; } = "theta";
    public new PolarCurveObject Validate() { base.Validate(); if (string.IsNullOrWhiteSpace(ParameterName) || ParameterName.Any(char.IsWhiteSpace)) throw new ArgumentException("A polar curve requires a valid angle symbol."); Context?.Validate(); return this; }
}

public sealed record GraphPathSample(double Parameter, GraphCoordinate? Coordinate, GraphDiagnostic? Diagnostic = null, double? SourceValue = null, bool IsSegmentBreak = false);
public sealed record GraphConversionResult(bool IsSupported, GraphPathObject? Converted, IReadOnlyList<string> Conditions, string? Diagnostic = null);
public sealed class GraphConversionService
{
    public GraphConversionResult PolarToParametric(PolarCurveObject polar)
    {
        polar.Validate(); var parameter = polar.ParameterName; var x = $"({polar.RadiusSource})*cos({parameter})"; var y = $"({polar.RadiusSource})*sin({parameter})";
                return new(true, new ParametricCurveObject($"{polar.Id}:parametric", x, y, polar.ParameterDomain, polar.Presentation, polar.DomainSemantics, polar.Context) { ParameterName = parameter }, [], "polar-to-parametric");
    }
    public GraphConversionResult CartesianToParametric(string source, string parameter = "t")
    {
        if (string.IsNullOrWhiteSpace(source) || string.IsNullOrWhiteSpace(parameter) || parameter.Any(char.IsWhiteSpace))
            return new(false, null, [], "cartesian-to-parametric-input-invalid");

        var normalized = Regex.Replace(source, @"\s+", string.Empty, RegexOptions.CultureInvariant);
        var pointSlope = Regex.Match(normalized, @"^y([+-](?:\d+(?:\.\d+)?))=([+-]?(?:\d+(?:\.\d+)?))\*?\(x([+-](?:\d+(?:\.\d+)?))\)$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase);
        if (pointSlope.Success && double.TryParse(pointSlope.Groups[1].Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var yOffset) && double.TryParse(pointSlope.Groups[2].Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var slopeValue) && double.TryParse(pointSlope.Groups[3].Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var xOffset))
        {
            var intercept = slopeValue * xOffset - yOffset;
            return new(true, new ParametricCurveObject("cartesian:point-slope", parameter, $"({slopeValue.ToString("G17", System.Globalization.CultureInfo.InvariantCulture)})*{parameter}+({intercept.ToString("G17", System.Globalization.CultureInfo.InvariantCulture)})", new(-1, 1)) { ParameterName = parameter }, [], "cartesian-point-slope-to-parametric");
        }
        var line = Regex.Match(normalized, @"^y=([+-]?(?:\d+(?:\.\d+)?)?)\*?x([+-]\d+(?:\.\d+)?)?$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase);
        if (line.Success)
        {
            var slope = string.IsNullOrEmpty(line.Groups[1].Value) || line.Groups[1].Value == "+" ? "1" : line.Groups[1].Value == "-" ? "-1" : line.Groups[1].Value;
            var intercept = string.IsNullOrEmpty(line.Groups[2].Value) ? "0" : line.Groups[2].Value;
            return new(true, new ParametricCurveObject("cartesian:line", parameter, $"({slope})*{parameter}+({intercept})", new(-1, 1)) { ParameterName = parameter }, [], "cartesian-line-to-parametric");
        }

        var circle = Regex.Match(normalized, @"^x\^2\+y\^2=([0-9]+(?:\.[0-9]+)?)(?:\^2)?$", RegexOptions.CultureInvariant | RegexOptions.IgnoreCase);
        if (circle.Success)
        {
            var right = double.Parse(circle.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture);
            var radius = normalized.EndsWith("^2", StringComparison.Ordinal) ? right : Math.Sqrt(right);
            if (radius > 0 && double.IsFinite(radius))
                return new(true, new ParametricCurveObject("cartesian:circle", $"{radius.ToString("G17", System.Globalization.CultureInfo.InvariantCulture)}*cos({parameter})", $"{radius.ToString("G17", System.Globalization.CultureInfo.InvariantCulture)}*sin({parameter})", new(0, 2 * Math.PI)) { ParameterName = parameter }, ["periodic-angle"], "cartesian-circle-to-parametric");
        }

        return new(false, null, [], "cartesian-to-parametric-conversion-not-recognized");
    }
    public GraphConversionResult ToPolar(string source) => new(false, null, [], "arbitrary-cartesian-to-polar-conversion-is-not-supported");
}

public sealed class ParametricPolarSampler
{
    private readonly IMathApplicationService _application;
    public ParametricPolarSampler(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public IReadOnlyList<GraphPathSample> Sample(ParametricCurveObject curve, EvaluationContext? context = null, int count = 256, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default)
    {
        curve.Validate(); if (count < 2) throw new ArgumentOutOfRangeException(nameof(count));
        var result = new List<GraphPathSample>(count); var evaluationContext = (context ?? curve.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate(); var semantics = curve.DomainSemantics?.Validate();
        var parameters = (semantics?.Sample(count) ?? Enumerable.Range(0, count).Select(index => At(curve.ParameterDomain, index, count))).ToArray();
        for (var index = 0; index < parameters.Length; index++) { cancellationToken.ThrowIfCancellationRequested(); if (index > 0 && semantics is not null && !SameInterval(semantics, parameters[index - 1], parameters[index])) result.Add(new(parameters[index], null, IsSegmentBreak: true)); result.Add(EvaluatePair(curve.XSource, curve.YSource, curve.ParameterName, parameters[index], evaluationContext, cancellationToken, variables, curve.Symbols)); }
        return result;
    }
    public IReadOnlyList<GraphPathSample> Sample(PolarCurveObject curve, EvaluationContext? context = null, int count = 256, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default)
    {
        curve.Validate(); if (count < 2) throw new ArgumentOutOfRangeException(nameof(count));
        var result = new List<GraphPathSample>(count); var evaluationContext = (context ?? curve.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate(); var semantics = curve.DomainSemantics?.Validate();
        var parameters = (semantics?.Sample(count) ?? Enumerable.Range(0, count).Select(index => At(curve.ParameterDomain, index, count))).ToArray();
        for (var index = 0; index < parameters.Length; index++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var theta = parameters[index];
            if (index > 0 && semantics is not null && !SameInterval(semantics, parameters[index - 1], theta)) result.Add(new(theta, null, IsSegmentBreak: true));
            var radius = Evaluate(curve.RadiusSource, curve.ParameterName, theta, evaluationContext, variables, curve.Symbols);
            var radians = evaluationContext.AngleUnit switch { AngleUnit.Degrees => theta * Math.PI / 180, AngleUnit.Gradians => theta * Math.PI / 200, _ => theta };
            result.Add(radius.Coordinate is { } value && value.IsFinite ? new(theta, new(value.X * Math.Cos(radians), value.X * Math.Sin(radians)), radius.Diagnostic, value.X) : new(theta, null, radius.Diagnostic));
        }
        return result;
    }
    public GraphPathSample Evaluate(ParametricCurveObject curve, double parameter, EvaluationContext? context = null, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default) { curve.Validate(); cancellationToken.ThrowIfCancellationRequested(); return EvaluatePair(curve.XSource, curve.YSource, curve.ParameterName, parameter, (context ?? curve.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate(), cancellationToken, variables, curve.Symbols); }
    public GraphPathSample Evaluate(PolarCurveObject curve, double parameter, EvaluationContext? context = null, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default)
    {
        curve.Validate(); cancellationToken.ThrowIfCancellationRequested(); var evaluationContext = (context ?? curve.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate(); var radius = Evaluate(curve.RadiusSource, curve.ParameterName, parameter, evaluationContext, variables, curve.Symbols); var radians = evaluationContext.AngleUnit switch { AngleUnit.Degrees => parameter * Math.PI / 180, AngleUnit.Gradians => parameter * Math.PI / 200, _ => parameter }; return radius.Coordinate is { } value && value.IsFinite ? new(parameter, new(value.X * Math.Cos(radians), value.X * Math.Sin(radians)), radius.Diagnostic, value.X) : new(parameter, null, radius.Diagnostic);
    }
    private GraphPathSample EvaluatePair(string xSource, string ySource, string parameterName, double t, EvaluationContext context, CancellationToken token, IReadOnlyDictionary<string, double>? variables = null, SymbolTable? sharedSymbols = null)
    {
        var x = Evaluate(xSource, parameterName, t, context, variables, sharedSymbols); token.ThrowIfCancellationRequested(); var y = Evaluate(ySource, parameterName, t, context, variables, sharedSymbols);
        if (x.Coordinate is { } xv && y.Coordinate is { } yv && xv.IsFinite && yv.IsFinite) return new(t, new(xv.X, yv.X));
        return new(t, null, x.Diagnostic ?? y.Diagnostic ?? new(GraphDiagnosticKind.EvaluationFailure, "graph.path-evaluation-failed", "The path did not produce a finite point.", t));
    }
    private GraphPathSample Evaluate(string source, string variable, double parameter, EvaluationContext context, IReadOnlyDictionary<string, double>? variables = null, SymbolTable? sharedSymbols = null)
    {
        var symbols = new SymbolTable();
        foreach (var entry in sharedSymbols?.Entries ?? []) symbols.Define(entry, allowReassignment: true);
        symbols.Define(new("graph_parameter", SymbolEntryKind.Variable, null, NumericValue.Approximate(parameter), "graph-parameter", new HashSet<string>()), allowReassignment: true);
        if (variables is not null) foreach (var variableValue in variables) symbols.Define(new(variableValue.Key, SymbolEntryKind.Variable, null, NumericValue.Approximate(variableValue.Value), "graph-parameter-binding", new HashSet<string>()), allowReassignment: true);
        var rewritten = Regex.Replace(source, $"\\b{Regex.Escape(variable)}\\b", "graph_parameter", RegexOptions.CultureInvariant);
        var result = _application.Evaluate(rewritten, context, symbols);
        if (result.Evaluation?.IsSuccess != true || result.Evaluation.Value!.Kind == NumericKind.Complex) return new(parameter, null, new(GraphDiagnosticKind.EvaluationFailure, "graph.path-evaluation-failed", result.Evaluation?.Diagnostic ?? "The path result is not a real scalar.", parameter));
        var value = result.Evaluation.Value.ToDouble(); return double.IsFinite(value) ? new(parameter, new(value, 0)) : new(parameter, null, new(GraphDiagnosticKind.EvaluationFailure, "graph.non-finite", "The path result is not finite.", parameter));
    }
    private static double At(GraphDomainInterval domain, int index, int count) => domain.Minimum + (domain.Maximum - domain.Minimum) * index / (count - 1);
    private static bool SameInterval(GraphParameterDomain domain, double first, double second) => domain.Intervals.Any(interval => interval.Contains(first) && interval.Contains(second));
}

public sealed record GraphPathSamplingProfile(int InitialSamples = 64, int MaximumSamples = 2048, int MaximumDepth = 9, double ScreenError = .02)
{
    public GraphPathSamplingProfile Validate() { if (InitialSamples < 2 || MaximumSamples < InitialSamples || MaximumDepth < 0 || !double.IsFinite(ScreenError) || ScreenError <= 0) throw new ArgumentException("Path sampling profile is invalid."); return this; }
}

public sealed class AdaptivePathSampler
{
    private readonly ParametricPolarSampler _sampler;
    public AdaptivePathSampler(IMathApplicationService application) => _sampler = new(application);
    public IReadOnlyList<GraphPathSample> Sample(ParametricCurveObject curve, GraphViewport viewport, GraphPathSamplingProfile? profile = null, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default)
    {
        var settings = (profile ?? new()).Validate(); var initial = _sampler.Sample(curve, count: settings.InitialSamples, variables: variables, cancellationToken: cancellationToken); return Refine(initial, curve, viewport, settings, variables, cancellationToken);
    }
    public IReadOnlyList<GraphPathSample> Sample(PolarCurveObject curve, GraphViewport viewport, GraphPathSamplingProfile? profile = null, IReadOnlyDictionary<string, double>? variables = null, CancellationToken cancellationToken = default)
    {
        var settings = (profile ?? new()).Validate(); var initial = _sampler.Sample(curve, count: settings.InitialSamples, variables: variables, cancellationToken: cancellationToken); return Refine(initial, curve, viewport, settings, variables, cancellationToken);
    }
    private IReadOnlyList<GraphPathSample> Refine(IReadOnlyList<GraphPathSample> initial, GraphPathObject curve, GraphViewport viewport, GraphPathSamplingProfile settings, IReadOnlyDictionary<string, double>? variables, CancellationToken token)
    {
        var output = new List<GraphPathSample>(); for (var index = 0; index < initial.Count - 1; index++) RefinePair(initial[index], initial[index + 1], 0, output, curve, viewport, settings, variables, token); if (output.Count < settings.MaximumSamples) output.Add(initial[^1]); return output;
    }
    private void RefinePair(GraphPathSample left, GraphPathSample right, int depth, List<GraphPathSample> output, GraphPathObject curve, GraphViewport viewport, GraphPathSamplingProfile settings, IReadOnlyDictionary<string, double>? variables, CancellationToken token)
    {
        if (output.Count >= settings.MaximumSamples) return;
        output.Add(left); if (depth >= settings.MaximumDepth || output.Count >= settings.MaximumSamples || left.Coordinate is not { } a || right.Coordinate is not { } b) return;
        var midpointParameter = (left.Parameter + right.Parameter) / 2; GraphPathSample middle = curve switch
        {
            ParametricCurveObject parametric => _sampler.Evaluate(parametric, midpointParameter, cancellationToken: token, variables: variables),
            PolarCurveObject polar => _sampler.Evaluate(polar, midpointParameter, cancellationToken: token, variables: variables),
            _ => throw new InvalidOperationException("Unsupported path object.")
        };
        if (middle.Parameter != midpointParameter) middle = middle with { Parameter = midpointParameter };
        var shouldRefine = middle.Coordinate is not { } m || !m.IsFinite || DistanceToChord(viewport.CreateProjection(new(1024, 768)).ToScreen(m), viewport.CreateProjection(new(1024, 768)).ToScreen(a), viewport.CreateProjection(new(1024, 768)).ToScreen(b)) > settings.ScreenError;
        if (shouldRefine) { RefinePair(left, middle, depth + 1, output, curve, viewport, settings, variables, token); RefinePair(middle, right, depth + 1, output, curve, viewport, settings, variables, token); }
    }
    private static double DistanceToChord(GraphScreenPoint point, GraphScreenPoint left, GraphScreenPoint right) { var dx = right.X - left.X; var dy = right.Y - left.Y; var length = Math.Sqrt(dx * dx + dy * dy); return length == 0 ? Math.Sqrt(Math.Pow(point.X - left.X, 2) + Math.Pow(point.Y - left.Y, 2)) : Math.Abs(dy * point.X - dx * point.Y + right.X * left.Y - right.Y * left.X) / length; }
}

public sealed record ImplicitRelationPlotObject(string Id, string Source, GraphDomainInterval XDomain, GraphDomainInterval YDomain, GraphPresentationMetadata? Presentation = null, EvaluationContext? Context = null, [property: JsonIgnore] SymbolTable? Symbols = null, bool FollowViewport = false)
{
    public ImplicitRelationPlotObject Validate() { if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Source)) throw new ArgumentException("Implicit relation identity and source are required."); XDomain.Validate(); YDomain.Validate(); Presentation?.Validate(); Context?.Validate(); return this; }
}

public sealed record GraphContour(IReadOnlyList<GraphSegment> Segments, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed record ImplicitContourSamplingProfile(int InitialResolution = 32, int MaximumResolution = 256, int MaximumRefinementPasses = 3)
{
    public ImplicitContourSamplingProfile Validate() { if (InitialResolution < 2 || MaximumResolution < InitialResolution || MaximumRefinementPasses < 0) throw new ArgumentException("Implicit contour sampling profile is invalid."); return this; }
}

public sealed class ImplicitContourSampler
{
    private readonly IMathApplicationService _application;
    public ImplicitContourSampler(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public GraphContour Sample(ImplicitRelationPlotObject relation, int resolution = 64, EvaluationContext? context = null, CancellationToken cancellationToken = default)
    {
        relation.Validate(); if (resolution < 2 || resolution > 512) throw new ArgumentOutOfRangeException(nameof(resolution));
        cancellationToken.ThrowIfCancellationRequested();
        var parsed = new MathExpressionParser().Parse(relation.Source);
        var expression = parsed.Expression;
        if (expression is BinaryExpression { Operator: "=" or "==" } equation)
            expression = new BinaryExpression("-", equation.Left, equation.Right);
        if (!parsed.IsSuccess || expression is null)
            return new([], [new(GraphDiagnosticKind.EvaluationFailure, "graph.implicit-parse-failed", parsed.Diagnostic ?? "The graph expression did not produce drawable geometry.")]);
        var source = ExpressionSourceSerializer.Serialize(expression);
        var settings = (context ?? relation.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate();
        var coordinates = expression.TraversePreOrder().OfType<SymbolExpression>().Select(symbol => symbol.Name).Where(name => name is "x" or "y").ToHashSet(StringComparer.Ordinal);
        if (coordinates.Count == 1)
        {
            var variable = coordinates.Single();
            var domain = variable == "x" ? relation.XDomain : relation.YDomain;
            IReadOnlyList<GraphRootResult> roots;
            if (!new GraphExactPolynomialRootService().TryFindRoots(source, variable, domain, out roots))
            {
                var evaluator = new ApplicationGraphExpressionService(_application);
                var prepared = evaluator.Prepare(source, variable, settings, relation.Symbols);
                if (!prepared.IsSuccess)
                    return new([], [new(GraphDiagnosticKind.EvaluationFailure, "graph.implicit-prepare-failed", prepared.Diagnostic!)]);
                var finiteSamples = 0;
                roots = new GraphNumericalAnalysisService().FindRoots(parameter =>
                {
                    var sample = evaluator.Evaluate(prepared, parameter, cancellationToken);
                    if (sample.Coordinate is not null) finiteSamples++;
                    return sample.Coordinate is { } point ? variable == "x" ? point.Y : point.X : double.NaN;
                }, domain);
                cancellationToken.ThrowIfCancellationRequested();
                if (finiteSamples == 0)
                    return new([], [new(GraphDiagnosticKind.EvaluationFailure, "graph.implicit-sample-failed", "The graph expression did not produce drawable geometry.")]);
            }
            cancellationToken.ThrowIfCancellationRequested();
            return new(roots.Select(root => variable == "x"
                ? new GraphSegment(new(root.X, relation.YDomain.Minimum), new(root.X, relation.YDomain.Maximum))
                : new GraphSegment(new(relation.XDomain.Minimum, root.X), new(relation.XDomain.Maximum, root.X))).ToArray(), []);
        }
        var values = new double[resolution, resolution]; var diagnostics = new List<GraphDiagnostic>();
        double F(double x, double y)
        {
            var symbols = new SymbolTable();
            foreach (var entry in relation.Symbols?.Entries ?? []) symbols.Define(entry, allowReassignment: true);
            symbols.Define(new("x", SymbolEntryKind.Variable, null, NumericValue.Approximate(x), "implicit-x", new HashSet<string>()), allowReassignment: true);
            symbols.Define(new("y", SymbolEntryKind.Variable, null, NumericValue.Approximate(y), "implicit-y", new HashSet<string>()), allowReassignment: true);
            var result = _application.Evaluate(source, settings, symbols);
            return result.Evaluation?.IsSuccess == true && result.Evaluation.Value!.Kind != NumericKind.Complex ? result.Evaluation.Value.ToDouble() : double.NaN;
        }
        for (var ix = 0; ix < resolution; ix++) for (var iy = 0; iy < resolution; iy++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var x = At(relation.XDomain, ix, resolution); var y = At(relation.YDomain, iy, resolution);
            values[ix, iy] = F(x, y);
            if (!double.IsFinite(values[ix, iy])) diagnostics.Add(new(GraphDiagnosticKind.EvaluationFailure, "graph.implicit-sample-failed", "An implicit sample was undefined.", x));
        }
        // A crossing on a cell edge is placed by a few Illinois false-position steps on f itself rather than by one straight-line reading of the corner values,
        // which lands off the curve where f bends inside the cell. Each edge is solved once and shared by the two cells beside it.
        var crossings = new Dictionary<(GraphCoordinate, GraphCoordinate), GraphCoordinate>();
        GraphCoordinate Crossing(double first, double second, GraphCoordinate firstPoint, GraphCoordinate secondPoint)
        {
            if (crossings.TryGetValue((firstPoint, secondPoint), out var known)) return known;
            var (t0, f0, t1, f1) = (0.0, first, 1.0, second); var side = 0;
            var t = f0 / (f0 - f1);
            for (var step = 0; step < 4; step++)
            {
                t = (t0 * f1 - t1 * f0) / (f1 - f0);
                var ft = F(firstPoint.X + t * (secondPoint.X - firstPoint.X), firstPoint.Y + t * (secondPoint.Y - firstPoint.Y));
                if (!double.IsFinite(ft) || ft == 0) break;
                if ((ft < 0) == (f0 < 0)) { (t0, f0) = (t, ft); if (side == -1) f1 /= 2; side = -1; }
                else { (t1, f1) = (t, ft); if (side == 1) f0 /= 2; side = 1; }
            }
            var point = new GraphCoordinate(firstPoint.X + t * (secondPoint.X - firstPoint.X), firstPoint.Y + t * (secondPoint.Y - firstPoint.Y));
            crossings[(firstPoint, secondPoint)] = point; crossings[(secondPoint, firstPoint)] = point;
            return point;
        }
        var segments = new List<GraphSegment>();
        // A cell whose corners share a sign can still hold a closed loop or a pair of branches closer together than the cell (sin(xy) = 1/2 far from the
        // origin). When the smallest corner value is within the change seen along the cell's edges, f could reach zero inside, so the cell is split in four and
        // looked at again, at most twice.
        void Cell(GraphCoordinate p0, GraphCoordinate p2, double[] corners, int depth)
        {
            if (corners.Any(double.IsNaN)) return;
            var p1 = new GraphCoordinate(p2.X, p0.Y); var p3 = new GraphCoordinate(p0.X, p2.Y);
            var sameSign = corners.All(value => value > 0) || corners.All(value => value < 0);
            if (sameSign)
            {
                var change = Math.Max(Math.Max(Math.Abs(corners[0] - corners[1]), Math.Abs(corners[1] - corners[2])), Math.Max(Math.Abs(corners[2] - corners[3]), Math.Abs(corners[3] - corners[0])));
                if (depth >= 2 || corners.Min(Math.Abs) >= change) return;
                cancellationToken.ThrowIfCancellationRequested();
                var mx = (p0.X + p2.X) / 2; var my = (p0.Y + p2.Y) / 2;
                var (bottom, right, top, left, centre) = (F(mx, p0.Y), F(p2.X, my), F(mx, p2.Y), F(p0.X, my), F(mx, my));
                Cell(p0, new(mx, my), [corners[0], bottom, centre, left], depth + 1);
                Cell(new(mx, p0.Y), new(p2.X, my), [bottom, corners[1], right, centre], depth + 1);
                Cell(new(mx, my), p2, [centre, right, corners[2], top], depth + 1);
                Cell(new(p0.X, my), new(mx, p2.Y), [left, centre, top, corners[3]], depth + 1);
                return;
            }
            var mask = (corners[0] >= 0 ? 1 : 0) | (corners[1] >= 0 ? 2 : 0) | (corners[2] >= 0 ? 4 : 0) | (corners[3] >= 0 ? 8 : 0);
            var points = new List<GraphCoordinate>();
            AddCrossing(points, corners[0], corners[1], p0, p1, Crossing); AddCrossing(points, corners[1], corners[2], p1, p2, Crossing); AddCrossing(points, corners[2], corners[3], p2, p3, Crossing); AddCrossing(points, corners[3], corners[0], p3, p0, Crossing);
            if (points.Count == 4 && mask is 5 or 10)
            {
                // A saddle cell's two pieces are paired by the sign of f at the cell centre, evaluated rather than guessed from the corner average.
                var center = F((p0.X + p2.X) / 2, (p0.Y + p2.Y) / 2);
                if (!double.IsFinite(center)) { center = corners.Average(); diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph.implicit-ambiguous-cell", "The implicit contour cell required a deterministic topology decision.", p0.X)); }
                var centerPositive = center >= 0; if ((mask == 5) == centerPositive) (points[1], points[2]) = (points[2], points[1]);
            }
            for (var pointIndex = 0; pointIndex + 1 < points.Count; pointIndex += 2) segments.Add(new(points[pointIndex], points[pointIndex + 1]));
        }
        for (var ix = 0; ix < resolution - 1; ix++) for (var iy = 0; iy < resolution - 1; iy++)
            Cell(new(At(relation.XDomain, ix, resolution), At(relation.YDomain, iy, resolution)), new(At(relation.XDomain, ix + 1, resolution), At(relation.YDomain, iy + 1, resolution)),
                [values[ix, iy], values[ix + 1, iy], values[ix + 1, iy + 1], values[ix, iy + 1]], 0);
        return new(segments, diagnostics.Distinct().ToArray());
    }
    public GraphContour SampleAdaptive(ImplicitRelationPlotObject relation, ImplicitContourSamplingProfile? profile = null, EvaluationContext? context = null, CancellationToken cancellationToken = default)
    {
        var settings = (profile ?? new()).Validate(); var resolution = settings.InitialResolution; GraphContour current = Sample(relation, resolution, context, cancellationToken);
        for (var pass = 0; pass < settings.MaximumRefinementPasses && resolution < settings.MaximumResolution; pass++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var nextResolution = Math.Min(settings.MaximumResolution, resolution * 2); var refined = Sample(relation, nextResolution, context, cancellationToken);
            if (refined.Segments.Count <= current.Segments.Count && current.Segments.Count > 0) break;
            current = refined; resolution = nextResolution;
        }
        return current;
    }
    private static void AddCrossing(List<GraphCoordinate> points, double first, double second, GraphCoordinate firstPoint, GraphCoordinate secondPoint, Func<double, double, GraphCoordinate, GraphCoordinate, GraphCoordinate>? solve = null)
    {
        if (!double.IsFinite(first) || !double.IsFinite(second)) return;
        if (first == 0 && second == 0) { AddUnique(points, firstPoint); AddUnique(points, secondPoint); return; }
        if (first == 0) { AddUnique(points, firstPoint); return; }
        if (second == 0) { AddUnique(points, secondPoint); return; }
        if ((first < 0) == (second < 0)) return;
        if (solve is not null) { AddUnique(points, solve(first, second, firstPoint, secondPoint)); return; }
        var ratio = first / (first - second);
        AddUnique(points, new(firstPoint.X + ratio * (secondPoint.X - firstPoint.X), firstPoint.Y + ratio * (secondPoint.Y - firstPoint.Y)));
    }
    private static void AddUnique(List<GraphCoordinate> points, GraphCoordinate point)
    {
        if (!points.Any(existing => Math.Abs(existing.X - point.X) <= 1e-12 && Math.Abs(existing.Y - point.Y) <= 1e-12)) points.Add(point);
    }
    private static double At(GraphDomainInterval domain, int index, int count) => domain.Minimum + (domain.Maximum - domain.Minimum) * index / (count - 1);
}

public enum RegionMembership { Inside, Outside, IncludedBoundary, ExcludedBoundary, Undefined }
public sealed record GraphRegion(string Id, string Condition, GraphDomainInterval XDomain, GraphDomainInterval YDomain, bool IsCompound = false, GraphPresentationMetadata? Presentation = null, EvaluationContext? Context = null, [property: JsonIgnore] SymbolTable? Symbols = null)
{
    public GraphRegion Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Condition)) throw new ArgumentException("A graph region requires an identity and condition.");
        XDomain.Validate(); YDomain.Validate(); Presentation?.Validate(); Context?.Validate(); return this;
    }
}
public sealed record RegionInspection(GraphCoordinate Coordinate, RegionMembership Membership, string Condition, GraphDiagnostic? Diagnostic = null, string? BoundaryCondition = null);

public sealed class RegionInspector
{
    private readonly IMathApplicationService _application;
    public RegionInspector(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));
    public RegionInspection Inspect(GraphRegion region, GraphCoordinate coordinate, EvaluationContext? context = null, double boundaryTolerance = 1e-10)
    {
        region.Validate();
        if (!double.IsFinite(boundaryTolerance) || boundaryTolerance < 0) throw new ArgumentOutOfRangeException(nameof(boundaryTolerance));
        if (!coordinate.IsFinite) return new(coordinate, RegionMembership.Undefined, region.Condition, new(GraphDiagnosticKind.EvaluationFailure, "graph.region-non-finite", "The inspected coordinate is not finite."));
        var symbols = new SymbolTable();
        foreach (var entry in region.Symbols?.Entries ?? []) symbols.Define(entry, allowReassignment: true);
        symbols.Define(new("x", SymbolEntryKind.Variable, null, NumericValue.Approximate(coordinate.X), "region-x", new HashSet<string>()), allowReassignment: true);
        symbols.Define(new("y", SymbolEntryKind.Variable, null, NumericValue.Approximate(coordinate.Y), "region-y", new HashSet<string>()), allowReassignment: true);
        var evaluationContext = (context ?? region.Context ?? new EvaluationContext(EvaluationIntent.Approximate)).Validate();
        var result = _application.Evaluate(region.Condition, evaluationContext, symbols);
        if (result.Evaluation?.IsSuccess != true) return new(coordinate, RegionMembership.Undefined, region.Condition, new(GraphDiagnosticKind.EvaluationFailure, "graph.region-undefined", result.Evaluation?.Diagnostic ?? "Region condition is undefined."));
        if (TryClassifyBoundary(result.Parse.Expression, symbols, evaluationContext, boundaryTolerance, out var boundaryMembership, out var boundaryCondition))
            return new(coordinate, boundaryMembership, region.Condition, BoundaryCondition: boundaryCondition);
        var value = result.Evaluation.Value!.ToDouble();
        return new(coordinate, value > 0 ? RegionMembership.Inside : RegionMembership.Outside, region.Condition);
    }

    private bool TryClassifyBoundary(ExpressionNode? expression, SymbolTable symbols, EvaluationContext context, double tolerance, out RegionMembership membership, out string? boundaryCondition)
    {
        membership = RegionMembership.Outside;
        boundaryCondition = null;
        if (expression is BinaryExpression { Operator: ">=" or "<=" or ">" or "<" or "=" or "==" } comparison)
        {
            var left = EvaluateScalar(comparison.Left, symbols, context);
            var right = EvaluateScalar(comparison.Right, symbols, context);
            if (left is not { } leftValue || right is not { } rightValue || !double.IsFinite(leftValue) || !double.IsFinite(rightValue) || Math.Abs(leftValue - rightValue) > tolerance) return false;
            membership = comparison.Operator is ">=" or "<=" or "=" or "==" ? RegionMembership.IncludedBoundary : RegionMembership.ExcludedBoundary;
            boundaryCondition = ExpressionSourceSerializer.Serialize(expression);
            return true;
        }
        if (expression is BinaryExpression { Operator: "and" or "&&" or "or" or "||" } logical)
        {
            var leftTruth = EvaluateTruth(logical.Left, symbols, context);
            var rightTruth = EvaluateTruth(logical.Right, symbols, context);
            var leftBoundary = TryClassifyBoundary(logical.Left, symbols, context, tolerance, out var leftMembership, out var leftCondition);
            var rightBoundary = TryClassifyBoundary(logical.Right, symbols, context, tolerance, out var rightMembership, out var rightCondition);
            var isAnd = logical.Operator is "and" or "&&";
            if (leftBoundary && ((isAnd && rightTruth) || (!isAnd && !rightTruth))) { membership = leftMembership; boundaryCondition = leftCondition; return true; }
            if (rightBoundary && ((isAnd && leftTruth) || (!isAnd && !leftTruth))) { membership = rightMembership; boundaryCondition = rightCondition; return true; }
        }
        if (expression is UnaryExpression { Operator: "!" or "not" } unary && TryClassifyBoundary(unary.Operand, symbols, context, tolerance, out var operandMembership, out boundaryCondition))
        {
            membership = operandMembership == RegionMembership.IncludedBoundary ? RegionMembership.ExcludedBoundary : RegionMembership.IncludedBoundary;
            return true;
        }
        return false;
    }

    private double? EvaluateScalar(ExpressionNode expression, SymbolTable symbols, EvaluationContext context)
    {
        var result = _application.Evaluate(ExpressionSourceSerializer.Serialize(expression), context, symbols);
        return result.Evaluation?.IsSuccess == true && result.Evaluation.Value!.Kind != NumericKind.Complex ? result.Evaluation.Value.ToDouble() : null;
    }

    private bool EvaluateTruth(ExpressionNode expression, SymbolTable symbols, EvaluationContext context)
    {
        var result = _application.Evaluate(ExpressionSourceSerializer.Serialize(expression), context, symbols);
        return result.Evaluation?.IsSuccess == true && Math.Abs(result.Evaluation.Value!.ToDouble()) > 0.5;
    }
}

public sealed record GraphTraceTarget(string ObjectId, IReadOnlyList<GraphCoordinate> Points, string Source, string? ParameterName = null, IReadOnlyList<double>? Parameters = null, bool IsVisible = true, string? ExpressionVersion = null, IReadOnlyList<string>? PointIdentities = null, IReadOnlyList<double?>? SourceValues = null, IReadOnlySet<int>? SegmentBreakIndices = null, IReadOnlyList<string?>? ConditionalBranches = null);
public sealed record GraphTraceResult(string ObjectId, GraphCoordinate Coordinate, double? Parameter, string Source, string Provenance, string? PointIdentity = null, double? SourceValue = null, Exactness Exactness = Exactness.Approximate, string? ConditionalBranch = null);
public sealed record GraphCoordinateInspection(GraphCoordinate Coordinate, string DisplayX, string DisplayY, Exactness Exactness, string Provenance);
public sealed class GraphCoordinateInspector
{
    public GraphCoordinateInspection Inspect(GraphTraceResult trace, int digits = 12)
    {
        if (digits < 1 || digits > 17) throw new ArgumentOutOfRangeException(nameof(digits));
        var format = $"G{digits}"; return new(trace.Coordinate, trace.Coordinate.X.ToString(format, System.Globalization.CultureInfo.InvariantCulture), trace.Coordinate.Y.ToString(format, System.Globalization.CultureInfo.InvariantCulture), trace.Exactness, $"inspect:{trace.Provenance}");
    }
}
public sealed class GraphTraceCursor
{
    public GraphTraceResult? Current { get; private set; }
    public GraphTraceResult SelectNearest(GraphScreenPoint screenPoint, GraphProjection projection, IEnumerable<GraphTraceTarget> targets)
    {
        // Single pass keeping the closest candidate. The first candidate at a given distance wins, and a
        // candidate whose screen distance is not finite (a NaN or infinite coordinate) can never be chosen.
        GraphTraceTarget? bestTarget = null;
        var bestPoint = default(GraphCoordinate);
        double? bestParameter = null;
        var bestIndex = 0;
        var bestDistance = double.PositiveInfinity;
        void Consider(GraphTraceTarget target, GraphCoordinate point, double? parameter, int index, GraphScreenPoint screen)
        {
            var distance = Distance(screen, screenPoint);
            if (!(distance < bestDistance)) return;
            bestTarget = target; bestPoint = point; bestParameter = parameter; bestIndex = index; bestDistance = distance;
        }
        foreach (var target in targets)
        {
            if (!target.IsVisible) continue;
            var points = target.Points;
            var parameters = target.Parameters;
            for (var index = 0; index < points.Count; index++)
            {
                var point = points[index];
                // A sample the function left undefined (a pole or a domain gap) has no screen position to trace to.
                if (!point.IsFinite) continue;
                var parameter = parameters is not null && index < parameters.Count ? (double?)parameters[index] : null;
                var a = projection.ToScreen(point);
                Consider(target, point, parameter, index, a);
                if (index + 1 >= points.Count || target.SegmentBreakIndices?.Contains(index + 1) == true || !points[index + 1].IsFinite) continue;
                var next = points[index + 1]; var b = projection.ToScreen(next); var dx = b.X - a.X; var dy = b.Y - a.Y; var lengthSquared = dx * dx + dy * dy; var ratio = lengthSquared == 0 ? 0 : Math.Clamp(((screenPoint.X - a.X) * dx + (screenPoint.Y - a.Y) * dy) / lengthSquared, 0, 1); var refined = new GraphCoordinate(point.X + (next.X - point.X) * ratio, point.Y + (next.Y - point.Y) * ratio); var refinedParameter = parameter is { } first && parameters is not null && index + 1 < parameters.Count ? first + (parameters[index + 1] - first) * ratio : parameter;
                Consider(target, refined, refinedParameter, index, projection.ToScreen(refined));
            }
        }
        if (bestTarget is null) throw new InvalidOperationException("No trace target is available.");
        var candidate = (Target: bestTarget, Point: bestPoint, Parameter: bestParameter, Index: bestIndex);
        var pointIdentity = candidate.Target.PointIdentities is { } identities && candidate.Index < identities.Count ? identities[candidate.Index] : null;
        var sourceValue = candidate.Target.SourceValues is { } sourceValues && candidate.Index < sourceValues.Count ? sourceValues[candidate.Index] : null;
        var conditionalBranch = candidate.Target.ConditionalBranches is { } branches && candidate.Index < branches.Count ? branches[candidate.Index] : null;
        Current = new(candidate.Target.ObjectId, candidate.Point, candidate.Parameter, candidate.Target.Source, $"trace:{candidate.Target.ObjectId}:{candidate.Target.ExpressionVersion ?? "current"}:{candidate.Parameter?.ToString("G17", System.Globalization.CultureInfo.InvariantCulture) ?? "none"}", pointIdentity, sourceValue, ConditionalBranch: conditionalBranch); return Current;
    }
    public void Clear() => Current = null;
    private static double Distance(GraphScreenPoint a, GraphScreenPoint b) => Math.Sqrt(Math.Pow(a.X - b.X, 2) + Math.Pow(a.Y - b.Y, 2));
}

public sealed record GraphSnapCandidate(GraphFeatureMarker Marker, double ScreenDistance, int Priority);
public sealed class GraphSnapService
{
    public GraphTraceResult Snap(GraphScreenPoint screenPoint, GraphProjection projection, string objectId, string source, IEnumerable<GraphFeatureMarker> markers, double threshold = 18)
    {
        var candidate = markers.Select(marker => new GraphSnapCandidate(marker, Distance(projection.ToScreen(marker.Coordinate), screenPoint), marker.Kind is "root" or "intersection" ? 0 : 1)).Where(candidate => candidate.ScreenDistance <= threshold).OrderBy(candidate => candidate.Priority).ThenBy(candidate => candidate.ScreenDistance).FirstOrDefault() ?? throw new InvalidOperationException("No snap feature is within the selection threshold.");
        return new(objectId, candidate.Marker.Coordinate, null, source, candidate.Marker.Provenance, Exactness: candidate.Marker.IsExact ? Exactness.Exact : Exactness.Approximate);
    }
    private static double Distance(GraphScreenPoint left, GraphScreenPoint right) => Math.Sqrt(Math.Pow(left.X - right.X, 2) + Math.Pow(left.Y - right.Y, 2));
}

public sealed record GraphMathHandoff(string Source, GraphCoordinate Coordinate, Exactness Exactness, string Provenance, string? ParameterName, double? Parameter, ExpressionNode? StructuredValue = null)
{
    public string? StructuredSource => StructuredValue is null ? null : ExpressionSourceSerializer.Serialize(StructuredValue);
}
public sealed class GraphHandoffService
{
    public GraphMathHandoff ToCalculator(GraphTraceResult trace, Exactness exactness = Exactness.Approximate, string? parameterName = null) => new(trace.Source, trace.Coordinate, exactness, trace.Provenance, parameterName, trace.Parameter, CoordinateExpression(trace.Coordinate));
    public GraphMathHandoff ToCalculator(GraphFeatureMarker marker, Exactness exactness = Exactness.Exact) => new(marker.Coordinate.X.ToString("G17", System.Globalization.CultureInfo.InvariantCulture), marker.Coordinate, exactness, marker.Provenance, null, null, CoordinateExpression(marker.Coordinate));
    private static ExpressionNode CoordinateExpression(GraphCoordinate coordinate) => new CompositeExpression([
        new NumericValueExpression(NumericValue.Approximate(coordinate.X)),
        new NumericValueExpression(NumericValue.Approximate(coordinate.Y))]);
}

public sealed record GraphFeatureMarker(string Id, GraphCoordinate Coordinate, string Kind, string SourceId, string Provenance, bool IsExact = false, int? Multiplicity = null, string? Classification = null, GraphAnalysisScope? Scope = null);
public sealed record GraphAreaOverlay(string Id, string SourceId, GraphAnalysisScope Scope, bool Absolute, GraphIntegralResult Result, IReadOnlyList<GraphCoordinate> Boundary, IReadOnlyList<IReadOnlyList<GraphCoordinate>>? Boundaries = null)
{
    public GraphAreaOverlay Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(SourceId) || Boundary is null || Boundary.Count < 3) throw new ArgumentException("An area overlay requires a source and a drawable boundary.");
        if (Boundaries is not null && Boundaries.Any(boundary => boundary is null || boundary.Count < 3 || boundary.Any(point => !point.IsFinite))) throw new ArgumentException("Area overlay boundaries must be drawable finite polygons.");
        Scope.Validate();
        if (!double.IsFinite(Result.Value) && Result.IsComplete) throw new ArgumentException("A complete area overlay must have a finite result.");
        return this;
    }
}
public enum GraphAnalysisScopeKind { VisibleRange, ExplicitInterval, SelectedNeighborhood }
public sealed record GraphAnalysisScope(GraphDomainInterval Interval, GraphAnalysisScopeKind Kind = GraphAnalysisScopeKind.ExplicitInterval, GraphCoordinate? SelectedPoint = null)
{
    public GraphDomainInterval EffectiveInterval => Interval.Minimum <= Interval.Maximum ? Interval : new(Interval.Maximum, Interval.Minimum, Interval.IncludeMaximum, Interval.IncludeMinimum);
    public GraphAnalysisScope Validate()
    {
        if (!double.IsFinite(Interval.Minimum) || !double.IsFinite(Interval.Maximum)) throw new ArgumentException("The analysis interval is invalid.");
        EffectiveInterval.Validate();
        if (Kind == GraphAnalysisScopeKind.SelectedNeighborhood && SelectedPoint is null) throw new ArgumentException("A neighborhood scope requires a selected point.");
        return this;
    }
}
public enum ConicKind { Circle, Ellipse, Parabola, Hyperbola, Point, LinePair, Empty, Unknown }
public sealed record ConicPlotObject(string Id, ConicKind Kind, IReadOnlyDictionary<string, double> Parameters, GraphPresentationMetadata? Presentation = null);
public sealed record GraphLineFeature(GraphCoordinate Anchor, GraphCoordinate Direction, string Kind, string Provenance)
{
    public GraphLineFeature Validate()
    {
        if (!Anchor.IsFinite || !Direction.IsFinite || Math.Sqrt(Direction.X * Direction.X + Direction.Y * Direction.Y) <= 1e-12 || string.IsNullOrWhiteSpace(Kind) || string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("A line feature requires a finite anchor, direction, kind, and provenance.");
        return this;
    }
}
public sealed record ConicFeatureOverlay(string SourceId, IReadOnlyList<GraphFeatureMarker> Markers, IReadOnlyList<GraphSegment> Axes, IReadOnlyList<GraphCoordinate>? Foci = null, IReadOnlyList<GraphLineFeature>? Directrices = null, double? Eccentricity = null, IReadOnlyList<GraphLineFeature>? Asymptotes = null);

public sealed record ConicRecognitionResult(ConicKind Kind, bool IsDegenerate, IReadOnlyDictionary<string, double> Coefficients, string Provenance, GraphCoordinate? Center = null, IReadOnlyList<GraphSegment>? Axes = null);


public enum DiscontinuityKind { Hole, Jump, Infinite, Endpoint, Unresolved, Oscillatory }
public sealed record DiscontinuityMarker(GraphFeatureMarker Marker, DiscontinuityKind Kind, double? LeftLimit, double? RightLimit);


public sealed record GraphRootResult(double X, int Multiplicity, bool IsExact, string Provenance);
public sealed record GraphExtremumResult(GraphCoordinate Coordinate, string Classification, bool IsExact, string Provenance);
public sealed record GraphAsymptoteResult(string Kind, double Value, bool Verified, string Provenance, double? Slope = null);
public enum GraphLimitDirection { Left, Right, TwoSided }
public sealed record GraphLimitResult(double Point, GraphLimitDirection Direction, double? Value, bool Exists, bool IsInfinite, bool IsComplete, string Provenance);

public sealed record GraphIntegralResult(double Value, double EstimatedError, bool IsComplete, string Provenance);
public sealed class GraphNumericalIntegrationService
{
    private readonly NumericalIntegrationService _integration = new();
    public GraphIntegralResult AreaBetween(Func<double, double> upper, Func<double, double> lower, GraphDomainInterval interval, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        interval.Validate();
        var result = _integration.AreaBetween(upper, lower, interval.Minimum, interval.Maximum, maximumSubdivisions, tolerance);
        return new(result.Value, result.EstimatedError, result.IsComplete, result.Provenance);
    }
    public GraphIntegralResult Integrate(Func<double, double> function, GraphDomainInterval interval, bool absolute = false, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        interval.Validate();
        var result = _integration.Integrate(function, interval.Minimum, interval.Maximum, absolute, maximumSubdivisions, tolerance);
        return new(result.Value, result.EstimatedError, result.IsComplete, result.Provenance);
    }
    public GraphIntegralResult ArcLength(Func<double, double> function, GraphDomainInterval interval, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        interval.Validate();
        var result = _integration.ArcLength(function, interval.Minimum, interval.Maximum, maximumSubdivisions, tolerance);
        return new(result.Value, result.EstimatedError, result.IsComplete, result.Provenance);
    }
    public GraphIntegralResult ArcLength(Func<double, GraphCoordinate> curve, GraphDomainInterval interval, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        interval.Validate();
        var result = _integration.ArcLength(parameter => { var point = curve(parameter); return (point.X, point.Y); }, interval.Minimum, interval.Maximum, maximumSubdivisions, tolerance);
        return new(result.Value, result.EstimatedError, result.IsComplete, result.Provenance);
    }
}

public sealed record GraphDataset(string Id, IReadOnlyList<(double X, double Y, string RowId)> Rows, string? SourceDocumentId = null, string? SourceRevision = null)
{
    public GraphDataset Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || Rows is null || Rows.Any(row => string.IsNullOrWhiteSpace(row.RowId)) || Rows.Select(row => row.RowId).Distinct(StringComparer.Ordinal).Count() != Rows.Count || (SourceDocumentId is not null && string.IsNullOrWhiteSpace(SourceDocumentId)) || (SourceRevision is not null && string.IsNullOrWhiteSpace(SourceRevision))) throw new ArgumentException("Dataset identity and row identities must be valid.");
        return this;
    }
}
public sealed record GraphRegressionModelContract(string ModelId, string DatasetId, string Equation, IReadOnlyDictionary<string, double> Parameters, GraphDomainInterval Domain, string FitMethod, Exactness Exactness = Exactness.Approximate, IReadOnlyList<GraphDiagnostic>? Diagnostics = null, string? SourceDocumentId = null, string? SourceRevision = null)
{
    public GraphRegressionModelContract Validate(GraphDataset dataset)
    {
        dataset.Validate(); Domain.Validate();
        if (string.IsNullOrWhiteSpace(ModelId) || string.IsNullOrWhiteSpace(DatasetId) || !string.Equals(DatasetId, dataset.Id, StringComparison.Ordinal) || string.IsNullOrWhiteSpace(Equation) || Parameters is null || Parameters.Any(parameter => string.IsNullOrWhiteSpace(parameter.Key) || !double.IsFinite(parameter.Value)) || string.IsNullOrWhiteSpace(FitMethod) || (SourceDocumentId is not null && !string.Equals(SourceDocumentId, dataset.SourceDocumentId, StringComparison.Ordinal)) || (SourceRevision is not null && !string.Equals(SourceRevision, dataset.SourceRevision, StringComparison.Ordinal))) throw new ArgumentException("A regression model contract must match its source dataset and contain finite fit metadata.");
        return this;
    }
}
public sealed record RegressionOverlay(string Id, string ModelId, string Equation, IReadOnlyDictionary<string, double> Parameters, GraphDomainInterval Domain, string DatasetId, string? ModelVersion = null, GraphPresentationMetadata? Presentation = null, string? FitMethod = null, Exactness Exactness = Exactness.Approximate, IReadOnlyList<GraphDiagnostic>? Diagnostics = null)
{
    public RegressionOverlay Validate(GraphDataset dataset)
    {
        dataset.Validate(); Domain.Validate();
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ModelId) || string.IsNullOrWhiteSpace(Equation) || Parameters is null || Parameters.Any(parameter => string.IsNullOrWhiteSpace(parameter.Key) || !double.IsFinite(parameter.Value)) || !string.Equals(DatasetId, dataset.Id, StringComparison.Ordinal) || (FitMethod is not null && string.IsNullOrWhiteSpace(FitMethod))) throw new ArgumentException("Regression overlay must reference its source dataset and model.");
        return this;
    }
}
public sealed record GraphSelection(string? DatasetId, string? ModelId, IReadOnlySet<string> RowIds);
public sealed record GraphStatisticsHandoff(string DatasetId, string? ModelId, IReadOnlySet<string> RowIds, string TargetView)
{
    public GraphStatisticsHandoff Validate(GraphDataset dataset)
    {
        dataset.Validate();
        if (!string.Equals(DatasetId, dataset.Id, StringComparison.Ordinal) || string.IsNullOrWhiteSpace(TargetView) || RowIds is null || RowIds.Any(rowId => !dataset.Rows.Any(row => row.RowId.Equals(rowId, StringComparison.Ordinal)))) throw new ArgumentException("Statistics handoff identity must match the linked dataset.");
        return this;
    }
}
public sealed record RegressionModelInspection(string ModelId, string DatasetId, string Equation, IReadOnlyDictionary<string, double> Parameters, string? ModelVersion, Exactness Exactness, string Provenance, string? FitMethod = null, IReadOnlyList<GraphDiagnostic>? Diagnostics = null);
public sealed record GraphDataLayer(string Id, GraphDataset Dataset, string XRole, string YRole, IReadOnlySet<string> MissingRows, GraphPresentationMetadata? Presentation = null)
{
    public GraphDataLayer Validate()
    {
        Dataset.Validate();
        var rowIds = Dataset.Rows.Select(row => row.RowId).ToHashSet(StringComparer.Ordinal);
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(XRole) || string.IsNullOrWhiteSpace(YRole) || MissingRows is null || MissingRows.Any(rowId => !rowIds.Contains(rowId))) throw new ArgumentException("A data layer requires valid roles and missing-row identities.");
        Presentation?.Validate();
        return this;
    }
}
public sealed record FitBandOverlay(string Id, string ModelId, GraphDomainInterval Domain, double Level, IReadOnlyList<GraphSegment> Bounds, string? BandKind = null, string? Method = null, GraphPresentationMetadata? Presentation = null)
{
    public FitBandOverlay Validate(RegressionOverlay model)
    {
        Domain.Validate(); Presentation?.Validate(); if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ModelId) || !string.Equals(ModelId, model.ModelId, StringComparison.Ordinal) || !double.IsFinite(Level) || Level <= 0 || Level >= 1 || Bounds is null || Bounds.Count == 0 || Bounds.Any(bound => !bound.Start.IsFinite || !bound.End.IsFinite || !Domain.Contains(bound.Start.X) || !Domain.Contains(bound.End.X)) || (BandKind is not null && string.IsNullOrWhiteSpace(BandKind)) || (Method is not null && string.IsNullOrWhiteSpace(Method))) throw new ArgumentException("Fit band must reference a valid regression model and confidence level."); return this;
    }
}
public sealed record ModelComparison(string DatasetId, IReadOnlyList<RegressionOverlay> Models)
{
    public ModelComparison Validate()
    {
        if (string.IsNullOrWhiteSpace(DatasetId) || Models is null || Models.Count == 0 || Models.Any(model => !string.Equals(model.DatasetId, DatasetId, StringComparison.Ordinal)) || Models.Select(model => model.ModelId).Distinct(StringComparer.Ordinal).Count() != Models.Count) throw new ArgumentException("A model comparison requires distinct models from one dataset.");
        return this;
    }
}
public sealed record GraphParameterDefinition(string Name, double Minimum, double Maximum, double Step, double Value)
{
    public GraphParameterDefinition Validate() { var protectedName = new[] { "x", "y", "t", "theta", "pi", "e", "graph_parameter" }.Contains(Name, StringComparer.OrdinalIgnoreCase); if (string.IsNullOrWhiteSpace(Name) || protectedName || !double.IsFinite(Minimum) || !double.IsFinite(Maximum) || Minimum > Maximum || !double.IsFinite(Step) || Step <= 0 || Value < Minimum || Value > Maximum) throw new ArgumentException("Graph parameter definition is invalid."); return this; }
}
public sealed record GraphInvalidationResult(IReadOnlySet<string> InvalidatedPlotIds, IReadOnlySet<string> InvalidatedMarkerIds);
public sealed record GraphLegendEntry(string ObjectId, string Label, bool IsVisible, int Order, GraphPresentationMetadata Presentation);

public sealed class GraphOverlayBridge
{
    public GraphSelection ToStatisticsSelection(GraphDataset dataset, IEnumerable<string> rowIds)
    {
        dataset.Validate();
        var selected = (rowIds ?? throw new ArgumentNullException(nameof(rowIds))).ToHashSet(StringComparer.Ordinal);
        var known = dataset.Rows.Select(row => row.RowId).ToHashSet(StringComparer.Ordinal);
        if (selected.Any(rowId => !known.Contains(rowId))) throw new ArgumentException("The selection contains a row that is not present in the linked dataset.", nameof(rowIds));
        return new(dataset.Id, null, selected);
    }
    public GraphSelection ToStatisticsSelection(RegressionOverlay model) => new(model.DatasetId, model.ModelId, new HashSet<string>());
    public GraphStatisticsHandoff ToResidualStatistics(RegressionOverlay model) => new(model.DatasetId, model.ModelId, new HashSet<string>(), "residuals");
    public GraphSelection ToCalculatorSelection(GraphTraceResult trace) => new(null, null, new HashSet<string>());
    public GraphDataLayer LinkDataset(GraphDataset dataset, string xRole = "x", string yRole = "y", GraphPresentationMetadata? presentation = null) { dataset.Validate(); return new GraphDataLayer($"data:{dataset.Id}", dataset, xRole, yRole, dataset.Rows.Where(row => !double.IsFinite(row.X) || !double.IsFinite(row.Y)).Select(row => row.RowId).ToHashSet(StringComparer.Ordinal), presentation).Validate(); }
    public RegressionOverlay LinkModel(GraphDataset dataset, RegressionOverlay model) => model.Validate(dataset);
    public RegressionOverlay LinkModel(GraphDataset dataset, GraphRegressionModelContract model, string? overlayId = null, GraphPresentationMetadata? presentation = null)
    {
        model.Validate(dataset);
        return new RegressionOverlay(overlayId ?? $"model:{model.ModelId}", model.ModelId, model.Equation, model.Parameters, model.Domain, model.DatasetId, model.SourceRevision, presentation, model.FitMethod, model.Exactness, model.Diagnostics).Validate(dataset);
    }
    public RegressionModelInspection InspectModel(RegressionOverlay model, Exactness exactness = Exactness.Approximate) => new(model.ModelId, model.DatasetId, model.Equation, model.Parameters, model.ModelVersion, exactness, $"regression:{model.DatasetId}:{model.ModelId}:{model.ModelVersion ?? "current"}", model.FitMethod, model.Diagnostics);
    public FitBandOverlay LinkFitBand(RegressionOverlay model, FitBandOverlay band) => band.Validate(model);
    public ModelComparison CompareModels(string datasetId, IEnumerable<RegressionOverlay> models) => new ModelComparison(datasetId, (models ?? throw new ArgumentNullException(nameof(models))).ToArray()).Validate();
}

public sealed class GraphDependencyInvalidator
{
    private readonly Dictionary<string, HashSet<string>> _dependents = new(StringComparer.OrdinalIgnoreCase);
    public void Register(string sourceId, string dependentId) { if (!_dependents.TryGetValue(sourceId, out var values)) _dependents[sourceId] = values = []; values.Add(dependentId); }
    public void Unregister(string dependentId)
    {
        foreach (var source in _dependents.Keys.ToArray())
        {
            _dependents[source].Remove(dependentId);
            if (_dependents[source].Count == 0) _dependents.Remove(source);
        }
    }
    public GraphInvalidationResult Invalidate(string sourceId)
    {
        var plots = new HashSet<string>(StringComparer.Ordinal); var markers = new HashSet<string>(StringComparer.Ordinal); var pending = new Queue<string>([sourceId]);
        while (pending.Count > 0) if (_dependents.TryGetValue(pending.Dequeue(), out var dependents)) foreach (var dependent in dependents) if (plots.Add(dependent)) pending.Enqueue(dependent);
        foreach (var plot in plots.Where(value => value.StartsWith("marker:", StringComparison.Ordinal))) markers.Add(plot[7..]);
        return new(plots, markers);
    }
}

public static class GraphConicIntegration
{
    public static ConicFeatureOverlay CreateOverlay(string sourceId, ConicRecognitionResult recognition)
    {
        var center = recognition.Center;
        var markers = new List<GraphFeatureMarker>();
        if (center is { } point) markers.Add(new GraphFeatureMarker($"center:{sourceId}", point, "center", sourceId, recognition.Provenance, true));
        var axes = recognition.Axes ?? [];
        if (axes.Count > 0)
            markers.AddRange(axes.SelectMany((axis, index) => new[] { new GraphFeatureMarker($"vertex:{sourceId}:{index}:a", axis.Start, "vertex", sourceId, recognition.Provenance, true), new GraphFeatureMarker($"vertex:{sourceId}:{index}:b", axis.End, "vertex", sourceId, recognition.Provenance, true) }));
        var foci = new List<GraphCoordinate>();
        var directrices = new List<GraphLineFeature>();
        var asymptotes = new List<GraphLineFeature>();
        double? eccentricity = recognition.Kind == ConicKind.Parabola ? 1 : null;
        if (recognition.Kind is ConicKind.Ellipse or ConicKind.Hyperbola && center is { } ellipseCenter && axes.Count >= 2)
        {
            var lengths = axes.Select(axis => Math.Sqrt(Math.Pow(axis.End.X - axis.Start.X, 2) + Math.Pow(axis.End.Y - axis.Start.Y, 2)) / 2).ToArray();
            var majorIndex = lengths[0] >= lengths[1] ? 0 : 1;
            var major = lengths[majorIndex];
            var minor = lengths[1 - majorIndex];
            var focalDistance = recognition.Kind == ConicKind.Ellipse
                ? Math.Sqrt(Math.Max(0, major * major - minor * minor))
                : Math.Sqrt(Math.Max(0, major * major + minor * minor));
            if (major > 1e-12 && double.IsFinite(focalDistance))
            {
                eccentricity = focalDistance / major;
                var axis = axes[majorIndex];
                var direction = new GraphCoordinate((axis.End.X - axis.Start.X) / (2 * major), (axis.End.Y - axis.Start.Y) / (2 * major));
                foci.Add(new(ellipseCenter.X - direction.X * focalDistance, ellipseCenter.Y - direction.Y * focalDistance));
                foci.Add(new(ellipseCenter.X + direction.X * focalDistance, ellipseCenter.Y + direction.Y * focalDistance));
                markers.AddRange(foci.Select((focus, index) => new GraphFeatureMarker($"focus:{sourceId}:{index}", focus, "focus", sourceId, recognition.Provenance, true)));
                if (focalDistance > 1e-12)
                {
                    var directrixDistance = major * major / focalDistance;
                    var lineDirection = new GraphCoordinate(-direction.Y, direction.X);
                    directrices.Add(new(new(ellipseCenter.X - direction.X * directrixDistance, ellipseCenter.Y - direction.Y * directrixDistance), lineDirection, "directrix", $"{recognition.Provenance}:directrix:negative"));
                    directrices.Add(new(new(ellipseCenter.X + direction.X * directrixDistance, ellipseCenter.Y + direction.Y * directrixDistance), lineDirection, "directrix", $"{recognition.Provenance}:directrix:positive"));
                    if (recognition.Kind == ConicKind.Hyperbola)
                    {
                        var ratio = minor / major;
                        asymptotes.Add(new(ellipseCenter, new(direction.X + lineDirection.X * ratio, direction.Y + lineDirection.Y * ratio), "asymptote", $"{recognition.Provenance}:asymptote:positive"));
                        asymptotes.Add(new(ellipseCenter, new(direction.X - lineDirection.X * ratio, direction.Y - lineDirection.Y * ratio), "asymptote", $"{recognition.Provenance}:asymptote:negative"));
                    }
                }
            }
        }
        return new(sourceId, markers, axes, foci, directrices, eccentricity, asymptotes);
    }
    public static ConicFeatureOverlay CreateOverlay(ConicPlotObject conic)
    {
        var centerX = conic.Parameters.TryGetValue("centerX", out var x) ? x : 0; var centerY = conic.Parameters.TryGetValue("centerY", out var y) ? y : 0;
        var radius = conic.Parameters.TryGetValue("radius", out var r) ? Math.Abs(r) : 1; var axes = new[] { new GraphSegment(new(centerX - radius, centerY), new(centerX + radius, centerY)), new GraphSegment(new(centerX, centerY - radius), new(centerX, centerY + radius)) };
        return new(conic.Id, [new($"center:{conic.Id}", new(centerX, centerY), "center", conic.Id, $"conic-center:{conic.Id}", true)], axes);
    }
}


public sealed record GraphModelComparisonState(string Id, ModelComparison Value);
public sealed record GraphAdvancedWorkspaceState(IReadOnlyList<GraphPathObject> Paths, IReadOnlyList<ImplicitRelationPlotObject> Relations, IReadOnlyList<GraphParameterDefinition> Parameters, IReadOnlyList<GraphDataset>? Datasets = null, IReadOnlyList<RegressionOverlay>? Models = null, IReadOnlyList<GraphFeatureMarker>? Markers = null, IReadOnlyList<FitBandOverlay>? FitBands = null, IReadOnlyList<GraphModelComparisonState>? Comparisons = null, IReadOnlyList<GraphRegion>? Regions = null, IReadOnlyList<GraphDataLayer>? DataLayers = null, IReadOnlyList<ConicFeatureOverlay>? ConicOverlays = null);

public static class PolarSemantics
{
    public static (double Radius, double Angle) Normalize(double radius, double angle)
    {
        if (!double.IsFinite(radius) || !double.IsFinite(angle)) throw new ArgumentException("Polar coordinates must be finite.");
        if (radius < 0) { radius = -radius; angle += Math.PI; }
        angle %= Math.PI * 2; if (angle < 0) angle += Math.PI * 2; return (radius, angle);
    }
    public static bool IsPeriodic(double period, double tolerance = 1e-10) => double.IsFinite(period) && period > tolerance;
}
