using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.Linq;
using System.Text.RegularExpressions;
using VoltaMathEngine.Application;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Graphing;

/// <summary>A region as filled polygons plus its boundary segments; <see cref="BoundaryIncluded"/> is false when every comparison is strict.</summary>
public sealed record RegionTrace(IReadOnlyList<IReadOnlyList<GraphCoordinate>> Polygons, IReadOnlyList<GraphSegment> Boundary, bool Strict);

public sealed class RegionRenderer
{
    private readonly RegionInspector _inspector;
    public RegionRenderer(IMathApplicationService application) => _inspector = new(application);
    /// <summary>Fast path: the region compiled once and traced against its true boundary. Null when the condition cannot be compiled.</summary>
    public RegionTrace? Trace(GraphRegion region, int resolution, CancellationToken cancellationToken = default)
    {
        region.Validate();
        if (resolution < 2) throw new ArgumentOutOfRangeException(nameof(resolution));
        if (RegionField.TryCreate(region) is not { } field) return null;
        var (polygons, boundary) = field.Trace(region, resolution, cancellationToken);
        return new(polygons, boundary, field.IsStrict);
    }
    public IReadOnlyList<GraphCoordinate> Render(GraphRegion region, int resolution = 32, CancellationToken cancellationToken = default)
    {
        if (resolution < 2) throw new ArgumentOutOfRangeException(nameof(resolution)); var points = new List<GraphCoordinate>();
        for (var x = 0; x < resolution; x++) for (var y = 0; y < resolution; y++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var coordinate = new GraphCoordinate(GraphValue(region.XDomain, x, resolution), GraphValue(region.YDomain, y, resolution));
            var result = _inspector.Inspect(region, coordinate, region.Context); if (result.Membership is RegionMembership.Inside or RegionMembership.IncludedBoundary) points.Add(coordinate);
        }
        return points;
    }
    public IReadOnlyList<IReadOnlyList<GraphCoordinate>> RenderCells(GraphRegion region, int resolution = 32, CancellationToken cancellationToken = default)
    {
        region.Validate();
        if (resolution < 2) throw new ArgumentOutOfRangeException(nameof(resolution));
        var cells = new List<IReadOnlyList<GraphCoordinate>>();
        for (var x = 0; x < resolution - 1; x++) for (var y = 0; y < resolution - 1; y++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var minimumX = GraphValue(region.XDomain, x, resolution);
            var maximumX = GraphValue(region.XDomain, x + 1, resolution);
            var minimumY = GraphValue(region.YDomain, y, resolution);
            var maximumY = GraphValue(region.YDomain, y + 1, resolution);
            var center = new GraphCoordinate((minimumX + maximumX) / 2, (minimumY + maximumY) / 2);
            var membership = _inspector.Inspect(region, center, region.Context).Membership;
            if (membership is RegionMembership.Inside or RegionMembership.IncludedBoundary)
                cells.Add([new(minimumX, minimumY), new(maximumX, minimumY), new(maximumX, maximumY), new(minimumX, maximumY)]);
        }
        return cells;
    }
    private static double GraphValue(GraphDomainInterval domain, int index, int count) => domain.Minimum + (domain.Maximum - domain.Minimum) * index / (count - 1);
}

public sealed class GraphTraceCatalog
{
    private readonly List<GraphTraceTarget> _targets = [];
    private int _cycleIndex;
    public void Register(GraphTraceTarget target) { _targets.RemoveAll(item => item.ObjectId == target.ObjectId); _targets.Add(target); }
    public GraphTraceResult Cycle(GraphScreenPoint screenPoint, GraphProjection projection, double threshold = double.PositiveInfinity)
    {
        var candidates = _targets.Where(target => target.IsVisible)
            .SelectMany(target =>
            {
                var nearby = target.Points.Select((point, index) => (target, point, index, distance: Distance(projection.ToScreen(point), screenPoint)))
                    .Where(item => item.distance <= threshold).OrderBy(item => item.distance).ThenBy(item => item.index).ToArray();
                if (nearby.Length == 0) return [];
                var nearestDistance = nearby[0].distance;
                return nearby.Where(item => item.distance <= nearestDistance + 1e-6).ToArray();
            })
            .OrderBy(item => item.distance).ThenBy(item => item.target.ObjectId, StringComparer.Ordinal).ThenBy(item => item.index).ToArray();
        if (candidates.Length == 0) throw new InvalidOperationException("No trace candidates are registered."); var candidate = candidates[_cycleIndex++ % candidates.Length];
        var parameter = candidate.target.Parameters is { } parameters && candidate.index < parameters.Count ? (double?)parameters[candidate.index] : null;
        var pointIdentity = candidate.target.PointIdentities is { } identities && candidate.index < identities.Count ? identities[candidate.index] : null;
        var sourceValue = candidate.target.SourceValues is { } sourceValues && candidate.index < sourceValues.Count ? sourceValues[candidate.index] : null;
        return new(candidate.target.ObjectId, candidate.point, parameter, candidate.target.Source, $"trace:{candidate.target.ObjectId}:{candidate.target.ExpressionVersion ?? "current"}:{parameter?.ToString("G17", System.Globalization.CultureInfo.InvariantCulture) ?? "none"}", pointIdentity, sourceValue);
    }
    public void Invalidate(string objectId) => _targets.RemoveAll(target => target.ObjectId == objectId);
    private static double Distance(GraphScreenPoint left, GraphScreenPoint right) => Math.Sqrt(Math.Pow(left.X - right.X, 2) + Math.Pow(left.Y - right.Y, 2));
}

public sealed class GraphCalculusAnalyzer
{
    public double Derivative(GraphPolyline polyline, int index) => index <= 0 || index >= polyline.Points.Count - 1 ? throw new ArgumentOutOfRangeException(nameof(index)) : (polyline.Points[index + 1].Y - polyline.Points[index - 1].Y) / (polyline.Points[index + 1].X - polyline.Points[index - 1].X);
    public GraphSegment Tangent(GraphPolyline polyline, int index) { var point = polyline.Points[index]; return new GraphAnalysisService().Tangent(point, Derivative(polyline, index)); }
    public GraphSegment Normal(GraphPolyline polyline, int index) { var point = polyline.Points[index]; return new GraphAnalysisService().Normal(point, Derivative(polyline, index)); }
}

public sealed class GraphPlotCollection
{
    private readonly ObservableCollection<CartesianPlotObject> _plots = [];
    private readonly Dictionary<string, IReadOnlySet<string>> _dependencies = new(StringComparer.Ordinal);
    public ReadOnlyObservableCollection<CartesianPlotObject> Plots { get; }
    public GraphPlotCollection() => Plots = new(_plots);
    public void Add(CartesianPlotObject plot, IEnumerable<string>? dependencies = null) { plot.Validate(); if (_plots.Any(item => item.Id == plot.Id)) throw new InvalidOperationException("Plot identity already exists."); _plots.Add(plot); _dependencies[plot.Id] = (dependencies ?? []).ToHashSet(StringComparer.OrdinalIgnoreCase); }
    public bool Remove(string id) { var removed = _plots.Remove(_plots.FirstOrDefault(plot => plot.Id == id)!); _dependencies.Remove(id); return removed; }
    public bool SetVisibility(string id, bool isVisible) => Update(id, plot => plot with { Presentation = (plot.Presentation ?? new()) with { IsVisible = isVisible } });
    public bool SetPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        return Update(id, plot => plot with { Presentation = presentation });
    }
    public bool Move(string id, int destinationIndex)
    {
        var currentIndex = _plots.IndexOf(_plots.FirstOrDefault(plot => plot.Id == id)!); if (currentIndex < 0) return false;
        destinationIndex = Math.Clamp(destinationIndex, 0, _plots.Count - 1); if (currentIndex == destinationIndex) return true; var plot = _plots[currentIndex]; _plots.RemoveAt(currentIndex); _plots.Insert(destinationIndex, plot); return true;
    }
    private bool Update(string id, Func<CartesianPlotObject, CartesianPlotObject> update)
    {
        var index = _plots.IndexOf(_plots.FirstOrDefault(plot => plot.Id == id)!); if (index < 0) return false; var updated = update(_plots[index]).Validate(); _plots[index] = updated; return true;
    }
    public void Clear() { _plots.Clear(); _dependencies.Clear(); }
    public bool SetDependencies(string id, IEnumerable<string> dependencies)
    {
        if (!_dependencies.ContainsKey(id) || dependencies is null) return false;
        _dependencies[id] = dependencies.ToHashSet(StringComparer.OrdinalIgnoreCase);
        return true;
    }
    public IReadOnlyList<CartesianPlotObject> AffectedBy(string dependency) => _plots.Where(plot => _dependencies.TryGetValue(plot.Id, out var dependencies) && dependencies.Contains(dependency)).ToArray();
    public IReadOnlyList<CartesianPlotObject> CreateFamily(string source, string parameter, IEnumerable<double> values, GraphPresentationMetadata? presentation = null)
    {
        if (string.IsNullOrWhiteSpace(source) || string.IsNullOrWhiteSpace(parameter)) throw new ArgumentException("A family requires a source and parameter.");
        if (!char.IsLetter(parameter[0]) || parameter.Any(static character => !char.IsLetterOrDigit(character) && character != '_')) throw new ArgumentException("A family parameter must be a valid identifier.", nameof(parameter));
        if (new[] { "x", "y", "t", "theta", "pi", "e" }.Contains(parameter, StringComparer.OrdinalIgnoreCase)) throw new ArgumentException("A family parameter cannot be a protected mathematical symbol.", nameof(parameter));
        var parameterValues = (values ?? throw new ArgumentNullException(nameof(values))).ToArray();
        if (parameterValues.Length == 0 || parameterValues.Any(value => !double.IsFinite(value))) throw new ArgumentException("A family requires at least one finite parameter value.", nameof(values));
        var familyId = $"family:{parameter}:{Guid.NewGuid():N}";
        var family = parameterValues.Select((value, index) => new CartesianPlotObject($"{familyId}:{index}", source, Presentation: presentation, FamilyBinding: new(familyId, parameter, value))).ToArray(); foreach (var plot in family) Add(plot, [parameter]); return family;
    }
    public string ResolveSource(CartesianPlotObject plot)
    {
        plot.Validate();
        if (plot.FamilyBinding is not { } binding) return plot.Source;
        var value = binding.Value.ToString("G17", System.Globalization.CultureInfo.InvariantCulture);
        return Regex.Replace(plot.Source, $"\\b{Regex.Escape(binding.ParameterName)}\\b", value, RegexOptions.CultureInvariant);
    }
    public GraphWorkspaceState Capture(GraphViewport viewport, GraphInteractionMode mode = GraphInteractionMode.Neutral) => new(viewport, _plots.ToArray(), mode);
}
