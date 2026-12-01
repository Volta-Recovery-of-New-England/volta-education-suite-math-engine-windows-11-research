using System;
using System.Linq;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed record Graph3DModelSurfaceLink(string Id, string ModelId, string DatasetId, string Expression, IReadOnlyDictionary<string, double> Parameters, Graph3DBoxDomain Domain, IReadOnlySet<string> Dependencies, string Provenance, long SourceRevision)
{
    public Graph3DModelSurfaceLink Validate()
    {
        Domain.Validate();
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ModelId) || string.IsNullOrWhiteSpace(DatasetId) || string.IsNullOrWhiteSpace(Expression) || Parameters is null || Parameters.Any(item => string.IsNullOrWhiteSpace(item.Key) || !double.IsFinite(item.Value)) || Dependencies is null || !Dependencies.Contains(DatasetId) || SourceRevision < 0) throw new ArgumentException("A 3D model surface link must retain model, dataset, domain, and dependency identity.");
        return this;
    }
}

public sealed class Graph3DModelSurfaceLinkService
{
    public Graph3DModelSurfaceLink Create(GraphRegressionModelContract model, GraphDataset dataset, Graph3DBoxDomain domain, string? linkId = null)
    {
        ArgumentNullException.ThrowIfNull(model); ArgumentNullException.ThrowIfNull(dataset); model.Validate(dataset); domain.Validate();
        return new Graph3DModelSurfaceLink(linkId ?? $"model-surface:{model.ModelId}", model.ModelId, dataset.Id, model.Equation, model.Parameters, domain, new HashSet<string>([dataset.Id, $"model:{model.ModelId}"], StringComparer.Ordinal), $"regression-model:{model.DatasetId}:{model.ModelId}:{model.SourceRevision ?? "current"}", ParseRevision(model.SourceRevision)).Validate();
    }
    public Graph3DExplicitSurface ToExplicitSurface(Graph3DModelSurfaceLink link)
    {
        ArgumentNullException.ThrowIfNull(link);
        link.Validate();
        var expression = link.Expression;
        if (link.Parameters.Count > 0)
        {
            var parsed = new MathExpressionParser().Parse(link.Expression);
            if (parsed.IsSuccess && parsed.Expression is not null)
            {
                var parameters = link.Parameters.Select(parameter => new KeyValuePair<string, ExpressionNode>(parameter.Key, new NumericValueExpression(NumericValue.Approximate(parameter.Value)))).ToArray();
                var substituted = SubstitutionService.Apply(parsed.Expression, parameters, SubstitutionMode.Simultaneous);
                if (substituted.IsSuccess && substituted.Expression is not null)
                    expression = ExpressionSourceSerializer.Serialize(substituted.Expression);
            }
        }
        return new Graph3DExplicitSurface(link.Id, expression, new Graph3DRectangularDomain(link.Domain.X, link.Domain.Y), new EvaluationContext(EvaluationIntent.Approximate), Dependencies: link.Dependencies, Revision: link.SourceRevision).Validate();
    }
    private static long ParseRevision(string? revision) => long.TryParse(revision, out var value) && value >= 0 ? value : 0;
}

public sealed record Graph3DModelSurfaceComparison(string Id, string DatasetId, IReadOnlyList<Graph3DModelSurfaceLink> Models, IReadOnlySet<string> VisibleModelIds)
{
    public Graph3DModelSurfaceComparison Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(DatasetId) || Models is null || Models.Count == 0 || Models.Any(model => !string.Equals(model.DatasetId, DatasetId, StringComparison.Ordinal)) || Models.Select(model => model.ModelId).Distinct(StringComparer.Ordinal).Count() != Models.Count || VisibleModelIds is null || VisibleModelIds.Any(modelId => !Models.Any(model => model.ModelId == modelId))) throw new ArgumentException("A model-surface comparison requires distinct linked models from one dataset.");
        foreach (var model in Models) model.Validate(); return this;
    }
}
public sealed class Graph3DModelSurfaceComparisonService
{
    public Graph3DModelSurfaceComparison SetVisible(Graph3DModelSurfaceComparison comparison, string modelId, bool isVisible)
    {
        ArgumentNullException.ThrowIfNull(comparison); comparison.Validate(); if (string.IsNullOrWhiteSpace(modelId) || !comparison.Models.Any(model => string.Equals(model.ModelId, modelId, StringComparison.Ordinal))) throw new KeyNotFoundException($"Model '{modelId}' is not part of the comparison.");
        var visible = comparison.VisibleModelIds.ToHashSet(StringComparer.Ordinal); if (isVisible) visible.Add(modelId); else visible.Remove(modelId); return comparison with { VisibleModelIds = visible };
    }
    public Graph3DModelSurfaceComparison Toggle(Graph3DModelSurfaceComparison comparison, string modelId)
    {
        ArgumentNullException.ThrowIfNull(comparison); comparison.Validate(); return SetVisible(comparison, modelId, !comparison.VisibleModelIds.Contains(modelId));
    }
}

public sealed record Graph3DResidualOverlay(string Id, string ModelId, string DatasetId, double DisplayScale = 1, bool IsVisible = true, IReadOnlySet<string>? Dependencies = null, long Revision = 0)
{
    public Graph3DResidualOverlay Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ModelId) || string.IsNullOrWhiteSpace(DatasetId) || !double.IsFinite(DisplayScale) || DisplayScale <= 0 || Dependencies is null || !Dependencies.Contains(ModelId) || !Dependencies.Contains(DatasetId) || Revision < 0) throw new ArgumentException("A residual overlay must preserve model, dataset, scale, and dependency identity."); return this;
    }
}

public sealed record Graph3DFitSliceLink(string Id, string ModelId, string DatasetId, string Linked2DObjectId, Graph3DSliceAxis Axis, Graph3DMathematicalBound Value, string Expression, IReadOnlySet<string> Dependencies, long SourceRevision, Graph3DBoxDomain? Domain = null)
{
    public Graph3DFitSliceLink Validate()
    {
        Value.Validate(); Domain?.Validate(); if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ModelId) || string.IsNullOrWhiteSpace(DatasetId) || string.IsNullOrWhiteSpace(Linked2DObjectId) || !Enum.IsDefined(Axis) || string.IsNullOrWhiteSpace(Expression) || Dependencies is null || !Dependencies.Contains(ModelId) || !Dependencies.Contains(DatasetId) || SourceRevision < 0) throw new ArgumentException("A fit slice link must preserve model, dataset, slice, and linked 2D identity."); return this;
    }
}
public sealed class Graph3DFitSliceBridge
{
    public Graph3DFitSliceLink Create(Graph3DModelSurfaceLink model, Graph3DSliceAxis axis, Graph3DMathematicalBound value, string linked2DObjectId)
    {
        ArgumentNullException.ThrowIfNull(model); model.Validate(); var dependencies = new HashSet<string>(model.Dependencies, StringComparer.Ordinal); dependencies.Add(model.ModelId); return new Graph3DFitSliceLink($"fit-slice:{model.ModelId}:{axis}", model.ModelId, model.DatasetId, linked2DObjectId, axis, value, model.Expression, dependencies, model.SourceRevision, model.Domain).Validate();
    }
    public Graph3DFitSliceLink Update(Graph3DFitSliceLink link, Graph3DSliceAxis axis, Graph3DMathematicalBound value)
    {
        ArgumentNullException.ThrowIfNull(link); link.Validate(); value.Validate(); return (link with { Id = $"fit-slice:{link.ModelId}:{axis}", Axis = axis, Value = value }).Validate();
    }
}

public sealed record Graph3DFitSliceExportResult(bool IsSupported, ImplicitRelationPlotObject? Relation, string SourceObjectId, Graph3DSliceAxis Axis, Graph3DMathematicalBound Value, string Provenance, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DFitSliceExportService
{
    public Graph3DFitSliceExportResult Export(Graph3DFitSliceLink link)
    {
        ArgumentNullException.ThrowIfNull(link); link.Validate();
        if (link.Domain is null) return new(false, null, link.Id, link.Axis, link.Value, $"unsupported-fit-slice:{link.Id}", [new(GraphDiagnosticKind.UnsupportedValue, "graph3d.fit-slice-domain-missing", "The fit slice cannot be exported without a mathematical source domain.")]);
        var domain = link.Domain;
        string? boundExpression = link.Axis switch
        {
            Graph3DSliceAxis.Z => link.Expression,
            Graph3DSliceAxis.X => Bind(link.Expression, "x", link.Value.Source),
            Graph3DSliceAxis.Y => Bind(link.Expression, "y", link.Value.Source),
            _ => null
        };
        if (boundExpression is null) return new(false, null, link.Id, link.Axis, link.Value, $"unsupported-fit-slice:{link.Id}", [new(GraphDiagnosticKind.UnsupportedValue, "graph3d.fit-slice-expression-unsupported", "The fit-slice expression could not be safely bound to its selected coordinate." )]);
        var (expression, x, y) = link.Axis switch
        {
            Graph3DSliceAxis.Z => ($"({boundExpression})-({link.Value.Source})=0", domain.X, domain.Y),
            Graph3DSliceAxis.X => ($"y-({boundExpression})=0", domain.Y, domain.Z),
            Graph3DSliceAxis.Y => ($"y-({boundExpression})=0", domain.X, domain.Z),
            _ => throw new ArgumentOutOfRangeException(nameof(link))
        };
        var relation = new ImplicitRelationPlotObject($"{link.Id}:2d", expression, new GraphDomainInterval(x.Minimum.ApproximateValue, x.Maximum.ApproximateValue, x.IncludeMinimum, x.IncludeMaximum), new GraphDomainInterval(y.Minimum.ApproximateValue, y.Maximum.ApproximateValue, y.IncludeMinimum, y.IncludeMaximum));
        return new(true, relation, link.Id, link.Axis, link.Value, $"3d-fit-slice-to-2d:{link.Id}:{link.Axis}:{link.Value.Source}", []);

        static string? Bind(string source, string variable, string value)
        {
            var parser = new MathExpressionParser(); var expression = parser.Parse(source); var replacement = parser.Parse(value);
            if (!expression.IsSuccess || expression.Expression is null || !replacement.IsSuccess || replacement.Expression is null) return null;
            var result = SubstitutionService.Apply(expression.Expression, new[] { new KeyValuePair<string, ExpressionNode>(variable, replacement.Expression) });
            return result.Expression is null ? null : ExpressionSourceSerializer.Serialize(result.Expression);
        }
    }
}
