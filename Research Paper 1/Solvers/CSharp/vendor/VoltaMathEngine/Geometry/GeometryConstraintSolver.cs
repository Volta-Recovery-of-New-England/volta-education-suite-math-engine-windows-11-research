namespace VoltaMathEngine.Geometry;

public enum GeometryConstraintSolveStatus { Determined, Underdetermined, Inconsistent, MultipleSolutions }
public sealed record GeometryConstraintSystem(IReadOnlyList<GeometryConstraint> Constraints, IReadOnlyDictionary<string, GeometryCoordinate> KnownPoints)
{
    public GeometryConstraintSystem Validate()
    {
        if (Constraints is null || KnownPoints is null) throw new ArgumentException("A constraint system requires constraints and point state.");
        foreach (var constraint in Constraints) constraint.Validate();
        foreach (var point in KnownPoints.Values) point.Validate();
        return this;
    }
}
public sealed record GeometryConstraintSolveResult(GeometryConstraintSolveStatus Status, IReadOnlyDictionary<string, GeometryCoordinate> Points, IReadOnlyList<GeometryConstraintResult> Results, IReadOnlyList<GeometryDiagnostic> Diagnostics, string Provenance, IReadOnlyList<IReadOnlyDictionary<string, GeometryCoordinate>>? Alternatives = null)
{
    public bool IsSuccess => Status == GeometryConstraintSolveStatus.Determined;
}

public sealed class GeometryConstraintSolver
{
    private readonly GeometryConstraintService _service = new GeometryConstraintService();
    public GeometryConstraintSolveResult SolveCircleIntersection(string pointId, GeometryCircle first, GeometryCircle second, int? branch = null, double tolerance = 1e-12)
    {
        if (string.IsNullOrWhiteSpace(pointId)) throw new ArgumentException("A branch solution requires a point identity.", nameof(pointId)); first.Validate(); second.Validate();
        var intersection = new GeometryIntersectionService().CircleCircle(first, second, tolerance); if (!intersection.IsSuccess || intersection.Value is null) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Inconsistent, new Dictionary<string, GeometryCoordinate>(), Array.Empty<GeometryConstraintResult>(), new[] { new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "circle-intersection-failed", "The circle intersection could not be resolved.") }, "constraint-solver:circle-intersection-failure");
        if (intersection.Value.Kind is GeometryIntersectionKind.None or GeometryIntersectionKind.Disjoint or GeometryIntersectionKind.Contained) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Inconsistent, new Dictionary<string, GeometryCoordinate>(), Array.Empty<GeometryConstraintResult>(), Array.Empty<GeometryDiagnostic>(), "constraint-solver:no-real-branch");
        var alternatives = intersection.Value.Points.Select(point => (IReadOnlyDictionary<string, GeometryCoordinate>)new Dictionary<string, GeometryCoordinate> { [pointId] = point.Coordinate }).ToArray();
        if (intersection.Value.Kind == GeometryIntersectionKind.TwoPoints && branch is null) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.MultipleSolutions, alternatives[0], Array.Empty<GeometryConstraintResult>(), new[] { new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "branch-selection-required", "Two valid geometric branches exist; select a branch explicitly.", new[] { pointId }) }, "constraint-solver:circle-intersection-multiple", alternatives);
        if (branch is { } selected && (selected < 0 || selected >= alternatives.Length)) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Inconsistent, new Dictionary<string, GeometryCoordinate>(), Array.Empty<GeometryConstraintResult>(), new[] { new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "branch-out-of-range", "The requested geometric branch does not exist.", new[] { pointId }) }, "constraint-solver:branch-invalid", alternatives);
        var index = branch ?? 0; return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Determined, alternatives[index], Array.Empty<GeometryConstraintResult>(), Array.Empty<GeometryDiagnostic>(), "constraint-solver:circle-intersection-selected", alternatives);
    }    public GeometryConstraintSolveResult Solve(GeometryConstraintSystem system, double tolerance = 1e-9)
    {
        system.Validate(); var results = new List<GeometryConstraintResult>(); var diagnostics = new List<GeometryDiagnostic>(); var points = new Dictionary<string, GeometryCoordinate>(system.KnownPoints, StringComparer.Ordinal);
        foreach (var constraint in system.Constraints)
        {
            var result = _service.Evaluate(constraint, points, tolerance); results.Add(result);
            if (result.Resolution == GeometryConstraintResolution.Unavailable) diagnostics.Add(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "constraint-operand-missing", "A constraint operand is not available.", constraint.OperandIds));
        }
        if (results.Any(result => result.Resolution == GeometryConstraintResolution.Violated)) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Inconsistent, points, results, diagnostics, "constraint-solver:residual-contradiction");
        if (results.Any(result => result.Resolution == GeometryConstraintResolution.Underdetermined || result.Resolution == GeometryConstraintResolution.Unavailable)) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Underdetermined, points, results, diagnostics, "constraint-solver:insufficient-equations");
        if (system.Constraints.Count == 0) return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Underdetermined, points, results, diagnostics, "constraint-solver:no-constraints");
        return new GeometryConstraintSolveResult(GeometryConstraintSolveStatus.Determined, points, results, diagnostics, "constraint-solver:validated-residuals");
    }
}