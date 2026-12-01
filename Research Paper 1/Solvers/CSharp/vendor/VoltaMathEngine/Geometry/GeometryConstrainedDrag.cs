namespace VoltaMathEngine.Geometry;

public enum GeometryDragResolution { Applied, Rejected, RequiresBranch, Unavailable }
public sealed record GeometryDragResult(GeometryDragResolution Resolution, IReadOnlyDictionary<string, GeometryCoordinate> Points, GeometryConstraintSolveResult? Solve, IReadOnlyList<GeometryDiagnostic> Diagnostics, string Provenance)
{
    public bool Applied => Resolution == GeometryDragResolution.Applied;
}

public sealed class GeometryConstrainedDragService
{
    private readonly GeometryConstraintSolver _solver = new GeometryConstraintSolver();
    public GeometryDragResult TryMove(string pointId, GeometryCoordinate requestedCoordinate, GeometryConstraintSystem currentSystem, int? branch = null, double tolerance = 1e-9)
    {
        if (string.IsNullOrWhiteSpace(pointId) || currentSystem is null) throw new ArgumentException("A constrained drag requires a point identity and constraint system.");
        requestedCoordinate.Validate(); currentSystem.Validate();
        if (!currentSystem.KnownPoints.ContainsKey(pointId)) return new GeometryDragResult(GeometryDragResolution.Unavailable, currentSystem.KnownPoints, null, new[] { new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "drag-point-missing", "The requested drag point is not present.", new[] { pointId }) }, "constrained-drag:missing-point");
        var requested = new Dictionary<string, GeometryCoordinate>(currentSystem.KnownPoints, StringComparer.Ordinal) { [pointId] = requestedCoordinate };
        var solved = _solver.Solve(new GeometryConstraintSystem(currentSystem.Constraints, requested), tolerance);
        if (solved.Status == GeometryConstraintSolveStatus.Determined) return new GeometryDragResult(GeometryDragResolution.Applied, solved.Points, solved, Array.Empty<GeometryDiagnostic>(), "constrained-drag:applied");
        if (solved.Status == GeometryConstraintSolveStatus.MultipleSolutions && branch is { } selected)
        {
            if (selected < 0 || solved.Alternatives is null || selected >= solved.Alternatives.Count) return new GeometryDragResult(GeometryDragResolution.RequiresBranch, requested, solved, new[] { new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "drag-branch-invalid", "The selected drag branch is unavailable.", new[] { pointId }) }, "constrained-drag:branch-invalid");
            return new GeometryDragResult(GeometryDragResolution.Applied, solved.Alternatives[selected], solved, Array.Empty<GeometryDiagnostic>(), "constrained-drag:branch-applied");
        }
        if (solved.Status == GeometryConstraintSolveStatus.MultipleSolutions) return new GeometryDragResult(GeometryDragResolution.RequiresBranch, requested, solved, solved.Diagnostics, "constrained-drag:branch-required");
        if (solved.Status == GeometryConstraintSolveStatus.Inconsistent) return new GeometryDragResult(GeometryDragResolution.Rejected, currentSystem.KnownPoints, solved, new[] { new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "drag-constraint-violation", "The requested drag would violate a geometry constraint.", new[] { pointId }) }, "constrained-drag:rejected");
        return new GeometryDragResult(GeometryDragResolution.Unavailable, currentSystem.KnownPoints, solved, solved.Diagnostics, "constrained-drag:underdetermined");
    }
}