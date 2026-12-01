using System;
using System.Globalization;
using System.Linq;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public GeometryOperationResult AddEllipseFromPoints(string centerId, string majorPointId, string minorPointId)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !Workspace.TryGetFreePoint(majorPointId, out var majorPoint) || !Workspace.TryGetFreePoint(minorPointId, out var minorPoint)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "ellipse-point-missing", "An ellipse construction requires an available center and two axis points.", new[] { centerId, majorPointId, minorPointId }));
        var majorVector = new GeometryVector(majorPoint.X - center.X, majorPoint.Y - center.Y);
        var minorVector = new GeometryVector(minorPoint.X - center.X, minorPoint.Y - center.Y);
        var majorLength = majorVector.Length;
        var minorLength = minorVector.Length;
        if (majorLength <= double.Epsilon || minorLength <= double.Epsilon || Math.Abs(GeometryVector.Cross(majorVector, minorVector)) <= 1e-12) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "ellipse-axis-invalid", "An ellipse requires two nonzero, non-collinear axis vectors.", new[] { centerId, majorPointId, minorPointId }));
        var semiMajor = Math.Max(majorLength, minorLength);
        var semiMinor = Math.Min(majorLength, minorLength);
        var axis = majorLength >= minorLength ? majorVector : minorVector;
        var rotation = Math.Atan2(axis.Y, axis.X);
        var ellipse = new GeometryEllipse(NextConstructionId("E"), new GeometryPoint(centerId, center), semiMajor, semiMinor, rotation).Validate();
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["a"] = ellipse.SemiMajorAxis.ToString("G17", CultureInfo.InvariantCulture), ["b"] = ellipse.SemiMinorAxis.ToString("G17", CultureInfo.InvariantCulture), ["rotation"] = ellipse.RotationRadians.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(ellipse.Id), GeometryObjectKind.Conic, GeometryFreedom.Derived, new[] { centerId, majorPointId, minorPointId }, new GeometryDefinition($"ellipse({centerId},{majorPointId},{minorPointId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("ellipse-tool", null); }
        return result;
    }

    public GeometryOperationResult AddParabolaFromFocusAndDirectrix(string focusId, string directrixId)
    {
        if (!Workspace.TryGetFreePoint(focusId, out var focus) || !TryReadLine(directrixId, out var directrix)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "parabola-input-missing", "A parabola requires an available focus point and directrix line.", new[] { focusId, directrixId }));
        var parabola = new GeometryParabola(NextConstructionId("P"), new GeometryPoint(focusId, focus), directrix).Validate();
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["fx"] = focus.X.ToString("G17", CultureInfo.InvariantCulture), ["fy"] = focus.Y.ToString("G17", CultureInfo.InvariantCulture), ["a"] = directrix.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = directrix.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = directrix.C.ToString("G17", CultureInfo.InvariantCulture), ["rotation"] = parabola.RotationRadians.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(parabola.Id), GeometryObjectKind.Conic, GeometryFreedom.Derived, new[] { focusId, directrixId }, new GeometryDefinition($"parabola({focusId},{directrixId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("parabola-tool", null); }
        return result;
    }

    public GeometryOperationResult AddHyperbolaFromPoints(string centerId, string transversePointId, string conjugatePointId)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !Workspace.TryGetFreePoint(transversePointId, out var transverse) || !Workspace.TryGetFreePoint(conjugatePointId, out var conjugate)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "hyperbola-point-missing", "A hyperbola requires an available center and two axis points.", new[] { centerId, transversePointId, conjugatePointId }));
        var transverseVector = new GeometryVector(transverse.X - center.X, transverse.Y - center.Y);
        var conjugateVector = new GeometryVector(conjugate.X - center.X, conjugate.Y - center.Y);
        var a = transverseVector.Length;
        var b = conjugateVector.Length;
        if (a <= double.Epsilon || b <= double.Epsilon || Math.Abs(GeometryVector.Cross(transverseVector, conjugateVector)) <= 1e-12) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "hyperbola-axis-invalid", "A hyperbola requires two nonzero, non-collinear axis vectors.", new[] { centerId, transversePointId, conjugatePointId }));
        var hyperbola = new GeometryHyperbola(NextConstructionId("H"), new GeometryPoint(centerId, center), a, b, Math.Atan2(transverseVector.Y, transverseVector.X)).Validate();
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["a"] = hyperbola.TransverseAxis.ToString("G17", CultureInfo.InvariantCulture), ["b"] = hyperbola.ConjugateAxis.ToString("G17", CultureInfo.InvariantCulture), ["rotation"] = hyperbola.RotationRadians.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(hyperbola.Id), GeometryObjectKind.Conic, GeometryFreedom.Derived, new[] { centerId, transversePointId, conjugatePointId }, new GeometryDefinition($"hyperbola({centerId},{transversePointId},{conjugatePointId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("hyperbola-tool", null); }
        return result;
    }

    public GeometryOperationResult AddQuadraticConic(double a, double b, double c, double d, double e, double f)
    {
        var conic = new GeometryQuadraticConic(a, b, c, d, e, f, $"quadratic({a.ToString("G17", CultureInfo.InvariantCulture)},{b.ToString("G17", CultureInfo.InvariantCulture)},{c.ToString("G17", CultureInfo.InvariantCulture)},{d.ToString("G17", CultureInfo.InvariantCulture)},{e.ToString("G17", CultureInfo.InvariantCulture)},{f.ToString("G17", CultureInfo.InvariantCulture)})").Validate();
        var classification = new GeometryConicClassifier().Classify(conic);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["a"] = a.ToString("G17", CultureInfo.InvariantCulture), ["b"] = b.ToString("G17", CultureInfo.InvariantCulture), ["c"] = c.ToString("G17", CultureInfo.InvariantCulture), ["d"] = d.ToString("G17", CultureInfo.InvariantCulture), ["e"] = e.ToString("G17", CultureInfo.InvariantCulture), ["f"] = f.ToString("G17", CultureInfo.InvariantCulture), ["classification"] = classification.Kind.ToString(), ["degenerate"] = classification.IsDegenerate.ToString() };
        if (classification.Center is { } center) { parameters["center-x"] = center.X.ToString("G17", CultureInfo.InvariantCulture); parameters["center-y"] = center.Y.ToString("G17", CultureInfo.InvariantCulture); }
        var id = NextConstructionId("Q");
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Conic, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition(conic.SourceExpression, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("quadratic-conic-tool", null); }
        return result;
    }

    public GeometryAnalyticResult<GeometryConstraintSolveResult> AddCircleIntersectionConstraint(string pointId, string firstCircleId, string secondCircleId, int? branch = null)
    {
        if (string.IsNullOrWhiteSpace(pointId) || !TryReadCircle(firstCircleId, out var first) || !TryReadCircle(secondCircleId, out var second))
            return GeometryAnalyticResult<GeometryConstraintSolveResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "circle-constraint-input-missing", "A circle intersection constraint requires two available circles and a point identity.", new[] { pointId, firstCircleId, secondCircleId }));
        var solved = new GeometryConstraintSolver().SolveCircleIntersection(pointId, first, second, branch);
        if (solved.Status != GeometryConstraintSolveStatus.Determined || !solved.Points.TryGetValue(pointId, out var coordinate))
            return GeometryAnalyticResult<GeometryConstraintSolveResult>.Success(solved);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["x"] = coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["y"] = coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
            ["branch"] = (branch ?? 0).ToString(CultureInfo.InvariantCulture),
            ["provenance"] = solved.Provenance
        };
        var construction = new GeometryConstructionObject(new GeometryIdentity(pointId), GeometryObjectKind.Point, GeometryFreedom.Derived, new[] { firstCircleId, secondCircleId }, new GeometryDefinition($"circle-intersection({firstCircleId},{secondCircleId};branch={branch ?? 0})", parameters));
        var added = AddDerivedConstruction(construction, "circle-constraint-tool");
        return added.IsSuccess ? GeometryAnalyticResult<GeometryConstraintSolveResult>.Success(solved) : GeometryAnalyticResult<GeometryConstraintSolveResult>.Failure(added.Diagnostics.ToArray());
    }
    public GeometryOperationResult AddConstraint(GeometryConstraint constraint)
    {
        try { constraint.Validate(); }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "constraint-invalid", exception.Message, constraint?.OperandIds)); }
        if (constraint.OperandIds.Any(id => !Workspace.ConstructionGraph.Objects.ContainsKey(id))) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "constraint-operand-missing", "A constraint requires available geometry operands.", constraint.OperandIds));
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["kind"] = constraint.Kind.ToString(), ["expression"] = constraint.Expression, ["operand-count"] = constraint.OperandIds.Count.ToString(CultureInfo.InvariantCulture) };
        for (var index = 0; index < constraint.OperandIds.Count; index++) parameters[$"operand-{index + 1}"] = constraint.OperandIds[index];
        var id = NextConstructionId("K");
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Constraint, GeometryFreedom.Derived, constraint.OperandIds.ToArray(), new GeometryDefinition($"constraint({constraint.Kind.ToString().ToLowerInvariant()},{string.Join(",", constraint.OperandIds)})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("constraint-tool", null); }
        return result;
    }

    public GeometryConstraintResult? EvaluateConstraint(string constraintId)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(constraintId, out var construction) || construction.Kind != GeometryObjectKind.Constraint || construction.Definition.Parameters is null || !construction.Definition.Parameters.TryGetValue("kind", out var kindText) || !Enum.TryParse<GeometryConstraintKind>(kindText, out var kind) || !construction.Definition.Parameters.TryGetValue("expression", out var expression)) return null;
        var constraint = new GeometryConstraint(constraintId, kind, construction.Dependencies.ToArray(), expression);
        var points = new Dictionary<string, GeometryCoordinate>(StringComparer.Ordinal);
        var lines = new Dictionary<string, GeometryLine>(StringComparer.Ordinal);
        var segments = new Dictionary<string, GeometrySegment>(StringComparer.Ordinal);
        var circles = new Dictionary<string, GeometryCircle>(StringComparer.Ordinal);
        foreach (var id in construction.Dependencies)
        {
            if (Workspace.TryGetFreePoint(id, out var freePoint)) points[id] = freePoint;
            else if (Workspace.ConstructionGraph.Objects.TryGetValue(id, out var source))
            {
                if (source.Definition.Parameters is not null && TryParameter(source, "x", out var x) && TryParameter(source, "y", out var y)) points[id] = GeometryCoordinate.Approximate(x, y);
                if (TryReadLine(id, out var line)) lines[id] = line;
                if (TryReadSegment(id, out var segment)) segments[id] = segment;
                if (TryReadCircle(id, out var circle)) circles[id] = circle;
            }
        }
        return new GeometryConstraintService().Evaluate(constraint, new GeometryConstraintContext(points, lines, segments, circles));
    }

    public GeometryAnalyticResult<GeometrySymmetryResult> AnalyzeSymmetry(string sourceId, string symmetryKind, string? mirrorLineId = null, GeometryCoordinate? center = null, int order = 2)
    {
        if (string.IsNullOrWhiteSpace(symmetryKind))
            return GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "symmetry-kind-missing", "A symmetry analysis requires a symmetry kind.", new[] { sourceId }));
        var normalized = symmetryKind.Trim().ToLowerInvariant();
        var service = new GeometrySymmetryService();
        try
        {
            if (TryReadPolygon(sourceId, out var polygon))
            {
                var points = polygon.Vertices;
                return normalized switch
                {
                    "reflection" when mirrorLineId is not null && TryReadLine(mirrorLineId, out var mirror) => GeometryAnalyticResult<GeometrySymmetryResult>.Success(service.ReflectionSymmetry(points, mirror)),
                    "rotational" when order >= 2 => GeometryAnalyticResult<GeometrySymmetryResult>.Success(service.RotationalSymmetry(points, center ?? GeometryConstructionService.Centroid(points).Coordinate, order)),
                    _ => GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "polygon-symmetry-unsupported", "The requested polygon symmetry analysis requires a supported kind and operands.", new[] { sourceId, mirrorLineId ?? string.Empty }))
                };
            }
            if (TryReadEllipse(sourceId, out var ellipse))
            {
                var conicCenter = center ?? ellipse.Center.Coordinate;
                return normalized switch
                {
                    "point" => GeometryAnalyticResult<GeometrySymmetryResult>.Success(new GeometrySymmetryResult(true, "point", 0, $"point-symmetry({sourceId})")),
                    "rotational" when order == 2 => GeometryAnalyticResult<GeometrySymmetryResult>.Success(new GeometrySymmetryResult(true, "rotational", 0, $"rotational-symmetry({sourceId},order=2,center={conicCenter.X:G17},{conicCenter.Y:G17})")),
                    _ => GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "ellipse-symmetry-unsupported", "The requested ellipse symmetry analysis is not supported.", new[] { sourceId }))
                };
            }
            if (TryReadHyperbola(sourceId, out var hyperbola))
            {
                var conicCenter = center ?? hyperbola.Center.Coordinate;
                return normalized switch
                {
                    "point" => GeometryAnalyticResult<GeometrySymmetryResult>.Success(new GeometrySymmetryResult(true, "point", 0, $"point-symmetry({sourceId})")),
                    "rotational" when order == 2 => GeometryAnalyticResult<GeometrySymmetryResult>.Success(new GeometrySymmetryResult(true, "rotational", 0, $"rotational-symmetry({sourceId},order=2,center={conicCenter.X:G17},{conicCenter.Y:G17})")),
                    _ => GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "hyperbola-symmetry-unsupported", "The requested hyperbola symmetry analysis is not supported.", new[] { sourceId }))
                };
            }
            if (TryReadCircle(sourceId, out var circle) && normalized is "point" or "rotational" && (normalized == "point" || order == 2))
                return GeometryAnalyticResult<GeometrySymmetryResult>.Success(new GeometrySymmetryResult(true, normalized, 0, $"{normalized}-symmetry({sourceId})"));
            return GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "symmetry-source-unsupported", "The selected geometry source has no supported symmetry analysis.", new[] { sourceId }));
        }
        catch (ArgumentException exception)
        {
            return GeometryAnalyticResult<GeometrySymmetryResult>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "symmetry-analysis-invalid", exception.Message, new[] { sourceId }));
        }
    }
    public GeometryAnalyticResult<IReadOnlyList<GeometryTriangle>> TriangulatePolygon(string polygonId)
    {
        if (!TryReadPolygon(polygonId, out var polygon))
            return GeometryAnalyticResult<IReadOnlyList<GeometryTriangle>>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "triangulation-polygon-missing", "A triangulation requires an available valid polygon.", new[] { polygonId }));
        try
        {
            var triangles = polygon.Triangulate().Select((vertices, index) =>
            {
                if (vertices.Count != 3) throw new InvalidOperationException("A polygon decomposition produced a non-triangular face.");
                return new GeometryTriangle($"{polygonId}:triangle:{index + 1}", vertices[0], vertices[1], vertices[2]).Validate();
            }).ToArray();
            return GeometryAnalyticResult<IReadOnlyList<GeometryTriangle>>.Success(triangles);
        }
        catch (ArgumentException exception)
        {
            return GeometryAnalyticResult<IReadOnlyList<GeometryTriangle>>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangulation-invalid", exception.Message, new[] { polygonId }));
        }
        catch (InvalidOperationException exception)
        {
            return GeometryAnalyticResult<IReadOnlyList<GeometryTriangle>>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "triangulation-failed", exception.Message, new[] { polygonId }));
        }
    }
    public GeometryAnalyticResult<string> InspectEquation(string sourceId)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(sourceId, out var construction))
            return GeometryAnalyticResult<string>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "equation-source-missing", "The requested geometry source is unavailable.", new[] { sourceId }));
        var inspector = new GeometryEquationInspector();
        try
        {
            var equation = construction.Kind switch
            {
                GeometryObjectKind.Line when TryReadLine(sourceId, out var line) => inspector.Line(line),
                GeometryObjectKind.Circle when TryReadCircle(sourceId, out var circle) => inspector.Circle(circle),
                GeometryObjectKind.Conic when TryReadQuadratic(construction, out var quadratic) => inspector.Quadratic(quadratic),
                GeometryObjectKind.Conic when TryReadEllipse(sourceId, out var ellipse) => inspector.Ellipse(ellipse),
                GeometryObjectKind.Conic when TryReadParabola(sourceId, out var parabola) => inspector.Parabola(parabola),
                GeometryObjectKind.Conic when TryReadHyperbola(sourceId, out var hyperbola) => inspector.Hyperbola(hyperbola),
                _ => null
            };
            return equation is null
                ? GeometryAnalyticResult<string>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "equation-source-unsupported", "The selected geometry type has no supported equation inspection.", new[] { sourceId }))
                : GeometryAnalyticResult<string>.Success(equation);
        }
        catch (ArgumentException exception)
        {
            return GeometryAnalyticResult<string>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "equation-source-invalid", exception.Message, new[] { sourceId }));
        }
    }
    public GeometryAnalyticResult<GeometryEquationInspection> InspectEquationDetail(string sourceId)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(sourceId, out var construction))
            return GeometryAnalyticResult<GeometryEquationInspection>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "equation-source-missing", "The requested geometry source is unavailable.", new[] { sourceId }));
        var equation = InspectEquation(sourceId);
        if (!equation.IsSuccess || equation.Value is null)
            return GeometryAnalyticResult<GeometryEquationInspection>.Failure(equation.Diagnostics.ToArray());
        var representation = construction.Kind == GeometryObjectKind.Line
            ? GeometryGraphRepresentation.Cartesian
            : GeometryGraphRepresentation.Implicit;
        return GeometryAnalyticResult<GeometryEquationInspection>.Success(new GeometryEquationInspection(sourceId, equation.Value, representation, $"geometry-equation:{sourceId}", construction.Revision).Validate());
    }

    public GeometryAnalyticResult<GeometryResultHandoff> HandoffResult(string sourceId)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(sourceId, out var construction))
            return GeometryAnalyticResult<GeometryResultHandoff>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "handoff-source-missing", "The requested geometry result is unavailable.", new[] { sourceId }));
        var parameters = construction.Definition.Parameters ?? new Dictionary<string, string>(StringComparer.Ordinal);
        var payloadKind = construction.Kind.ToString().ToLowerInvariant();
        if (construction.Kind == GeometryObjectKind.Point && Workspace.TryGetFreePoint(sourceId, out var coordinate))
            return GeometryAnalyticResult<GeometryResultHandoff>.Success(new GeometryGraphExportService().Coordinate(sourceId, coordinate, $"geometry-handoff:{sourceId}"));
        if (parameters.TryGetValue("x", out var x) && parameters.TryGetValue("y", out var y) && double.TryParse(x, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsedX) && double.TryParse(y, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsedY))
            return GeometryAnalyticResult<GeometryResultHandoff>.Success(new GeometryGraphExportService().Coordinate(sourceId, GeometryCoordinate.Approximate(parsedX, parsedY), $"geometry-handoff:{sourceId}"));
        var exactness = parameters.TryGetValue("exactness", out var exactnessText) && Enum.TryParse<Exactness>(exactnessText, out var parsedExactness)
            ? parsedExactness
            : Exactness.Approximate;
        var provenance = parameters.TryGetValue("provenance", out var sourceProvenance) && !string.IsNullOrWhiteSpace(sourceProvenance)
            ? sourceProvenance
            : $"geometry-handoff:{sourceId}";
        return GeometryAnalyticResult<GeometryResultHandoff>.Success(new GeometryResultHandoff(sourceId, payloadKind, construction.Definition.Expression, exactness, provenance, parameters).Validate());
    }

    private bool TryReadConicQuadratic(string id, out GeometryQuadraticConic conic)
    {
        conic = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Conic) return false;
        if (TryReadQuadratic(construction, out conic)) return true;
        if (TryReadEllipse(id, out var ellipse))
        {
            conic = CenteredConicQuadratic(ellipse.Center.Coordinate.X, ellipse.Center.Coordinate.Y, ellipse.SemiMajorAxis, ellipse.SemiMinorAxis, ellipse.RotationRadians, false, ellipse.Id);
            return true;
        }
        if (TryReadHyperbola(id, out var hyperbola))
        {
            conic = CenteredConicQuadratic(hyperbola.Center.Coordinate.X, hyperbola.Center.Coordinate.Y, hyperbola.TransverseAxis, hyperbola.ConjugateAxis, hyperbola.RotationRadians, true, hyperbola.Id);
            return true;
        }
        if (TryReadParabola(id, out var parabola))
        {
            var normSquared = parabola.Directrix.A * parabola.Directrix.A + parabola.Directrix.B * parabola.Directrix.B;
            var fx = parabola.Focus.Coordinate.X; var fy = parabola.Focus.Coordinate.Y;
            conic = new GeometryQuadraticConic(1 - parabola.Directrix.A * parabola.Directrix.A / normSquared, -2 * parabola.Directrix.A * parabola.Directrix.B / normSquared, 1 - parabola.Directrix.B * parabola.Directrix.B / normSquared, -2 * fx - 2 * parabola.Directrix.A * parabola.Directrix.C / normSquared, -2 * fy - 2 * parabola.Directrix.B * parabola.Directrix.C / normSquared, fx * fx + fy * fy - parabola.Directrix.C * parabola.Directrix.C / normSquared, $"parabola({id})").Validate();
            return true;
        }
        return false;
    }

    private static GeometryQuadraticConic CenteredConicQuadratic(double centerX, double centerY, double axisA, double axisB, double rotation, bool hyperbola, string sourceId)
    {
        var cos = Math.Cos(rotation); var sin = Math.Sin(rotation);
        var inverseA = 1 / (axisA * axisA); var signedInverseB = (hyperbola ? -1 : 1) / (axisB * axisB);
        var qxx = cos * cos * inverseA + sin * sin * signedInverseB;
        var qxy = cos * sin * (inverseA - signedInverseB);
        var qyy = sin * sin * inverseA + cos * cos * signedInverseB;
        return new GeometryQuadraticConic(qxx, 2 * qxy, qyy, -2 * (qxx * centerX + qxy * centerY), -2 * (qxy * centerX + qyy * centerY), qxx * centerX * centerX + 2 * qxy * centerX * centerY + qyy * centerY * centerY - 1, $"{(hyperbola ? "hyperbola" : "ellipse")}({sourceId})").Validate();
    }

    private GeometryOperationResult AddTransformedQuadraticConic(GeometryQuadraticConic value, string sourceId, string transformationId)
    {
        var classification = new GeometryConicClassifier().Classify(value);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["a"] = value.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = value.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = value.C.ToString("G17", CultureInfo.InvariantCulture),
            ["d"] = value.D.ToString("G17", CultureInfo.InvariantCulture), ["e"] = value.E.ToString("G17", CultureInfo.InvariantCulture), ["f"] = value.F.ToString("G17", CultureInfo.InvariantCulture),
            ["classification"] = classification.Kind.ToString(), ["degenerate"] = classification.IsDegenerate.ToString(), ["provenance"] = value.SourceExpression
        };
        if (classification.Center is { } center) { parameters["center-x"] = center.X.ToString("G17", CultureInfo.InvariantCulture); parameters["center-y"] = center.Y.ToString("G17", CultureInfo.InvariantCulture); }
        var id = NextConstructionId("Q");
        return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Conic, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition(value.SourceExpression, parameters)));
    }
    private static bool TryReadQuadratic(GeometryConstructionObject construction, out GeometryQuadraticConic conic)
    {
        conic = null!;
        if (!TryParameter(construction, "a", out var a) || !TryParameter(construction, "b", out var b) || !TryParameter(construction, "c", out var c) || !TryParameter(construction, "d", out var d) || !TryParameter(construction, "e", out var e) || !TryParameter(construction, "f", out var f)) return false;
        conic = new GeometryQuadraticConic(a, b, c, d, e, f, construction.Definition.Expression).Validate();
        return true;
    }
}
