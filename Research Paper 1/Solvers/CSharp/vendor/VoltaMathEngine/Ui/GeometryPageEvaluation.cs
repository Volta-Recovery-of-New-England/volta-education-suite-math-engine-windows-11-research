using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    private GeometryOperationResult RecomputeDependents(string sourceId)
    {
        foreach (var id in Workspace.ConstructionGraph.GetAffectedOrder(sourceId).Skip(1))
        {
            if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Freedom != GeometryFreedom.Derived) continue;
            var parameters = construction.Definition.Parameters is null
                ? new Dictionary<string, string>(StringComparer.Ordinal)
                : new Dictionary<string, string>(construction.Definition.Parameters, StringComparer.Ordinal);
            if (construction.Definition.Expression.StartsWith("circle-intersection(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && construction.Definition.Parameters is not null && TryReadCircle(construction.Dependencies.ElementAt(0), out var constraintFirstCircle) && TryReadCircle(construction.Dependencies.ElementAt(1), out var constraintSecondCircle))
            {
                var branch = construction.Definition.Parameters.TryGetValue("branch", out var branchText) && int.TryParse(branchText, NumberStyles.Integer, CultureInfo.InvariantCulture, out var parsedBranch) ? parsedBranch : 0;
                var solved = new GeometryConstraintSolver().SolveCircleIntersection(construction.Identity.Id, constraintFirstCircle, constraintSecondCircle, branch);
                if (!solved.IsSuccess || !solved.Points.TryGetValue(construction.Identity.Id, out var solvedPoint))
                    return GeometryOperationResult.Failure(solved.Diagnostics.Count > 0 ? solved.Diagnostics.ToArray() : new[] { new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "circle-constraint-unresolved", "The circle-intersection constraint no longer has a determined solution.", construction.Dependencies.ToArray()) });
                SetParameters(parameters, ("x", solvedPoint.X), ("y", solvedPoint.Y));
                parameters["provenance"] = solved.Provenance;
            }
            else if (construction.Definition.Expression.StartsWith("intersection(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && construction.Definition.Parameters is not null)
            {
                var firstId = construction.Dependencies.ElementAt(0);
                var secondId = construction.Dependencies.ElementAt(1);
                var intersection = ComputeIntersection(firstId, secondId);
                if (!intersection.IsSuccess || intersection.Value is not { } intersectionValue) return GeometryOperationResult.Failure(intersection.Diagnostics.ToArray());
                var branchIndex = construction.Definition.Parameters.TryGetValue("intersection-index", out var branchText) && int.TryParse(branchText, NumberStyles.Integer, CultureInfo.InvariantCulture, out var parsedBranch) ? parsedBranch : 0;
                if (branchIndex < 0 || branchIndex >= intersectionValue.Points.Count) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "intersection-branch-lost", "A dependent intersection branch is no longer available after its source geometry changed.", construction.Dependencies.ToArray()));
                var intersectionPoint = intersectionValue.Points[branchIndex];
                SetParameters(parameters, ("x", intersectionPoint.Coordinate.X), ("y", intersectionPoint.Coordinate.Y));
                parameters["provenance"] = intersectionValue.Provenance;
                parameters["intersection-kind"] = intersectionValue.Kind.ToString();
                parameters["multiplicity"] = intersectionValue.Kind == GeometryIntersectionKind.Tangent ? "2" : "1";
            }
            else if (construction.Definition.Expression.StartsWith("point-on-", StringComparison.OrdinalIgnoreCase) && TryEvaluatePointOnObject(construction, out var pointOnObjectCoordinate))
            {
                SetParameters(parameters, ("x", pointOnObjectCoordinate.X), ("y", pointOnObjectCoordinate.Y));
            }
            else if (construction.Definition.Expression.StartsWith("apply(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var appliedPoint) && TryReadTransform(construction.Dependencies.ElementAt(1), out var appliedTransform))
            {
                SetParameters(parameters, ("x", appliedTransform.Apply(appliedPoint).X), ("y", appliedTransform.Apply(appliedPoint).Y));
            }
            else if (construction.Definition.Expression.StartsWith("transform(", StringComparison.OrdinalIgnoreCase) && TryRecomputeTransformedConstruction(construction, parameters))
            {
            }
            else if (construction.Definition.Expression.StartsWith("regular-polygon(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var polygonCenter) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var polygonEdge) && construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("count", out var polygonCountText) && int.TryParse(polygonCountText, NumberStyles.Integer, CultureInfo.InvariantCulture, out var polygonCount) && polygonCount >= 3)
            {
                var polygonRadius = GeometryMath.Hypot(polygonEdge.X - polygonCenter.X, polygonEdge.Y - polygonCenter.Y);
                if (polygonRadius <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "regular-polygon-zero-radius", "A regular polygon requires distinct center and edge points.", construction.Dependencies.ToArray()));
                var polygonRotation = Math.Atan2(polygonEdge.Y - polygonCenter.Y, polygonEdge.X - polygonCenter.X);
                var polygonVertices = GeometryConstructionService.RegularPolygon(polygonCenter, polygonRadius, polygonCount, polygonRotation);
                SetParameters(parameters, ("center-x", polygonCenter.X), ("center-y", polygonCenter.Y), ("radius", polygonRadius), ("rotation", polygonRotation));
                for (var polygonIndex = 0; polygonIndex < polygonVertices.Count; polygonIndex++) SetParameters(parameters, ($"x{polygonIndex + 1}", polygonVertices[polygonIndex].Coordinate.X), ($"y{polygonIndex + 1}", polygonVertices[polygonIndex].Coordinate.Y));
            }
            else if (construction.Definition.Expression.StartsWith("triangle-center(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var centerFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var centerSecond) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var centerThird) && construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("center-kind", out var centerKind))
            {
                try
                {
                    var triangle = new GeometryTriangle("triangle", new GeometryPoint(construction.Dependencies.ElementAt(0), centerFirst), new GeometryPoint(construction.Dependencies.ElementAt(1), centerSecond), new GeometryPoint(construction.Dependencies.ElementAt(2), centerThird)).Validate();
                    var center = centerKind switch
                    {
                        "centroid" => new GeometryMeasurementService().Centroid(triangle),
                        "incenter" => new GeometryMeasurementService().Incenter(triangle),
                        "orthocenter" => new GeometryMeasurementService().Orthocenter(triangle),
                        "circumcenter" => new GeometryMeasurementService().Circumcenter(triangle),
                        "nine-point-center" => new GeometryMeasurementService().NinePointCenter(triangle),
                        _ => throw new ArgumentException("The triangle center kind is not supported.")
                    };
                    SetParameters(parameters, ("x", center.Coordinate.X), ("y", center.Coordinate.Y));
                }
                catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangle-center-invalid", exception.Message, construction.Dependencies.ToArray())); }
            }            else if (construction.Definition.Expression.StartsWith("triangle(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var triangleObjectFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var triangleObjectSecond) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var triangleObjectThird))
            {
                try
                {
                    new GeometryTriangle("triangle", new GeometryPoint(construction.Dependencies.ElementAt(0), triangleObjectFirst), new GeometryPoint(construction.Dependencies.ElementAt(1), triangleObjectSecond), new GeometryPoint(construction.Dependencies.ElementAt(2), triangleObjectThird)).Validate();
                    SetParameters(parameters, ("x1", triangleObjectFirst.X), ("y1", triangleObjectFirst.Y), ("x2", triangleObjectSecond.X), ("y2", triangleObjectSecond.Y), ("x3", triangleObjectThird.X), ("y3", triangleObjectThird.Y));
                }
                catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangle-invalid", exception.Message, construction.Dependencies.ToArray())); }
            }            else if (construction.Definition.Expression.StartsWith("segment-division(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var divisionFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var divisionSecond) && construction.Definition.Parameters is not null && TryParameter(construction, "fraction", out var fraction))
            {
                if (fraction < 0 || fraction > 1) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "segment-division-domain", "A segment division parameter must lie between zero and one.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("x", divisionFirst.X + fraction * (divisionSecond.X - divisionFirst.X)), ("y", divisionFirst.Y + fraction * (divisionSecond.Y - divisionFirst.Y)));
            }
            else if (construction.Definition.Expression.StartsWith("midpoint(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var midpointFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var midpointSecond))
            {
                SetParameters(parameters, ("x", (midpointFirst.X + midpointSecond.X) / 2), ("y", (midpointFirst.Y + midpointSecond.Y) / 2));
            }
            else if (construction.Definition.Expression.StartsWith("perpendicular-bisector(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var bisectorFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var bisectorSecond))
            {
                var side = new GeometryLine("segment", bisectorSecond.Y - bisectorFirst.Y, bisectorFirst.X - bisectorSecond.X, 0);
                var midpoint = new GeometryPoint("midpoint", GeometryCoordinate.Approximate((bisectorFirst.X + bisectorSecond.X) / 2, (bisectorFirst.Y + bisectorSecond.Y) / 2));
                var bisectorResult = new GeometryAnalyticService().PerpendicularThrough(id, side, midpoint);
                if (!bisectorResult.IsSuccess || bisectorResult.Value is not { } bisectorLine) return GeometryOperationResult.Failure(bisectorResult.Diagnostics.ToArray());
                SetParameters(parameters, ("a", bisectorLine.A), ("b", bisectorLine.B), ("c", bisectorLine.C));
            }
            else if (construction.Definition.Expression.StartsWith("angle-bisector(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var angleFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var angleVertex) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var angleSecond))
            {
                var bisectorResult = new GeometryClassicalConstructionService().AngleBisector(new GeometryPoint(construction.Dependencies.ElementAt(1), angleVertex), new GeometryPoint(construction.Dependencies.ElementAt(0), angleFirst), new GeometryPoint(construction.Dependencies.ElementAt(2), angleSecond));
                if (!bisectorResult.IsSuccess || bisectorResult.Value is not { } bisectorLine) return GeometryOperationResult.Failure(bisectorResult.Diagnostics.ToArray());
                SetParameters(parameters, ("a", bisectorLine.A), ("b", bisectorLine.B), ("c", bisectorLine.C));
            }
            else if (construction.Definition.Expression.StartsWith("approximate-line(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var approximateFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var approximateSecond))
            {
                var dx = approximateSecond.X - approximateFirst.X;
                var dy = approximateSecond.Y - approximateFirst.Y;
                if (GeometryMath.Hypot(dx, dy) <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "line-zero-direction", "An approximate line requires two distinct points.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("a", dy), ("b", -dx), ("c", dx * approximateFirst.Y - dy * approximateFirst.X));
            }
            else if (construction.Definition.Expression.StartsWith("through(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var first) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var second))
            {
                var line = new GeometryAnalyticService().LineThrough(id, new GeometryPoint(construction.Dependencies.ElementAt(0), first), new GeometryPoint(construction.Dependencies.ElementAt(1), second));
                if (!line.IsSuccess || line.Value is not { } value) return GeometryOperationResult.Failure(line.Diagnostics.ToArray());
                SetParameters(parameters, ("a", value.A), ("b", value.B), ("c", value.C));
            }
            else if (construction.Definition.Expression.StartsWith("circle(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var center) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var edge))
            {
                var radius = GeometryMath.Hypot(edge.X - center.X, edge.Y - center.Y);
                if (radius <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "circle-zero-radius", "A circle requires distinct center and edge points.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("cx", center.X), ("cy", center.Y), ("r", radius));
            }
            else if (construction.Definition.Expression.StartsWith("ellipse(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var ellipseCenter) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var ellipseMajorPoint) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var ellipseMinorPoint))
            {
                var majorVector = new GeometryVector(ellipseMajorPoint.X - ellipseCenter.X, ellipseMajorPoint.Y - ellipseCenter.Y);
                var minorVector = new GeometryVector(ellipseMinorPoint.X - ellipseCenter.X, ellipseMinorPoint.Y - ellipseCenter.Y);
                var majorLength = majorVector.Length;
                var minorLength = minorVector.Length;
                if (majorLength <= double.Epsilon || minorLength <= double.Epsilon || Math.Abs(GeometryVector.Cross(majorVector, minorVector)) <= 1e-12) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "ellipse-axis-invalid", "An ellipse requires two nonzero, non-collinear axis vectors.", construction.Dependencies.ToArray()));
                var semiMajor = Math.Max(majorLength, minorLength);
                var semiMinor = Math.Min(majorLength, minorLength);
                var axis = majorLength >= minorLength ? majorVector : minorVector;
                SetParameters(parameters, ("cx", ellipseCenter.X), ("cy", ellipseCenter.Y), ("a", semiMajor), ("b", semiMinor), ("rotation", Math.Atan2(axis.Y, axis.X)));
            }
            else if (construction.Definition.Expression.StartsWith("parabola(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var parabolaFocus) && TryReadLine(construction.Dependencies.ElementAt(1), out var parabolaDirectrix))
            {
                try
                {
                    var parabola = new GeometryParabola(construction.Identity.Id, new GeometryPoint(construction.Dependencies.ElementAt(0), parabolaFocus), parabolaDirectrix).Validate();
                    SetParameters(parameters, ("fx", parabolaFocus.X), ("fy", parabolaFocus.Y), ("a", parabolaDirectrix.A), ("b", parabolaDirectrix.B), ("c", parabolaDirectrix.C), ("rotation", parabola.RotationRadians));
                }
                catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "parabola-invalid", exception.Message, construction.Dependencies.ToArray())); }
            }
            else if (construction.Definition.Expression.StartsWith("hyperbola(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var hyperbolaCenter) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var hyperbolaTransversePoint) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var hyperbolaConjugatePoint))
            {
                var transverseVector = new GeometryVector(hyperbolaTransversePoint.X - hyperbolaCenter.X, hyperbolaTransversePoint.Y - hyperbolaCenter.Y);
                var conjugateVector = new GeometryVector(hyperbolaConjugatePoint.X - hyperbolaCenter.X, hyperbolaConjugatePoint.Y - hyperbolaCenter.Y);
                var transverseLength = transverseVector.Length;
                var conjugateLength = conjugateVector.Length;
                if (transverseLength <= double.Epsilon || conjugateLength <= double.Epsilon || Math.Abs(GeometryVector.Cross(transverseVector, conjugateVector)) <= 1e-12) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "hyperbola-axis-invalid", "A hyperbola requires two nonzero, non-collinear axis vectors.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("cx", hyperbolaCenter.X), ("cy", hyperbolaCenter.Y), ("a", transverseLength), ("b", conjugateLength), ("rotation", Math.Atan2(transverseVector.Y, transverseVector.X)));
            }
            else if (construction.Definition.Expression.StartsWith("segment(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var segmentStart) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var segmentEnd))
            {
                if (GeometryMath.Hypot(segmentEnd.X - segmentStart.X, segmentEnd.Y - segmentStart.Y) <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "segment-zero-length", "A segment requires distinct endpoints.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("x1", segmentStart.X), ("y1", segmentStart.Y), ("x2", segmentEnd.X), ("y2", segmentEnd.Y));
            }
            else if (construction.Definition.Expression.StartsWith("ray(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 2 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var origin) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var rayEdge))
            {
                var dx = rayEdge.X - origin.X; var dy = rayEdge.Y - origin.Y;
                if (GeometryMath.Hypot(dx, dy) <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "ray-zero-direction", "A ray requires distinct origin and edge points.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("ox", origin.X), ("oy", origin.Y), ("dx", dx), ("dy", dy));
            }
            else if (construction.Definition.Expression.StartsWith("arc(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCircle(construction.Dependencies.ElementAt(0), out var circle) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var arcStart) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var arcEnd))
            {
                var tolerance = 1e-10 * Math.Max(1, circle.Radius);
                if (Math.Abs(GeometryMath.Hypot(arcStart.X - circle.Center.Coordinate.X, arcStart.Y - circle.Center.Coordinate.Y) - circle.Radius) > tolerance || Math.Abs(GeometryMath.Hypot(arcEnd.X - circle.Center.Coordinate.X, arcEnd.Y - circle.Center.Coordinate.Y) - circle.Radius) > tolerance)
                    return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "arc-endpoint-off-circle", "Arc endpoints must lie on the source circle.", construction.Dependencies.ToArray()));
                var start = Math.Atan2(arcStart.Y - circle.Center.Coordinate.Y, arcStart.X - circle.Center.Coordinate.X);
                var end = Math.Atan2(arcEnd.Y - circle.Center.Coordinate.Y, arcEnd.X - circle.Center.Coordinate.X);
                var sweep = end - start;
                var counterClockwise = construction.Definition.Expression.EndsWith(",ccw)", StringComparison.OrdinalIgnoreCase);
                if (counterClockwise) while (sweep < 0) sweep += 2 * Math.PI; else while (sweep > 0) sweep -= 2 * Math.PI;
                if (Math.Abs(sweep) <= 1e-12) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "arc-full-turn-ambiguous", "Distinct arc endpoints are required; use a dedicated full-circle construction for a full turn.", construction.Dependencies.ToArray()));
                SetParameters(parameters, ("cx", circle.Center.Coordinate.X), ("cy", circle.Center.Coordinate.Y), ("r", circle.Radius), ("start", start), ("sweep", sweep));
            }
            else if ((construction.Definition.Expression.StartsWith("altitude(", StringComparison.OrdinalIgnoreCase) || construction.Definition.Expression.StartsWith("median(", StringComparison.OrdinalIgnoreCase)) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var triangleVertex) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var triangleFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var triangleSecond))
            {
                var vertexPoint = new GeometryPoint(construction.Dependencies.ElementAt(0), triangleVertex);
                var firstPoint = new GeometryPoint(construction.Dependencies.ElementAt(1), triangleFirst);
                var secondPoint = new GeometryPoint(construction.Dependencies.ElementAt(2), triangleSecond);
                var lineResult = construction.Definition.Expression.StartsWith("altitude(", StringComparison.OrdinalIgnoreCase)
                    ? new GeometryClassicalConstructionService().Altitude(vertexPoint, firstPoint, secondPoint)
                    : new GeometryClassicalConstructionService().Median(vertexPoint, firstPoint, secondPoint);
                if (!lineResult.IsSuccess || lineResult.Value is not { } triangleLine) return GeometryOperationResult.Failure(lineResult.Diagnostics.ToArray());
                SetParameters(parameters, ("a", triangleLine.A), ("b", triangleLine.B), ("c", triangleLine.C));
            }
            else if ((construction.Definition.Expression.StartsWith("circumcircle(", StringComparison.OrdinalIgnoreCase) || construction.Definition.Expression.StartsWith("incircle(", StringComparison.OrdinalIgnoreCase) || construction.Definition.Expression.StartsWith("nine-point-circle(", StringComparison.OrdinalIgnoreCase)) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var circleFirst) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var circleSecond) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var circleThird))
            {
                try
                {
                    var triangle = new GeometryTriangle("triangle", new GeometryPoint(construction.Dependencies.ElementAt(0), circleFirst), new GeometryPoint(construction.Dependencies.ElementAt(1), circleSecond), new GeometryPoint(construction.Dependencies.ElementAt(2), circleThird)).Validate();
                    var circleResult = construction.Definition.Expression.StartsWith("circumcircle(", StringComparison.OrdinalIgnoreCase)
                        ? new GeometryClassicalConstructionService().Circumcircle(triangle)
                        : construction.Definition.Expression.StartsWith("incircle(", StringComparison.OrdinalIgnoreCase)
                            ? new GeometryClassicalConstructionService().Incircle(triangle)
                            : new GeometryClassicalConstructionService().NinePointCircle(triangle);
                    if (!circleResult.IsSuccess || circleResult.Value is not { } dependentCircle) return GeometryOperationResult.Failure(circleResult.Diagnostics.ToArray());
                    SetParameters(parameters, ("cx", dependentCircle.Center.Coordinate.X), ("cy", dependentCircle.Center.Coordinate.Y), ("r", dependentCircle.Radius));
                }
                catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangle-construction-invalid", exception.Message, construction.Dependencies.ToArray())); }
            }
            else if (construction.Kind == GeometryObjectKind.Measurement && TryRecomputeMeasurement(construction, parameters)) { }
            else continue;
            var updated = construction with { Definition = new GeometryDefinition(construction.Definition.Expression, parameters), Validity = GeometryValidity.Valid, Revision = checked(construction.Revision + 1) };
            var result = Workspace.UpdateConstruction(updated);
            if (!result.IsSuccess) return result;
        }
        return GeometryOperationResult.Success();
    }

    private bool TryEvaluatePointOnObject(GeometryPointOnObject construction, out GeometryCoordinate coordinate)
    {
        coordinate = default;
        try
        {
            if (TryReadLine(construction.ParentId, out var line)) { coordinate = construction.Evaluate(line); return construction.ObjectKind == GeometryPointOnObjectKind.Line; }
            if (TryReadSegment(construction.ParentId, out var segment)) { coordinate = construction.Evaluate(segment); return construction.ObjectKind == GeometryPointOnObjectKind.Segment; }
            if (TryReadRay(construction.ParentId, out var ray)) { coordinate = construction.Evaluate(ray); return construction.ObjectKind == GeometryPointOnObjectKind.Ray; }
            if (TryReadCircle(construction.ParentId, out var circle)) { coordinate = construction.Evaluate(circle); return construction.ObjectKind == GeometryPointOnObjectKind.Circle; }
            if (TryReadEllipse(construction.ParentId, out var ellipse)) { coordinate = construction.Evaluate(ellipse); return construction.ObjectKind == GeometryPointOnObjectKind.Ellipse; }
            if (TryReadParabola(construction.ParentId, out var parabola)) { coordinate = construction.Evaluate(parabola); return construction.ObjectKind == GeometryPointOnObjectKind.Parabola; }
            if (TryReadHyperbola(construction.ParentId, out var hyperbola)) { coordinate = construction.Evaluate(hyperbola); return construction.ObjectKind == GeometryPointOnObjectKind.Hyperbola; }
        }
        catch (ArgumentException) { }
        return false;
    }

    private bool TryEvaluatePointOnObject(GeometryConstructionObject construction, out GeometryCoordinate coordinate)
    {
        coordinate = default;
        if (construction.Dependencies.Count != 1 || construction.Definition.Parameters is null || !construction.Definition.Parameters.TryGetValue("parameter", out var parameterText) || !double.TryParse(parameterText, NumberStyles.Float, CultureInfo.InvariantCulture, out var parameter) || !construction.Definition.Parameters.TryGetValue("parent-kind", out var kindText) || !Enum.TryParse<GeometryPointOnObjectKind>(kindText, out var kind)) return false;
        return TryEvaluatePointOnObject(new GeometryPointOnObject(construction.Identity.Id, kind, construction.Dependencies.Single(), parameter), out coordinate);
    }
    private bool TryRecomputeTransformedConstruction(GeometryConstructionObject construction, IDictionary<string, string> parameters)
    {
        if (construction.Dependencies.Count != 2 || !TryReadTransform(construction.Dependencies.ElementAt(1), out var transform)) return false;
        var sourceId = construction.Dependencies.ElementAt(0);
        if (construction.Kind == GeometryObjectKind.Conic && TryReadConicQuadratic(sourceId, out var sourceConic))
        {
            var transformed = new GeometryAffineConicService().Transform(sourceConic, transform);
            if (!transformed.IsSuccess || transformed.Value is not { } transformedConic) return false;
            var classification = new GeometryConicClassifier().Classify(transformedConic);
            SetParameters(parameters, ("a", transformedConic.A), ("b", transformedConic.B), ("c", transformedConic.C), ("d", transformedConic.D), ("e", transformedConic.E), ("f", transformedConic.F));
            parameters["classification"] = classification.Kind.ToString();
            parameters["degenerate"] = classification.IsDegenerate.ToString();
            if (classification.Center is { } transformedCenter) SetParameters(parameters, ("center-x", transformedCenter.X), ("center-y", transformedCenter.Y));
            return true;
        }
        if (construction.Kind == GeometryObjectKind.Line && TryReadLine(sourceId, out var sourceLine))
        {
            var anchor = Math.Abs(sourceLine.B) > Math.Abs(sourceLine.A)
                ? GeometryCoordinate.Approximate(0, -sourceLine.C / sourceLine.B)
                : GeometryCoordinate.Approximate(-sourceLine.C / sourceLine.A, 0);
            var first = transform.Apply(anchor);
            var second = transform.Apply(GeometryCoordinate.Approximate(anchor.X + sourceLine.Direction.X, anchor.Y + sourceLine.Direction.Y));
            var result = new GeometryAnalyticService().LineThrough(construction.Identity.Id, new GeometryPoint($"{construction.Identity.Id}:a", first), new GeometryPoint($"{construction.Identity.Id}:b", second));
            if (!result.IsSuccess || result.Value is not { } line) return false;
            SetParameters(parameters, ("a", line.A), ("b", line.B), ("c", line.C));
            return true;
        }
        if (construction.Kind == GeometryObjectKind.Segment && TryReadSegment(sourceId, out var sourceSegment))
        {
            var first = transform.Apply(sourceSegment.Start.Coordinate);
            var second = transform.Apply(sourceSegment.End.Coordinate);
            SetParameters(parameters, ("x1", first.X), ("y1", first.Y), ("x2", second.X), ("y2", second.Y));
            return true;
        }
        if (construction.Kind == GeometryObjectKind.Ray && TryReadRay(sourceId, out var sourceRay))
        {
            var origin = transform.Apply(sourceRay.Origin.Coordinate);
            var direction = ApplyLinear(transform, sourceRay.Direction);
            if (direction.Length <= double.Epsilon) return false;
            SetParameters(parameters, ("ox", origin.X), ("oy", origin.Y), ("dx", direction.X), ("dy", direction.Y));
            return true;
        }
        if (construction.Kind == GeometryObjectKind.Circle && TryReadCircle(sourceId, out var sourceCircle))
        {
            var first = new GeometryVector(transform.M11, transform.M21);
            var second = new GeometryVector(transform.M12, transform.M22);
            var scale = first.Length;
            if (scale <= double.Epsilon || Math.Abs(first.Length - second.Length) > 1e-10 * Math.Max(1, scale) || Math.Abs(GeometryVector.Dot(first, second)) > 1e-10 * Math.Max(1, scale * scale)) return false;
            var center = transform.Apply(sourceCircle.Center.Coordinate);
            SetParameters(parameters, ("cx", center.X), ("cy", center.Y), ("r", sourceCircle.Radius * scale));
            return true;
        }
        if ((construction.Kind is GeometryObjectKind.Polygon or GeometryObjectKind.Triangle) && TryReadPolygon(sourceId, out var sourcePolygon))
        {
            for (var index = 0; index < sourcePolygon.Vertices.Count; index++)
            {
                var point = transform.Apply(sourcePolygon.Vertices[index].Coordinate);
                SetParameters(parameters, ($"x{index + 1}", point.X), ($"y{index + 1}", point.Y));
            }
            return true;
        }
        return false;
    }
    private bool TryRecomputeMeasurement(GeometryConstructionObject construction, IDictionary<string, string> parameters)
    {
        if (construction.Dependencies.Count == 2 && construction.Definition.Expression.StartsWith("distance(", StringComparison.OrdinalIgnoreCase) && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var firstPoint))
        {
            var secondId = construction.Dependencies.ElementAt(1);
            if (TryReadCoordinate(secondId, out var secondPoint)) { parameters["value"] = GeometryMath.Hypot(secondPoint.X - firstPoint.X, secondPoint.Y - firstPoint.Y).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (TryReadLine(secondId, out var line)) { parameters["value"] = (Math.Abs(line.Residual(firstPoint)) / GeometryMath.Hypot(line.A, line.B)).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (TryReadSegment(secondId, out var segment)) { parameters["value"] = PointToSegmentDistance(firstPoint, segment).ToString("G17", CultureInfo.InvariantCulture); return true; }
        }
        if (construction.Dependencies.Count == 1 && construction.Definition.Expression.StartsWith("length(", StringComparison.OrdinalIgnoreCase) && TryReadSegment(construction.Dependencies.Single(), out var segmentLength))
        {
            parameters["value"] = segmentLength.Length.ToString("G17", CultureInfo.InvariantCulture); return true;
        }
        if (construction.Definition.Expression.StartsWith("perimeter(", StringComparison.OrdinalIgnoreCase) || construction.Definition.Expression.StartsWith("area(", StringComparison.OrdinalIgnoreCase))
        {
            var points = construction.Dependencies.Select(id => TryReadCoordinate(id, out var point) ? new GeometryPoint(id, point) : null).ToArray();
            if (points.All(point => point is not null))
            {
                try
                {
                    var polygon = new GeometryPolygon("measurement-polygon", points! ).Validate();
                    parameters["value"] = (construction.Definition.Expression.StartsWith("area(", StringComparison.OrdinalIgnoreCase) ? Math.Abs(polygon.SignedArea) : polygon.Perimeter).ToString("G17", CultureInfo.InvariantCulture);
                    return true;
                }
                catch (ArgumentException) { return false; }
            }
        }
        if (construction.Definition.Expression.StartsWith("angle(", StringComparison.OrdinalIgnoreCase) && construction.Dependencies.Count == 3 && TryReadCoordinate(construction.Dependencies.ElementAt(0), out var first) && TryReadCoordinate(construction.Dependencies.ElementAt(1), out var vertex) && TryReadCoordinate(construction.Dependencies.ElementAt(2), out var second))
        {
            var directed = construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("directed", out var directedText) && bool.TryParse(directedText, out var directedValue) && directedValue; var angle = new GeometryMeasurementService().Angle(construction.Definition.Expression, new GeometryPoint(construction.Dependencies.ElementAt(1), vertex), new GeometryPoint(construction.Dependencies.ElementAt(0), first), new GeometryPoint(construction.Dependencies.ElementAt(2), second), directed);
            if (angle.IsSuccess && angle.Value is { } value) { parameters["radians"] = value.Radians.ToString("G17", CultureInfo.InvariantCulture); return true; }
        }
        if (construction.Dependencies.Count == 1 && TryReadArc(construction.Dependencies.Single(), out var arc) && construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("provenance", out var arcProvenance))
        {
            if (arcProvenance == "arc-length") { parameters["value"] = (arc.Radius * Math.Abs(arc.SweepRadians)).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (arcProvenance == "sector-area") { parameters["value"] = (0.5 * arc.Radius * arc.Radius * Math.Abs(arc.SweepRadians)).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (arcProvenance == "arc-central-angle") { parameters["value"] = Math.Abs(arc.SweepRadians).ToString("G17", CultureInfo.InvariantCulture); return true; }
        }
        if (construction.Dependencies.Count == 1 && TryReadCircle(construction.Dependencies.Single(), out var circle) && construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("provenance", out var circleProvenance))
        {
            if (circleProvenance == "circle-area") { parameters["value"] = (Math.PI * circle.Radius * circle.Radius).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (circleProvenance == "circle-circumference") { parameters["value"] = (2 * Math.PI * circle.Radius).ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (circleProvenance == "circle-radius") { parameters["value"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture); return true; }
            if (circleProvenance == "circle-diameter") { parameters["value"] = (2 * circle.Radius).ToString("G17", CultureInfo.InvariantCulture); return true; }
        }
        if (construction.Dependencies.Count == 1 && construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue("provenance", out var conicProvenance))
        {
            var conicId = construction.Dependencies.Single();
            if (TryReadEllipse(conicId, out var ellipse))
            {
                if (conicProvenance == "ellipse-eccentricity") { parameters["value"] = ellipse.Eccentricity.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "ellipse-focal-distance") { parameters["value"] = ellipse.FocalDistance.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "ellipse-semi-major") { parameters["value"] = ellipse.SemiMajorAxis.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "ellipse-semi-minor") { parameters["value"] = ellipse.SemiMinorAxis.ToString("G17", CultureInfo.InvariantCulture); return true; }
            }
            if (TryReadParabola(conicId, out var parabola) && conicProvenance == "parabola-focal-parameter")
            {
                parameters["value"] = parabola.FocalParameter.ToString("G17", CultureInfo.InvariantCulture);
                return true;
            }
            if (TryReadHyperbola(conicId, out var hyperbola))
            {
                if (conicProvenance == "hyperbola-eccentricity") { parameters["value"] = hyperbola.Eccentricity.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "hyperbola-focal-distance") { parameters["value"] = hyperbola.FocalDistance.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "hyperbola-transverse-axis") { parameters["value"] = hyperbola.TransverseAxis.ToString("G17", CultureInfo.InvariantCulture); return true; }
                if (conicProvenance == "hyperbola-conjugate-axis") { parameters["value"] = hyperbola.ConjugateAxis.ToString("G17", CultureInfo.InvariantCulture); return true; }
            }
        }
        return false;
    }

    private static double PointToSegmentDistance(GeometryCoordinate point, GeometrySegment segment)
    {
        var vector = segment.Vector;
        var lengthSquared = GeometryVector.Dot(vector, vector);
        var delta = new GeometryVector(point.X - segment.Start.Coordinate.X, point.Y - segment.Start.Coordinate.Y);
        var parameter = lengthSquared <= double.Epsilon ? 0 : Math.Clamp(GeometryVector.Dot(delta, vector) / lengthSquared, 0, 1);
        var nearest = GeometryCoordinate.Approximate(segment.Start.Coordinate.X + parameter * vector.X, segment.Start.Coordinate.Y + parameter * vector.Y);
        return GeometryMath.Hypot(point.X - nearest.X, point.Y - nearest.Y);
    }
    private static void SetParameters(IDictionary<string, string> parameters, params (string Key, double Value)[] values)
    {
        foreach (var (key, value) in values) parameters[key] = value.ToString("G17", CultureInfo.InvariantCulture);
    }

    private bool TryReadCoordinate(string id, out GeometryCoordinate coordinate)
    {
        coordinate = default;
        if (Workspace.TryGetFreePoint(id, out coordinate)) return true;
        return Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) && TryParameter(construction, "x", out var x) && TryParameter(construction, "y", out var y) && (coordinate = GeometryCoordinate.Approximate(x, y)).IsFinite;
    }
    private bool TryReadLine(string id, out GeometryLine line)
    {
        line = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Line || !TryParameter(construction, "a", out var a) || !TryParameter(construction, "b", out var b) || !TryParameter(construction, "c", out var c)) return false;
        line = new GeometryLine(id, a, b, c).Validate();
        return true;
    }

    private bool TryReadCircle(string id, out GeometryCircle circle)
    {
        circle = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Circle || !TryParameter(construction, "cx", out var cx) || !TryParameter(construction, "cy", out var cy) || !TryParameter(construction, "r", out var radius)) return false;
        circle = new GeometryCircle(id, new GeometryPoint($"{id}:center", GeometryCoordinate.Approximate(cx, cy)), radius).Validate();
        return true;
    }

    private bool TryReadArc(string id, out GeometryArc arc)
    {
        arc = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Arc || !TryParameter(construction, "cx", out var cx) || !TryParameter(construction, "cy", out var cy) || !TryParameter(construction, "r", out var radius) || !TryParameter(construction, "start", out var start) || !TryParameter(construction, "sweep", out var sweep)) return false;
        try { arc = new GeometryArc(GeometryCoordinate.Approximate(cx, cy), radius, start, sweep).Validate(); return true; }
        catch (ArgumentException) { return false; }
    }
    private bool TryReadRay(string id, out GeometryRay ray)
    {
        ray = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Ray || !TryParameter(construction, "ox", out var ox) || !TryParameter(construction, "oy", out var oy) || !TryParameter(construction, "dx", out var dx) || !TryParameter(construction, "dy", out var dy)) return false;
        ray = new GeometryRay(id, new GeometryPoint($"{id}:origin", GeometryCoordinate.Approximate(ox, oy)), new GeometryVector(dx, dy)).Validate();
        return true;
    }

    private bool TryReadPolygon(string id, out GeometryPolygon polygon)
    {
        polygon = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind is not (GeometryObjectKind.Polygon or GeometryObjectKind.Triangle) || construction.Definition.Parameters is null || !construction.Definition.Parameters.TryGetValue("count", out var countText) || !int.TryParse(countText, NumberStyles.Integer, CultureInfo.InvariantCulture, out var count) || count < 3) return false;
        var vertices = new List<GeometryPoint>(count);
        for (var index = 1; index <= count; index++)
        {
            if (!TryParameter(construction, $"x{index}", out var x) || !TryParameter(construction, $"y{index}", out var y)) return false;
            vertices.Add(new GeometryPoint($"{id}:v{index}", GeometryCoordinate.Approximate(x, y)));
        }
        try { polygon = new GeometryPolygon(id, vertices).Validate(); return true; }
        catch (ArgumentException) { return false; }
    }
    private bool TryReadEllipse(string id, out GeometryEllipse ellipse)
    {
        ellipse = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Conic || !TryParameter(construction, "cx", out var cx) || !TryParameter(construction, "cy", out var cy) || !TryParameter(construction, "a", out var a) || !TryParameter(construction, "b", out var b) || !TryParameter(construction, "rotation", out var rotation) || !construction.Definition.Expression.StartsWith("ellipse(", StringComparison.OrdinalIgnoreCase)) return false;
        ellipse = new GeometryEllipse(id, new GeometryPoint($"{id}:center", GeometryCoordinate.Approximate(cx, cy)), a, b, rotation).Validate();
        return true;
    }

    private bool TryReadParabola(string id, out GeometryParabola parabola)
    {
        parabola = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Conic || !TryParameter(construction, "fx", out var fx) || !TryParameter(construction, "fy", out var fy) || !TryParameter(construction, "a", out var a) || !TryParameter(construction, "b", out var b) || !TryParameter(construction, "c", out var c) || !construction.Definition.Expression.StartsWith("parabola(", StringComparison.OrdinalIgnoreCase)) return false;
        parabola = new GeometryParabola(id, new GeometryPoint($"{id}:focus", GeometryCoordinate.Approximate(fx, fy)), new GeometryLine($"{id}:directrix", a, b, c)).Validate();
        return true;
    }

    private bool TryReadHyperbola(string id, out GeometryHyperbola hyperbola)
    {
        hyperbola = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Conic || !TryParameter(construction, "cx", out var cx) || !TryParameter(construction, "cy", out var cy) || !TryParameter(construction, "a", out var a) || !TryParameter(construction, "b", out var b) || !TryParameter(construction, "rotation", out var rotation) || !construction.Definition.Expression.StartsWith("hyperbola(", StringComparison.OrdinalIgnoreCase)) return false;
        hyperbola = new GeometryHyperbola(id, new GeometryPoint($"{id}:center", GeometryCoordinate.Approximate(cx, cy)), a, b, rotation).Validate();
        return true;
    }
    private bool TryReadSegment(string id, out GeometrySegment segment)
    {
        segment = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Segment || !TryParameter(construction, "x1", out var x1) || !TryParameter(construction, "y1", out var y1) || !TryParameter(construction, "x2", out var x2) || !TryParameter(construction, "y2", out var y2)) return false;
        segment = new GeometrySegment(id, new GeometryPoint($"{id}:start", GeometryCoordinate.Approximate(x1, y1)), new GeometryPoint($"{id}:end", GeometryCoordinate.Approximate(x2, y2))).Validate();
        return true;
    }
}
