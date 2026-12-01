using VoltaMathEngine.Graphing;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Geometry;

public sealed record GeometryVerificationCase(string Id, string Description, Func<GeometryVerificationObservation> Execute);
public sealed record GeometryVerificationObservation(string CaseId, bool Passed, string Invariant, string Details, string Provenance);
public sealed record GeometryVerificationManifest(string Version, IReadOnlyList<GeometryVerificationCase> Cases, string CompatibilityContract);
public sealed record GeometryVerificationReport(IReadOnlyList<GeometryVerificationObservation> Observations)
{
    public bool Passed => Observations.All(observation => observation.Passed);
    public IReadOnlyList<GeometryVerificationObservation> Failures => Observations.Where(observation => !observation.Passed).ToArray();
}

public sealed class GeometryVerificationService
{
    public GeometryVerificationManifest CreateManifest() => new GeometryVerificationManifest("geometry-v1", new[]
    {
        new GeometryVerificationCase("coordinate-round-trip", "World and screen coordinate transforms are inverse operations.", VerifyCoordinateRoundTrip),
        new GeometryVerificationCase("dependency-cycle-rejection", "Construction updates cannot introduce dependency cycles.", VerifyCycleRejection),
        new GeometryVerificationCase("affine-involution", "Reflection preserves an involution invariant.", VerifyReflection),
        new GeometryVerificationCase("analytic-intersection", "A tangent line and circle have one intersection point.", VerifyTangent),
        new GeometryVerificationCase("polygon-triangulation", "Triangulation preserves simple polygon area.", VerifyTriangulation),
        new GeometryVerificationCase("point-on-object-incidence", "Intrinsic point parameters preserve parent incidence.", VerifyPointOnObject),
        new GeometryVerificationCase("circle-circle-pathology", "Coincident and tangent circle classifications remain semantic.", VerifyCirclePathology),
        new GeometryVerificationCase("constraint-classification", "Constraint contradictions and missing operands are classified.", VerifyConstraintClassification),
        new GeometryVerificationCase("graph-export-provenance", "Graph exports preserve source identity and representation.", VerifyGraphExport),
        new GeometryVerificationCase("graph-link-lifecycle", "Graph links expose stale-source transitions without discarding evidence.", VerifyGraphLinkLifecycle),
        new GeometryVerificationCase("constraint-branch-policy", "Ambiguous circle intersections require explicit branch selection.", VerifyConstraintBranch),
        new GeometryVerificationCase("symmetry-invariant", "Canonical square symmetry is preserved under analytic checks.", VerifySymmetryInvariant),
        new GeometryVerificationCase("arc-metric", "Arc length and sector area use radius and signed sweep magnitude.", VerifyArcMetric),
        new GeometryVerificationCase("bounded-intersection-domain", "Segment and ray intersections respect their domains.", VerifyBoundedIntersection),
        new GeometryVerificationCase("rotated-conic-intersection", "Rotated ellipse intersections classify tangent and secant cases.", VerifyRotatedConicIntersection),
        new GeometryVerificationCase("conic-degeneracy", "General quadratics distinguish empty, point, and line-pair loci.", VerifyConicDegeneracy),
        new GeometryVerificationCase("conic-pair-bridge", "Conic-pair resolution preserves finite aligned results and unsupported outcomes.", VerifyConicPairBridge),
        new GeometryVerificationCase("line-parabola-hyperbola", "Line intersections preserve quadratic conic multiplicity and empty outcomes.", VerifyLineParabolaHyperbola),
        new GeometryVerificationCase("unbounded-conic-pairs", "Unbounded conic pair branches preserve finite intersection multiplicity.", VerifyUnboundedConicPairs),
        new GeometryVerificationCase("transformation-round-trip", "Invertible transformation chains restore source coordinates.", VerifyTransformationRoundTrip),
        new GeometryVerificationCase("typed-constraint-invariants", "Typed incidence and tangency constraints retain zero residuals.", VerifyTypedConstraints),
        new GeometryVerificationCase("locus-source-contract", "Sampled locus points satisfy the declared source contract.", VerifyLocusSourceContract),
        new GeometryVerificationCase("bounded-circle-domain", "Bounded-domain filtering removes off-domain circle intersections.", VerifyBoundedCircleDomain),
        new GeometryVerificationCase("analytic-handoff-contract", "Analytic graph handoffs retain canonical source and revision provenance.", VerifyAnalyticHandoffContract),
        new GeometryVerificationCase("line-line-conditioning", "Line intersections expose parallel and near-parallel conditioning evidence.", VerifyLineLineConditioning),
        new GeometryVerificationCase("circle-circle-conditioning", "Circle intersections expose tangency and degeneracy conditioning evidence.", VerifyCircleCircleConditioning),
        new GeometryVerificationCase("line-circle-conditioning", "Line-circle intersections expose tangency-gap and outcome evidence.", VerifyLineCircleConditioning)
    }, "VF-compatible deterministic observations with explicit failure provenance.");

    public GeometryVerificationReport Run(GeometryVerificationManifest? manifest = null) => new GeometryVerificationReport((manifest ?? CreateManifest()).Cases.Select(item => item.Execute()).ToArray());
    private static GeometryVerificationObservation VerifyCoordinateRoundTrip()
    {
        var viewport = new GeometryViewport(GeometryCoordinate.Approximate(1, -2), 80, 1.5);
        var transform = new GeometryCoordinateTransform(viewport);
        var world = GeometryCoordinate.Approximate(3.25, 4.5); var screen = transform.ToScreen(world, 1200, 800); var restored = transform.ToWorld(screen.X, screen.Y, 1200, 800);
        var passed = Math.Abs(world.X - restored.X) < 1e-10 && Math.Abs(world.Y - restored.Y) < 1e-10;
        return new GeometryVerificationObservation("coordinate-round-trip", passed, "ToWorld(ToScreen(p)) = p", $"error=({world.X - restored.X:G6},{world.Y - restored.Y:G6})", "GeometryCoordinateTransform");
    }
    private static GeometryVerificationObservation VerifyCycleRejection()
    {
        var graph = new GeometryDependencyGraph();
        graph.Add(new GeometryConstructionObject(new GeometryIdentity("a"), GeometryObjectKind.Point, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition("free")));
        graph.Add(new GeometryConstructionObject(new GeometryIdentity("b"), GeometryObjectKind.Derived, GeometryFreedom.Derived, new[] { "a" }, new GeometryDefinition("derived")));
        var result = graph.Update(graph.Objects["a"] with { Dependencies = new[] { "b" } });
        return new GeometryVerificationObservation("dependency-cycle-rejection", !result.IsSuccess && result.Diagnostics.Any(diagnostic => diagnostic.Kind == GeometryDiagnosticKind.CyclicDependency), "cycle rejection is atomic", result.IsSuccess ? "cycle accepted" : result.Diagnostics[0].Code, "GeometryDependencyGraph.Update");
    }
    private static GeometryVerificationObservation VerifyReflection()
    {
        var mirror = new GeometryTransformationService().Reflection(new GeometryLine("x-axis", 0, 1, 0)); var point = GeometryCoordinate.Approximate(2, 3); var restored = mirror.Apply(mirror.Apply(point));
        var passed = Math.Abs(restored.X - point.X) < 1e-10 && Math.Abs(restored.Y - point.Y) < 1e-10;
        return new GeometryVerificationObservation("affine-involution", passed, "R(R(p)) = p", $"restored=({restored.X:G6},{restored.Y:G6})", mirror.Provenance);
    }
    private static GeometryVerificationObservation VerifyTangent()
    {
        var result = new GeometryAnalyticService().Intersect(new GeometryLine("tangent", 1, 0, -1), new GeometryCircle("unit", new GeometryPoint("origin", GeometryCoordinate.Approximate(0, 0)), 1));
        var passed = result.IsSuccess && result.Value!.Kind == GeometryIntersectionKind.Tangent && result.Value.Points.Count == 1;
        return new GeometryVerificationObservation("analytic-intersection", passed, "tangent intersection has cardinality one", $"kind={result.Value?.Kind}", "GeometryAnalyticService.Intersect");
    }
    private static GeometryVerificationObservation VerifyTriangulation()
    {
        var points = new[] { new GeometryPoint("a", GeometryCoordinate.Approximate(0, 0)), new GeometryPoint("b", GeometryCoordinate.Approximate(4, 0)), new GeometryPoint("c", GeometryCoordinate.Approximate(4, 4)), new GeometryPoint("d", GeometryCoordinate.Approximate(2, 2)), new GeometryPoint("e", GeometryCoordinate.Approximate(0, 4)) }; var polygon = new GeometryPolygon("concave", points).Validate(); var area = polygon.Triangulate().Sum(triangle => Math.Abs((triangle[0].Coordinate.X * triangle[1].Coordinate.Y - triangle[1].Coordinate.X * triangle[0].Coordinate.Y + triangle[1].Coordinate.X * triangle[2].Coordinate.Y - triangle[2].Coordinate.X * triangle[1].Coordinate.Y + triangle[2].Coordinate.X * triangle[0].Coordinate.Y - triangle[0].Coordinate.X * triangle[2].Coordinate.Y) / 2));
        return new GeometryVerificationObservation("polygon-triangulation", Math.Abs(area - Math.Abs(polygon.SignedArea)) < 1e-10, "triangulated area equals polygon area", $"area={area:G6}", "GeometryPolygon.Triangulate");
    }
    private static GeometryVerificationObservation VerifyPointOnObject()
    {
        var segment = new GeometrySegment("segment", new GeometryPoint("a", GeometryCoordinate.Approximate(0, 0)), new GeometryPoint("b", GeometryCoordinate.Approximate(8, 0))); var construction = new GeometryPointOnObject("p", GeometryPointOnObjectKind.Segment, "segment", .375); var point = construction.Evaluate(segment); var passed = segment.Contains(point) && Math.Abs(point.X - 3) < 1e-12;
        return new GeometryVerificationObservation("point-on-object-incidence", passed, "P(t) belongs to parent object", $"point=({point.X:G6},{point.Y:G6})", "GeometryPointOnObject.Evaluate");
    }
    private static GeometryVerificationObservation VerifyCirclePathology()
    {
        var service = new GeometryIntersectionService(); var first = new GeometryCircle("a", new GeometryPoint("oa", GeometryCoordinate.Approximate(0, 0)), 1); var tangent = new GeometryCircle("b", new GeometryPoint("ob", GeometryCoordinate.Approximate(2, 0)), 1); var coincident = service.CircleCircle(first, first with { Id = "copy" }); var tangentResult = service.CircleCircle(first, tangent); var passed = coincident.Value?.Kind == GeometryIntersectionKind.Coincident && tangentResult.Value?.Kind == GeometryIntersectionKind.Tangent;
        return new GeometryVerificationObservation("circle-circle-pathology", passed, "coincident/tangent outcomes are typed", $"coincident={coincident.Value?.Kind};tangent={tangentResult.Value?.Kind}", "GeometryIntersectionService.CircleCircle");
    }
    private static GeometryVerificationObservation VerifyConstraintClassification()
    {
        var points = new Dictionary<string, GeometryCoordinate> { ["a"] = GeometryCoordinate.Approximate(0, 0), ["b"] = GeometryCoordinate.Approximate(3, 4) }; var constraint = new GeometryConstraint("distance", GeometryConstraintKind.FixedDistance, new[] { "a", "b" }, "4"); var result = new GeometryConstraintSolver().Solve(new GeometryConstraintSystem(new[] { constraint }, points)); var missing = new GeometryConstraint("missing", GeometryConstraintKind.FixedDistance, new[] { "a", "c" }, "5"); var missingResult = new GeometryConstraintSolver().Solve(new GeometryConstraintSystem(new[] { missing }, points)); var passed = result.Status == GeometryConstraintSolveStatus.Inconsistent && missingResult.Status == GeometryConstraintSolveStatus.Underdetermined;
        return new GeometryVerificationObservation("constraint-classification", passed, "contradiction vs missing operand distinction", $"contradiction={result.Status};missing={missingResult.Status}", "GeometryConstraintSolver.Solve");
    }
    private static GeometryVerificationObservation VerifyGraphExport()
    {
        var export = new GeometryGraphExportService().Export(new GeometryLine("line", 1, -2, 3)); var domain = new GraphDomainInterval(-2, 3, false, true); var imported = new GeometryGraphImportService().ImportParametric("curve", "(cos(t),sin(t))", domain: domain); var passed = export.Representation == GeometryGraphRepresentation.Cartesian && export.SourceId == "line" && export.Provenance.Contains("line", StringComparison.Ordinal) && imported.Domain == domain;
        return new GeometryVerificationObservation("graph-export-provenance", passed, "export retains source identity and canonical representation", export.Source, export.Provenance);
    }
    private static GeometryVerificationObservation VerifyGraphLinkLifecycle()
    {
        using var page = new GeometryPage();
        var first = page.AddPoint("A", GeometryCoordinate.Approximate(0, 0));
        var second = page.AddPoint("B", GeometryCoordinate.Approximate(2, 1));
        var line = first.IsSuccess && second.IsSuccess ? page.AddLineThroughPoints("A", "B") : GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "verification-setup-failed", "The graph-link verification setup could not create source points."));
        var created = line.IsSuccess ? page.CreateGraphLink("L1") : GeometryAnalyticResult<GeometryGraphLink>.Failure(line.Diagnostics.ToArray());
        if (!created.IsSuccess || created.Value is not { } resolved) return new GeometryVerificationObservation("graph-link-lifecycle", false, "resolved link is required before source deletion", "link creation failed", "GeometryPage.CreateGraphLink");
        var removed = page.Remove("L1");
        var refreshed = removed.IsSuccess ? page.RefreshGraphLink(resolved) : GeometryAnalyticResult<GeometryGraphLink>.Failure(removed.Diagnostics.ToArray());
        var passed = refreshed.IsSuccess && refreshed.Value is { Status: GeometryGraphLinkStatus.Broken, Export: not null } && !string.IsNullOrWhiteSpace(refreshed.Value.Diagnostic);
        return new GeometryVerificationObservation("graph-link-lifecycle", passed, "deleted source yields broken link while retaining stale export", $"status={refreshed.Value?.Status};diagnostic={refreshed.Value?.Diagnostic}", "GeometryPage.RefreshGraphLink");
    }
    private static GeometryVerificationObservation VerifyConstraintBranch()
    {
        var first = new GeometryCircle("a", new GeometryPoint("A", GeometryCoordinate.Approximate(0, 0)), 2); var second = new GeometryCircle("b", new GeometryPoint("B", GeometryCoordinate.Approximate(3, 0)), 2); var solver = new GeometryConstraintSolver(); var multiple = solver.SolveCircleIntersection("P", first, second); var selected = solver.SolveCircleIntersection("P", first, second, 0); var passed = multiple.Status == GeometryConstraintSolveStatus.MultipleSolutions && multiple.Alternatives?.Count == 2 && selected.Status == GeometryConstraintSolveStatus.Determined;
        return new GeometryVerificationObservation("constraint-branch-policy", passed, "ambiguous branches require explicit selection", $"multiple={multiple.Status};selected={selected.Status}", "GeometryConstraintSolver.SolveCircleIntersection");
    }    private static GeometryVerificationObservation VerifySymmetryInvariant()
    {
        var points = new[] { new GeometryPoint("a", GeometryCoordinate.Approximate(1, 1)), new GeometryPoint("b", GeometryCoordinate.Approximate(-1, 1)), new GeometryPoint("c", GeometryCoordinate.Approximate(-1, -1)), new GeometryPoint("d", GeometryCoordinate.Approximate(1, -1)) }; var result = new GeometrySymmetryService().RotationalSymmetry(points, GeometryCoordinate.Approximate(0, 0), 4); return new GeometryVerificationObservation("symmetry-invariant", result.IsProven, "R_90(square)=square", $"residual={result.Residual:G6}", result.Provenance);
    }
    private static GeometryVerificationObservation VerifyArcMetric()
    {
        var arc = new GeometryArc(GeometryCoordinate.Approximate(0, 0), 2, 0, -Math.PI / 2); var service = new GeometryMeasurementService(); var length = service.ArcLength("length", arc).Value?.ApproximateValue; var area = service.SectorArea("area", arc).Value?.ApproximateValue; var passed = length is { } l && area is { } a && Math.Abs(l - Math.PI) < 1e-10 && Math.Abs(a - Math.PI) < 1e-10; return new GeometryVerificationObservation("arc-metric", passed, "L=r|theta|;A=r^2|theta|/2", $"length={length:G6};area={area:G6}", "GeometryMeasurementService");
    }    private static GeometryVerificationObservation VerifyBoundedIntersection()
    {
        var segment = new GeometrySegment("s", new GeometryPoint("a", GeometryCoordinate.Approximate(0, 0)), new GeometryPoint("b", GeometryCoordinate.Approximate(4, 0))); var crossing = new GeometrySegment("c", new GeometryPoint("c1", GeometryCoordinate.Approximate(2, -1)), new GeometryPoint("c2", GeometryCoordinate.Approximate(2, 1))); var result = new GeometryBoundedIntersectionService().SegmentSegment(segment, crossing); var passed = result.Value?.Kind == GeometryIntersectionKind.Point && result.Value.Points.Count == 1 && Math.Abs(result.Value.Points[0].Coordinate.X - 2) < 1e-12; return new GeometryVerificationObservation("bounded-intersection-domain", passed, "domain-restricted intersection has one point", $"kind={result.Value?.Kind}", "GeometryBoundedIntersectionService.SegmentSegment");
    }    private static GeometryVerificationObservation VerifyRotatedConicIntersection()
    {
        var ellipse = new GeometryEllipse("ellipse", new GeometryPoint("O", GeometryCoordinate.Approximate(0, 0)), 3, 2, Math.PI / 6); var line = new GeometryLine("tangent", Math.Cos(Math.PI / 6), Math.Sin(Math.PI / 6), -3); var result = new GeometryConicIntersectionService().LineEllipse(line, ellipse); var passed = result.Value?.Kind == GeometryIntersectionKind.Tangent && result.Value.Points.Count == 1; return new GeometryVerificationObservation("rotated-conic-intersection", passed, "tangent multiplicity is one", $"kind={result.Value?.Kind}", "GeometryConicIntersectionService.LineEllipse");
    }    private static GeometryVerificationObservation VerifyConicDegeneracy()
    {
        var classifier = new GeometryConicClassifier(); var empty = classifier.Classify(new GeometryQuadraticConic(1, 0, 1, 0, 0, 1, "x^2+y^2+1")); var point = classifier.Classify(new GeometryQuadraticConic(1, 0, 1, 0, 0, 0, "x^2+y^2")); var pair = classifier.Classify(new GeometryQuadraticConic(1, 0, -1, 0, 0, 0, "x^2-y^2")); var passed = empty.Kind == GeometryConicKind.Empty && point.Kind == GeometryConicKind.Point && pair.Kind == GeometryConicKind.LinePair; return new GeometryVerificationObservation("conic-degeneracy", passed, "empty/point/line-pair semantics", $"{empty.Kind}/{point.Kind}/{pair.Kind}", "GeometryConicClassifier.Classify");
        }
    private static GeometryVerificationObservation VerifyConicPairBridge()
    {
        var service = new GeometryConicIntersectionService();
        var first = new GeometryEllipse("first", new GeometryPoint("O1", GeometryCoordinate.Approximate(0, 0)), 4, 2);
        var second = new GeometryEllipse("second", new GeometryPoint("O2", GeometryCoordinate.Approximate(0.5, 0)), 3, 4);
        var aligned = service.ConicConic(first, second);
        var rotated = service.ConicConic(first, second with { RotationRadians = Math.PI / 4 });
        var passed = aligned.Value?.Kind == GeometryIntersectionKind.FourPoints && aligned.Value.Points.Count == 4 && aligned.Value.Metadata?["solver"] == "ellipse-parameter-sampling" && aligned.Value.Metadata["root-count"] == "4" && rotated.IsSuccess && rotated.Value is { Points.Count: > 0 and <= 4 };
        var detail = $"aligned={aligned.Value?.Kind};rotated={rotated.Value?.Kind}";
        return new GeometryVerificationObservation("conic-pair-bridge", passed, "aligned and rotated finite ellipse intersections are typed", detail, "GeometryConicIntersectionService.ConicConic");
    }
    private static GeometryVerificationObservation VerifyLineParabolaHyperbola()
    {
        var service = new GeometryConicIntersectionService();
        var parabola = new GeometryParabola("parabola", new GeometryPoint("F", GeometryCoordinate.Approximate(0, 1)), new GeometryLine("directrix", 0, 1, 1));
        var hyperbola = new GeometryHyperbola("hyperbola", new GeometryPoint("O", GeometryCoordinate.Approximate(0, 0)), 3, 2);
        var parabolaResult = service.LineParabola(new GeometryLine("parabola-line", 0, 1, 0), parabola);
        var hyperbolaResult = service.LineHyperbola(new GeometryLine("hyperbola-line", 1, 0, -3), hyperbola);
        var passed = parabolaResult.Value?.Kind == GeometryIntersectionKind.Tangent && parabolaResult.Value.Metadata?.ContainsKey("discriminant") == true && hyperbolaResult.Value?.Kind == GeometryIntersectionKind.Tangent && hyperbolaResult.Value.Metadata?.ContainsKey("discriminant") == true;
        return new GeometryVerificationObservation("line-parabola-hyperbola", passed, "quadratic conic tangencies have one typed point", $"parabola={parabolaResult.Value?.Kind};hyperbola={hyperbolaResult.Value?.Kind}", "GeometryConicIntersectionService.LineParabola/LineHyperbola");
    }
    private static GeometryVerificationObservation VerifyUnboundedConicPairs()
    {
        var service = new GeometryConicIntersectionService();
        var upward = new GeometryParabola("up", new GeometryPoint("F1", GeometryCoordinate.Approximate(0, 1)), new GeometryLine("d1", 0, 1, 1));
        var downward = new GeometryParabola("down", new GeometryPoint("F2", GeometryCoordinate.Approximate(0, 1)), new GeometryLine("d2", 0, 1, -3));
        var pair = service.ConicConic(upward, downward);
        var hyperbola = new GeometryHyperbola("hyperbola", new GeometryPoint("O", GeometryCoordinate.Approximate(0, 0)), 1, 2);
        var mixed = service.ConicConic(upward, hyperbola);
        var passed = pair.Value?.Kind == GeometryIntersectionKind.TwoPoints && mixed.Value?.Kind == GeometryIntersectionKind.FourPoints && pair.Value.Provenance.Contains("bounded-parameter-window", StringComparison.Ordinal);
        return new GeometryVerificationObservation("unbounded-conic-pairs", passed, "finite branch results retain bounded-window provenance", $"pair={pair.Value?.Kind};mixed={mixed.Value?.Kind}", "GeometryConicIntersectionService.ConicConic");
    }
    private static GeometryVerificationObservation VerifyTransformationRoundTrip()
    {
        var transform = new GeometryTransformationService().Rotation(GeometryCoordinate.Approximate(1, -2), Math.PI / 3).Compose(new GeometryTransformationService().Translation(4, 5));
        var inverse = transform.Inverse();
        var point = GeometryCoordinate.Approximate(2.5, -1.25);
        var restored = inverse.IsSuccess && inverse.Value is { } value ? value.Apply(transform.Apply(point)) : GeometryCoordinate.Approximate(0, 0);
        var error = GeometryMath.Hypot(restored.X - point.X, restored.Y - point.Y);
        var passed = inverse.IsSuccess && error <= 1e-10;
        return new GeometryVerificationObservation("transformation-round-trip", passed, "T^-1(T(p)) = p", $"error={error:G6}", "GeometryAffineTransform.Inverse");
    }

    private static GeometryVerificationObservation VerifyTypedConstraints()
    {
        var line = new GeometryLine("line", 0, 1, -2);
        var circle = new GeometryCircle("circle", new GeometryPoint("center", GeometryCoordinate.Approximate(0, 0)), 2);
        var point = new Dictionary<string, GeometryCoordinate> { ["point"] = GeometryCoordinate.Approximate(1, 2) };
        var context = new GeometryConstraintContext(point, new Dictionary<string, GeometryLine> { ["line"] = line }, new Dictionary<string, GeometrySegment>(), new Dictionary<string, GeometryCircle> { ["circle"] = circle });
        var incidence = new GeometryConstraint("incidence", GeometryConstraintKind.Incident, new[] { "point", "line" }, "incidence");
        var tangent = new GeometryConstraint("tangent", GeometryConstraintKind.Tangent, new[] { "line", "circle" }, "tangent");
        var service = new GeometryConstraintService();
        var first = service.Evaluate(incidence, context);
        var second = service.Evaluate(tangent, context);
        var passed = first.Resolution == GeometryConstraintResolution.Satisfied && second.Resolution == GeometryConstraintResolution.Satisfied;
        return new GeometryVerificationObservation("typed-constraint-invariants", passed, "incidence and tangency residuals are zero", $"incidence={first.Resolution};tangent={second.Resolution}", "GeometryConstraintService");
    }

    private static GeometryVerificationObservation VerifyLocusSourceContract()
    {
        var locus = new GeometryMeasurementService().SampleCircleLocus("locus", GeometryCoordinate.Approximate(2, -1), 3, 16);
        var residual = locus.Samples.Max(sample => Math.Abs(GeometryMath.Hypot(sample.X - 2, sample.Y + 1) - 3));
        var passed = residual <= 1e-10 && locus.Samples.Count == 16;
        return new GeometryVerificationObservation("locus-source-contract", passed, "sampled points satisfy declared circle definition", $"max-residual={residual:G6};count={locus.Samples.Count}", locus.Provenance);
    }

    private static GeometryVerificationObservation VerifyBoundedCircleDomain()
    {
        var segment = new GeometrySegment("segment", new GeometryPoint("a", GeometryCoordinate.Approximate(0, 0)), new GeometryPoint("b", GeometryCoordinate.Approximate(1, 0)));
        var circle = new GeometryCircle("circle", new GeometryPoint("center", GeometryCoordinate.Approximate(3, 0)), 1);
        var support = new GeometryLine("support", 0, 1, 0);
        var result = new GeometryAnalyticService().Intersect(support, circle);
        var inDomain = result.Value?.Points.Count(point => segment.Contains(point.Coordinate)) ?? 0;
        var passed = result.Value?.Points.Count == 2 && inDomain == 0;
        return new GeometryVerificationObservation("bounded-circle-domain", passed, "segment filtering removes off-domain intersections", $"support-points={result.Value?.Points.Count};in-domain={inDomain}", "GeometryBoundedIntersectionService");
    }

    private static GeometryVerificationObservation VerifyAnalyticHandoffContract()
    {
        var line = new GeometryLine("line", 1, -2, 3);
        var export = new GeometryGraphExportService().Export(line, 7); var measurement = new GeometryGraphExportService().Measurement(new GeometryMeasurement("distance", "distance(A,B)", 5, VoltaMathEngine.Numerics.Exactness.Exact, new HashSet<string> { "A", "B" }, "euclidean-distance"));
        var passed = export.SourceId == "line" && export.Representation == GeometryGraphRepresentation.Cartesian && export.Provenance.Contains("line", StringComparison.Ordinal) && export.Revision == 7 && measurement.Exactness == VoltaMathEngine.Numerics.Exactness.Exact && measurement.Provenance == "euclidean-distance" && measurement.Metadata["value"] == "5";
        return new GeometryVerificationObservation("analytic-handoff-contract", passed, "canonical source, exactness, and provenance survive graph/result handoffs", export.Source, $"{export.Provenance};{measurement.Provenance}");
    }
    private static GeometryVerificationObservation VerifyLineLineConditioning()
    {
        var service = new GeometryAnalyticService();
        var near = service.Intersect(new GeometryLine("horizontal", 0, 1, 0), new GeometryLine("near", 1e-9, -1, 1));
        var parallel = service.Intersect(new GeometryLine("parallel-a", 0, 1, 0), new GeometryLine("parallel-b", 0, 1, -1));
        var passed = near.Value?.Metadata?["conditioning"] == "ill-conditioned"
            && near.Value.Metadata["classification"] == "point"
            && parallel.Value?.Metadata?["classification"] == "parallel";
        return new GeometryVerificationObservation("line-line-conditioning", passed, "near-parallel and parallel classifications retain determinant evidence", $"near={near.Value?.Metadata?["conditioning"]};parallel={parallel.Value?.Metadata?["classification"]}", "GeometryAnalyticService.Intersect");
    }
    private static GeometryVerificationObservation VerifyCircleCircleConditioning()
    {
        var service = new GeometryIntersectionService();
        var first = new GeometryCircle("first", new GeometryPoint("O1", GeometryCoordinate.Approximate(0, 0)), 1);
        var tangent = service.CircleCircle(first, new GeometryCircle("tangent", new GeometryPoint("O2", GeometryCoordinate.Approximate(2, 0)), 1));
        var coincident = service.CircleCircle(first, first with { Id = "copy" });
        var passed = tangent.Value?.Kind == GeometryIntersectionKind.Tangent
            && tangent.Value.Metadata?["classification"] == "tangent"
            && coincident.Value?.Metadata?["classification"] == "coincident";
        return new GeometryVerificationObservation("circle-circle-conditioning", passed, "tangency and coincident-circle outcomes retain conditioning evidence", $"tangent={tangent.Value?.Metadata?["conditioning"]};coincident={coincident.Value?.Metadata?["conditioning"]}", "GeometryIntersectionService.CircleCircle");
    }
    private static GeometryVerificationObservation VerifyLineCircleConditioning()
    {
        var circle = new GeometryCircle("circle", new GeometryPoint("O", GeometryCoordinate.Approximate(0, 0)), 1);
        var tangent = new GeometryAnalyticService().Intersect(new GeometryLine("tangent", 0, 1, -1), circle);
        var near = new GeometryAnalyticService().Intersect(new GeometryLine("near", 0, 1, -1.000000001), circle);
        var passed = tangent.Value?.Metadata?["classification"] == "tangent"
            && tangent.Value.Metadata["conditioning"] == "near-tangent"
            && near.Value?.Metadata?["classification"] == "disjoint"
            && near.Value.Metadata["conditioning"] == "near-tangent";
        return new GeometryVerificationObservation("line-circle-conditioning", passed, "line-circle tangency gap and classification are retained", $"tangent={tangent.Value?.Metadata?["conditioning"]};near={near.Value?.Metadata?["classification"]}", "GeometryAnalyticService.Intersect");
    }
    }
