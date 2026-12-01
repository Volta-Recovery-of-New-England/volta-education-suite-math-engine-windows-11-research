using System.Numerics;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed class Graph3DGeometrySampler
{
    private readonly Graph3DExpressionEvaluator _evaluator;
    public Graph3DGeometrySampler(IMathApplicationService application) => _evaluator = new(application);
    public Graph3DGenerationResult<Graph3DMesh> SampleExplicitGrid(Graph3DExplicitSurface surface, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var diagnostics = new List<GraphDiagnostic>(); var patches = new List<IReadOnlyList<Graph3DMeshVertex>>(); var triangles = new List<(int A, int B, int C)>(); var vertices = new List<Graph3DMeshVertex>();
        var definedSampleCount = 0; var undefinedSampleCount = 0;
        var nx = Math.Max(2, (int)Math.Sqrt(settings.MaximumSurfaceCells)); var ny = nx; var cells = 0; var curvature = false; var variation = false; var discontinuity = false;
        var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue;
        var grid = new (Graph3DPoint? Point, GraphDiagnostic? Diagnostic)[nx + 1, ny + 1];
        for (var iy = 0; iy <= ny; iy++) for (var ix = 0; ix <= nx; ix++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var x = x0 + (x1 - x0) * ix / nx; var y = y0 + (y1 - y0) * iy / ny;
            if (!surface.Domain.Contains(x, y)) { undefinedSampleCount++; grid[ix, iy] = (null, new(GraphDiagnosticKind.DomainExhausted, "graph3d.domain-excluded", "The sample is outside the declared domain.")); continue; }
            var evaluated = EvaluateSurface(surface, x, y, context); if (evaluated.Point is null) undefinedSampleCount++; else definedSampleCount++; grid[ix, iy] = (evaluated.Point, evaluated.Diagnostic); if (evaluated.Diagnostic is not null && evaluated.Diagnostic.Kind == GraphDiagnosticKind.EvaluationFailure) diagnostics.Add(evaluated.Diagnostic);
        }
        var domainIntersection = CreateDomainIntersection(surface, context, definedSampleCount, undefinedSampleCount, diagnostics);
        if (!grid.Cast<(Graph3DPoint? Point, GraphDiagnostic? Diagnostic)>().Any(item => item.Point is not null)) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.domain-empty", "The requested domain has no real evaluated intersection.")); domainIntersection = CreateDomainIntersection(surface, context, definedSampleCount, undefinedSampleCount, diagnostics); return new(null, diagnostics, surface.Revision, true, DomainIntersection: domainIntersection); }
        for (var iy = 0; iy < ny; iy++) for (var ix = 0; ix < nx; ix++)
        {
            cancellationToken.ThrowIfCancellationRequested(); if (++cells > settings.MaximumSurfaceCells) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.surface-budget", "The bounded 3D surface detail budget was exhausted.")); goto Finished; }
            var a = grid[ix, iy].Point; var b = grid[ix + 1, iy].Point; var c = grid[ix, iy + 1].Point; var d = grid[ix + 1, iy + 1].Point;
            if (a is null || b is null || c is null || d is null) { discontinuity = true; continue; }
            var local = new[] { a.Value, b.Value, c.Value, d.Value }; var start = vertices.Count; vertices.AddRange(local.Select(point => new Graph3DMeshVertex(point, SourceId: surface.Id))); triangles.Add((start, start + 1, start + 2)); triangles.Add((start + 1, start + 3, start + 2));
            var variationValue = Math.Abs(a.Value.Z - d.Value.Z) + Math.Abs(b.Value.Z - c.Value.Z); variation |= variationValue > settings.VariationThreshold; curvature |= Math.Abs(a.Value.Z - b.Value.Z - c.Value.Z + d.Value.Z) > settings.CurvatureThreshold;
        }
    Finished:
        if (vertices.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.no-mesh", "No finite mesh patch could be generated."));
        patches.Add(vertices.ToArray()); var evidence = new Graph3DRefinementEvidence(curvature, false, variation, discontinuity, 0, cells);
        return new(new Graph3DMesh(vertices, triangles, patches, diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence, domainIntersection);
    }
    public Graph3DGenerationResult<Graph3DMesh> SampleExplicit(Graph3DExplicitSurface surface, Graph3DDetailProfile? profile = null, IProgress<Graph3DSampleProgress>? progress = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        try { return SampleExplicitCore(surface, settings, context, cancellationToken, progress); }
        catch (OutOfMemoryException)
        {
            var diagnostic = new GraphDiagnostic(GraphDiagnosticKind.BudgetExhausted, "graph3d.surface-out-of-memory", "The requested detail level exceeded available memory; reduce the surface-cell budget or refinement depth.");
            return new(null, [diagnostic], surface.Revision, true);
        }
    }
    private Graph3DGenerationResult<Graph3DMesh> SampleExplicitCore(Graph3DExplicitSurface surface, Graph3DDetailProfile settings, EvaluationContext context, CancellationToken cancellationToken, IProgress<Graph3DSampleProgress>? progress)
    {
        var diagnostics = new List<GraphDiagnostic>(); var vertices = new List<Graph3DMeshVertex>(); var triangles = new List<(int A, int B, int C)>(); var patches = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var samples = new Dictionary<(long X, long Y), (Graph3DPoint? Point, GraphDiagnostic? Diagnostic)>(); var queue = new Queue<(double X0, double X1, double Y0, double Y1, int Depth)>();
        var definedSampleCount = 0; var undefinedSampleCount = 0;
        var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue; queue.Enqueue((x0, x1, y0, y1, 0));
        var cellsVisited = 0; var refinementDepth = 0; var curvature = false; var variation = false; var discontinuity = false; var budgetReported = false; var resolutionReported = false;
        var levelVisited = new int[settings.MaximumRefinementDepth + 1]; var levelWanted = new int[settings.MaximumRefinementDepth + 1]; var levelRefused = new int[settings.MaximumRefinementDepth + 1];
        var stopwatch = progress is null ? null : System.Diagnostics.Stopwatch.StartNew(); var lastProgressReport = 0L;
        (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Sample(double x, double y)
        {
            var key = (BitConverter.DoubleToInt64Bits(x), BitConverter.DoubleToInt64Bits(y));
            if (samples.TryGetValue(key, out var value)) return value;
            value = !surface.Domain.Contains(x, y) ? (null, new(GraphDiagnosticKind.DomainExhausted, "graph3d.domain-excluded", "The sample is outside the declared domain.")) : EvaluateSurface(surface, x, y, context);
            if (value.Point is null) undefinedSampleCount++; else definedSampleCount++;
            samples[key] = value; return value;
        }
        // True when f changes sign along p-q by passing through a pole rather than through zero: bisecting toward the sign change, a continuous function's values
        // at the bracket shrink toward zero, while near a pole they grow (or the function is undefined there).
        bool PoleOnEdge(Graph3DPoint p, Graph3DPoint q)
        {
            if (!(p.Z > 0 && q.Z < 0 || p.Z < 0 && q.Z > 0)) return false;
            var (lo, hi) = (p, q); var start = Math.Min(Math.Abs(p.Z), Math.Abs(q.Z));
            for (var k = 0; k < 12; k++)
            {
                if (Sample((lo.X + hi.X) / 2, (lo.Y + hi.Y) / 2).Point is not { } m) return true;
                if (m.Z == 0) return false;
                if (k == 0 && Math.Abs(m.Z) <= start) return false;
                if (Math.Sign(m.Z) == Math.Sign(lo.Z)) lo = m; else hi = m;
            }
            return Math.Min(Math.Abs(lo.Z), Math.Abs(hi.Z)) > start;
        }
        // A coarse cell can look flat because its nine samples happen to agree (an odd function such as x*exp(-x^2-y^2) is zero on every axis and corner),
        // so every cell is split a few times before its samples are trusted to say the surface is flat there.
        var minimumDepth = MinimumDepth(settings);
        while (queue.Count > 0)
        {
            cancellationToken.ThrowIfCancellationRequested(); var cell = queue.Dequeue(); cellsVisited++; refinementDepth = Math.Max(refinementDepth, cell.Depth); var overBudget = cellsVisited > settings.MaximumSurfaceCells; if (overBudget && !budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.surface-budget", "The bounded 3D surface detail budget was exhausted.")); budgetReported = true; }
            if (stopwatch is not null && cellsVisited - lastProgressReport >= 2_000) { progress!.Report(new Graph3DSampleProgress(cellsVisited, stopwatch.ElapsedMilliseconds)); lastProgressReport = cellsVisited; }
            var xm = (cell.X0 + cell.X1) / 2;
            var ym = (cell.Y0 + cell.Y1) / 2;
            var bottomMidpoint = Sample(xm, cell.Y0);
            var rightMidpoint = Sample(cell.X1, ym);
            var topMidpoint = Sample(xm, cell.Y1);
            var leftMidpoint = Sample(cell.X0, ym);
            var a = Sample(cell.X0, cell.Y0);
            var b = Sample(cell.X1, cell.Y0);
            var c = Sample(cell.X0, cell.Y1);
            var d = Sample(cell.X1, cell.Y1);
            var center = Sample(xm, ym);
            var values = new[]
            {
                a.Point, b.Point, c.Point, d.Point, center.Point,
                bottomMidpoint.Point, rightMidpoint.Point, topMidpoint.Point, leftMidpoint.Point
            };

            var (invalid, localVariation, localCurvature, localJump, wantsSplit) = SplitTest(values, cell.Depth, minimumDepth, settings);
            variation |= localVariation; curvature |= localCurvature; discontinuity |= invalid || localJump;
            levelVisited[cell.Depth]++; if (wantsSplit) levelWanted[cell.Depth]++;
            var shouldRefine = !overBudget && cell.Depth < settings.MaximumRefinementDepth && wantsSplit;
            // The budget bounds every cell the run will visit: those already visited, those queued and the four children. Counting only the queue let a
            // run visit close to twice its budget, so the cell count shown before a run understated the real one.
            if (shouldRefine && cellsVisited + queue.Count + 4 <= settings.MaximumSurfaceCells)
            {
                var xmid = (cell.X0 + cell.X1) / 2; var ymid = (cell.Y0 + cell.Y1) / 2; queue.Enqueue((cell.X0, xmid, cell.Y0, ymid, cell.Depth + 1)); queue.Enqueue((xmid, cell.X1, cell.Y0, ymid, cell.Depth + 1)); queue.Enqueue((cell.X0, xmid, ymid, cell.Y1, cell.Depth + 1)); queue.Enqueue((xmid, cell.X1, ymid, cell.Y1, cell.Depth + 1)); continue;
            }
            if (shouldRefine) levelRefused[cell.Depth]++;
            if (shouldRefine && !budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.surface-budget", "The bounded 3D surface detail budget was exhausted.")); budgetReported = true; }
            if (a.Point is not { } ap || b.Point is not { } bp || c.Point is not { } cp || d.Point is not { } dp || center.Point is null) { if (invalid) diagnostics.AddRange(new[] { a.Diagnostic, b.Diagnostic, c.Diagnostic, d.Diagnostic, center.Diagnostic }.OfType<GraphDiagnostic>().Where(diagnostic => diagnostic.Kind is GraphDiagnosticKind.EvaluationFailure or GraphDiagnosticKind.DomainExhausted)); continue; }
            void AddLeaf(Graph3DPoint p00, Graph3DPoint p10, Graph3DPoint p01, Graph3DPoint p11)
            {
                var start = vertices.Count; var leaf = new[] { new Graph3DMeshVertex(p00, SourceId: surface.Id), new Graph3DMeshVertex(p10, SourceId: surface.Id), new Graph3DMeshVertex(p01, SourceId: surface.Id), new Graph3DMeshVertex(p11, SourceId: surface.Id) }; vertices.AddRange(leaf); triangles.Add((start, start + 1, start + 2)); triangles.Add((start + 1, start + 3, start + 2)); patches.Add(leaf);
            }
            // A cell that still bends or varies when refinement has stopped has already been sampled at its centre and edge midpoints. Those five points are
            // drawn as four quarter cells instead of being thrown away, and the page is told that the surface changes faster than the refinement could follow.
            var stillChanging = localCurvature || localVariation || localJump;
            if (stillChanging && center.Point is { } mp && bottomMidpoint.Point is { } bm && rightMidpoint.Point is { } rm && topMidpoint.Point is { } tm && leftMidpoint.Point is { } lm)
            {
                // A quarter whose edge crosses a pole (tan, sec, 1/x) is left out rather than drawn as a wall joining +large to -large.
                foreach (var (q00, q10, q01, q11) in new[] { (ap, bm, lm, mp), (bm, bp, mp, rm), (lm, mp, cp, tm), (mp, rm, tm, dp) })
                {
                    if (PoleOnEdge(q00, q10) || PoleOnEdge(q10, q11) || PoleOnEdge(q11, q01) || PoleOnEdge(q01, q00) || PoleOnEdge(q10, q01)) { discontinuity = true; continue; }
                    AddLeaf(q00, q10, q01, q11);
                }
                if (!overBudget && cell.Depth >= settings.MaximumRefinementDepth && !resolutionReported && (localCurvature || localVariation) && Undersampled(ap, bp, cp, dp, mp, bm, rm, tm, lm, settings.CurvatureThreshold))
                {
                    diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.surface-resolution", "The surface changes faster than the finest refinement can follow, so some of its detail may be missing or aliased. A higher detail setting or a smaller window draws more of it."));
                    resolutionReported = true;
                }
                continue;
            }
            AddLeaf(ap, bp, cp, dp);
        }
        progress?.Report(new Graph3DSampleProgress(cellsVisited, stopwatch?.ElapsedMilliseconds ?? 0));
        var domainIntersection = CreateDomainIntersection(surface, context, definedSampleCount, undefinedSampleCount, diagnostics);
        if (vertices.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.domain-empty", "The requested domain has no real evaluated intersection.")); domainIntersection = CreateDomainIntersection(surface, context, definedSampleCount, undefinedSampleCount, diagnostics); return new(null, diagnostics, surface.Revision, true, DomainIntersection: domainIntersection); }
        var levels = Enumerable.Range(0, refinementDepth + 1).Select(depth => new Graph3DRefinementLevel(depth, levelVisited[depth], levelWanted[depth], levelRefused[depth])).ToArray();
        var evidence = new Graph3DRefinementEvidence(curvature, false, variation, discontinuity, refinementDepth, cellsVisited, levels);
        return new(new Graph3DMesh(vertices, triangles, patches, diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence, domainIntersection);
    }

    // Every cell is split down to this depth before its samples are trusted to say the surface is flat there.
    private static int MinimumDepth(Graph3DDetailProfile settings)
    {
        var minimumDepth = 0;
        while (minimumDepth < 4 && minimumDepth < settings.MaximumRefinementDepth && Math.Pow(4, minimumDepth + 1) <= settings.MaximumSurfaceCells / 2d) minimumDepth++;
        return minimumDepth;
    }

    // Whether a cell asks to be split, from its four corners (values[0..3]: bottom left, bottom right, top left, top right), centre and four edge
    // midpoints (bottom, right, top, left). The decision reads only the cell's own nine samples, which is what lets the workload estimate below sample it.
    private static (bool Invalid, bool Variation, bool Curvature, bool Jump, bool WantsSplit) SplitTest(Graph3DPoint?[] values, int depth, int minimumDepth, Graph3DDetailProfile settings)
    {
        var invalid = values.Any(point => point is null);
        var finite = values.Where(point => point is not null).Select(point => point!.Value.Z).ToArray();
        var range = finite.Length > 0 ? finite.Max() - finite.Min() : 0;
        var localVariation = range > settings.VariationThreshold;
        var localCurvature = values[0] is { } av && values[1] is { } bv && values[2] is { } cv && values[3] is { } dv
            && (Math.Abs(av.Z - bv.Z - cv.Z + dv.Z) > settings.CurvatureThreshold
                || HasDirectionalCurvature(av, bv, cv, dv, values[5], values[6], values[7], values[8], settings.CurvatureThreshold));
        var localJump = finite.Length > 1 && range > settings.DiscontinuityJump;
        var wantsSplit = depth < minimumDepth || localCurvature || localVariation || localJump || invalid && finite.Length > 0;
        return (invalid, localVariation, localCurvature, localJump, wantsSplit);
    }

    /// <summary>
    /// Estimates how many cells <see cref="SampleExplicit"/> will visit with this profile, without drawing anything. Each depth is walked breadth first
    /// with the run's own split test. While a depth holds at most <paramref name="sampleWidth"/> cells every cell is tested and the count is exact; past
    /// that a fixed-seed uniform sample of that many cells stands in for the depth, each carrying the number of real cells it represents, so the count at
    /// every depth is an unbiased estimate. The total stops at the budget, which a run never exceeds.
    /// </summary>
    internal (long Cells, bool Exact) EstimateVisitedCells(Graph3DExplicitSurface surface, Graph3DDetailProfile profile, int sampleWidth, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = profile.Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var samples = new Dictionary<(long X, long Y), Graph3DPoint?>();
        Graph3DPoint? Sample(double x, double y)
        {
            var key = (BitConverter.DoubleToInt64Bits(x), BitConverter.DoubleToInt64Bits(y));
            if (samples.TryGetValue(key, out var value)) return value;
            value = surface.Domain.Contains(x, y) ? EvaluateSurface(surface, x, y, context).Point : null;
            samples[key] = value; return value;
        }
        var minimumDepth = MinimumDepth(settings); var random = new Random(0x5EED); var exact = true; var total = 0d;
        var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue;
        var level = new List<(double X0, double X1, double Y0, double Y1, double Weight)> { (x0, x1, y0, y1, 1d) };
        for (var depth = 0; level.Count > 0; depth++)
        {
            total += level.Sum(cell => cell.Weight);
            if (total >= settings.MaximumSurfaceCells) return (settings.MaximumSurfaceCells, false);
            if (depth >= settings.MaximumRefinementDepth) break;
            var children = new List<(double X0, double X1, double Y0, double Y1, double Weight)>();
            foreach (var cell in level)
            {
                cancellationToken.ThrowIfCancellationRequested();
                var xm = (cell.X0 + cell.X1) / 2; var ym = (cell.Y0 + cell.Y1) / 2;
                var values = new[] { Sample(cell.X0, cell.Y0), Sample(cell.X1, cell.Y0), Sample(cell.X0, cell.Y1), Sample(cell.X1, cell.Y1), Sample(xm, ym), Sample(xm, cell.Y0), Sample(cell.X1, ym), Sample(xm, cell.Y1), Sample(cell.X0, ym) };
                if (!SplitTest(values, depth, minimumDepth, settings).WantsSplit) continue;
                children.Add((cell.X0, xm, cell.Y0, ym, cell.Weight)); children.Add((xm, cell.X1, cell.Y0, ym, cell.Weight));
                children.Add((cell.X0, xm, ym, cell.Y1, cell.Weight)); children.Add((xm, cell.X1, ym, cell.Y1, cell.Weight));
            }
            if (children.Count > sampleWidth)
            {
                // Each child is kept with the same chance, so scaling the kept ones by the inverse of that chance keeps the depth's count unbiased.
                exact = false; var scale = (double)children.Count / sampleWidth;
                for (var i = 0; i < sampleWidth; i++) { var j = random.Next(i, children.Count); (children[i], children[j]) = (children[j], children[i]); }
                children = children.Take(sampleWidth).Select(child => child with { Weight = child.Weight * scale }).ToList();
            }
            level = children;
        }
        return ((long)Math.Round(total), exact);
    }

    /// <summary>True when a cell's centre differs from the mean of its corners, or of its edge midpoints, by more than half the cell's range: the sign that a
    /// wave shorter than the cell is passing through it.</summary>
    private static bool Undersampled(Graph3DPoint a, Graph3DPoint b, Graph3DPoint c, Graph3DPoint d, Graph3DPoint center, Graph3DPoint bottom, Graph3DPoint right, Graph3DPoint top, Graph3DPoint left, double threshold)
    {
        var all = new[] { a.Z, b.Z, c.Z, d.Z, center.Z, bottom.Z, right.Z, top.Z, left.Z };
        var range = all.Max() - all.Min();
        if (!(range > threshold)) return false;
        var bilinear = (a.Z + b.Z + c.Z + d.Z) / 4;
        var edges = (bottom.Z + right.Z + top.Z + left.Z) / 4;
        return Math.Abs(center.Z - bilinear) > range / 2 || Math.Abs(center.Z - edges) > range / 2;
    }

    private static bool HasDirectionalCurvature(
        Graph3DPoint bottomLeft,
        Graph3DPoint bottomRight,
        Graph3DPoint topLeft,
        Graph3DPoint topRight,
        Graph3DPoint? bottomMidpoint,
        Graph3DPoint? rightMidpoint,
        Graph3DPoint? topMidpoint,
        Graph3DPoint? leftMidpoint,
        double threshold)
    {
        return bottomMidpoint is { } bottom && Math.Abs(bottom.Z - (bottomLeft.Z + bottomRight.Z) / 2) > threshold
            || rightMidpoint is { } right && Math.Abs(right.Z - (bottomRight.Z + topRight.Z) / 2) > threshold
            || topMidpoint is { } top && Math.Abs(top.Z - (topLeft.Z + topRight.Z) / 2) > threshold
            || leftMidpoint is { } left && Math.Abs(left.Z - (bottomLeft.Z + topLeft.Z) / 2) > threshold;
    }

    private static Graph3DDomainIntersectionEvidence CreateDomainIntersection(Graph3DExplicitSurface surface, EvaluationContext context, int definedSampleCount, int undefinedSampleCount, IReadOnlyList<GraphDiagnostic> diagnostics)
    {
        var parsed = surface.Branches is not { Count: > 0 } ? new MathExpressionParser().Parse(surface.Expression) : null;
        var analysis = parsed is { IsSuccess: true, Expression: not null } ? ExpressionDomainAnalyzer.Analyze(parsed.Expression, context.DomainPreference) : DomainAnalysisResult.Unknown;
        var restrictions = analysis.Restrictions.Select(restriction => new Graph3DDomainRestrictionEvidence(restriction.Kind.ToString(), ExpressionSourceSerializer.Serialize(restriction.Expression))).ToArray();
        return new(new Graph3DRectangularDomain(surface.Domain.X, surface.Domain.Y), definedSampleCount == 0, definedSampleCount, undefinedSampleCount, analysis.IsKnown, diagnostics.ToArray(), restrictions);
    }

    /// <summary>The smallest cell budget and refinement depth an implicit surface should be drawn with, whatever the detail level.</summary>
    public const int ImplicitMinimumCells = 2_048, ImplicitMinimumDepth = 5;

    /// <summary>
    /// The profile to draw an implicit surface with at a chosen detail level. A level set fills a volume, so a cell budget sized for a draft surface (128 cells,
    /// a 2-a-side grid) breaks it into disconnected blobs; implicit surfaces get at least the Balanced budget and depth, still only a few thousand evaluations.
    /// <see cref="SampleImplicit"/> itself honours whatever budget it is given.
    /// </summary>
    public static Graph3DDetailProfile ImplicitProfile(Graph3DDetailProfile profile)
        => profile with { MaximumSurfaceCells = Math.Max(profile.MaximumSurfaceCells, ImplicitMinimumCells), MaximumRefinementDepth = Math.Max(profile.MaximumRefinementDepth, ImplicitMinimumDepth) };

    public Graph3DGenerationResult<Graph3DMesh> SampleImplicit(Graph3DImplicitSurface surface, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var diagnostics = new List<GraphDiagnostic>(); var vertices = new List<Graph3DMeshVertex>(); var triangles = new List<(int A, int B, int C)>(); var patches = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue; var z0 = surface.Domain.Z.Minimum.ApproximateValue; var z1 = surface.Domain.Z.Maximum.ApproximateValue;
        var baseResolution = Math.Clamp((int)Math.Cbrt(Math.Max(1, settings.MaximumSurfaceCells / 8)), 1, settings.MaximumImplicitResolution);
        // A level set is found only where a cell's corners change sign, so a coarse cell can step over a whole feature: at 2 cells a side every corner of the
        // tanglecube's box lies outside the surface and nothing was drawn. A cell coarser than an 8-a-side grid is therefore also probed on a 4-a-side lattice
        // of interior points, and refined when the sign changes there. The probes are evaluations only; the cell budget still limits refinement.
        var probeSpan = (X: (x1 - x0) / 8, Y: (y1 - y0) / 8, Z: (z1 - z0) / 8);
        bool HiddenCrossing((Graph3DPoint Min, Graph3DPoint Max, int Depth) cell, double cornerSign)
        {
            if (cell.Max.X - cell.Min.X <= probeSpan.X * 1.0000001 && cell.Max.Y - cell.Min.Y <= probeSpan.Y * 1.0000001 && cell.Max.Z - cell.Min.Z <= probeSpan.Z * 1.0000001) return false;
            for (var k = 0; k <= 4; k++) for (var j = 0; j <= 4; j++) for (var i = 0; i <= 4; i++)
            {
                var value = Sample(new(cell.Min.X + (cell.Max.X - cell.Min.X) * i / 4, cell.Min.Y + (cell.Max.Y - cell.Min.Y) * j / 4, cell.Min.Z + (cell.Max.Z - cell.Min.Z) * k / 4)).Value;
                if (value is { } v && Math.Sign(v) != cornerSign) return true;
            }
            return false;
        }
        var samples = new Dictionary<(double X, double Y, double Z), (double? Value, GraphDiagnostic? Diagnostic)>();
        (double? Value, GraphDiagnostic? Diagnostic) Sample(Graph3DPoint point)
        {
            var key = (point.X, point.Y, point.Z); if (samples.TryGetValue(key, out var cached)) return cached;
            var evaluated = _evaluator.Evaluate(surface.Expression, new Dictionary<string, double> { ["x"] = point.X, ["y"] = point.Y, ["z"] = point.Z }, context);
            var value = evaluated.Value is { } number ? number - surface.Level.ApproximateValue : (double?)null;
            samples[key] = (value, evaluated.Diagnostic); return samples[key];
        }
        var tetrahedra = new[] { new[] { 0, 1, 3, 7 }, new[] { 0, 1, 5, 7 }, new[] { 0, 5, 4, 7 }, new[] { 0, 2, 3, 7 }, new[] { 0, 4, 2, 7 }, new[] { 0, 6, 4, 7 } };
        var cubeOffsets = new[] { (0d, 0d, 0d), (1d, 0d, 0d), (0d, 1d, 0d), (1d, 1d, 0d), (0d, 0d, 1d), (1d, 0d, 1d), (0d, 1d, 1d), (1d, 1d, 1d) };
        var level = new List<(Graph3DPoint Min, Graph3DPoint Max, int Depth)>();
        static double Coordinate(double minimum, double maximum, int index, int resolution) => minimum + (maximum - minimum) * index / resolution;
        for (var iz = 0; iz < baseResolution; iz++) for (var iy = 0; iy < baseResolution; iy++) for (var ix = 0; ix < baseResolution; ix++)
        {
            level.Add((new(Coordinate(x0, x1, ix, baseResolution), Coordinate(y0, y1, iy, baseResolution), Coordinate(z0, z1, iz, baseResolution)), new(Coordinate(x0, x1, ix + 1, baseResolution), Coordinate(y0, y1, iy + 1, baseResolution), Coordinate(z0, z1, iz + 1, baseResolution)), 0));
        }
        var discontinuity = false; var curvature = false; var cellsVisited = 0; var refinementDepth = 0; var budgetExhausted = false;
        // Cells are refined one depth at a time. When the budget cannot refine every candidate at a depth, it goes to cells with a hidden crossing and then
        // to those with the largest change across them, so the budget is spent across the whole surface rather than on whichever side was queued first
        // (refining in queue order drew a symmetric surface finer on one side).
        while (level.Count > 0)
        {
            var candidates = new List<(Graph3DPoint Min, Graph3DPoint Max, int Depth, Graph3DPoint[] Points, (double? Value, GraphDiagnostic? Diagnostic)[] Values, bool Hidden, double Variation)>();
            foreach (var cell in level)
            {
                cancellationToken.ThrowIfCancellationRequested();
                cellsVisited++; refinementDepth = Math.Max(refinementDepth, cell.Depth);
                var points = cubeOffsets.Select(offset => new Graph3DPoint(cell.Min.X + (cell.Max.X - cell.Min.X) * offset.Item1, cell.Min.Y + (cell.Max.Y - cell.Min.Y) * offset.Item2, cell.Min.Z + (cell.Max.Z - cell.Min.Z) * offset.Item3)).ToArray();
                var values = points.Select(Sample).ToArray();
                if (values.Any(sample => sample.Value is null)) { discontinuity = true; continue; }
                var finiteValues = values.Select(sample => sample.Value!.Value).ToArray(); var minimum = finiteValues.Min(); var maximum = finiteValues.Max(); var variation = maximum - minimum;
                var nearLevel = finiteValues.Any(value => Math.Abs(value) <= Math.Max(1e-10, settings.VariationThreshold * .01));
                var crossesLevel = minimum <= 0 && maximum >= 0 || nearLevel;
                var hidden = !crossesLevel && cell.Depth < settings.MaximumRefinementDepth && HiddenCrossing(cell, Math.Sign(minimum));
                if (!crossesLevel && !hidden) continue;
                curvature |= variation > settings.CurvatureThreshold;
                if (cell.Depth < settings.MaximumRefinementDepth && (variation > settings.VariationThreshold || nearLevel || hidden)) candidates.Add((cell.Min, cell.Max, cell.Depth, points, values, hidden, variation));
                else AppendImplicitCell(surface.Id, points, values, tetrahedra, vertices, triangles, patches);
            }
            var affordable = Math.Max(0, (settings.MaximumSurfaceCells - cellsVisited) / 8);
            if (affordable < candidates.Count) budgetExhausted = true;
            var ranked = candidates.Select((candidate, index) => (candidate, index)).OrderByDescending(item => item.candidate.Hidden).ThenByDescending(item => item.candidate.Variation).ThenBy(item => item.index).Select(item => item.candidate).ToList();
            var next = new List<(Graph3DPoint Min, Graph3DPoint Max, int Depth)>();
            for (var index = 0; index < ranked.Count; index++)
            {
                var cell = ranked[index];
                if (index >= affordable) { AppendImplicitCell(surface.Id, cell.Points, cell.Values, tetrahedra, vertices, triangles, patches); continue; }
                var midpoint = new Graph3DPoint((cell.Min.X + cell.Max.X) / 2, (cell.Min.Y + cell.Max.Y) / 2, (cell.Min.Z + cell.Max.Z) / 2);
                for (var childZ = 0; childZ < 2; childZ++) for (var childY = 0; childY < 2; childY++) for (var childX = 0; childX < 2; childX++)
                {
                    var childMin = new Graph3DPoint(childX == 0 ? cell.Min.X : midpoint.X, childY == 0 ? cell.Min.Y : midpoint.Y, childZ == 0 ? cell.Min.Z : midpoint.Z);
                    var childMax = new Graph3DPoint(childX == 0 ? midpoint.X : cell.Max.X, childY == 0 ? midpoint.Y : cell.Max.Y, childZ == 0 ? midpoint.Z : cell.Max.Z);
                    next.Add((childMin, childMax, cell.Depth + 1));
                }
            }
            level = next;
        }
        if (discontinuity) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.implicit-invalid-cells", "Some implicit-surface cells contained undefined samples and were omitted."));
        if (budgetExhausted) diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.implicit-budget", "The bounded implicit-surface refinement budget was exhausted before all level-set cells could be refined."));
        if (triangles.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.implicit-empty", "The requested level has no finite extracted surface in the declared domain.")); return new(null, diagnostics, surface.Revision, true); }
        var evidence = new Graph3DRefinementEvidence(curvature, false, true, discontinuity, refinementDepth, cellsVisited);
        return new(new Graph3DMesh(vertices, triangles, patches, diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence);
    }

    private static void AppendImplicitCell(string sourceId, IReadOnlyList<Graph3DPoint> points, IReadOnlyList<(double? Value, GraphDiagnostic? Diagnostic)> values, IReadOnlyList<int[]> tetrahedra, List<Graph3DMeshVertex> vertices, List<(int A, int B, int C)> triangles, List<IReadOnlyList<Graph3DMeshVertex>> patches)
    {
        foreach (var tetrahedron in tetrahedra)
        {
            var intersections = new List<Graph3DPoint>();
            foreach (var edge in new[] { (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3) })
            {
                var left = tetrahedron[edge.Item1]; var right = tetrahedron[edge.Item2]; var a = values[left].Value!.Value; var b = values[right].Value!.Value;
                if (!((a < 0 && b > 0) || (a > 0 && b < 0) || Math.Abs(a) <= 1e-12 || Math.Abs(b) <= 1e-12)) continue;
                var denominator = b - a; var amount = Math.Abs(denominator) <= 1e-12 ? 0d : Math.Clamp(-a / denominator, 0, 1); var point = points[left] + (points[right] - points[left]) * amount;
                if (!intersections.Any(existing => (existing - point).Length <= 1e-10)) intersections.Add(point);
            }
            if (intersections.Count is not (3 or 4)) continue;
            var localTriangles = intersections.Count == 3 ? new[] { (0, 1, 2) } : new[] { (0, 1, 2), (0, 2, 3) };
            foreach (var local in localTriangles)
            {
                var start = vertices.Count; var patch = new[] { new Graph3DMeshVertex(intersections[local.Item1], SourceId: sourceId), new Graph3DMeshVertex(intersections[local.Item2], SourceId: sourceId), new Graph3DMeshVertex(intersections[local.Item3], SourceId: sourceId) }; vertices.AddRange(patch); triangles.Add((start, start + 1, start + 2)); patches.Add(patch);
            }
        }
    }

    public Graph3DGenerationResult<Graph3DContourGeometry> SampleExplicitContour(Graph3DExplicitSurface surface, Graph3DMathematicalBound level, bool projectToBasePlane = false, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); level.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        var diagnostics = new List<GraphDiagnostic>(); var segments = new List<IReadOnlyList<Graph3DMeshVertex>>(); var samples = new Dictionary<(double X, double Y), (double? Value, Graph3DPoint? Point)>(); var baseResolution = Math.Clamp((int)Math.Sqrt(Math.Max(4, settings.MaximumSurfaceCells)) / 2, 2, settings.MaximumContourResolution); var cellsVisited = 0; var maximumDepth = 0; var curvature = false; var variation = false; var discontinuity = false; var budgetReported = false;
        var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue;
        (double? Value, Graph3DPoint? Point) Sample(double x, double y)
        {
            var key = (x, y); if (samples.TryGetValue(key, out var cached)) return cached; var evaluated = surface.Domain.Contains(x, y) ? EvaluateSurface(surface, x, y, context) : (null, new GraphDiagnostic(GraphDiagnosticKind.DomainExhausted, "graph3d.contour-domain-excluded", "The contour sample is outside the declared mathematical domain.")); var result = ((double?)(evaluated.Point is { } point ? point.Z - level.ApproximateValue : null), evaluated.Point); samples[key] = result; if (evaluated.Diagnostic is { Kind: GraphDiagnosticKind.EvaluationFailure } diagnostic) diagnostics.Add(diagnostic); return result;
        }
        void Visit(double ax, double bx, double ay, double by, int depth)
        {
            cancellationToken.ThrowIfCancellationRequested(); if (++cellsVisited > settings.MaximumSurfaceCells) { if (!budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.contour-budget", "The bounded contour-refinement budget was exhausted deterministically.")); budgetReported = true; } return; }
            maximumDepth = Math.Max(maximumDepth, depth); var corners = new[] { Sample(ax, ay), Sample(bx, ay), Sample(bx, by), Sample(ax, by) }; var center = Sample((ax + bx) / 2, (ay + by) / 2); if (corners.Any(corner => corner.Value is null || corner.Point is null) || center.Value is null || center.Point is null) { discontinuity = true; return; }
            var cornerValues = corners.Select(corner => corner.Value!.Value).ToArray(); var centerValue = center.Value.Value; var bilinear = cornerValues.Average(); var localVariation = Math.Abs(centerValue - bilinear); variation |= localVariation > settings.VariationThreshold;
            var crossings = Crossings(corners, ax, bx, ay, by); var ambiguous = crossings.Count == 4; var shouldRefine = depth < settings.MaximumRefinementDepth && (localVariation > settings.VariationThreshold || ambiguous || crossings.Count > 0 && Math.Abs(centerValue) < settings.CurvatureThreshold);
            if (shouldRefine && cellsVisited + 4 <= settings.MaximumSurfaceCells) { curvature |= ambiguous || localVariation > settings.CurvatureThreshold; var midX = (ax + bx) / 2; var midY = (ay + by) / 2; Visit(ax, midX, ay, midY, depth + 1); Visit(midX, bx, ay, midY, depth + 1); Visit(midX, bx, midY, by, depth + 1); Visit(ax, midX, midY, by, depth + 1); return; }
            if (shouldRefine && depth < settings.MaximumRefinementDepth) { if (!budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.contour-budget", "The bounded contour-refinement budget was exhausted deterministically.")); budgetReported = true; } }
            if (crossings.Count < 2) return; var z = projectToBasePlane ? 0 : level.ApproximateValue;
            void AddSegment(Graph3DPoint start, Graph3DPoint end) => segments.Add([new Graph3DMeshVertex(new Graph3DPoint(start.X, start.Y, z), SourceId: surface.Id), new Graph3DMeshVertex(new Graph3DPoint(end.X, end.Y, z), SourceId: surface.Id)]);
            if (crossings.Count == 4) { AddSegment(crossings[0], crossings[1]); AddSegment(crossings[2], crossings[3]); } else AddSegment(crossings[0], crossings[1]);
        }
        IReadOnlyList<Graph3DPoint> Crossings(IReadOnlyList<(double? Value, Graph3DPoint? Point)> corners, double ax, double bx, double ay, double by)
        {
            var coordinates = new[] { new Graph3DPoint(ax, ay, 0), new Graph3DPoint(bx, ay, 0), new Graph3DPoint(bx, by, 0), new Graph3DPoint(ax, by, 0) }; var crossings = new List<Graph3DPoint>(); foreach (var edge in new[] { (0, 1), (1, 2), (2, 3), (3, 0) }) { var a = corners[edge.Item1].Value!.Value; var b = corners[edge.Item2].Value!.Value; if (!((a < 0 && b > 0) || (a > 0 && b < 0) || Math.Abs(a) <= 1e-12 || Math.Abs(b) <= 1e-12)) continue; var amount = Math.Abs(b - a) <= 1e-12 ? 0d : Math.Clamp(-a / (b - a), 0, 1); var point = coordinates[edge.Item1] + (coordinates[edge.Item2] - coordinates[edge.Item1]) * amount; if (!crossings.Any(existing => (existing - point).Length <= 1e-10)) crossings.Add(point); } return crossings;
        }
        for (var iy = 0; iy < baseResolution; iy++) for (var ix = 0; ix < baseResolution; ix++) Visit(x0 + (x1 - x0) * ix / baseResolution, x0 + (x1 - x0) * (ix + 1) / baseResolution, y0 + (y1 - y0) * iy / baseResolution, y0 + (y1 - y0) * (iy + 1) / baseResolution, 0);
        if (segments.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.contour-empty", "The requested contour level has no finite intersection in the declared domain."));
        var evidence = new Graph3DRefinementEvidence(curvature, false, variation, discontinuity, maximumDepth, cellsVisited); return new(new Graph3DContourGeometry(StitchContourSegments(segments), diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence);
    }

    private static IReadOnlyList<IReadOnlyList<Graph3DMeshVertex>> StitchContourSegments(IReadOnlyList<IReadOnlyList<Graph3DMeshVertex>> rawSegments)
    {
        const double tolerance = 1e-8;
        var edges = rawSegments
            .Where(segment => segment.Count >= 2 && segment[0].Position.IsFinite && segment[^1].Position.IsFinite)
            .Select(segment => (Start: segment[0], End: segment[^1]))
            .ToArray();
        if (edges.Length < 2) return edges.Select(edge => (IReadOnlyList<Graph3DMeshVertex>)[edge.Start, edge.End]).ToArray();

        static long Quantize(double value) => (long)Math.Round(value / tolerance, MidpointRounding.AwayFromZero);
        static string Key(Graph3DPoint point) => $"{Quantize(point.X)}:{Quantize(point.Y)}:{Quantize(point.Z)}";
        var adjacency = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        for (var index = 0; index < edges.Length; index++)
        {
            foreach (var key in new[] { Key(edges[index].Start.Position), Key(edges[index].End.Position) })
            {
                if (!adjacency.TryGetValue(key, out var linked)) adjacency[key] = linked = [];
                linked.Add(index);
            }
        }

        var used = new bool[edges.Length];
        var stitched = new List<IReadOnlyList<Graph3DMeshVertex>>();
        for (var seed = 0; seed < edges.Length; seed++)
        {
            if (used[seed]) continue;
            used[seed] = true;
            var path = new List<Graph3DMeshVertex> { edges[seed].Start, edges[seed].End };
            Extend(path, append: true);
            Extend(path, append: false);
            stitched.Add(path);

            void Extend(List<Graph3DMeshVertex> current, bool append)
            {
                while (current.Count > 1)
                {
                    var endpoint = append ? current[^1] : current[0];
                    var endpointKey = Key(endpoint.Position);
                    if (!adjacency.TryGetValue(endpointKey, out var candidates)) return;
                    var nextIndex = candidates.Where(index => !used[index]).OrderBy(index => index).FirstOrDefault(-1);
                    if (nextIndex < 0) return;
                    var edge = edges[nextIndex];
                    var next = Key(edge.Start.Position) == endpointKey ? edge.End : edge.Start;
                    used[nextIndex] = true;
                    if (append) current.Add(next); else current.Insert(0, next);
                    if (Key(current[0].Position) == Key(current[^1].Position)) return;
                }
            }
        }
        return stitched;
    }

    public Graph3DGenerationResult<Graph3DContourGeometry> SampleExplicitCoordinateSlice(Graph3DExplicitSurface surface, Graph3DSliceAxis axis, Graph3DMathematicalBound value, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); value.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        if (axis == Graph3DSliceAxis.Z) return SampleExplicitContour(surface, value, false, settings, cancellationToken);
        var diagnostics = new List<GraphDiagnostic>(); var segments = new List<IReadOnlyList<Graph3DMeshVertex>>(); var current = new List<Graph3DMeshVertex>(); var samples = Math.Clamp(settings.MaximumContourResolution, 2, settings.MaximumCurveSamples); var discontinuity = false;
        void Flush() { if (current.Count >= 2) segments.Add(current.ToArray()); current.Clear(); }
        var interval = axis == Graph3DSliceAxis.X ? surface.Domain.Y : surface.Domain.X; var minimum = interval.Minimum.ApproximateValue; var maximum = interval.Maximum.ApproximateValue;
        for (var index = 0; index < samples; index++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var varying = minimum + (maximum - minimum) * index / (samples - 1d); var x = axis == Graph3DSliceAxis.X ? value.ApproximateValue : varying; var y = axis == Graph3DSliceAxis.Y ? value.ApproximateValue : varying; var evaluated = EvaluateSurface(surface, x, y, context);
            if (evaluated.Point is { } point) current.Add(new(point, Parameter: varying, SourceId: surface.Id)); else { Flush(); discontinuity = true; if (evaluated.Diagnostic is not null) diagnostics.Add(evaluated.Diagnostic); }
        }
        Flush(); if (discontinuity) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.slice-discontinuity", "Undefined slice samples were split into separate finite segments.")); if (segments.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.slice-empty", "The requested coordinate slice has no finite samples in the declared domain."));
        return new(new Graph3DContourGeometry(segments, diagnostics, surface.Revision), diagnostics, surface.Revision, true, new Graph3DRefinementEvidence(false, false, false, discontinuity, 0, samples));
    }

    public Graph3DGenerationResult<Graph3DContourGeometry> SampleExplicitPlaneSlice(Graph3DExplicitSurface surface, Graph3DPlane plane, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var normalizedPlane = plane.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate(); var diagnostics = new List<GraphDiagnostic>(); var rawSegments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var resolution = Math.Clamp((int)Math.Sqrt(Math.Max(4, settings.MaximumContourResolution)), 2, settings.MaximumContourResolution); var x0 = surface.Domain.X.Minimum.ApproximateValue; var x1 = surface.Domain.X.Maximum.ApproximateValue; var y0 = surface.Domain.Y.Minimum.ApproximateValue; var y1 = surface.Domain.Y.Maximum.ApproximateValue;
        (double? Value, Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Sample(int ix, int iy)
        {
            var x = x0 + (x1 - x0) * ix / resolution; var y = y0 + (y1 - y0) * iy / resolution; if (!surface.Domain.Contains(x, y)) return (null, null, new(GraphDiagnosticKind.DomainExhausted, "graph3d.slice-domain-excluded", "The plane sample is outside the explicit surface domain."));
            var evaluated = EvaluateSurface(surface, x, y, context); if (evaluated.Point is not { } point) return (null, null, evaluated.Diagnostic); return (Graph3DVector.Dot(point - normalizedPlane.Point, normalizedPlane.Normal), point, null);
        }
        var grid = new (double? Value, Graph3DPoint? Point, GraphDiagnostic? Diagnostic)[resolution + 1, resolution + 1]; var discontinuity = false; var visited = 0;
        for (var iy = 0; iy <= resolution; iy++) for (var ix = 0; ix <= resolution; ix++) { cancellationToken.ThrowIfCancellationRequested(); grid[ix, iy] = Sample(ix, iy); visited++; if (grid[ix, iy].Diagnostic is { } diagnostic) { discontinuity = true; diagnostics.Add(diagnostic); } }
        for (var iy = 0; iy < resolution; iy++) for (var ix = 0; ix < resolution; ix++)
        {
            var cell = new[] { grid[ix, iy], grid[ix + 1, iy], grid[ix + 1, iy + 1], grid[ix, iy + 1] }; if (cell.Any(sample => sample.Value is null || sample.Point is null)) continue; var intersections = new List<Graph3DPoint>();
            foreach (var edge in new[] { (0, 1), (1, 2), (2, 3), (3, 0) }) { var a = cell[edge.Item1].Value!.Value; var b = cell[edge.Item2].Value!.Value; if (!((a < 0 && b > 0) || (a > 0 && b < 0) || Math.Abs(a) <= 1e-12 || Math.Abs(b) <= 1e-12)) continue; var amount = Math.Abs(b - a) <= 1e-12 ? 0 : Math.Clamp(-a / (b - a), 0, 1); var point = cell[edge.Item1].Point!.Value + (cell[edge.Item2].Point!.Value - cell[edge.Item1].Point!.Value) * amount; if (!intersections.Any(existing => (existing - point).Length <= 1e-10)) intersections.Add(point); }
            if (intersections.Count >= 2) rawSegments.Add(intersections.Take(2).Select(point => new Graph3DMeshVertex(point, SourceId: surface.Id)).ToArray());
        }
        if (discontinuity) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.plane-slice-discontinuity", "Undefined explicit-surface samples were omitted without bridging the resulting gaps.")); if (rawSegments.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.plane-slice-empty", "The plane has no finite intersection with the explicit surface in the declared domain."));
        var evidence = new Graph3DRefinementEvidence(false, false, true, discontinuity, 0, visited); return new(new Graph3DContourGeometry(StitchContourSegments(rawSegments), diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence);
    }

    public Graph3DGenerationResult<Graph3DContourGeometry> SampleImplicitPlaneSlice(Graph3DImplicitSurface surface, Graph3DPlane plane, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var normalizedPlane = plane.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate(); var diagnostics = new List<GraphDiagnostic>(); var segments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var normal = normalizedPlane.Normal; var reference = Math.Abs(normal.Z) < .9 ? new Graph3DVector(0, 0, 1) : new Graph3DVector(0, 1, 0); var basisU = Graph3DVector.Cross(reference, normal).Normalize(); var basisV = Graph3DVector.Cross(normal, basisU).Normalize();
        var corners = new[] { (surface.Domain.X.Minimum.ApproximateValue, surface.Domain.Y.Minimum.ApproximateValue, surface.Domain.Z.Minimum.ApproximateValue), (surface.Domain.X.Maximum.ApproximateValue, surface.Domain.Y.Minimum.ApproximateValue, surface.Domain.Z.Minimum.ApproximateValue), (surface.Domain.X.Minimum.ApproximateValue, surface.Domain.Y.Maximum.ApproximateValue, surface.Domain.Z.Minimum.ApproximateValue), (surface.Domain.X.Maximum.ApproximateValue, surface.Domain.Y.Maximum.ApproximateValue, surface.Domain.Z.Minimum.ApproximateValue), (surface.Domain.X.Minimum.ApproximateValue, surface.Domain.Y.Minimum.ApproximateValue, surface.Domain.Z.Maximum.ApproximateValue), (surface.Domain.X.Maximum.ApproximateValue, surface.Domain.Y.Minimum.ApproximateValue, surface.Domain.Z.Maximum.ApproximateValue), (surface.Domain.X.Minimum.ApproximateValue, surface.Domain.Y.Maximum.ApproximateValue, surface.Domain.Z.Maximum.ApproximateValue), (surface.Domain.X.Maximum.ApproximateValue, surface.Domain.Y.Maximum.ApproximateValue, surface.Domain.Z.Maximum.ApproximateValue) }.Select(corner => new Graph3DPoint(corner.Item1, corner.Item2, corner.Item3)).ToArray();
        var projected = corners.Select(corner => Graph3DVector.Dot(corner - normalizedPlane.Point, basisU)).Concat(corners.Select(corner => Graph3DVector.Dot(corner - normalizedPlane.Point, basisV))).ToArray(); var u0 = projected.Take(8).Min(); var u1 = projected.Take(8).Max(); var v0 = projected.Skip(8).Min(); var v1 = projected.Skip(8).Max(); var resolution = Math.Clamp((int)Math.Sqrt(Math.Max(4, settings.MaximumContourResolution)), 2, settings.MaximumContourResolution);
        double Coordinate(double minimum, double maximum, int index) => minimum + (maximum - minimum) * index / resolution;
        (double? Value, Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Sample(int iu, int iv)
        {
            var u = Coordinate(u0, u1, iu); var v = Coordinate(v0, v1, iv); var point = normalizedPlane.Point + basisU * u + basisV * v; if (!surface.Domain.Contains(point.X, point.Y, point.Z)) return (null, null, new(GraphDiagnosticKind.DomainExhausted, "graph3d.slice-domain-excluded", "The plane sample is outside the implicit surface domain."));
            var result = _evaluator.Evaluate(surface.Expression, new Dictionary<string, double> { ["x"] = point.X, ["y"] = point.Y, ["z"] = point.Z }, context); return (result.Value is { } value ? value - surface.Level.ApproximateValue : null, result.Value is not null ? point : null, result.Diagnostic);
        }
        var grid = new (double? Value, Graph3DPoint? Point, GraphDiagnostic? Diagnostic)[resolution + 1, resolution + 1]; var discontinuity = false; for (var iv = 0; iv <= resolution; iv++) for (var iu = 0; iu <= resolution; iu++) { cancellationToken.ThrowIfCancellationRequested(); grid[iu, iv] = Sample(iu, iv); if (grid[iu, iv].Diagnostic is { } diagnostic && diagnostic.Kind is GraphDiagnosticKind.EvaluationFailure or GraphDiagnosticKind.DomainExhausted) { discontinuity = true; diagnostics.Add(diagnostic); } }
        for (var iv = 0; iv < resolution; iv++) for (var iu = 0; iu < resolution; iu++)
        {
            var cell = new[] { grid[iu, iv], grid[iu + 1, iv], grid[iu + 1, iv + 1], grid[iu, iv + 1] }; if (cell.Any(sample => sample.Value is null || sample.Point is null)) { discontinuity = true; continue; } var intersections = new List<Graph3DPoint>(); foreach (var edge in new[] { (0, 1), (1, 2), (2, 3), (3, 0) }) { var a = cell[edge.Item1].Value!.Value; var b = cell[edge.Item2].Value!.Value; if (!((a < 0 && b > 0) || (a > 0 && b < 0) || Math.Abs(a) <= 1e-12 || Math.Abs(b) <= 1e-12)) continue; var amount = Math.Abs(b - a) <= 1e-12 ? 0 : Math.Clamp(-a / (b - a), 0, 1); var point = cell[edge.Item1].Point!.Value + (cell[edge.Item2].Point!.Value - cell[edge.Item1].Point!.Value) * amount; if (!intersections.Any(existing => (existing - point).Length <= 1e-10)) intersections.Add(point); }
            if (intersections.Count < 2) continue; segments.Add(intersections.Take(2).Select(point => new Graph3DMeshVertex(point, SourceId: surface.Id)).ToArray());
        }
        if (discontinuity) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.plane-slice-discontinuity", "Undefined plane samples were omitted without bridging the resulting gaps.")); if (segments.Count == 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.plane-slice-empty", "The plane has no finite intersection with the implicit surface in the declared domain."));
        return new(new Graph3DContourGeometry(StitchContourSegments(segments), diagnostics, surface.Revision), diagnostics, surface.Revision, true, new Graph3DRefinementEvidence(false, false, true, discontinuity, 0, (resolution + 1) * (resolution + 1)));
    }

    public Graph3DGenerationResult<Graph3DVectorFieldGeometry> SampleVectorField(Graph3DVectorField field, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        field.Validate(); var settings = (profile ?? new()).Validate(); var context = (field.Context ?? new(EvaluationIntent.Approximate)).Validate(); var diagnostics = new List<GraphDiagnostic>(); var samples = new List<Graph3DVectorSample>();
        var resolution = Math.Clamp((int)Math.Cbrt(Math.Max(8, settings.MaximumVectorSamples)), 2, settings.MaximumImplicitResolution); var x0 = field.Domain.X.Minimum.ApproximateValue; var x1 = field.Domain.X.Maximum.ApproximateValue; var y0 = field.Domain.Y.Minimum.ApproximateValue; var y1 = field.Domain.Y.Maximum.ApproximateValue; var z0 = field.Domain.Z.Minimum.ApproximateValue; var z1 = field.Domain.Z.Maximum.ApproximateValue;
        double Coordinate(double minimum, double maximum, int index) => minimum + (maximum - minimum) * index / (resolution - 1d);
        for (var iz = 0; iz < resolution; iz++) for (var iy = 0; iy < resolution; iy++) for (var ix = 0; ix < resolution; ix++)
        {
            cancellationToken.ThrowIfCancellationRequested(); var point = new Graph3DPoint(Coordinate(x0, x1, ix), Coordinate(y0, y1, iy), Coordinate(z0, z1, iz)); var value = EvaluatePoint([field.XExpression, field.YExpression, field.ZExpression], new Dictionary<string, double> { ["x"] = point.X, ["y"] = point.Y, ["z"] = point.Z }, context);
            if (value.Point is not { } vector) { if (value.Diagnostic is not null) diagnostics.Add(value.Diagnostic); continue; }
            samples.Add(new(point, new Graph3DVector(vector.X, vector.Y, vector.Z), field.Id));
        }
        if (samples.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.vector-field-empty", "The vector field has no finite samples in the declared domain.")); return new(null, diagnostics, field.Revision, true); }
        if (samples.Count >= settings.MaximumVectorSamples) diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.vector-field-budget", "The bounded vector-field detail budget was exhausted."));
        return new(new Graph3DVectorFieldGeometry(samples, diagnostics, field.Revision), diagnostics, field.Revision, true);
    }
    public Graph3DGenerationResult<Graph3DPolyline> SampleCurve(Graph3DParametricCurve curve, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        curve.Validate(); var settings = (profile ?? new()).Validate(); var context = (curve.Context ?? new(EvaluationIntent.Approximate)).Validate(); var diagnostics = new List<GraphDiagnostic>(); var samples = new Dictionary<double, (Graph3DPoint? Point, GraphDiagnostic? Diagnostic)>();
        (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Sample(double parameter)
        {
            if (samples.TryGetValue(parameter, out var cached)) return cached;
            var value = !curve.Domain.Contains(parameter) ? (null, new GraphDiagnostic(GraphDiagnosticKind.DomainExhausted, "graph3d.curve-domain-excluded", "The parameter is outside the declared curve domain.", parameter)) : EvaluatePoint([curve.XExpression, curve.YExpression, curve.ZExpression], new Dictionary<string, double> { [curve.Parameter] = parameter }, context);
            samples[parameter] = value; return value;
        }
        var baseSegments = Math.Min(8, settings.MaximumCurveSamples - 1); var queue = new Queue<(double A, double B, int Depth)>(); var minimum = curve.Domain.Minimum.ApproximateValue; var maximum = curve.Domain.Maximum.ApproximateValue;
        for (var index = 0; index < baseSegments; index++) queue.Enqueue((minimum + (maximum - minimum) * index / baseSegments, minimum + (maximum - minimum) * (index + 1) / baseSegments, 0));
        var leaves = new List<(double A, double B, (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Start, (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Mid, (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) End)>(); var visited = 0; var maximumDepth = 0; var curvature = false; var budgetReported = false;
        while (queue.Count > 0)
        {
            cancellationToken.ThrowIfCancellationRequested(); var interval = queue.Dequeue(); visited++; maximumDepth = Math.Max(maximumDepth, interval.Depth); var midpoint = (interval.A + interval.B) / 2; var start = Sample(interval.A); var middle = Sample(midpoint); var end = Sample(interval.B); var invalid = start.Point is null || middle.Point is null || end.Point is null; var deviation = 0d;
            if (!invalid) { var chordMidpoint = start.Point!.Value + (end.Point!.Value - start.Point.Value) * .5; var scale = Math.Max(1, (end.Point.Value - start.Point.Value).Length); deviation = (middle.Point!.Value - chordMidpoint).Length / scale; curvature |= deviation > settings.CurvatureThreshold; }
            var shouldRefine = interval.Depth < settings.MaximumRefinementDepth && (invalid || deviation > settings.CurvatureThreshold);
            if (shouldRefine && visited + queue.Count + 2 <= settings.MaximumCurveSamples)
            {
                queue.Enqueue((interval.A, midpoint, interval.Depth + 1)); queue.Enqueue((midpoint, interval.B, interval.Depth + 1)); continue;
            }
            if (shouldRefine && !budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.curve-budget", "The bounded 3D curve refinement budget was exhausted.")); budgetReported = true; }
            foreach (var diagnostic in new[] { start.Diagnostic, middle.Diagnostic, end.Diagnostic }.OfType<GraphDiagnostic>()) if (!diagnostics.Contains(diagnostic)) diagnostics.Add(diagnostic);
            leaves.Add((interval.A, interval.B, start, middle, end));
        }
        var segments = new List<IReadOnlyList<Graph3DMeshVertex>>(); var current = new List<Graph3DMeshVertex>();
        foreach (var leaf in leaves.OrderBy(leaf => leaf.A))
        {
            if (leaf.Start.Point is null || leaf.Mid.Point is null || leaf.End.Point is null) { if (current.Count > 0) { segments.Add(current.ToArray()); current.Clear(); } continue; }
            if (current.Count == 0 || current[^1].Parameter != leaf.A) current.Add(new Graph3DMeshVertex(leaf.Start.Point.Value, Parameter: leaf.A, SourceId: curve.Id));
            current.Add(new Graph3DMeshVertex(leaf.End.Point.Value, Parameter: leaf.B, SourceId: curve.Id));
        }
        if (current.Count > 0) segments.Add(current.ToArray());
        var vertices = segments.SelectMany(segment => segment).ToArray(); if (vertices.Length == 0) diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.curve-empty", "The curve has no finite samples in its parameter domain."));
        var evidence = new Graph3DRefinementEvidence(curvature, false, false, diagnostics.Any(diagnostic => diagnostic.Kind == GraphDiagnosticKind.EvaluationFailure), maximumDepth, visited);
        return new(new Graph3DPolyline(vertices, diagnostics, curve.Revision, segments), diagnostics, curve.Revision, true, evidence);
    }
    public Graph3DGenerationResult<Graph3DMesh> SampleParametricSurface(Graph3DParametricSurface surface, Graph3DDetailProfile? profile = null, CancellationToken cancellationToken = default)
    {
        surface.Validate(); var settings = (profile ?? new()).Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate(); var vertices = new List<Graph3DMeshVertex>(); var triangles = new List<(int A, int B, int C)>(); var patches = new List<IReadOnlyList<Graph3DMeshVertex>>(); var diagnostics = new List<GraphDiagnostic>();
        var baseResolution = Math.Clamp((int)Math.Sqrt(Math.Max(1, settings.MaximumSurfaceCells / 4)), 1, settings.MaximumImplicitResolution); var u0 = surface.Domain.X.Minimum.ApproximateValue; var u1 = surface.Domain.X.Maximum.ApproximateValue; var v0 = surface.Domain.Y.Minimum.ApproximateValue; var v1 = surface.Domain.Y.Maximum.ApproximateValue; var samples = new Dictionary<(double U, double V), (Graph3DPoint? Point, GraphDiagnostic? Diagnostic)>();
        (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) Sample(double u, double v)
        {
            var key = (u, v); if (samples.TryGetValue(key, out var cached)) return cached; var value = !surface.Domain.Contains(u, v) ? (null, new GraphDiagnostic(GraphDiagnosticKind.DomainExhausted, "graph3d.parametric-domain-excluded", "The parameter pair is outside the declared surface domain.")) : EvaluatePoint([surface.XExpression, surface.YExpression, surface.ZExpression], new Dictionary<string, double> { [surface.UParameter] = u, [surface.VParameter] = v }, context); samples[key] = value; return value;
        }
        var queue = new Queue<(double U0, double U1, double V0, double V1, int Depth)>(); for (var iy = 0; iy < baseResolution; iy++) for (var ix = 0; ix < baseResolution; ix++) queue.Enqueue((u0 + (u1 - u0) * ix / baseResolution, u0 + (u1 - u0) * (ix + 1) / baseResolution, v0 + (v1 - v0) * iy / baseResolution, v0 + (v1 - v0) * (iy + 1) / baseResolution, 0));
        var cellsVisited = 0; var refinementDepth = 0; var curvature = false; var discontinuity = false; var budgetReported = false;
        while (queue.Count > 0)
        {
            cancellationToken.ThrowIfCancellationRequested(); var cell = queue.Dequeue(); cellsVisited++; refinementDepth = Math.Max(refinementDepth, cell.Depth); var um = (cell.U0 + cell.U1) / 2; var vm = (cell.V0 + cell.V1) / 2; var a = Sample(cell.U0, cell.V0); var b = Sample(cell.U1, cell.V0); var c = Sample(cell.U0, cell.V1); var d = Sample(cell.U1, cell.V1); var center = Sample(um, vm); var invalid = new[] { a, b, c, d, center }.Any(sample => sample.Point is null); var deviation = 0d;
            if (!invalid) { var expected = new Graph3DPoint((a.Point!.Value.X + b.Point!.Value.X + c.Point!.Value.X + d.Point!.Value.X) / 4, (a.Point.Value.Y + b.Point.Value.Y + c.Point.Value.Y + d.Point.Value.Y) / 4, (a.Point.Value.Z + b.Point.Value.Z + c.Point.Value.Z + d.Point.Value.Z) / 4); var scale = Math.Max(1, Math.Max((b.Point.Value - a.Point.Value).Length, (c.Point.Value - a.Point.Value).Length)); deviation = (center.Point!.Value - expected).Length / scale; curvature |= deviation > settings.CurvatureThreshold; }
            else discontinuity = true;
            var shouldRefine = cell.Depth < settings.MaximumRefinementDepth && (invalid || deviation > settings.CurvatureThreshold);
            if (shouldRefine && cellsVisited + queue.Count + 4 <= settings.MaximumSurfaceCells)
            {
                queue.Enqueue((cell.U0, um, cell.V0, vm, cell.Depth + 1)); queue.Enqueue((um, cell.U1, cell.V0, vm, cell.Depth + 1)); queue.Enqueue((cell.U0, um, vm, cell.V1, cell.Depth + 1)); queue.Enqueue((um, cell.U1, vm, cell.V1, cell.Depth + 1)); continue;
            }
            if (shouldRefine && !budgetReported) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.parametric-surface-budget", "The bounded parametric-surface refinement budget was exhausted.")); budgetReported = true; }
            foreach (var diagnostic in new[] { a.Diagnostic, b.Diagnostic, c.Diagnostic, d.Diagnostic, center.Diagnostic }.OfType<GraphDiagnostic>()) if (!diagnostics.Contains(diagnostic)) diagnostics.Add(diagnostic);
            if (invalid) continue;
            var start = vertices.Count; var patch = new[] { new Graph3DMeshVertex(a.Point!.Value, U: cell.U0, V: cell.V0, SourceId: surface.Id), new Graph3DMeshVertex(b.Point!.Value, U: cell.U1, V: cell.V0, SourceId: surface.Id), new Graph3DMeshVertex(c.Point!.Value, U: cell.U0, V: cell.V1, SourceId: surface.Id), new Graph3DMeshVertex(d.Point!.Value, U: cell.U1, V: cell.V1, SourceId: surface.Id) }; vertices.AddRange(patch); triangles.Add((start, start + 1, start + 2)); triangles.Add((start + 1, start + 3, start + 2)); patches.Add(patch);
        }
        if (discontinuity) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.parametric-surface-invalid-cells", "Undefined parameter cells were omitted without bridging neighboring geometry."));
        if (vertices.Count == 0) { diagnostics.Add(new(GraphDiagnosticKind.DomainExhausted, "graph3d.parametric-surface-empty", "The parametric surface has no finite evaluated cells in its declared domain.")); return new(null, diagnostics, surface.Revision, true); }
        var evidence = new Graph3DRefinementEvidence(curvature, false, false, discontinuity, refinementDepth, cellsVisited); return new(new Graph3DMesh(vertices, triangles, patches, diagnostics, surface.Revision), diagnostics, surface.Revision, true, evidence);
    }
    public Graph3DNormal Normal(Graph3DExplicitSurface surface, double x, double y, double step = 1e-5)
    {
        surface.Validate(); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate(); var center = EvaluateSurface(surface, x, y, context).Point; if (center is null) return new(null, Graph3DNormalMethod.Undefined, $"surface:{surface.Id}:undefined", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.normal-undefined", "The surface is undefined at the requested point."), surface.Revision);
        if (surface.Branches is not { Count: > 0 } && TryAnalyticNormal(surface, x, y, context, out var analytic)) return analytic;
        var left = EvaluateSurface(surface, x - step, y, context).Point; var right = EvaluateSurface(surface, x + step, y, context).Point; var down = EvaluateSurface(surface, x, y - step, context).Point; var up = EvaluateSurface(surface, x, y + step, context).Point;
        if (left is null || right is null || down is null || up is null) return new(null, Graph3DNormalMethod.Undefined, $"surface:{surface.Id}:undefined-gradient", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.normal-undefined-gradient", "The surface normal is undefined at the requested point."), surface.Revision);
        var dx = right.Value - left.Value; var dy = up.Value - down.Value; var normal = Graph3DVector.Cross(new(2 * step, 0, dx.Z), new(0, 2 * step, dy.Z)); if (normal.Length <= 1e-12) return new(null, Graph3DNormalMethod.Undefined, $"surface:{surface.Id}:zero-gradient", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.normal-zero-gradient", "The surface normal is undefined because the gradient is zero."), surface.Revision);
        return new(normal.Normalize(), Graph3DNormalMethod.Numerical, $"surface:{surface.Id}:numerical-gradient", null, surface.Revision);
    }

    public Graph3DSurfaceProbe ProbeExplicitSurface(Graph3DExplicitSurface surface, Graph3DPoint candidate)
    {
        surface.Validate(); if (!candidate.IsFinite) throw new ArgumentException("A surface probe candidate must be finite.", nameof(candidate)); var context = (surface.Context ?? new(EvaluationIntent.Approximate)).Validate();
        if (!surface.Domain.Contains(candidate.X, candidate.Y)) return new(surface.Id, candidate, candidate.X, candidate.Y, 0, surface.Revision, "undefined-domain", new(GraphDiagnosticKind.DomainExhausted, "graph3d.probe-domain-excluded", "The probe candidate is outside the surface domain."));
        var evaluated = EvaluateSurface(surface, candidate.X, candidate.Y, context); if (evaluated.Point is not { } point) return new(surface.Id, candidate, candidate.X, candidate.Y, 0, surface.Revision, "undefined-evaluation", evaluated.Diagnostic ?? new(GraphDiagnosticKind.EvaluationFailure, "graph3d.probe-undefined", "The surface is undefined at the probe coordinates."));
        return new(surface.Id, point, point.X, point.Y, (point - candidate).Length, surface.Revision, "authoritative-expression-evaluation");
    }
    private bool TryAnalyticNormal(Graph3DExplicitSurface surface, double x, double y, EvaluationContext context, out Graph3DNormal normal)
    {
        normal = null!;
        var parsed = new MathExpressionParser().Parse(surface.Expression);
        if (!parsed.IsSuccess || parsed.Expression is null) return false;
        var differentiator = new SymbolicDifferentiator(); var dx = differentiator.Differentiate(parsed.Expression, "x"); var dy = differentiator.Differentiate(parsed.Expression, "y");
        if (!dx.IsSuccess || !dy.IsSuccess || dx.Expression is null || dy.Expression is null) return false;
        var xSource = ExpressionSourceSerializer.Serialize(dx.Expression); var ySource = ExpressionSourceSerializer.Serialize(dy.Expression); var evaluatedX = _evaluator.Evaluate(xSource, new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context); var evaluatedY = _evaluator.Evaluate(ySource, new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context);
        if (evaluatedX.Value is not { } xValue || evaluatedY.Value is not { } yValue) return false;
        var candidate = Graph3DVector.Cross(new(1, 0, xValue), new(0, 1, yValue)); if (candidate.Length <= 1e-12) { normal = new(null, Graph3DNormalMethod.Undefined, $"surface:{surface.Id}:analytic-zero-gradient", new(GraphDiagnosticKind.EvaluationFailure, "graph3d.normal-zero-gradient", "The analytic surface gradient is zero."), surface.Revision); return true; }
        normal = new(candidate.Normalize(), Graph3DNormalMethod.AnalyticGradient, $"surface:{surface.Id}:analytic-gradient", null, surface.Revision); return true;
    }
    private (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) EvaluateSurface(Graph3DExplicitSurface surface, double x, double y, EvaluationContext context)
    {
        if (surface.Branches is { Count: > 0 })
        {
            foreach (var branch in surface.Branches)
            {
                var condition = _evaluator.Evaluate(branch.Condition, new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context);
                if (condition.Value is > 0) return EvaluatePoint(["x", "y", branch.Expression], new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context);
                if (branch.IncludeBoundary && IsBranchBoundary(branch.Condition, x, y, context)) return EvaluatePoint(["x", "y", branch.Expression], new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context);
                if (condition.Diagnostic is not null && condition.Diagnostic.Code != "graph3d.evaluation-failed") return (null, condition.Diagnostic);
            }
            return (null, new(GraphDiagnosticKind.DomainExhausted, "graph3d.piecewise-hole", "No ordered piecewise-surface branch includes this point."));
        }
        return EvaluatePoint(["x", "y", surface.Expression], new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context);
    }
    private bool IsBranchBoundary(string conditionSource, double x, double y, EvaluationContext context)
    {
        var parsed = new MathExpressionParser().Parse(conditionSource); if (!parsed.IsSuccess || parsed.Expression is not BinaryExpression comparison || comparison.Operator is not ("<" or ">" or "<=" or ">=" or "==" or "=")) return false;
        var variables = new Dictionary<string, double> { ["x"] = x, ["y"] = y }; var left = _evaluator.Evaluate(ExpressionSourceSerializer.Serialize(comparison.Left), variables, context).Value; var right = _evaluator.Evaluate(ExpressionSourceSerializer.Serialize(comparison.Right), variables, context).Value;
        return left is { } leftValue && right is { } rightValue && Math.Abs(leftValue - rightValue) <= 1e-12;
    }
    private (Graph3DPoint? Point, GraphDiagnostic? Diagnostic) EvaluatePoint(IReadOnlyList<string> expressions, IReadOnlyDictionary<string, double> variables, EvaluationContext context)
    {
        var values = new double[expressions.Count]; for (var index = 0; index < expressions.Count; index++) { var result = _evaluator.Evaluate(expressions[index], variables, context); if (result.Value is null) return (null, result.Diagnostic); values[index] = result.Value.Value; } return (new(values[0], values[1], values[2]), null);
    }
    private static double Interpolate(Graph3DDomainInterval interval, int index, int resolution) => interval.Minimum.ApproximateValue + (interval.Maximum.ApproximateValue - interval.Minimum.ApproximateValue) * index / resolution;
}

// Absolute computation size, independent of the machine running it. A 20M-cell
// workload is "Extreme" on a laptop and a workstation alike — whether it is
// *dangerous* is a separate, hardware-relative question (see Graph3DRiskAssessor).
