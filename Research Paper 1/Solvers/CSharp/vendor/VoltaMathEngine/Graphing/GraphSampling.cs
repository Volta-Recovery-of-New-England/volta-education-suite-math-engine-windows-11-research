using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed record GraphSamplingProfile(int InitialSamples = 96, int MaximumSamples = 2048, int MaximumDepth = 10, double CurvatureTolerance = 0.08, double DiscontinuityRatio = 8)
{
    public GraphSamplingProfile Validate()
    {
        if (InitialSamples < 2 || MaximumSamples < InitialSamples || MaximumDepth < 0 || !double.IsFinite(CurvatureTolerance) || CurvatureTolerance <= 0 || !double.IsFinite(DiscontinuityRatio) || DiscontinuityRatio <= 1)
            throw new ArgumentException("Graph sampling profile is invalid.");
        return this;
    }
}

public sealed class AdaptiveCartesianSampler
{
    public GraphPolyline Sample(CartesianPlotObject plot, GraphExpressionResult expression, GraphViewport viewport, IGraphExpressionService evaluator, GraphSamplingProfile? profile = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(plot); ArgumentNullException.ThrowIfNull(expression); ArgumentNullException.ThrowIfNull(evaluator);
        var settings = (profile ?? new()).Validate(); viewport.Validate(); plot.Validate();
        if (plot.DomainSet is { } domainSet)
        {
            var pieces = domainSet.Intervals.Select(interval => Sample(plot with { Domain = interval, DomainSet = null }, expression, viewport, evaluator, settings, cancellationToken)).ToArray();
            return new(pieces.SelectMany(piece => piece.Points).ToArray(), pieces.SelectMany(piece => piece.Diagnostics).Distinct().ToArray(), pieces.SelectMany(piece => piece.ContinuousSegments).ToArray());
        }
        var domain = plot.Domain ?? (plot.Orientation == CartesianOrientation.YFromX ? new(viewport.MinimumX, viewport.MaximumX) : new(viewport.MinimumY, viewport.MaximumY));
        var start = Math.Max(domain.Minimum, plot.Orientation == CartesianOrientation.YFromX ? viewport.MinimumX : viewport.MinimumY);
        var end = Math.Min(domain.Maximum, plot.Orientation == CartesianOrientation.YFromX ? viewport.MaximumX : viewport.MaximumY);
        if (start > end) return new([], [new(GraphDiagnosticKind.DomainExhausted, "graph.domain-empty", "The plot domain does not overlap the visible viewport.")]);
        var samples = new List<GraphSample>();
        var diagnostics = new List<GraphDiagnostic>();
        var count = Math.Max(2, settings.InitialSamples);
        void SampleGrid(int n)
        {
            samples.Clear(); diagnostics.Clear();
            for (var i = 0; i < n; i++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                var parameter = start + (end - start) * i / (n - 1);
                var sample = expression.IsSuccess && domain.Contains(parameter) ? evaluator.Evaluate(expression, parameter, cancellationToken) : new(parameter, null, new(GraphDiagnosticKind.DomainExhausted, "graph.domain-excluded", "The point is outside the declared domain.", parameter));
                samples.Add(sample); if (sample.Diagnostic is not null) diagnostics.Add(sample.Diagnostic);
            }
        }
        SampleGrid(count);
        // A function that turns at a large share of the starting samples (sin(x^2) far from the origin) oscillates faster than the grid can see, and bisection
        // from such a grid follows whichever wave the samples happened to land on. Its grid is made four times finer before refining, within the sample budget.
        if (Oscillates(samples) && count * 4 <= settings.MaximumSamples / 2) SampleGrid(count * 4);
        var cached = new CachingEvaluator(evaluator);
        var gridDiagnostics = diagnostics.Count;
        List<GraphSample> RefineAll(int limit)
        {
            diagnostics.RemoveRange(gridDiagnostics, diagnostics.Count - gridDiagnostics);
            var result = new List<GraphSample>();
            for (var i = 0; i < samples.Count - 1; i++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                Refine(samples[i], samples[i + 1], 0, limit, result, cached, expression, settings, viewport, diagnostics, cancellationToken);
            }
            if (samples.Count > 0 && result.Count < settings.MaximumSamples) result.Add(samples[^1]);
            return result;
        }
        var refined = RefineAll(settings.MaximumDepth);
        // Refinement runs left to right, so a budget spent before the right end leaves the rest of the curve at grid spacing (sin(x^2) drawn finely on the left
        // and not at all on the right). The depth is then lowered until the whole range fits, so every part is refined equally far; the evaluations are reused.
        var budgetReached = refined.Count >= settings.MaximumSamples;
        for (var limit = settings.MaximumDepth - 1; refined.Count >= settings.MaximumSamples && limit >= 0; limit--) refined = RefineAll(limit);
        var points = new List<GraphCoordinate>();
        var segments = new List<IReadOnlyList<GraphCoordinate>>();
        var currentSegment = new List<GraphCoordinate>();
        GraphCoordinate? previousCoordinate = null;
        foreach (var sample in refined)
        {
            if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite)
            {
                if (sample.Diagnostic is not null && !diagnostics.Contains(sample.Diagnostic)) diagnostics.Add(sample.Diagnostic);
                if (currentSegment.Count > 0) { segments.Add(currentSegment.ToArray()); currentSegment.Clear(); }
                previousCoordinate = null;
                continue;
            }
            if (previousCoordinate is { } previous && IsDiscontinuous(previous, coordinate, settings.DiscontinuityRatio) && currentSegment.Count > 0) { segments.Add(currentSegment.ToArray()); currentSegment.Clear(); previousCoordinate = null; }
            points.Add(coordinate); currentSegment.Add(coordinate);
            previousCoordinate = coordinate;
        }
        if (currentSegment.Count > 0) segments.Add(currentSegment.ToArray());
        if (budgetReached) diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph.sampling-budget", "The bounded graph sampling budget was reached."));
        return new(points, diagnostics.Distinct().ToArray(), segments);
    }

    private static void Refine(GraphSample left, GraphSample right, int depth, int limit, List<GraphSample> output, IGraphExpressionService evaluator, GraphExpressionResult expression, GraphSamplingProfile profile, GraphViewport viewport, List<GraphDiagnostic> diagnostics, CancellationToken token)
    {
        if (output.Count >= profile.MaximumSamples) return;
        // Where one neighbour is defined and the other is not (the end of sqrt(r^2 - x^2), the start of a gamma branch), the edge of the defined part is found by
        // bisection, so the curve is drawn out to it instead of stopping at the last grid point.
        if ((left.Coordinate is { IsFinite: true }) != (right.Coordinate is { IsFinite: true }) && (left.Coordinate is { IsFinite: true } ? right : left).Diagnostic?.Code != "graph.domain-excluded"
            && FindEdge(left, right, evaluator, expression, viewport, token) is { Count: > 0 } chain)
        {
            // The chain halves its distance to the edge at each point, so a curve that steepens toward the edge (ln, a pole) is followed rather than cut by one chord.
            if (left.Coordinate is { IsFinite: true })
            {
                var previous = left;
                foreach (var point in chain) { Refine(previous, point, depth + 1, limit, output, evaluator, expression, profile, viewport, diagnostics, token); previous = point; }
                if (output.Count < profile.MaximumSamples) output.Add(previous);
            }
            else
            {
                output.Add(left);
                chain.Reverse(); chain.Add(right);
                for (var i = 0; i < chain.Count - 1; i++) Refine(chain[i], chain[i + 1], depth + 1, limit, output, evaluator, expression, profile, viewport, diagnostics, token);
            }
            return;
        }
        output.Add(left);
        if (output.Count >= profile.MaximumSamples || left.Coordinate is not { } a || right.Coordinate is not { } b) return;
        // A sign change between neighbours only means a break if the jump survives refinement down to the depth limit.
        // A smooth curve crossing zero shrinks its jump with the interval; a pole does not.
        var projection = viewport.CreateProjection(new(1024, 768));
        if (depth >= profile.MaximumDepth)
        {
            // At the finest spacing a chord still several pixels tall is a jump (a step, or a pole's two sides) unless its midpoint lies well between its ends,
            // which a steep but continuous curve (gamma beside a pole) does and a step (level with one end) or a pole (beyond both ends) does not.
            var jump = IsSignJump(a, b);
            if (!jump && a.IsFinite && b.IsFinite && Math.Abs(projection.ToScreen(b).Y - projection.ToScreen(a).Y) > 4)
            {
                var finest = evaluator.Evaluate(expression, (left.Parameter + right.Parameter) / 2, token).Coordinate;
                if (finest is not { IsFinite: true } f) jump = true;
                else
                {
                    var (ya, yb, yf) = (projection.ToScreen(a).Y, projection.ToScreen(b).Y, projection.ToScreen(f).Y);
                    jump = Math.Min(yf - Math.Min(ya, yb), Math.Max(ya, yb) - yf) < 0.5;
                }
            }
            if (jump)
            {
                var diagnostic = new GraphDiagnostic(GraphDiagnosticKind.InsufficientConfidence, "graph.discontinuity-suspected", "Adjacent samples suggest a discontinuity; the segment was not bridged.", (left.Parameter + right.Parameter) / 2);
                diagnostics.Add(diagnostic);
                output.Add(new GraphSample(diagnostic.Parameter ?? left.Parameter, null, diagnostic));
            }
            return;
        }
        if (depth >= limit) return;
        var parameter = (left.Parameter + right.Parameter) / 2;
        var middle = evaluator.Evaluate(expression, parameter, token);
        if (middle.Diagnostic is not null) diagnostics.Add(middle.Diagnostic);
        var shouldRefine = middle.Coordinate is { } m && a.IsFinite && b.IsFinite && m.IsFinite &&
            (DistanceToLine(projection.ToScreen(m), projection.ToScreen(a), projection.ToScreen(b)) > profile.CurvatureTolerance ||
             IsDiscontinuous(a, b, profile.DiscontinuityRatio));
        if (middle.Coordinate is null || IsDiscontinuous(a, b, profile.DiscontinuityRatio)) shouldRefine = true;
        if (middle.Coordinate is { } midpoint && IsSuspiciousSignReversal(a, b, midpoint)) shouldRefine = true;
        // A midpoint beyond both ends of a chord too steep for the distance test (a pole with a tiny residue, thinner than the sample spacing) is a turn the
        // chord would cut off.
        if (!shouldRefine && middle.Coordinate is { IsFinite: true } beyond && a.IsFinite && b.IsFinite)
        {
            var (ya, yb, ym) = (projection.ToScreen(a).Y, projection.ToScreen(b).Y, projection.ToScreen(beyond).Y);
            if (ym < Math.Min(ya, yb) - 0.5 || ym > Math.Max(ya, yb) + 0.5) shouldRefine = true;
        }
        // A chord under a pixel wide looks straight to the distance test even when it is a step: the midpoint lies on the vertical line, level with one end
        // (the flat side of the step) instead of between the ends.
        if (!shouldRefine && middle.Coordinate is { IsFinite: true } stepMiddle && a.IsFinite && b.IsFinite)
        {
            var (sa, sb, sm) = (projection.ToScreen(a), projection.ToScreen(b), projection.ToScreen(stepMiddle));
            if (Math.Abs(sb.X - sa.X) < 1 && Math.Abs(sb.Y - sa.Y) > 2 && Math.Min(Math.Abs(sm.Y - sa.Y), Math.Abs(sm.Y - sb.Y)) < 0.5) shouldRefine = true;
        }
        // A chord a few pixels wide crossing most of the view (between two close poles) is near enough vertical that a midpoint far below or above its middle
        // is still close to it in distance; the shape of the curve on screen depends on where it is, so an on-screen midpoint more than two pixels off the
        // chord's middle height is refined. Narrower chords than a quarter pixel look the same either way and are left.
        if (!shouldRefine && middle.Coordinate is { IsFinite: true } steepMiddle && a.IsFinite && b.IsFinite && steepMiddle.Y >= viewport.MinimumY && steepMiddle.Y <= viewport.MaximumY)
        {
            var (sa, sb, sm) = (projection.ToScreen(a), projection.ToScreen(b), projection.ToScreen(steepMiddle));
            if (Math.Abs(sb.X - sa.X) >= 0.25 && Math.Abs(sm.Y - (sa.Y + sb.Y) / 2) > 2) shouldRefine = true;
        }
        // A midpoint can sit on the chord while the curve between swings away from it (one whole wave across the interval), so a wide interval whose midpoint
        // agrees is also checked at its quarter points before it is accepted as straight.
        if (!shouldRefine && middle.Coordinate is { IsFinite: true } && a.IsFinite && b.IsFinite && Math.Abs(projection.ToScreen(b).X - projection.ToScreen(a).X) > 2)
            foreach (var fraction in new[] { 0.25, 0.75 })
            {
                var quarter = evaluator.Evaluate(expression, left.Parameter + (right.Parameter - left.Parameter) * fraction, token);
                if (quarter.Coordinate is not { IsFinite: true } q || DistanceToLine(projection.ToScreen(q), projection.ToScreen(a), projection.ToScreen(b)) > profile.CurvatureTolerance * 4) { shouldRefine = true; break; }
            }
        if (shouldRefine)
        {
            Refine(left, middle, depth + 1, limit, output, evaluator, expression, profile, viewport, diagnostics, token);
            Refine(middle, right, depth + 1, limit, output, evaluator, expression, profile, viewport, diagnostics, token);
        }
    }

    /// <summary>The defined samples found by bisecting toward the boundary between a defined and an undefined neighbour, to 2^-20 of their spacing, nearest the
    /// defined neighbour first. A function that
    /// leaves the view on the way (an asymptote) stops there, since the rest of the approach is off screen. Empty when bisection finds
    /// nothing nearer than the defined neighbour.</summary>
    private static List<GraphSample> FindEdge(GraphSample left, GraphSample right, IGraphExpressionService evaluator, GraphExpressionResult expression, GraphViewport viewport, CancellationToken token)
    {
        var (defined, undefined) = left.Coordinate is { IsFinite: true } ? (left, right) : (right, left);
        var chain = new List<GraphSample>();
        for (var i = 0; i < 20; i++)
        {
            token.ThrowIfCancellationRequested();
            var middle = evaluator.Evaluate(expression, (defined.Parameter + undefined.Parameter) / 2, token);
            if (middle.Coordinate is { IsFinite: true } point)
            {
                defined = middle; chain.Add(middle);
                if (point.Y > viewport.MaximumY || point.Y < viewport.MinimumY) break;
            }
            else undefined = middle;
        }
        return chain;
    }

    /// <summary>Remembers each evaluation, so refining again at a lower depth costs no new evaluations.</summary>
    private sealed class CachingEvaluator(IGraphExpressionService inner) : IGraphExpressionService
    {
        private readonly Dictionary<double, GraphSample> _samples = [];
        public GraphExpressionResult Prepare(string source, string independentVariable, EvaluationContext context, SymbolTable? symbols = null) => inner.Prepare(source, independentVariable, context, symbols);
        public GraphSample Evaluate(GraphExpressionResult expression, double parameter, CancellationToken cancellationToken = default)
        {
            if (_samples.TryGetValue(parameter, out var sample)) return sample;
            return _samples[parameter] = inner.Evaluate(expression, parameter, cancellationToken);
        }
    }

    /// <summary>True when more than a quarter of the interior samples are turning points, the mark of a wave shorter than a few sample spacings.</summary>
    private static bool Oscillates(List<GraphSample> samples)
    {
        var turns = 0; var interior = 0;
        for (var i = 1; i < samples.Count - 1; i++)
        {
            if (samples[i - 1].Coordinate is not { IsFinite: true } p || samples[i].Coordinate is not { IsFinite: true } c || samples[i + 1].Coordinate is not { IsFinite: true } n) continue;
            interior++;
            if ((c.Y - p.Y) * (n.Y - c.Y) < 0) turns++;
        }
        return interior > 8 && turns > interior / 4;
    }

    private static bool IsDiscontinuous(GraphCoordinate a, GraphCoordinate b, double ratio) =>
        !a.IsFinite || !b.IsFinite || Math.Abs(b.X - a.X) > ratio * Math.Max(1, Math.Abs(a.X) + Math.Abs(b.X)) || Math.Abs(b.Y - a.Y) > ratio * Math.Max(1, Math.Abs(a.Y) + Math.Abs(b.Y));
    private static bool IsSignJump(GraphCoordinate left, GraphCoordinate right) =>
        left.Y != 0 && right.Y != 0 && Math.Sign(left.Y) != Math.Sign(right.Y) && Math.Abs(right.Y - left.Y) > .25 * Math.Max(1, Math.Max(Math.Abs(left.Y), Math.Abs(right.Y)));
    private static bool IsSuspiciousSignReversal(GraphCoordinate left, GraphCoordinate right, GraphCoordinate midpoint)
    {
        if (left.Y == 0 || right.Y == 0 || Math.Sign(left.Y) == Math.Sign(right.Y)) return false;
        var linearMidpoint = (left.Y + right.Y) / 2;
        var scale = Math.Max(1, Math.Max(Math.Abs(left.Y), Math.Max(Math.Abs(right.Y), Math.Abs(midpoint.Y))));
        return Math.Abs(midpoint.Y - linearMidpoint) / scale > .25;
    }
    private static double DistanceToLine(GraphScreenPoint point, GraphScreenPoint a, GraphScreenPoint b)
    {
        var dx = b.X - a.X; var dy = b.Y - a.Y; var length = Math.Sqrt(dx * dx + dy * dy);
        return length == 0 ? Math.Sqrt(Math.Pow(point.X - a.X, 2) + Math.Pow(point.Y - a.Y, 2)) : Math.Abs(dy * point.X - dx * point.Y + b.X * a.Y - b.Y * a.X) / length;
    }
}

public sealed class GraphEvaluationCoordinator : IDisposable
{
    private readonly AdaptiveCartesianSampler _sampler;
    private readonly object _gate = new();
    private CancellationTokenSource? _active;
    private long _generation;
    public GraphEvaluationCoordinator(AdaptiveCartesianSampler? sampler = null) => _sampler = sampler ?? new();
    public long CurrentGeneration { get { lock (_gate) return _generation; } }
    public async Task<GraphEvaluationResult> EvaluateAsync(CartesianPlotObject plot, GraphExpressionResult expression, GraphViewport viewport, IGraphExpressionService evaluator, GraphSamplingProfile? profile = null, CancellationToken cancellationToken = default)
    {
        CancellationTokenSource source;
        long generation;
        lock (_gate) { _active?.Cancel(); _active?.Dispose(); _active = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken); source = _active; generation = ++_generation; }
        try
        {
            var polyline = await Task.Run(() => _sampler.Sample(plot, expression, viewport, evaluator, profile, source.Token), source.Token).ConfigureAwait(false);
            lock (_gate) if (generation != _generation) return new(generation, false, null, [new(GraphDiagnosticKind.InsufficientConfidence, "graph.stale-result", "A newer graph request superseded this result.")]);
            return new(generation, true, polyline, polyline.Diagnostics);
        }
        catch (OperationCanceledException) when (source.IsCancellationRequested) { return new(generation, false, null, [new(GraphDiagnosticKind.InsufficientConfidence, "graph.canceled", "Graph evaluation was canceled.")]); }
        finally { lock (_gate) if (ReferenceEquals(_active, source)) { _active.Dispose(); _active = null; } }
    }
    public void Cancel() { lock (_gate) { _generation++; _active?.Cancel(); } }
    public void Dispose() { lock (_gate) { _active?.Cancel(); _active?.Dispose(); _active = null; } }
}

public sealed record GraphEvaluationResult(long Generation, bool IsCurrent, GraphPolyline? Polyline, IReadOnlyList<GraphDiagnostic> Diagnostics);
