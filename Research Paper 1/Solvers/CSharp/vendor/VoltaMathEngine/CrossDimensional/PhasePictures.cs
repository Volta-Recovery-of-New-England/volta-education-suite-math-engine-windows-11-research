using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.CrossDimensional;

internal static partial class CrossDimensionalOperations
{
    /// <summary>A closed orbit found by the periodic-orbit owner: a point on it, its period, its Floquet multipliers and one period of it as a polyline.</summary>
    internal sealed record ClosedOrbit(double[] Point, double Period, IReadOnlyList<Complex> Multipliers, OrbitStability Stability, IReadOnlyList<(double X, double Y)> Path);

    /// <summary>
    /// The drawn phase portrait of a planar polynomial field in a window: equilibria marked by kind (sink, source, saddle, nonhyperbolic), saddle
    /// separatrices and closed orbits as curves, basin boundaries as grid-cell edges between cells that end at different attractors, the Poincaré
    /// section of each focus as a dashed segment with successive returns marked, and the basin label of every grid cell (attractor index, or
    /// <see cref="BasinEscaped"/>, or <see cref="BasinUnreliable"/>).
    /// </summary>
    internal sealed record PhasePicture(
        (double XLo, double XHi, double YLo, double YHi) Window,
        IReadOnlyList<IReadOnlyList<(double X, double Y)>> Curves,
        IReadOnlyList<ZeroSegment> Boundaries,
        IReadOnlyList<ZeroSegment> Sections,
        IReadOnlyList<((double X, double Y) At, string Kind)> Points,
        int[,] Basins,
        IReadOnlyList<ClosedOrbit> Orbits,
        ApproximationStatus Status,
        IReadOnlyList<string> Notes);

    internal const int BasinEscaped = -2;
    internal const int BasinUnreliable = -1;

    /// <summary>Time each basin trajectory is followed before a cell is called unreliable.</summary>
    internal const double BasinHorizon = 60;

    /// <summary>Time allowed for one return to a Poincaré section.</summary>
    internal const double ReturnHorizon = 60;

    private static readonly NumericalTolerance PictureTolerance = new(1e-8, 1e-8);

    /// <summary>
    /// phasegeom drawn. The equilibria, their types and the separatrices are those of <see cref="PhaseGeometry"/>. Basins: a grid of starting points
    /// (side from <paramref name="basinSide"/>) is followed by the adaptive ODE solver until it comes within a capture radius of a sink, leaves a
    /// large disc, or runs out of time; a cell that ends nowhere is <c>unreliable:basin</c> and belongs to no basin. Closed orbits: around each focus
    /// or linear center, the return map of the horizontal ray to its right is sampled at <paramref name="seeds"/> points and every sign change of
    /// P(s) − s is handed as a guess to the periodic-orbit owner (single shooting with Floquet multipliers); only an orbit it proves is drawn.
    /// </summary>
    internal static PhasePicture PhasePictureOf(FunctionExpression call, int basinSide, int seeds, int returns, int orbitSamples)
    {
        var names = Variables(call.Arguments[1], 2);
        var components = Items(call.Arguments[0], 2, "field");
        var length = call.Arguments.Length == 3 ? RealNumber(call.Arguments[2], "separatrix length") : 5;
        if (!(length > 0) || length > 1000) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The separatrix length must be positive and at most 1000.");
        var portrait = PhaseGeometry(components[0], components[1], names, length);
        if (portrait.Unresolved is { } unresolved) throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, unresolved);
        var fp = Poly(components[0], names, "first component");
        var gp = Poly(components[1], names, "second component");
        if (!PolynomialVectorField.TryParse(names, [ExpressionSourceSerializer.Serialize(fp.ToExpression(names)), ExpressionSourceSerializer.Serialize(gp.ToExpression(names))], out var field, out var reason) || field is null)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NonPolynomial, $"The field could not be compiled: {reason}");
        if (field.Parameters.Length > 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, $"Give {field.Parameters[0]} a value first; the field may use only {names[0]} and {names[1]}.");
        var rhs = field.CompileDouble();

        // The window: the equilibria with room around them, at least [−2, 2] on each side of their centre.
        var xs = portrait.Equilibria.Select(static e => e.X).DefaultIfEmpty(0).ToList();
        var ys = portrait.Equilibria.Select(static e => e.Y).DefaultIfEmpty(0).ToList();
        var (cx, cy) = ((xs.Min() + xs.Max()) / 2, (ys.Min() + ys.Max()) / 2);
        var half = Math.Max(2, 0.75 * Math.Max(xs.Max() - xs.Min(), ys.Max() - ys.Min()) + 1);
        var window = (cx - half, cx + half, cy - half, cy + half);
        var notes = new List<string> { $"Window [{G(window.Item1)}, {G(window.Item2)}] × [{G(window.Item3)}, {G(window.Item4)}] ({names[0]} across, {names[1]} up), chosen around the equilibria." };
        var statuses = new List<ApproximationStatus>();

        var curves = new List<IReadOnlyList<(double X, double Y)>>();
        var points = new List<((double X, double Y), string)>();
        foreach (var e in portrait.Equilibria)
        {
            var kind = !e.Decided ? "unresolved" : e.NonHyperbolic ? "nonhyperbolic" : e.Type.StartsWith("saddle", StringComparison.Ordinal) ? "saddle" : e.Type.StartsWith("stable", StringComparison.Ordinal) ? "sink" : "source";
            points.Add(((e.X, e.Y), kind));
            curves.AddRange(e.Separatrices);
            statuses.Add(e.Status switch { "exact" => ApproximationStatus.Exact, "certified" => ApproximationStatus.Certified, _ => ApproximationStatus.Unverified });
            notes.Add($"({G(e.X)}, {G(e.Y)}): {e.Type}{(e.NonHyperbolic ? $" — {CrossDimensionalCodes.NonHyperbolic}: the linear type does not classify the nonlinear behaviour" : "")}, {e.Status}.");
            if (e.SeparatrixNote is { } s) notes.Add(s);
        }
        if (portrait.Equilibria.Count == 0) notes.Add("The field has no real equilibria.");
        if (portrait.Equilibria.Any(static e => e.Separatrices.Count > 0)) { notes.Add("Separatrices (saddle manifolds) are numerical integrations."); statuses.Add(ApproximationStatus.Numerical); }

        // Closed orbits, found from the return map of a section through each focus or linear center.
        var orbits = new List<ClosedOrbit>();
        var sections = new List<ZeroSegment>();
        foreach (var e in portrait.Equilibria.Where(static e => e.Decided && !e.Type.StartsWith("saddle", StringComparison.Ordinal) && (e.Type.Contains("focus", StringComparison.Ordinal) || e.Type.Contains("imaginary", StringComparison.Ordinal))))
        {
            var reach = window.Item2 - e.X;
            if (!(reach > 0)) continue;
            sections.Add(new(e.X, e.Y, window.Item2, e.Y));
            var direction = Math.Sign(rhs([e.X + reach / 2, e.Y])[1]);
            if (direction == 0) { notes.Add($"The section to the right of ({G(e.X)}, {G(e.Y)}) is not crossed transversally, so no return map is drawn there."); continue; }
            double? Return(double s, out double time) => ReturnTo(rhs, e.X, e.Y, s, direction, out time);
            var samples = Enumerable.Range(1, seeds).Select(k => e.X + reach * k / (seeds + 1)).Select(s => (S: s, P: Return(s, out var t), T: t)).ToList();
            for (var k = 0; k + 1 < samples.Count; k++)
            {
                var (a, b) = (samples[k], samples[k + 1]);
                if (a.P is not { } pa || b.P is not { } pb || Math.Sign(pa - a.S) == Math.Sign(pb - b.S) || pa == a.S && pb == b.S) continue;
                // Narrow the sign change of P(s) − s a little before handing it to the owner as a guess.
                var (lo, hi, flo) = (a.S, b.S, pa - a.S);
                var guessT = (a.T + b.T) / 2;
                for (var i = 0; i < 12; i++)
                {
                    var mid = (lo + hi) / 2;
                    if (Return(mid, out var tm) is not { } pm) break;
                    guessT = tm;
                    if (Math.Sign(pm - mid) == Math.Sign(flo)) { lo = mid; flo = pm - mid; } else hi = mid;
                }
                var found = FloquetAnalysis.FindPeriodicOrbit(field, [(lo + hi) / 2, e.Y], guessT);
                if (found.Disposition != DynamicsDisposition.Proven || found.Point.IsDefaultOrEmpty || found.Floquet is not { } floquet) { notes.Add($"A sign change of the return map near {names[0]} = {G((lo + hi) / 2)} gave no proven closed orbit: {found.Detail}."); continue; }
                var path = OrbitPath(rhs, [.. found.Point], found.Period, orbitSamples);
                if (path.Count < 2 || orbits.Any(o => Distance(o.Path, found.Point[0], found.Point[1]) < 1e-4 * half)) continue;
                orbits.Add(new([.. found.Point], found.Period, floquet.Multipliers, floquet.Stability, path));
            }
            // The return map shown as successive returns of the seed nearest the middle of the section.
            var seed = samples[samples.Count / 2].S;
            for (var n = 0; n < returns; n++)
            {
                if (Return(seed, out _) is not { } next || next > window.Item2 + half) break;
                points.Add(((next, e.Y), "return"));
                seed = next;
            }
        }
        foreach (var o in orbits)
        {
            curves.Add(o.Path);
            var nontrivial = o.Multipliers.OrderByDescending(m => Complex.Abs(m - 1)).First();
            notes.Add($"Closed orbit through ({G(o.Point[0])}, {G(o.Point[1])}) with period {G(o.Period)}, numerical (single shooting by the periodic-orbit owner): Floquet multipliers {string.Join(", ", o.Multipliers.Select(MultiplierText))}; the nontrivial multiplier {MultiplierText(nontrivial)} makes it {StabilityWord(o.Stability)}.");
            statuses.Add(ApproximationStatus.Numerical);
        }
        if (sections.Count > 0)
        {
            notes.Add($"Poincaré section{(sections.Count > 1 ? "s" : "")} dashed: the horizontal ray to the right of each focus or center, crossed with the flow; up to {returns} successive returns of one point are marked. Returns are found by the adaptive ODE solver (tolerance {PictureTolerance.Absolute:G2}), numerical.");
            statuses.Add(ApproximationStatus.Numerical);
            if (orbits.Count == 0) notes.Add($"No closed orbit was found from {seeds} sample points of the return map.");
        }

        // Basins of the sinks and of the stable closed orbits.
        var sinks = portrait.Equilibria.Where(static e => e.Decided && !e.NonHyperbolic && e.Type.StartsWith("stable", StringComparison.Ordinal)).Select(static e => (e.X, e.Y)).ToList();
        var stableOrbits = orbits.Where(static o => o.Stability == OrbitStability.Stable).ToList();
        var basins = new int[basinSide, basinSide];
        var boundaries = new List<ZeroSegment>();
        if (sinks.Count + stableOrbits.Count > 0)
        {
            var (x0, x1, y0, y1) = window;
            var (dx, dy) = ((x1 - x0) / basinSide, (y1 - y0) / basinSide);
            var capture = 0.01 * half;
            var escape = 100 * half;
            // Capture by a sink or by a stable closed orbit ends the run at once, so a cell costs only the time it takes to settle.
            var events = sinks.Select(s => new OdeEventSpec((_, y) => Math.Sqrt((y[0] - s.X) * (y[0] - s.X) + (y[1] - s.Y) * (y[1] - s.Y)) - capture, -1, true))
                .Concat(stableOrbits.Select(o => new OdeEventSpec((_, y) => Distance(o.Path, y[0], y[1]) - capture, -1, true)))
                .Append(new OdeEventSpec((_, y) => Math.Sqrt((y[0] - cx) * (y[0] - cx) + (y[1] - cy) * (y[1] - cy)) - escape, 1, true)).ToImmutableArray();
            var options = new OdeOptions(new NumericalTolerance(1e-6, 1e-6), MaximumSteps: 50_000, Events: events);
            Parallel.For(0, basinSide * basinSide, index =>
            {
                var (i, j) = (index % basinSide, index / basinSide);
                double[] start = [x0 + (i + 0.5) * dx, y0 + (j + 0.5) * dy];
                var run = OdeSolver.Solve((_, y) => rhs(y), 0, start, BasinHorizon, OdeMethod.AdaptiveRk45, options);
                var label = BasinUnreliable;
                if (run.Termination == OdeTermination.Event && run.Events.Length > 0) label = run.Events[^1].Index < sinks.Count + stableOrbits.Count ? run.Events[^1].Index : BasinEscaped;
                else if (run.Complete)
                {
                    var end = run.Final;
                    var sink = sinks.FindIndex(q => Math.Sqrt((end[0] - q.X) * (end[0] - q.X) + (end[1] - q.Y) * (end[1] - q.Y)) < capture);
                    var orbit = stableOrbits.FindIndex(o => Distance(o.Path, end[0], end[1]) < capture);
                    if (sink >= 0) label = sink;
                    else if (orbit >= 0) label = sinks.Count + orbit;
                    else if (Math.Sqrt((end[0] - cx) * (end[0] - cx) + (end[1] - cy) * (end[1] - cy)) >= escape) label = BasinEscaped;
                }
                basins[i, j] = label;
            });
            for (var i = 0; i < basinSide; i++)
                for (var j = 0; j < basinSide; j++)
                {
                    if (i + 1 < basinSide && basins[i, j] != basins[i + 1, j]) boundaries.Add(new(x0 + (i + 1) * dx, y0 + j * dy, x0 + (i + 1) * dx, y0 + (j + 1) * dy));
                    if (j + 1 < basinSide && basins[i, j] != basins[i, j + 1]) boundaries.Add(new(x0 + i * dx, y0 + (j + 1) * dy, x0 + (i + 1) * dx, y0 + (j + 1) * dy));
                }
            var counts = Enumerable.Range(0, sinks.Count + stableOrbits.Count).Select(k => (k, n: basins.Cast<int>().Count(v => v == k))).ToList();
            var unreliable = basins.Cast<int>().Count(static v => v == BasinUnreliable);
            var escaped = basins.Cast<int>().Count(static v => v == BasinEscaped);
            notes.Add($"Basins on a {basinSide} × {basinSide} grid of starting points (cell centres), each followed by the adaptive ODE solver (tolerance 1e-6) for time {G(BasinHorizon)} until it comes within {G(capture)} of a sink or a stable closed orbit: "
                + string.Join("; ", counts.Select(c => c.k < sinks.Count ? $"{c.n} cells to the sink ({G(sinks[c.k].X)}, {G(sinks[c.k].Y)})" : $"{c.n} cells to the closed orbit of period {G(stableOrbits[c.k - sinks.Count].Period)}"))
                + $"{(escaped > 0 ? $"; {escaped} cells escape past radius {G(escape)}" : "")}. Boundaries are drawn along the cell edges between cells that end differently, at the grid resolution: numerical, never exact.");
            if (unreliable > 0) notes.Add($"unreliable:basin: {unreliable} cells did not reach an attractor or escape within time {G(BasinHorizon)}; they belong to no basin.");
            statuses.Add(ApproximationStatus.Numerical);
        }
        else notes.Add("No sink or stable closed orbit was found, so no basin is drawn.");

        return new(window, curves, boundaries, sections, points, basins, orbits, ApproximationStatuses.Weakest(statuses.DefaultIfEmpty(ApproximationStatus.Exact)), notes);
    }

    /// <summary>
    /// pdetype drawn: the curve where B² − 4AC = 0 (the coefficients of A u_xx + B u_xy + C u_yy) solid, and on a coarse grid of the window a cross
    /// where the equation is hyperbolic and a circle where it is elliptic. The window is [−5, 5]² about the origin, or about the given point, which is
    /// marked with a diamond. A constant discriminant has no type-change curve and is refused with its type.
    /// </summary>
    internal static (List<ZeroSegment> Curve, List<((double X, double Y) At, string Kind)> Points, (double XLo, double XHi, double YLo, double YHi) Window, List<string> Notes) PdeTypePicture(FunctionExpression call, int grid, int marks)
    {
        var names = Variables(call.Arguments[3], 2);
        var discriminant = VariationalAlgebra.Simplify(Ex.Sub(Ex.Pow(call.Arguments[1], 2), Ex.Mul(Ex.Int(4), Ex.Mul(call.Arguments[0], call.Arguments[2]))));
        if (Ex.FreeSymbols(discriminant).Count == 0)
        {
            var answer = PdeType(call);
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NotApplicable, $"B² − 4AC = {Show(discriminant)} does not depend on the point, so the equation is {(answer.Expression is { } e ? Show(e) : "of one type")} everywhere and there is no type-change curve to draw.");
        }
        if (Ex.FreeSymbols(discriminant).Any(v => v != names[0] && v != names[1]))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, $"The discriminant {Show(discriminant)} uses names other than {names[0]} and {names[1]}; give them values first.");
        if (!DoubleFunction.TryCompile2(discriminant, names[0], names[1], out var d))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NoExactDerivative, $"The discriminant {Show(discriminant)} could not be evaluated on the plane.");
        var (cx, cy) = (0.0, 0.0);
        var points = new List<((double X, double Y), string)>();
        if (call.Arguments.Length == 5)
        {
            var at = Items(call.Arguments[4], 2, "point");
            (cx, cy) = (RealNumber(at[0], "point"), RealNumber(at[1], "point"));
            points.Add(((cx, cy), "point"));
        }
        var window = (cx - 5, cx + 5, cy - 5, cy + 5);
        var curve = GraphAnalysisOperations.ZeroSet(d, window.Item1, window.Item2, window.Item3, window.Item4, grid);
        var scale = 1e-9 * Math.Max(1, Enumerable.Range(0, marks).SelectMany(i => Enumerable.Range(0, marks).Select(j => Math.Abs(d(window.Item1 + 10 * (i + 0.5) / marks, window.Item3 + 10 * (j + 0.5) / marks)))).Where(double.IsFinite).DefaultIfEmpty(1).Max());
        for (var i = 0; i < marks; i++)
            for (var j = 0; j < marks; j++)
            {
                var (x, y) = (window.Item1 + 10 * (i + 0.5) / marks, window.Item3 + 10 * (j + 0.5) / marks);
                var v = d(x, y);
                if (!double.IsFinite(v) || Math.Abs(v) <= scale) continue;
                points.Add(((x, y), v > 0 ? "hyperbolic" : "elliptic"));
            }
        var notes = new List<string>
        {
            $"Coefficients of A u_xx + B u_xy + C u_yy (mixed term B, not 2B), discriminant B² − 4AC = {Show(discriminant)}. Window [{G(window.Item1)}, {G(window.Item2)}] × [{G(window.Item3)}, {G(window.Item4)}].",
            $"The parabolic set B² − 4AC = 0 is drawn solid, traced on a {grid} × {grid} grid (numerical); crosses mark where the equation is hyperbolic (B² − 4AC > 0) and circles where it is elliptic (< 0), on a {marks} × {marks} grid of sample points.{(curve.Count == 0 ? " The discriminant does not change sign in the window." : " The equation is of mixed type across the drawn curve.")}",
            $"{CrossDimensionalCodes.MissingPdeSolver}: the type is classified here; solving the equation needs a PDE solver, which is not registered.",
        };
        return (curve, points, window, notes);
    }

    /// <summary>The first return of the point (s, ye) to the ray y = ye, x &gt; xe, crossing in <paramref name="direction"/>; null when it does not return in time.</summary>
    private static double? ReturnTo(Func<double[], double[]> rhs, double xe, double ye, double s, int direction, out double time)
    {
        time = double.NaN;
        var options = new OdeOptions(PictureTolerance, MaximumSteps: 200_000, Events: [new OdeEventSpec((_, y) => y[1] - ye, direction, false)]);
        var run = OdeSolver.Solve((_, y) => rhs(y), 0, [s, ye], ReturnHorizon, OdeMethod.AdaptiveRk45, options);
        foreach (var hit in run.Events)
        {
            if (hit.Time <= 1e-9) continue;
            if (hit.State[0] <= xe) return null;
            time = hit.Time;
            return hit.State[0];
        }
        return null;
    }

    private static List<(double X, double Y)> OrbitPath(Func<double[], double[]> rhs, double[] point, double period, int samples)
    {
        var run = OdeSolver.Solve((_, y) => rhs(y), 0, point, period, OdeMethod.AdaptiveRk45, new OdeOptions(PictureTolerance, MaximumSteps: 400_000));
        if (!run.Complete) return [];
        var path = new List<(double, double)>();
        for (var k = 0; k <= samples; k++)
            if (run.TryEvaluate(period * k / samples, out var state)) path.Add((state[0], state[1]));
        return path;
    }

    private static double Distance(IReadOnlyList<(double X, double Y)> path, double x, double y)
    {
        var best = double.PositiveInfinity;
        for (var k = 0; k < path.Count; k++)
        {
            var (px, py) = path[k];
            best = Math.Min(best, (px - x) * (px - x) + (py - y) * (py - y));
        }
        return Math.Sqrt(best);
    }

    private static string MultiplierText(Complex m) => Math.Abs(m.Imaginary) < 1e-9 ? G(m.Real) : $"{G(m.Real)} {(m.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(m.Imaginary))}i";

    private static string StabilityWord(OrbitStability stability) => stability switch
    {
        OrbitStability.Stable => "stable (|μ| < 1)",
        OrbitStability.Unstable => "unstable (|μ| > 1)",
        OrbitStability.NonHyperbolic => "nonhyperbolic (|μ| = 1 to the tolerance), so its stability is not decided",
        _ => "of undecided stability",
    };
}
