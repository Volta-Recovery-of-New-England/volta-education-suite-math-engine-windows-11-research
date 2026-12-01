using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// The loci where the curvature field of a surface is special: umbilics (κ1 = κ2), parabolic curves (K = 0) and asymptotic curves (tangent to a
/// direction of zero normal curvature, which exists only where K ≤ 0). Every value comes from the exact fundamental forms. Isolated umbilics are
/// solved for as the common zeros of A = E·Mt − F·Lt and B = E·Nt − G·Lt (the 2 × 2 minors of the rows (E, F, G) and (Lt, Mt, Nt), which vanish
/// together exactly where II is a multiple of I); H² − K is read from the sum of squares ((E·B − 2F·A)² + 4W·A²)/(4E²W³), which does not cancel
/// near an umbilic. An isolated point is never reported where the umbilics form a curve or the whole surface.
/// </summary>
internal static partial class SurfaceGeometryOperations
{
    internal const string LociName = "surface-curvature-loci";

    internal const int DefaultLociSize = 40;

    /// <summary>The dimensionless tolerance (√(H² − K) times the size of the drawn surface) within which a point is taken as umbilic.</summary>
    internal const double UmbilicGapTolerance = 1e-6;

    /// <summary>The dimensionless tolerance (|K| times the square of the size of the drawn surface) within which K is taken as 0.</summary>
    internal const double FlatTolerance = 1e-9;

    internal sealed record LociUmbilic(double U, double V, double[] Position, ExpressionNode? ExactU, ExpressionNode? ExactV, bool Planar, bool Degenerate, UmbilicType? Type = null);

    /// <summary>
    /// How finely the loci are found: the grid is <paramref name="GridSize"/> × <paramref name="GridSize"/> vertices, each asymptotic curve runs
    /// <paramref name="AsymptoticSteps"/> Runge–Kutta steps each way over twice the size of the surface, and a degenerate umbilic is checked on a ring of
    /// <paramref name="RingSamples"/> points. A grid size typed in the call takes precedence over the grid size here.
    /// </summary>
    internal sealed record LociDetail(int GridSize, int AsymptoticSteps, int RingSamples)
    {
        /// <summary>The sizes used when no detail level is given, so the typed call gives the same answer everywhere.</summary>
        internal static LociDetail Default { get; } = new(DefaultLociSize, 300, 64);

        /// <summary>The sizes for a detail level of the 3D page: the grid follows the surface cell budget, the curve steps the curve sample budget and the ring the supplemental budget.</summary>
        internal static LociDetail For(VoltaMathEngine.Graphing.Graph3DDetailProfile profile) => new(
            Math.Clamp((int)Math.Sqrt(profile.MaximumSurfaceCells), 16, MaximumOverlaySize),
            Math.Clamp(profile.MaximumCurveSamples / 14, 150, 20_000),
            Math.Clamp(profile.MaximumSupplementalSamples / 64, 32, 4_096));
    }

    internal sealed record LociResult(Surface Surface, int Size, double[] Us, double[] Vs, double[]?[] Positions, double?[] Gaussian, double Length,
        bool TotallyUmbilic, bool TotallyUmbilicExact, bool FlatEverywhere, bool FlatEverywhereExact, IReadOnlyList<LociUmbilic> Umbilics,
        int NonIsolatedUmbilics, IReadOnlyList<(double[] FromUv, double[] ToUv, double[] From, double[] To)> Parabolic, int ParabolicPieces, int FlatCells,
        IReadOnlyList<IReadOnlyList<double[]>> AsymptoticUv, IReadOnlyList<IReadOnlyList<double[]>> Asymptotic, IReadOnlyList<(double[] From, double[] To)> MergeTicks,
        int Elliptic, int Hyperbolic, int ParabolicVertices, int Missing, ApproximationStatus Status, IReadOnlyList<string> Notes);

    private static SymbolicResult Loci(FunctionExpression call)
    {
        var loci = BuildLoci(call);
        return Report(LociName, Vector(Ex.Int(loci.Umbilics.Count), Ex.Int(loci.ParabolicPieces), Ex.Int(loci.Asymptotic.Count), Ex.Int(loci.Elliptic), Ex.Int(loci.Hyperbolic)), loci.Status, loci.Notes);
    }

    /// <summary>The compiled quantities of a surface at a parameter point.</summary>
    private sealed class LociField(Surface surface, ExactForms forms)
    {
        private readonly Func<double[], double>[] _position = [.. surface.R.Select(c => CompileOrRefuse(c, surface))];
        private readonly Func<double[], double>[] _ru = [.. forms.Ru.Select(c => CompileOrRefuse(c, surface))];
        private readonly Func<double[], double>[] _rv = [.. forms.Rv.Select(c => CompileOrRefuse(c, surface))];
        private readonly Func<double[], double> _e = CompileOrRefuse(forms.E, surface), _f = CompileOrRefuse(forms.F, surface), _g = CompileOrRefuse(forms.G, surface),
            _lt = CompileOrRefuse(forms.Lt, surface), _mt = CompileOrRefuse(forms.Mt, surface), _nt = CompileOrRefuse(forms.Nt, surface);

        internal readonly record struct Local(double E, double F, double G, double W, double Lt, double Mt, double Nt)
        {
            internal bool Regular => double.IsFinite(W) && double.IsFinite(Lt + Mt + Nt) && W > RegularityTolerance * (E + G) * (E + G);
            internal double A => E * Mt - F * Lt;
            internal double B => E * Nt - G * Lt;
            /// <summary>K = (Lt·Nt − Mt²)/W².</summary>
            internal double K => (Lt * Nt - Mt * Mt) / (W * W);
            /// <summary>√(H² − K) = √((E·B − 2F·A)² + 4W·A²)/(2E·W^(3/2)), a sum of squares.</summary>
            internal double Gap => Math.Sqrt((E * B - 2 * F * A) * (E * B - 2 * F * A) + 4 * W * A * A) / (2 * E * W * Math.Sqrt(W));
            /// <summary>The largest |κ|: |H| + √(H² − K).</summary>
            internal double LargestKappa => Math.Abs((E * Nt - 2 * F * Mt + G * Lt) / (2 * W * Math.Sqrt(W))) + Gap;
        }

        internal Local At(double u, double v)
        {
            double[] at = [u, v];
            double e = _e(at), f = _f(at), g = _g(at);
            return new(e, f, g, e * g - f * f, _lt(at), _mt(at), _nt(at));
        }

        internal double[]? Position(double u, double v)
        {
            double[] at = [u, v];
            double[] p = [_position[0](at), _position[1](at), _position[2](at)];
            return p.All(double.IsFinite) ? p : null;
        }

        internal double[] Tangent(double u, double v, double a, double b)
        {
            double[] at = [u, v];
            return [a * _ru[0](at) + b * _rv[0](at), a * _ru[1](at) + b * _rv[1](at), a * _ru[2](at) + b * _rv[2](at)];
        }
    }

    internal static LociResult BuildLoci(FunctionExpression call, LociDetail? detail = null)
    {
        detail ??= LociDetail.Default;
        if (call.Arguments.Length is < 5 or > 6)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.InvalidArgument, "curvloci takes the surface, its two parameters, the u range, the v range and optionally n.");
        var surface = ReadSurface(call);
        var (u0, u1) = Range(call.Arguments[3], surface.U);
        var (v0, v1) = Range(call.Arguments[4], surface.V);
        var n = call.Arguments.Length == 6 ? Size(call.Arguments[5]) : detail.GridSize;
        var forms = Compute(surface);
        var field = new LociField(surface, forms);
        var spanU = u1 - u0;
        var spanV = v1 - v0;
        var us = Enumerable.Range(0, n).Select(i => i == n - 1 ? u1 : u0 + spanU * i / (n - 1)).ToArray();
        var vs = Enumerable.Range(0, n).Select(j => j == n - 1 ? v1 : v0 + spanV * j / (n - 1)).ToArray();

        var positions = new double[]?[n * n];
        var local = new LociField.Local?[n * n];
        var missing = 0;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var index = i * n + j;
                positions[index] = field.Position(us[i], vs[j]);
                var q = field.At(us[i], vs[j]);
                if (positions[index] is null || !q.Regular || !double.IsFinite(q.K) || !double.IsFinite(q.Gap)) { missing++; continue; }
                local[index] = q;
            }
        var drawn = positions.Where((p, k) => p is not null && local[k] is not null).Select(static p => p!).ToArray();
        if (drawn.Length == 0)
            throw new SurfaceGeometryRefusal(SurfaceGeometryCodes.NonRegular, $"None of the {n * n} vertices is regular (EG − F² > 0 with finite values), so there are no loci to find.");
        var length = Math.Sqrt(Enumerable.Range(0, 3).Sum(k => Math.Pow(drawn.Max(p => p[k]) - drawn.Min(p => p[k]), 2)));
        if (!(length > 0)) length = 1;
        bool Umbilic(LociField.Local q) => q.Gap * length <= UmbilicGapTolerance;
        bool Flat(double k) => Math.Abs(k) * length * length <= FlatTolerance;

        var notes = new List<string>();
        var unresolved = false;

        // ---- the whole surface ------------------------------------------------------------------------------------------------------------------
        var exactA = Clean(Ex.Sub(Ex.Mul(forms.E, forms.Mt), Ex.Mul(forms.F, forms.Lt)));
        var exactB = Clean(Ex.Sub(Ex.Mul(forms.E, forms.Nt), Ex.Mul(forms.G, forms.Lt)));
        var exactP = Clean(Ex.Sub(Ex.Mul(forms.Lt, forms.Nt), Ex.Pow(forms.Mt, 2)));
        static bool IsZero(ExpressionNode node) => Ex.TryRational(node, out var r) && r.Numerator.IsZero;
        var totalExact = IsZero(exactA) && IsZero(exactB);
        var regular = local.OfType<LociField.Local>().ToArray();
        var umbilicVertices = regular.Count(Umbilic);
        var total = totalExact || umbilicVertices == regular.Length;
        var flatExact = IsZero(exactP);
        var flatVertices = regular.Count(q => Flat(q.K));
        var flatEverywhere = flatExact || flatVertices == regular.Length;

        // ---- umbilics ---------------------------------------------------------------------------------------------------------------------------
        var umbilics = new List<LociUmbilic>();
        var nonIsolated = 0;
        if (total)
        {
            notes.Add(totalExact
                ? $"{SurfaceGeometryCodes.NonIsolatedUmbilic}: E·Mt − F·Lt and E·Nt − G·Lt simplify to 0, so every regular point is umbilic (II is a multiple of I everywhere) and no isolated umbilic is reported. A connected surface of umbilics lies in a sphere or a plane."
                : $"{SurfaceGeometryCodes.NonIsolatedUmbilic}: every one of the {regular.Length} regular vertices has √(H² − K) within {G(UmbilicGapTolerance)}/ℓ (ℓ = {G(length)}, the size of the surface), so the surface is taken as totally umbilic and no isolated umbilic is reported; this was not decided exactly.");
        }
        else
        {
            var cellU = spanU / (n - 1);
            var cellV = spanV / (n - 1);
            var seeds = new List<(double U, double V)>();
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    if (local[i * n + j] is not { } q) continue;
                    var minimum = true;
                    for (var di = -1; di <= 1 && minimum; di++)
                        for (var dj = -1; dj <= 1 && minimum; dj++)
                        {
                            if ((di | dj) == 0 || i + di < 0 || i + di >= n || j + dj < 0 || j + dj >= n) continue;
                            if (local[(i + di) * n + j + dj] is { } other && other.Gap < q.Gap) minimum = false;
                        }
                    if (minimum) seeds.Add((us[i], vs[j]));
                }
            var failedSeeds = 0;
            UmbilicDerivatives? derivatives = null;
            foreach (var seed in seeds.Take(96))
            {
                var root = SolveUmbilic(field, seed.U, seed.V, cellU, cellV, u0, u1, v0, v1);
                if (root is not { } r) continue;
                var q = field.At(r.U, r.V);
                if (!q.Regular || !Umbilic(q)) { if (field.At(seed.U, seed.V).Gap * length < 0.05) failedSeeds++; continue; }
                if (umbilics.Any(x => Math.Abs(x.U - r.U) <= 1e-7 * spanU && Math.Abs(x.V - r.V) <= 1e-7 * spanV)) continue;
                var degenerate = r.Degenerate;
                if (degenerate)
                {
                    // A singular Jacobian leaves isolation undecided by the linear test; a ring of radius a third of a cell decides it.
                    var ringMinimum = Enumerable.Range(0, detail.RingSamples).Min(k =>
                    {
                        var angle = 2 * Math.PI * k / detail.RingSamples;
                        var p = field.At(r.U + cellU / 3 * Math.Cos(angle), r.V + cellV / 3 * Math.Sin(angle));
                        return p.Regular ? p.Gap * length : double.PositiveInfinity;
                    });
                    if (ringMinimum <= UmbilicGapTolerance) { nonIsolated++; continue; }
                }
                var (exactU, exactV) = ExactUmbilic(r.U, r.V, exactA, exactB, surface);
                var planar = q.LargestKappa * length <= UmbilicGapTolerance;
                UmbilicType type;
                try
                {
                    derivatives ??= new UmbilicDerivatives(surface, forms, exactA, exactB);
                    type = ClassifyUmbilic(derivatives, field, r.U, r.V, exactU, exactV, cellU / 3, cellV / 3, detail.RingSamples);
                }
                catch (Exception ex) when (ex is VariationsStop or SurfaceGeometryRefusal)
                {
                    type = new(null, null, null, null, false, false, "no exact derivative of A and B is available to read the first-order terms");
                }
                umbilics.Add(new(r.U, r.V, field.Position(r.U, r.V) ?? [double.NaN, double.NaN, double.NaN], exactU, exactV, planar, degenerate, type));
            }
            umbilics.Sort((a, b) => a.U != b.U ? a.U.CompareTo(b.U) : a.V.CompareTo(b.V));
            foreach (var x in umbilics)
            {
                var at = x.ExactU is not null ? $"({Show(x.ExactU)}, {Show(x.ExactV!)})" : $"({G(x.U)}, {G(x.V)})";
                notes.Add($"Umbilic at {surface.U}, {surface.V} = {at}, point ({G(x.Position[0])}, {G(x.Position[1])}, {G(x.Position[2])}){(x.ExactU is not null ? ", where A and B are decided 0 exactly" : $", where √(H² − K)·ℓ = {G(field.At(x.U, x.V).Gap * length)}")}{(x.Planar ? "; a planar point: II = 0 there, so both principal curvatures are 0" : "")}.");
                if (x.Degenerate)
                    notes.Add($"{SurfaceGeometryCodes.DegenerateUmbilic}: at ({G(x.U)}, {G(x.V)}) the Jacobian of (A, B) is singular, so the umbilic is isolated (checked on a ring of radius a third of a grid cell) and its index is read off the winding of the principal lines on a ring, since the first-order terms do not give it.");
            }
            foreach (var x in umbilics)
            {
                if (x.Type is not { } t) continue;
                var at = $"({G(x.U)}, {G(x.V)})";
                var parts = new List<string>();
                if (t.Darboux is not null) parts.Add($"a {t.Darboux}");
                if (t.Index is { } index) parts.Add($"index {(index > 0 ? "+" : index < 0 ? "−" : "")}{G(Math.Abs(index))} of the principal line field{(t.IndexFromRing ? $" (read off its winding on a ring of {detail.RingSamples} points)" : "")}");
                if (t.Lines is { } lines) parts.Add($"{lines} principal line{(lines == 1 ? "" : "s")} through it");
                if (t.Cubic is not null) parts.Add($"{t.Cubic} (the Monge cubic has {(t.Cubic == "elliptic" ? "three distinct real" : t.Cubic == "hyperbolic" ? "one real" : "a repeated real")} root{(t.Cubic == "hyperbolic" ? "" : "s")})");
                var how = t.Exact ? "decided exactly at the exact point" : "decided in floating point from the exact first derivatives of A and B";
                notes.Add(parts.Count > 0 ? $"Umbilic at {at}: {string.Join(", ", parts)}; {how}." : $"Umbilic at {at}: no type is decided.");
                if (t.Undecided is not null)
                {
                    unresolved = true;
                    notes.Add($"{SurfaceGeometryCodes.Unresolved}: the type of the umbilic at {at} is not fully decided: {t.Undecided}.");
                }
            }
            if (umbilics.Count > 0)
                notes.Add("Umbilic types come from the linear part of A and B at the point: the index is ½·sign(A_u·B_v − A_v·B_u); the principal lines through the point are the real roots of a binary cubic built from the same derivatives (three for a star or monstar, one for a lemon); elliptic, hyperbolic or parabolic follows the real roots of the cubic term of the Monge form.");
            if (nonIsolated > 0)
                notes.Add($"{SurfaceGeometryCodes.NonIsolatedUmbilic}: {nonIsolated} solved umbilic{(nonIsolated == 1 ? " lies" : "s lie")} on a curve or region of umbilics (the ring around it has umbilic points too), so {(nonIsolated == 1 ? "it is" : "they are")} not reported as isolated.");
            if (failedSeeds > 0)
            {
                unresolved = true;
                notes.Add($"{SurfaceGeometryCodes.Unresolved}: {failedSeeds} grid minim{(failedSeeds == 1 ? "um" : "a")} of √(H² − K) below 0.05/ℓ did not converge to an umbilic; an umbilic may be missed there.");
            }
            notes.Add($"Umbilics are solved by Newton's method on A = E·Mt − F·Lt = 0, B = E·Nt − G·Lt = 0 from every local minimum of √(H² − K) on the {n} × {n} grid, and accepted where √(H² − K)·ℓ ≤ {G(UmbilicGapTolerance)} (ℓ = {G(length)}); {umbilics.Count} isolated umbilic{(umbilics.Count == 1 ? "" : "s")} found.");
        }

        // ---- parabolic curves -------------------------------------------------------------------------------------------------------------------
        var gaussian = new double?[n * n];
        int elliptic = 0, hyperbolic = 0, parabolicVertices = 0;
        for (var index = 0; index < n * n; index++)
        {
            if (local[index] is not { } q) continue;
            gaussian[index] = flatExact ? 0 : q.K;
            if (flatExact || Flat(q.K)) parabolicVertices++;
            else if (q.K > 0) elliptic++;
            else hyperbolic++;
        }
        var parabolic = new List<(double[] FromUv, double[] ToUv, double[] From, double[] To)>();
        var flatCells = 0;
        var parabolicPieces = 0;
        if (flatEverywhere)
        {
            notes.Add(flatExact
                ? "K = (Lt·Nt − Mt²)/W² simplifies to 0: the surface is flat (developable) everywhere, so the parabolic locus is the whole surface, not a curve, and none is drawn."
                : $"|K|·ℓ² ≤ {G(FlatTolerance)} at all {regular.Length} regular vertices, so K is taken as 0 on the whole surface: the parabolic locus is a region, not a curve, and none is drawn. This was not decided exactly.");
        }
        else
        {
            double P(double u, double v) { var q = field.At(u, v); return q.Lt * q.Nt - q.Mt * q.Mt; }
            double[] Crossing(int ia, int ja, int ib, int jb)
            {
                double ua = us[ia], va = vs[ja], ub = us[ib], vb = vs[jb];
                var sa = Math.Sign(gaussian[ia * n + ja]!.Value);
                double lo = 0, hi = 1;
                for (var step = 0; step < 60; step++)
                {
                    var mid = 0.5 * (lo + hi);
                    if (Math.Sign(P(ua + (ub - ua) * mid, va + (vb - va) * mid)) == sa) lo = mid; else hi = mid;
                }
                var t = 0.5 * (lo + hi);
                return [ua + (ub - ua) * t, va + (vb - va) * t];
            }
            for (var i = 0; i + 1 < n; i++)
                for (var j = 0; j + 1 < n; j++)
                {
                    (int I, int J)[] corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
                    if (corners.Any(c => gaussian[c.I * n + c.J] is null)) continue;
                    var values = corners.Select(c => gaussian[c.I * n + c.J]!.Value).ToArray();
                    if (values.All(Flat)) { flatCells++; continue; }
                    var crossings = new List<double[]>();
                    for (var e = 0; e < 4; e++)
                    {
                        var (a, b) = (corners[e], corners[(e + 1) % 4]);
                        double ka = values[e], kb = values[(e + 1) % 4];
                        if (Math.Sign(ka) * Math.Sign(kb) < 0 && !(Flat(ka) && Flat(kb))) crossings.Add(Crossing(a.I, a.J, b.I, b.J));
                    }
                    if (crossings.Count == 2) Add(crossings[0], crossings[1]);
                    else if (crossings.Count == 4)
                    {
                        // A saddle cell: the sign at the centre decides which pairs of edges are joined.
                        var centre = Math.Sign(P(0.5 * (us[i] + us[i + 1]), 0.5 * (vs[j] + vs[j + 1])));
                        if (centre == Math.Sign(values[0])) { Add(crossings[0], crossings[1]); Add(crossings[2], crossings[3]); }
                        else { Add(crossings[3], crossings[0]); Add(crossings[1], crossings[2]); }
                    }
                }
            void Add(double[] a, double[] b)
            {
                if (field.Position(a[0], a[1]) is { } pa && field.Position(b[0], b[1]) is { } pb) parabolic.Add((a, b, pa, pb));
            }
            if (parabolic.Count > 0)
                parabolicPieces = GraphBranchColoring.Components([.. parabolic.Select(s => new GraphSegment(new(s.FromUv[0], s.FromUv[1]), new(s.ToUv[0], s.ToUv[1])))], 1e-9 * Math.Max(spanU, spanV)).Distinct().Count();
            notes.Add($"Parabolic curves (K = 0): {parabolicPieces} piece{(parabolicPieces == 1 ? "" : "s")} of {parabolic.Count} segments, traced where K changes sign along a grid edge and placed by bisection of Lt·Nt − Mt² (the sign of K, since W² > 0) along that edge; a cell with both pairings possible is resolved by the sign at its centre.");
            notes.Add($"Sign of K at the {regular.Length} regular vertices: {elliptic} elliptic (K > 0), {hyperbolic} hyperbolic (K < 0), {parabolicVertices} with |K|·ℓ² ≤ {G(FlatTolerance)}.");
            if (flatCells > 0)
            {
                unresolved = true;
                notes.Add($"{SurfaceGeometryCodes.Unresolved}: K is 0 within the tolerance at all four corners of {flatCells} cell{(flatCells == 1 ? "" : "s")}; there the parabolic locus may be a region rather than a curve, and no curve is drawn in {(flatCells == 1 ? "it" : "them")}.");
            }
        }

        // ---- asymptotic directions and curves ---------------------------------------------------------------------------------------------------
        var asymptoticUv = new List<IReadOnlyList<double[]>>();
        var asymptotic = new List<IReadOnlyList<double[]>>();
        var ticks = new List<(double[] From, double[] To)>();
        if (flatEverywhere && total)
            notes.Add("Every point is a planar point (II = 0), so every direction is asymptotic and no asymptotic curve is singled out.");
        else if (flatEverywhere)
            notes.Add("K = 0 everywhere: at each point there is one asymptotic direction, or every direction at a planar point; no asymptotic curves are traced on a flat surface.");
        else if (hyperbolic == 0)
            notes.Add("K ≥ 0 at every regular vertex, so there are no hyperbolic points and no asymptotic curves (asymptotic directions exist only where K ≤ 0).");
        else
        {
            var stride = Math.Max(1, (n - 1) / 5);
            var step = 2 * length / detail.AsymptoticSteps;
            for (var i = 0; i < n && asymptotic.Count < 60; i += stride)
                for (var j = 0; j < n && asymptotic.Count < 60; j += stride)
                {
                    if (local[i * n + j] is not { } q || Flat(q.K) || q.K > 0) continue;
                    for (var family = 0; family < 2; family++)
                    {
                        var start = AsymptoticDirections(q)[family];
                        var backward = TraceAsymptotic(field, us[i], vs[j], (-start.A, -start.B), step, length, u0, u1, v0, v1, detail.AsymptoticSteps);
                        var forward = TraceAsymptotic(field, us[i], vs[j], start, step, length, u0, u1, v0, v1, detail.AsymptoticSteps);
                        var uv = backward.AsEnumerable().Reverse().Concat(forward.Skip(1)).ToList();
                        if (uv.Count < 2) continue;
                        var points = uv.Select(p => field.Position(p[0], p[1])).ToList();
                        if (points.Any(static p => p is null)) continue;
                        asymptoticUv.Add(uv);
                        asymptotic.Add([.. points.Select(static p => p!)]);
                    }
                }
            notes.Add($"Asymptotic curves: {asymptotic.Count}, two through each hyperbolic vertex whose grid indices are multiples of {stride}, one per family of L du² + 2M du dv + N dv² = 0. Each is integrated by the classical Runge–Kutta method in steps of {G(step)} of arc length, keeping to the direction nearest the previous one, and stops where K stops being negative, at the edge of the parameter rectangle or after {detail.AsymptoticSteps} steps each way.");
            if (parabolic.Count > 0)
            {
                var every = Math.Max(1, parabolic.Count / 40);
                for (var k = 0; k < parabolic.Count; k += every)
                {
                    var s = parabolic[k];
                    double mu = 0.5 * (s.FromUv[0] + s.ToUv[0]), mv = 0.5 * (s.FromUv[1] + s.ToUv[1]);
                    var q = field.At(mu, mv);
                    if (!q.Regular || q.LargestKappa * length <= UmbilicGapTolerance || field.Position(mu, mv) is not { } p) continue;
                    var (a, b) = q.Lt * q.Lt + q.Mt * q.Mt >= q.Mt * q.Mt + q.Nt * q.Nt ? (-q.Mt, q.Lt) : (q.Nt, -q.Mt);
                    var t = field.Tangent(mu, mv, a, b);
                    var norm = Math.Sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
                    if (!(norm > 0)) continue;
                    var half = 0.02 * length / norm;
                    ticks.Add(([p[0] - half * t[0], p[1] - half * t[1], p[2] - half * t[2]], [p[0] + half * t[0], p[1] + half * t[1], p[2] + half * t[2]]));
                }
                notes.Add($"On the parabolic curve the two asymptotic directions merge into one; it is marked by {ticks.Count} short segments along that single direction.");
            }
        }

        notes.Add(NormalNote + " The sign of K and the loci do not depend on it.");
        notes.Add(missing == 0 ? "Every vertex is regular." : $"{missing} of the {n * n} vertices are not regular (EG − F² ≤ {G(RegularityTolerance)}·(E + G)², or a value or position is not finite); no locus is reported there.");
        notes.Add("On the 3D graph page the surface is shaded by K on a diverging map centred at 0, so elliptic and hyperbolic regions take opposite hues, with the parabolic curves, asymptotic curves and umbilic marks drawn over it.");
        var status = unresolved ? ApproximationStatus.Unverified : ApproximationStatus.Numerical;
        if (!unresolved) notes.Insert(0, $"{SurfaceGeometryCodes.Numerical}: the loci are located in floating point from the exact forms, with the tolerances stated; no error bound is claimed.");
        return new(surface, n, us, vs, positions, gaussian, length, total, totalExact, flatEverywhere, flatExact, umbilics, nonIsolated, parabolic, parabolicPieces, flatCells,
            asymptoticUv, asymptotic, ticks, elliptic, hyperbolic, parabolicVertices, missing, status, notes);
    }

    /// <summary>Newton's method on (A, B) with a central-difference Jacobian; steps are held to half a grid cell and the root must stay in the rectangle.</summary>
    private static (double U, double V, bool Degenerate)? SolveUmbilic(LociField field, double u, double v, double cellU, double cellV, double u0, double u1, double v0, double v1)
    {
        double hu = 1e-6 * cellU, hv = 1e-6 * cellV;
        for (var iteration = 0; iteration < 60; iteration++)
        {
            var q = field.At(u, v);
            if (!q.Regular) return null;
            double a = q.A, b = q.B;
            LociField.Local up = field.At(u + hu, v), um = field.At(u - hu, v), vp = field.At(u, v + hv), vm = field.At(u, v - hv);
            double aU = (up.A - um.A) / (2 * hu), aV = (vp.A - vm.A) / (2 * hv), bU = (up.B - um.B) / (2 * hu), bV = (vp.B - vm.B) / (2 * hv);
            var det = aU * bV - aV * bU;
            var scale = (Math.Abs(aU) + Math.Abs(bU)) * cellU * (Math.Abs(aV) + Math.Abs(bV)) * cellV;
            var degenerate = !(Math.Abs(det) * cellU * cellV > 1e-6 * scale);
            if (a == 0 && b == 0) return (u, v, degenerate);
            if (degenerate || !double.IsFinite(det))
            {
                // A singular Jacobian (a planar point, a degenerate umbilic or a curve of umbilics): stop if (A, B) is already 0 to rounding.
                var size = Math.Abs(q.E * q.Mt) + Math.Abs(q.F * q.Lt) + Math.Abs(q.E * q.Nt) + Math.Abs(q.G * q.Lt);
                return Math.Abs(a) + Math.Abs(b) <= 1e-12 * Math.Max(size, 1e-300) || size == 0 ? (u, v, true) : null;
            }
            var du = -(a * bV - aV * b) / det;
            var dv = -(aU * b - a * bU) / det;
            var shrink = Math.Max(1, Math.Max(Math.Abs(du) / (0.5 * cellU), Math.Abs(dv) / (0.5 * cellV)));
            u += du / shrink;
            v += dv / shrink;
            if (u < u0 - 1e-9 * cellU || u > u1 + 1e-9 * cellU || v < v0 - 1e-9 * cellV || v > v1 + 1e-9 * cellV) return null;
            if (Math.Abs(du) <= 1e-14 * cellU && Math.Abs(dv) <= 1e-14 * cellV) return (u, v, degenerate);
        }
        var last = field.At(u, v);
        return last.Regular ? (u, v, false) : null;
    }

    /// <summary>The root as exact coordinates when it is a nearby rational (or a rational multiple of π) at which A and B are decided 0 exactly.</summary>
    private static (ExpressionNode? U, ExpressionNode? V) ExactUmbilic(double u, double v, ExpressionNode a, ExpressionNode b, Surface surface)
    {
        ExpressionNode? Snap(double x)
        {
            if (Math.Abs(x) < 1e-12) return Ex.Int(0);
            if (NearbyRational(x) is { } q && Math.Abs(x - (double)q.Numerator / (double)q.Denominator) <= 1e-9 * Math.Max(1, Math.Abs(x))) return Ex.Rat(q);
            if (NearbyRational(x / Math.PI) is { } p && Math.Abs(x - Math.PI * (double)p.Numerator / (double)p.Denominator) <= 1e-9 * Math.Max(1, Math.Abs(x))) return Clean(Ex.Mul(Ex.Rat(p), Ex.Sym("pi")));
            return null;
        }
        if (Snap(u) is not { } su || Snap(v) is not { } sv) return (null, null);
        try
        {
            var atA = VariationalAlgebra.Substitute(a, surface.Names, [su, sv]);
            var atB = VariationalAlgebra.Substitute(b, surface.Names, [su, sv]);
            return VariationalAlgebra.DecideZero(atA).Value == true && VariationalAlgebra.DecideZero(atB).Value == true ? (su, sv) : (null, null);
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return (null, null); }
    }

    /// <summary>
    /// The two roots (a, b) of Lt a² + 2Mt ab + Nt b² = 0 where the discriminant Mt² − Lt·Nt is positive. Each root has two parallel forms,
    /// (−Mt ± √D, Lt) and (Nt, −Mt ∓ √D); the longer one is used so that neither collapses to (0, 0) when Lt or Nt vanishes.
    /// </summary>
    private static (double A, double B)[] AsymptoticDirections(LociField.Local q)
    {
        var root = Math.Sqrt(Math.Max(0, q.Mt * q.Mt - q.Lt * q.Nt));
        (double, double) Longer((double, double) x, (double, double) y) => x.Item1 * x.Item1 + x.Item2 * x.Item2 >= y.Item1 * y.Item1 + y.Item2 * y.Item2 ? x : y;
        return [Longer((-q.Mt + root, q.Lt), (q.Nt, -q.Mt - root)), Longer((-q.Mt - root, q.Lt), (q.Nt, -q.Mt + root))];
    }

    /// <summary>
    /// An asymptotic curve from (u, v) in the direction nearest <paramref name="start"/>, as parameter points. Each stage takes the asymptotic
    /// direction (of either family and either sign) closest in the first fundamental form to the previous one, scaled to unit speed in space.
    /// </summary>
    private static List<double[]> TraceAsymptotic(LociField field, double u, double v, (double A, double B) start, double step, double length, double u0, double u1, double v0, double v1, int steps)
    {
        var points = new List<double[]> { new[] { u, v } };
        var previous = start;
        (double A, double B)? Direction(double pu, double pv, (double A, double B) near)
        {
            var q = field.At(pu, pv);
            if (!q.Regular || !(q.K * length * length < -FlatTolerance)) return null;
            (double A, double B)? best = null;
            var bestDot = double.NegativeInfinity;
            foreach (var d in AsymptoticDirections(q))
            {
                var norm = Math.Sqrt(q.E * d.A * d.A + 2 * q.F * d.A * d.B + q.G * d.B * d.B);
                if (!(norm > 0)) continue;
                var unit = (d.A / norm, d.B / norm);
                var dot = q.E * unit.Item1 * near.A + q.F * (unit.Item1 * near.B + unit.Item2 * near.A) + q.G * unit.Item2 * near.B;
                if (Math.Abs(dot) > bestDot) { bestDot = Math.Abs(dot); best = dot >= 0 ? unit : (-unit.Item1, -unit.Item2); }
            }
            return best;
        }
        for (var k = 0; k < steps; k++)
        {
            if (Direction(u, v, previous) is not { } k1) break;
            if (Direction(u + 0.5 * step * k1.A, v + 0.5 * step * k1.B, k1) is not { } k2) break;
            if (Direction(u + 0.5 * step * k2.A, v + 0.5 * step * k2.B, k2) is not { } k3) break;
            if (Direction(u + step * k3.A, v + step * k3.B, k3) is not { } k4) break;
            var nu = u + step * (k1.A + 2 * k2.A + 2 * k3.A + k4.A) / 6;
            var nv = v + step * (k1.B + 2 * k2.B + 2 * k3.B + k4.B) / 6;
            if (nu < u0 || nu > u1 || nv < v0 || nv > v1) break;
            (u, v, previous) = (nu, nv, k4);
            points.Add([u, v]);
        }
        return points;
    }
}
