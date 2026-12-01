using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Transforms.Conformal;
using VoltaMathEngine.Transforms.Laurent;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>The amplitude g = P·e^Q/D expanded about a point. D may be the constant one.</summary>
internal sealed class RationalAmplitude(RPoly p, RPoly q, RPoly d)
{
    private readonly Complex[] _p = Real(p);
    private readonly Complex[] _q = Real(q);
    private readonly Complex[] _d = Real(d);

    private static Complex[] Real(RPoly r) => r.Coefficients.Select(c => new Complex(PhaseGeometry.ToDouble(c), 0)).ToArray();

    /// <summary>The Taylor coefficients of P·e^Q about z.</summary>
    internal Complex[] Numerator(Complex z, int length)
    {
        var pt = Pad(PoleResidues.TaylorShift(_p, z), length);
        if (_q.Length == 0) return pt;
        var qt = Pad(PoleResidues.TaylorShift(_q, z), length);
        var scale = Complex.Exp(qt[0]);
        qt[0] = Complex.Zero;
        var e = ComplexSeries.Exp(qt, length);
        return ComplexSeries.Multiply(pt, e.Select(v => v * scale).ToArray(), length);
    }

    /// <summary>The Taylor coefficients of P·e^Q/D about z, a point where D does not vanish.</summary>
    internal Complex[] At(Complex z, int length)
    {
        var numerator = Numerator(z, length);
        if (_d.Length <= 1) return _d.Length == 1 && _d[0] != Complex.One ? numerator.Select(v => v / _d[0]).ToArray() : numerator;
        return ComplexSeries.Multiply(numerator, Reciprocal(Pad(PoleResidues.TaylorShift(_d, z), length), length), length);
    }

    internal static Complex[] Reciprocal(Complex[] d, int length)
    {
        var r = new Complex[length];
        r[0] = Complex.One / d[0];
        for (var k = 1; k < length; k++)
        {
            var s = Complex.Zero;
            for (var j = 1; j <= k && j < d.Length; j++) s += d[j] * r[k - j];
            r[k] = -s * r[0];
        }
        return r;
    }

    internal static Complex[] Pad(Complex[] a, int length) => Enumerable.Range(0, length).Select(k => k < a.Length ? a[k] : Complex.Zero).ToArray();
}

/// <summary>What the pole analysis found: the residue contributions of the poles swept by the deformation, or a refusal.</summary>
internal sealed record PoleAnalysis(string? Refusal, IReadOnlyList<SaddleContribution> Contributions, IReadOnlyList<string> Crossed, IReadOnlyList<string> Notes)
{
    internal static PoleAnalysis Refuse(string reason) => new(reason, [], [], []);

    /// <summary>Every pole and branch point with the winding number of C − D about it, zero windings included.</summary>
    internal IReadOnlyList<SweptSingularity> Windings { get; init; } = [];

    /// <summary>The amplitude with each branch factor on the branch the residue theorem uses, or null when g has no branch factors.</summary>
    internal SaddleAmplitude? Amplitude { get; init; }

    /// <summary>The branch stated for each branch factor.</summary>
    internal IReadOnlyList<BranchCutReport> Cuts { get; init; } = [];
}

/// <summary>
/// Residue terms for the saddle-point method when g has poles. The integral over the original contour C equals the integral over the deformed contour D
/// (the chain of descent paths) plus 2πi·Σ w(p)·Res_p(g e^{|x|F}), where w(p) is the winding number of the closed loop C − D about the pole p. The loop is
/// closed through the valleys at a radius beyond every pole and every traced sample, and w is the signed crossing count of <see cref="Contour.WindingAbout"/>. This is the residue theorem (DLMF 1.10.8) applied to that loop,
/// counted w times, and the residue is the coefficient of (z − p)^−1 in the Laurent series about p (DLMF §1.10(iii)).
/// A pole of order m has residue e^{|x|F(p)}·Σ_{n&lt;m} R_n |x|^n, with R_n from the Taylor series of g·(z − p)^m and of F about p. Poles come from
/// <see cref="PoleFinder"/>. The original contour is the problem's waypoints joined by straight segments, with straight rays to infinity; with no waypoints and
/// two ends at infinity it is the two rays meeting at the origin.
/// </summary>
internal static class SaddlePointPoles
{
    internal static PoleAnalysis Analyse(SaddlePointProblem problem, PhaseGeometry geometry, IReadOnlyList<SaddleData> saddles, DescentPath[] plus, DescentPath[] minus,
        DescentPath? startPath, DescentPath? endPath, IReadOnlyList<(int Saddle, int Orientation)>? chain, bool ambiguous, int? startValley, int? endValley, bool endOnBoundary,
        IReadOnlyList<DescentPath>? branchPaths = null)
    {
        var branched = problem.BranchFactors.Count > 0;
        var poles = problem.Denominator.Degree >= 1 ? PoleFinder.Find(ComplexPoly.FromReal(problem.Denominator)) : [];
        if (poles is null) return PoleAnalysis.Refuse("inconclusive:pole-location-failed (the roots of the denominator did not converge)");
        if (poles.Count == 0 && !branched) return new(null, [], [], []);
        if (chain is null || ambiguous || endOnBoundary)
            return PoleAnalysis.Refuse(poles.Count > 0
                ? "inconclusive:pole-winding-needs-a-complete-unambiguous-deformation (the chain of descent paths is missing, on a Stokes line, or an end is on a valley boundary)"
                : $"{SaddleBranchCodes.NeedsDeformation} (the chain of descent paths is missing, on a Stokes line, or an end is on a valley boundary)");
        var branchPoints = problem.BranchFactors.Select(b => ComplexPoly.ToComplex(b.Point)).ToList();

        // The deformed contour D, as a polyline from the start end to the finish end.
        var usedPaths = new List<DescentPath>();
        var deformed = new List<Complex>();
        var farMarks = new List<int>();
        if (startPath is not null)
        {
            if (startPath.Termination != DescentTermination.Valley) return PoleAnalysis.Refuse("inconclusive:pole-winding-needs-a-traced-descent-path");
            usedPaths.Add(startPath);
            deformed.AddRange(startPath.Samples);
            farMarks.Add(deformed.Count - 1);
            deformed.Add(Placeholder);
        }
        foreach (var (index, orientation) in chain)
        {
            var head = plus[index];
            var tail = minus[index];
            if (head.Termination != DescentTermination.Valley || tail.Termination != DescentTermination.Valley)
                return PoleAnalysis.Refuse("inconclusive:pole-winding-needs-a-traced-descent-path");
            usedPaths.Add(head);
            usedPaths.Add(tail);
            var piece = new List<Complex> { Placeholder };
            piece.AddRange(Enumerable.Reverse(tail.Samples));
            piece.Add(saddles[index].Point);
            piece.AddRange(head.Samples);
            piece.Add(Placeholder);
            if (orientation == -1) piece.Reverse();
            deformed.AddRange(piece);
        }
        if (endPath is not null)
        {
            if (endPath.Termination != DescentTermination.Valley) return PoleAnalysis.Refuse("inconclusive:pole-winding-needs-a-traced-descent-path");
            usedPaths.Add(endPath);
            deformed.Add(Placeholder);
            deformed.AddRange(Enumerable.Reverse(endPath.Samples));
        }
        // Resolve the placeholders: each is a radial extension of its neighbouring traced sample out to the closing radius. A placeholder at index i takes
        // its direction from the nearest non-placeholder neighbour that is a path end (the sample next to it).
        var waypoints = (problem.ContourWaypoints ?? []).Select(w => ComplexPoly.ToComplex(w)).ToList();
        var contourNeedsOrigin = problem.ContourWaypoints is null && problem.Start is ContourEnd.AtInfinity && problem.End is ContourEnd.AtInfinity;
        if (contourNeedsOrigin) waypoints.Add(Complex.Zero);

        var reach = 1.0;
        foreach (var z in deformed) if (!IsPlaceholder(z)) reach = Math.Max(reach, Complex.Abs(z));
        foreach (var w in waypoints) reach = Math.Max(reach, Complex.Abs(w));
        foreach (var pole in poles) reach = Math.Max(reach, Complex.Abs(pole.Value));
        foreach (var b in branchPoints) reach = Math.Max(reach, Complex.Abs(b));
        foreach (var finite in new[] { problem.Start, problem.End }.OfType<ContourEnd.AtPoint>()) reach = Math.Max(reach, Complex.Abs(ComplexPoly.ToComplex(finite.Point)));
        var big = 4 * reach;
        for (var i = 0; i < deformed.Count; i++)
        {
            if (!IsPlaceholder(deformed[i])) continue;
            var neighbour = i > 0 && !IsPlaceholder(deformed[i - 1]) ? deformed[i - 1] : deformed[i + 1];
            deformed[i] = Complex.FromPolarCoordinates(big, neighbour.Phase);
        }

        // Every pole must lie inside the region the traced paths cover: beyond the last traced sample of a path the true path is not known.
        var traced = usedPaths.Select(p => Complex.Abs(p.Samples[^1])).DefaultIfEmpty(double.PositiveInfinity).Min();
        foreach (var pole in poles)
            if (Complex.Abs(pole.Value) >= 0.99 * traced)
                return PoleAnalysis.Refuse("inconclusive:pole-beyond-traced-region (a pole lies outside the radius to which the descent paths were traced)");
        foreach (var b in branchPoints)
            if (Complex.Abs(b) >= 0.99 * traced)
                return PoleAnalysis.Refuse("inconclusive:branch-point-beyond-traced-region (a branch point lies outside the radius to which the descent paths were traced)");

        // The original contour C.
        var original = new List<Complex>();
        Complex? startAnchor = waypoints.Count > 0 ? waypoints[0] : problem.End is ContourEnd.AtPoint endPoint ? ComplexPoly.ToComplex(endPoint.Point) : null;
        Complex? endAnchor = waypoints.Count > 0 ? waypoints[^1] : problem.Start is ContourEnd.AtPoint startPoint ? ComplexPoly.ToComplex(startPoint.Point) : null;
        var startFar = FarPoint(problem.Start, startAnchor, false, big, geometry, startValley, out var startFarRefusal);
        if (startFarRefusal is not null) return PoleAnalysis.Refuse(startFarRefusal);
        var endFar = FarPoint(problem.End, endAnchor, true, big, geometry, endValley, out var endFarRefusal);
        if (endFarRefusal is not null) return PoleAnalysis.Refuse(endFarRefusal);
        if (problem.Start is ContourEnd.AtPoint sp) original.Add(ComplexPoly.ToComplex(sp.Point)); else original.Add(startFar);
        original.AddRange(waypoints);
        if (problem.End is ContourEnd.AtPoint ep) original.Add(ComplexPoly.ToComplex(ep.Point)); else original.Add(endFar);

        var loop = new List<Complex>(original);
        for (var i = deformed.Count - 1; i >= 0; i--) loop.Add(deformed[i]);

        var contributions = new List<SaddleContribution>();
        var crossed = new List<string>();
        var notes = new List<string>();
        var windings = new List<SweptSingularity>();
        // With poles or branch points present the value depends on which side of each the contour passes, not only on its ends, so the contour used is always stated.
        var singularity = poles.Count > 0 && branched ? "pole or branch point" : branched ? "branch point" : "pole";
        notes.Add(problem.ContourWaypoints is { Count: > 0 }
            ? $"Contour taken through the given points {string.Join(", ", waypoints.Select(Format))}, joined by straight segments, with straight rays to any end at infinity; a contour with the same ends passing a {singularity} on its other side gives a different value."
            : contourNeedsOrigin
                ? $"No contour points were given, so the contour is taken as the two straight rays from the origin to the ends; a contour with the same ends passing a {singularity} on its other side gives a different value."
                : $"No contour points were given, so the contour is taken as straight between the ends (a straight ray to an end at infinity); a contour with the same ends passing a {singularity} on its other side gives a different value.");
        var rational = new RationalAmplitude(problem.Amplitude, problem.AmplitudeExponent, problem.Denominator);
        foreach (var pole in poles)
        {
            var p = pole.Value;
            var scale = 1 + Complex.Abs(p);
            if (NearPolyline(original, p, 1e-3 * scale, false))
                return PoleAnalysis.Refuse($"inconclusive:pole-near-path (pole {Format(p)} is within tolerance of the original contour)");
            if (NearPolyline(deformed, p, 1e-3 * scale, true))
                return PoleAnalysis.Refuse($"inconclusive:pole-near-path (pole {Format(p)} is within tolerance of a steepest-descent path)");
        }

        // Branch points: the branch of each factor on C, its winding, and the cut term when the deformation sweeps across it.
        BranchAnalysis? branches = null;
        if (branched)
        {
            var evaluation = chain.Select(c => saddles[c.Saddle].Point).Concat(new[] { problem.Start, problem.End }.OfType<ContourEnd.AtPoint>().Select(e => ComplexPoly.ToComplex(e.Point))).ToList();
            branches = SaddlePointBranches.Analyse(problem, geometry, saddles, original, deformed, loop, branchPaths ?? [], poles.Select(p => p.Value).ToList(), evaluation, rational);
            if (branches.Refusal is { } branchRefusal) return PoleAnalysis.Refuse(branchRefusal);
        }
        var amplitude = branches?.Amplitude ?? new SaddleAmplitude(rational, null, problem.AmplitudeScale);
        var tau = 2 * Math.PI;
        foreach (var pole in poles)
        {
            var p = pole.Value;
            var w = Contour.WindingAbout(loop, p);
            windings.Add(new(SweptSingularityKind.Pole, p, pole.Order, w));
            if (w == 0)
            {
                notes.Add($"Pole {Format(p)} (order {pole.Order}) is not crossed by the deformation (winding 0).");
                continue;
            }
            var m = pole.Order;
            var phi = PoleResidues.TaylorShift(geometry.Coefficients, p);
            var g = amplitude.Regular(p, ResidueSeries(rational, problem.Denominator, p, m), m);
            var coefficients = ResidueCoefficients(g, phi, m).Select(c => new Complex(0, tau) * w * c).ToList();
            contributions.Add(new(CriticalPointKind.Pole, -1, p, geometry.F(p), w, Complex.Zero, new Rational(m - 1, 1), coefficients, false, true, null, null));
            crossed.Add($"pole {Format(p)} of order {m}, winding {w}");
        }
        if (branches is not null)
        {
            contributions.AddRange(branches.Contributions);
            crossed.AddRange(branches.Crossed);
            notes.AddRange(branches.Notes);
            windings.AddRange(branches.Windings);
        }
        return new(null, contributions, crossed, notes) { Windings = windings, Amplitude = branches?.Amplitude, Cuts = branches?.Cuts ?? [] };
    }

    private static readonly Complex Placeholder = new(double.NaN, double.NaN);
    private static bool IsPlaceholder(Complex z) => double.IsNaN(z.Real);

    private static string Format(Complex p) => $"{p.Real:G6}{(p.Imaginary < 0 ? "-" : "+")}{Math.Abs(p.Imaginary):G6}i";

    /// <summary>A point far out on the end's ray, which leaves the neighbouring waypoint (or the finite end) along the end's direction.</summary>
    private static Complex FarPoint(ContourEnd end, Complex? anchor, bool isEnd, double big, PhaseGeometry geometry, int? valley, out string? refusal)
    {
        refusal = null;
        if (end is not ContourEnd.AtInfinity ray) return Complex.Zero;
        var direction = PhaseGeometry.UnitPhase(ray.AngleOverPi);
        var far = (anchor ?? Complex.Zero) + big * direction;
        if (valley is not { } m) { refusal = "inconclusive:pole-winding-needs-a-valley-for-an-infinite-end"; return far; }
        var centre = Math.PI * PhaseGeometry.ToDouble(geometry.ValleyCentresOverPi[m]);
        var d = Math.IEEERemainder(far.Phase - centre, 2 * Math.PI);
        if (Math.Abs(d) >= 0.98 * Math.PI / (2 * geometry.Degree))
            refusal = "inconclusive:pole-winding-end-too-close-to-a-valley-boundary (the closing arc at the traced radius is not inside the valley)";
        return far;
    }

    internal static bool NearPolyline(IReadOnlyList<Complex> points, Complex p, double tolerance, bool useSegmentLength)
    {
        for (var i = 0; i + 1 < points.Count; i++)
        {
            var a = points[i];
            var b = points[i + 1];
            var ab = b - a;
            var length2 = ab.Real * ab.Real + ab.Imaginary * ab.Imaginary;
            var t = length2 == 0 ? 0 : Math.Clamp(((p - a) * Complex.Conjugate(ab)).Real / length2, 0, 1);
            var distance = Complex.Abs(p - (a + t * ab));
            var limit = useSegmentLength ? Math.Max(tolerance, Math.Min(0.1 * Math.Sqrt(length2), 20 * tolerance)) : tolerance;
            if (distance < limit) return true;
        }
        return false;
    }

    /// <summary>The Taylor coefficients G_j of (z − p)^m · g(z) about p, for j &lt; m (g = P·e^Q/D).</summary>
    private static Complex[] ResidueSeries(RationalAmplitude amplitude, RPoly denominator, Complex p, int m)
    {
        var numerator = amplitude.Numerator(p, m);
        var dCoefficients = denominator.Coefficients.Select(c => new Complex(PhaseGeometry.ToDouble(c), 0)).ToArray();
        var shifted = PoleResidues.TaylorShift(dCoefficients, p);
        var quotient = RationalAmplitude.Pad(shifted.Skip(m).ToArray(), m);
        return ComplexSeries.Multiply(numerator, RationalAmplitude.Reciprocal(quotient, m), m);
    }

    /// <summary>
    /// For e^{X(F(p + w) − F(p))} = Σ_n X^n φ(w)^n / n! with φ = F(p + w) − F(p), the coefficient of w^{m−1−j} is a polynomial in X; the residue divided by
    /// e^{X F(p)} is Σ_n R_n X^n with R_n = Σ_j G_j [w^{m−1−j}] φ^n / n!. The result lists R_{m−1}, …, R_0 (descending powers of X).
    /// </summary>
    private static List<Complex> ResidueCoefficients(Complex[] g, Complex[] shiftedPhase, int m)
    {
        var phi = new Complex[m];
        for (var k = 1; k < m; k++) phi[k] = k < shiftedPhase.Length ? shiftedPhase[k] : Complex.Zero;
        var r = new Complex[m];
        r[0] = g[m - 1];
        var power = new Complex[m];
        power[0] = Complex.One;
        var factorial = 1.0;
        for (var n = 1; n < m; n++)
        {
            power = ComplexSeries.Multiply(power, phi, m);
            factorial *= n;
            var s = Complex.Zero;
            for (var j = 0; j < m; j++) s += g[j] * power[m - 1 - j];
            r[n] = s / factorial;
        }
        var result = new List<Complex>();
        for (var n = m - 1; n >= 0; n--) result.Add(r[n]);
        return result;
    }
}
