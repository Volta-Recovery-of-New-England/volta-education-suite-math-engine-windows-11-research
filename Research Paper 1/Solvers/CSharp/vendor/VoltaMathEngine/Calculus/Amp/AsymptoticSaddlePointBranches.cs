using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Transforms.Conformal;
using VoltaMathEngine.Transforms.Laurent;
using VoltaMathEngine.Transforms.MellinHankel;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// A factor (z − b)^α of the amplitude, with α not an integer, taken on the branch arg(z − b) ∈ (θ − 2π, θ]: its cut is the ray from b at angle θ.
/// <see cref="PrincipalCut"/> is the θ of the principal value of the factor as written: (a·z + c)^α = a^α·(z − b)^α with θ = π − Arg a, and a^α goes into
/// <see cref="SaddlePointProblem.AmplitudeScale"/>. <see cref="StatedCut"/>, when set, fixes θ; otherwise <see cref="SaddlePointBranches"/> chooses it.
/// </summary>
internal sealed record BranchFactor(ComplexRational Point, ComplexRational Exponent)
{
    internal double PrincipalCut { get; init; } = Math.PI;
    internal double? StatedCut { get; init; }
}

/// <summary>
/// What a result states about one branch point: the cut of the branch used on the original contour (the ray from the point at angle <see cref="Cut"/>), the
/// winding number of C − D about the point, whether the principal cut had to be turned away from the contour, and, when the deformation is continued across
/// that cut without sweeping the point, the ray it is moved to (<see cref="ContinuationCut"/>).
/// </summary>
internal sealed record BranchCutReport(Complex Point, ComplexRational Exponent, double Cut, int Winding, bool PrincipalMoved, double? ContinuationCut);

/// <summary>The refusal codes of the branch-point analysis.</summary>
internal static class SaddleBranchCodes
{
    internal const string NearPath = "inconclusive:branch-point-near-path";
    internal const string AtSaddle = "unsupported:branch-point-at-saddle";
    internal const string CutCrossesContour = "inconclusive:cut-crosses-contour";
    internal const string LogAmplitude = "unsupported:log-amplitude";
    internal const string AmplitudeFactor = "unsupported:amplitude-factor";
    internal const string ConflictingCuts = "unsupported:conflicting-branch-cuts";
    internal const string IntegerExponent = "unsupported:integer-branch-exponent";
    internal const string RepeatedPoint = "unsupported:repeated-branch-point";
    internal const string PoleAtBranchPoint = "unsupported:pole-at-branch-point";
    internal const string WoundTwice = "unsupported:branch-point-wound-more-than-once";
    internal const string CutNotTraced = "inconclusive:branch-cut-path-not-traced";
    internal const string CutMeetsSaddle = "inconclusive:branch-cut-meets-a-saddle";
    internal const string PoleNearCut = "inconclusive:pole-near-branch-cut";
    internal const string SheetAmbiguous = "inconclusive:branch-sheet-ambiguous";
    internal const string NeedsDeformation = "inconclusive:branch-winding-needs-a-complete-unambiguous-deformation";
}

/// <summary>A straight piece Start + t·Delta for t in [0, 1], or a ray for t in [0, ∞) when <see cref="Infinite"/>.</summary>
internal readonly record struct CutPiece(Complex Start, Complex Delta, bool Infinite)
{
    internal double Max => Infinite ? double.PositiveInfinity : 1;
}

/// <summary>Intersections, distances and signed crossings of straight pieces, polylines and rays.</summary>
internal static class CutGeometry
{
    internal static double Cross(Complex a, Complex b) => a.Real * b.Imaginary - a.Imaginary * b.Real;

    /// <summary>The polyline through the points, followed by the ray from the last point along <paramref name="tail"/> when it is given.</summary>
    internal static List<CutPiece> Path(IReadOnlyList<Complex> points, Complex? tail)
    {
        var pieces = new List<CutPiece>();
        for (var i = 0; i + 1 < points.Count; i++)
            if (points[i + 1] != points[i]) pieces.Add(new(points[i], points[i + 1] - points[i], false));
        if (tail is { } t) pieces.Add(new(points[^1], t / Complex.Abs(t), true));
        return pieces;
    }

    internal static List<CutPiece> Ray(Complex from, double angle) => [new(from, Complex.FromPolarCoordinates(1, angle), true)];

    /// <summary>True when the pieces meet at a single point; parallel pieces are left to <see cref="Distance(CutPiece, CutPiece)"/>.</summary>
    internal static bool Intersect(CutPiece p, CutPiece q, out double t, out double u)
    {
        t = u = 0;
        var denominator = Cross(p.Delta, q.Delta);
        if (Math.Abs(denominator) <= 1e-14 * Complex.Abs(p.Delta) * Complex.Abs(q.Delta)) return false;
        var w = q.Start - p.Start;
        t = Cross(w, q.Delta) / denominator;
        u = Cross(w, p.Delta) / denominator;
        return t >= 0 && t <= p.Max && u >= 0 && u <= q.Max;
    }

    internal static double Distance(Complex z, CutPiece p)
    {
        var length2 = p.Delta.Real * p.Delta.Real + p.Delta.Imaginary * p.Delta.Imaginary;
        var t = length2 == 0 ? 0 : Math.Clamp(((z - p.Start) * Complex.Conjugate(p.Delta)).Real / length2, 0, p.Max);
        return Complex.Abs(z - (p.Start + t * p.Delta));
    }

    internal static double Distance(CutPiece p, CutPiece q)
    {
        if (Intersect(p, q, out _, out _)) return 0;
        var best = Math.Min(Distance(p.Start, q), Distance(q.Start, p));
        if (!p.Infinite) best = Math.Min(best, Distance(p.Start + p.Delta, q));
        if (!q.Infinite) best = Math.Min(best, Distance(q.Start + q.Delta, p));
        return best;
    }

    internal static double Distance(IReadOnlyList<CutPiece> a, IReadOnlyList<CutPiece> b)
    {
        var best = double.PositiveInfinity;
        foreach (var p in a)
            foreach (var q in b)
                best = Math.Min(best, Distance(p, q));
        return best;
    }

    internal static double Distance(Complex z, IReadOnlyList<CutPiece> a) => a.Select(p => Distance(z, p)).DefaultIfEmpty(double.PositiveInfinity).Min();

    /// <summary>
    /// The signed number of times the segment from <paramref name="a"/> to <paramref name="z"/> crosses a cut directed away from its branch point: +1 for each
    /// crossing from the cut's right side to its left (travelling outwards along the cut), −1 for each crossing the other way. Each piece is half-open at its
    /// far end so that a crossing through a vertex is counted once.
    /// </summary>
    internal static int SignedCrossings(Complex a, Complex z, IReadOnlyList<CutPiece> cut)
    {
        var segment = new CutPiece(a, z - a, false);
        var count = 0;
        foreach (var c in cut)
        {
            if (!Intersect(segment, c, out _, out var u) || (!c.Infinite && u >= 1)) continue;
            count += Cross(c.Delta, a - c.Start) < 0 ? 1 : -1;
        }
        return count;
    }

    /// <summary>arg w in (θ − 2π, θ].</summary>
    internal static double StatedArg(Complex w, double theta)
    {
        var a = w.Phase;
        while (a > theta) a -= 2 * Math.PI;
        while (a <= theta - 2 * Math.PI) a += 2 * Math.PI;
        return a;
    }
}

/// <summary>
/// The branch of each factor (z − b)^α on the integrand that the residue theorem is applied to: the branch analytic off a cut L_b that agrees with the stated
/// branch on the original contour C. L_b is the stated cut S_b itself when the deformation does not cross it, the steepest-descent path from b when the
/// deformation sweeps across b, and otherwise a ray from b that the deformation does not cross. At a point z off both cuts,
/// arg_def(z) = arg_stated(z) + 2π(X_S − X_L), where X_S and X_L count the signed crossings of S_b and L_b by a segment from a reference point on C to z
/// (continuing the stated branch along the segment adds 2π at each right-to-left crossing of S_b; the branch with cut L_b drops 2π at each right-to-left
/// crossing of L_b). The value is computed from two reference points on C and is used only where they agree.
/// </summary>
internal sealed class BranchSheets
{
    private readonly List<Entry> _entries = [];
    private readonly Complex[] _references;

    internal BranchSheets(IReadOnlyList<Complex> references) => _references = references.ToArray();

    private sealed record Entry(Complex Point, Complex Exponent, double Theta, List<CutPiece> Stated, List<CutPiece>? Moved);

    internal int Count => _entries.Count;

    internal void Add(Complex point, Complex exponent, double theta, List<CutPiece>? moved)
        => _entries.Add(new(point, exponent, theta, CutGeometry.Ray(point, theta), moved));

    /// <summary>arg_def(z − b_k), or NaN when the two reference points disagree.</summary>
    internal double Arg(int k, Complex z)
    {
        var e = _entries[k];
        var stated = CutGeometry.StatedArg(z - e.Point, e.Theta);
        if (e.Moved is null) return stated;
        double? first = null;
        foreach (var r in _references)
        {
            var value = stated + 2 * Math.PI * (CutGeometry.SignedCrossings(r, z, e.Stated) - CutGeometry.SignedCrossings(r, z, e.Moved));
            if (first is null) first = value;
            else if (Math.Abs(first.Value - value) > 1) return double.NaN;
        }
        return first ?? stated;
    }

    internal bool Consistent(Complex z)
    {
        for (var k = 0; k < _entries.Count; k++)
            if (Complex.Abs(z - _entries[k].Point) > 1e-12 * (1 + Complex.Abs(z)) && double.IsNaN(Arg(k, z))) return false;
        return true;
    }

    /// <summary>The Taylor coefficients about z of the product of every factor except <paramref name="exclude"/>, on the deformed branches.</summary>
    internal Complex[] Product(Complex z, int length, int exclude = -1)
    {
        var product = new Complex[length];
        product[0] = Complex.One;
        for (var k = 0; k < _entries.Count; k++)
        {
            if (k == exclude) continue;
            var e = _entries[k];
            var w = z - e.Point;
            var value = Complex.Exp(e.Exponent * new Complex(Math.Log(Complex.Abs(w)), Arg(k, z)));
            var series = new Complex[length];
            var c = value;
            for (var j = 0; j < length; j++)
            {
                series[j] = c;
                c = c * (e.Exponent - j) / ((j + 1) * w);
            }
            product = ComplexSeries.Multiply(product, series, length);
        }
        return product;
    }
}

/// <summary>The amplitude g = scale·P·e^Q/D·∏(z − b_k)^{α_k} expanded about a point, with each branch factor on its deformed branch.</summary>
internal sealed class SaddleAmplitude(RationalAmplitude rational, BranchSheets? sheets, Complex scale)
{
    internal RationalAmplitude Rational => rational;

    /// <summary>The Taylor coefficients of g about z, a point where D does not vanish and z is off every cut.</summary>
    internal Complex[] At(Complex z, int length) => Regular(z, rational.At(z, length), length);

    /// <summary>Multiplies a series of the rational part about z by the branch factors (except one) and the scale.</summary>
    internal Complex[] Regular(Complex z, Complex[] series, int length, int exclude = -1)
    {
        var result = sheets is null || sheets.Count == 0 ? RationalAmplitude.Pad(series, length) : ComplexSeries.Multiply(series, sheets.Product(z, length, exclude), length);
        if (scale == Complex.One) return result;
        for (var i = 0; i < result.Length; i++) result[i] *= scale;
        return result;
    }
}

/// <summary>What the branch-point analysis found.</summary>
internal sealed record BranchAnalysis(string? Refusal, SaddleAmplitude? Amplitude, IReadOnlyList<SaddleContribution> Contributions, IReadOnlyList<BranchCutReport> Cuts,
    IReadOnlyList<SweptSingularity> Windings, IReadOnlyList<string> Crossed, IReadOnlyList<string> Notes)
{
    internal static BranchAnalysis Refuse(string reason) => new(reason, null, [], [], [], [], []);
}

/// <summary>
/// Branch points of the amplitude g = R(z)·∏(z − b_k)^{α_k} in the saddle-point method. Each factor takes the branch with its cut along a ray from b_k: the
/// stated direction if one is given; otherwise the principal cut, unless that meets the original contour C and the deformation does not sweep b_k, in which
/// case the nearest direction (in steps of π/12, the upper side first) whose ray the deformation does not cross. A swept b_k with a principal cut that meets C is
/// refused. When the deformation from C to the descent paths D sweeps across b (winding w ≠ 0), the cut is moved onto the steepest-descent path L_b of F from
/// b and the integral gains K = w·∫_{L_b}(g_R − g_L) e^{xF} dz, with g_R and g_L the values just right and left of L_b travelling away from b, and
/// g_L = g_R·e^{−2πiα}. On L_b, F(b + v) − F(b) = −τ; with v(τ) = v₁τ(1 + w(τ)) by series reversion (v₁ = −1/F′(b)) and the regular part G of g,
/// H(τ) = (1 + w)^α·G(b + v)·v′(τ) = Σ h_s τ^s, and Watson's lemma (DLMF 2.3(ii)) gives
/// K ~ w·(1 − e^{−2πiα})·|v₁|^α e^{iαΦ₀}·e^{xF(b)} Σ h_s Γ(s + α + 1) x^{−(s+α+1)}, where Φ₀ is arg(z − b) on the right side of L_b leaving b. By the
/// reflection formula (1 − e^{−2πiα})Γ(s + α + 1) = 2πi·e^{−iπα}(−1)^{s+1}/Γ(−α − s), which is also the value of the Hankel loop when Re α ≤ −1
/// (DLMF 5.9.2), so the same coefficients serve every non-integer α. Here f′(b) ≠ 0 (μ = 1); a branch point at a saddle is refused.
/// </summary>
internal static class SaddlePointBranches
{
    internal const int MinimumCutTerms = 3;

    internal static BranchAnalysis Analyse(SaddlePointProblem problem, PhaseGeometry geometry, IReadOnlyList<SaddleData> saddles, IReadOnlyList<Complex> original,
        IReadOnlyList<Complex> deformed, IReadOnlyList<Complex> loop, IReadOnlyList<DescentPath> branchPaths, IReadOnlyList<Complex> poles,
        IReadOnlyList<Complex> evaluationPoints, RationalAmplitude rational)
    {
        var factors = problem.BranchFactors;
        var contour = ContourPieces(problem, original);
        var closed = new List<Complex>(loop) { loop[0] };
        var loopPieces = CutGeometry.Path(closed, null);
        var references = References(original);
        var sheets = new BranchSheets(references);
        var cuts = new List<BranchCutReport>();
        var windings = new List<SweptSingularity>();
        var notes = new List<string>();
        var crossed = new List<string>();
        var deformedCuts = new List<List<CutPiece>>();

        for (var k = 0; k < factors.Count; k++)
        {
            var factor = factors[k];
            var b = ToComplex(factor.Point);
            var alpha = ToComplex(factor.Exponent);
            var tolerance = 1e-3 * (1 + Complex.Abs(b));
            if (CutGeometry.Distance(b, contour) < tolerance)
                return BranchAnalysis.Refuse($"{SaddleBranchCodes.NearPath} (branch point {Format(b)} is within tolerance of the original contour)");
            if (SaddlePointPoles.NearPolyline(deformed, b, tolerance, true))
                return BranchAnalysis.Refuse($"{SaddleBranchCodes.NearPath} (branch point {Format(b)} is within tolerance of a steepest-descent path)");
            var w = Contour.WindingAbout(loop, b);
            if (Math.Abs(w) > 1) return BranchAnalysis.Refuse($"{SaddleBranchCodes.WoundTwice} (the deformation winds {w} times round branch point {Format(b)})");
            windings.Add(new(SweptSingularityKind.BranchPoint, b, 0, w));

            // The cut of the branch used on C.
            var principal = factor.PrincipalCut;
            double theta;
            var moved = false;
            if (factor.StatedCut is { } stated)
            {
                theta = stated;
                if (CutGeometry.Distance(CutGeometry.Ray(b, theta), contour) < tolerance)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutCrossesContour} (the stated cut from {Format(b)} at angle {FormatAngle(theta)} meets the original contour)");
            }
            else if (CutGeometry.Distance(CutGeometry.Ray(b, principal), contour) >= tolerance) theta = principal;
            else if (w != 0)
                return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutCrossesContour} (the principal cut of the factor at {Format(b)}, the ray at angle {FormatAngle(principal)}, meets the original contour, and the deformation sweeps across the branch point)");
            else
            {
                var found = Candidates(principal).Cast<double?>().FirstOrDefault(a => Clear(CutGeometry.Ray(b, a!.Value), contour, loopPieces, tolerance));
                if (found is null)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutCrossesContour} (the principal cut of the factor at {Format(b)} meets the original contour, and every other direction tried meets the contour or the descent paths)");
                theta = found.Value;
                moved = true;
            }

            // The cut of the deformed branch.
            List<CutPiece>? cut = null;
            double? continuation = null;
            if (w != 0)
            {
                var path = branchPaths.FirstOrDefault(p => Complex.Abs(p.Samples[0] - b) <= 1e-12 * (1 + Complex.Abs(b)));
                if (path is null || path.Termination == DescentTermination.Failed)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutNotTraced} (the steepest-descent path from branch point {Format(b)} could not be traced{(path?.Failure is { } why ? ": " + why : "")})");
                if (path.Termination == DescentTermination.HitSaddle)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutMeetsSaddle} (the steepest-descent path from branch point {Format(b)} runs into a saddle, a Stokes-line condition)");
                cut = CutOf(path, geometry);
                if (CutGeometry.Distance(cut, contour) < tolerance)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutCrossesContour} (the steepest-descent path from branch point {Format(b)}, onto which the deformation moves the cut, meets the original contour)");
                foreach (var s in saddles)
                    if (CutGeometry.Distance(s.Point, cut) < 1e-3 * (1 + Complex.Abs(s.Point)))
                        return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutMeetsSaddle} (the steepest-descent path from branch point {Format(b)} passes within tolerance of the saddle {Format(s.Point)})");
            }
            else if (!Clear(CutGeometry.Ray(b, theta), contour, loopPieces, tolerance))
            {
                var found = Candidates(theta).Cast<double?>().FirstOrDefault(a => Clear(CutGeometry.Ray(b, a!.Value), contour, loopPieces, tolerance));
                if (found is null)
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.CutCrossesContour} (the deformation crosses the cut from {Format(b)}, and every ray from it tried meets the contour or the descent paths)");
                continuation = found.Value;
                cut = CutGeometry.Ray(b, found.Value);
            }
            sheets.Add(b, alpha, theta, cut);
            deformedCuts.Add(cut ?? CutGeometry.Ray(b, theta));
            cuts.Add(new(b, factor.Exponent, theta, w, moved, continuation));
        }

        // Poles and the other branch points are expanded about, so they must stay clear of every cut of the deformed branches, and every point the expansions
        // evaluate g at must get one branch from both references.
        for (var k = 0; k < factors.Count; k++)
        {
            var cut = deformedCuts[k];
            var bk = ToComplex(factors[k].Point);
            for (var j = 0; j < factors.Count; j++)
            {
                if (j == k) continue;
                var bj = ToComplex(factors[j].Point);
                if (CutGeometry.Distance(bj, cut) < 1e-3 * (1 + Complex.Abs(bj)))
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.NearPath} (branch point {Format(bj)} is within tolerance of the cut from branch point {Format(bk)})");
            }
            foreach (var p in poles)
                if (CutGeometry.Distance(p, cut) < 1e-3 * (1 + Complex.Abs(p)))
                    return BranchAnalysis.Refuse($"{SaddleBranchCodes.PoleNearCut} (pole {Format(p)} is within tolerance of the cut from branch point {Format(bk)})");
        }
        foreach (var z in evaluationPoints.Concat(poles).Concat(factors.Select(f => ToComplex(f.Point))))
            if (!sheets.Consistent(z))
                return BranchAnalysis.Refuse($"{SaddleBranchCodes.SheetAmbiguous} (the branch at {Format(z)} continued from the two ends of the contour disagrees)");

        var amplitude = new SaddleAmplitude(rational, sheets, problem.AmplitudeScale);
        var contributions = new List<SaddleContribution>();
        var terms = Math.Max(problem.Terms, MinimumCutTerms);
        for (var k = 0; k < factors.Count; k++)
        {
            var report = cuts[k];
            var b = report.Point;
            var alpha = ToComplex(report.Exponent);
            var label = $"Branch point {Format(b)} with exponent {FormatExponent(report.Exponent)}";
            if (report.Winding == 0)
            {
                notes.Add(report.PrincipalMoved
                    ? $"{label}: the principal cut (the ray from it at angle {FormatAngle(factors[k].PrincipalCut)}) meets the contour, so the cut is taken along the ray at angle {FormatAngle(report.Cut)}, which the deformation does not sweep. On the contour the factor is the branch continuous along it, with arg(z − b) in ({FormatAngle(report.Cut)} − 2π, {FormatAngle(report.Cut)}]; it differs from the principal value by a factor e^(±2πiα) wherever the contour runs between the two cuts, and a cut placed elsewhere gives a different value. The deformation does not sweep across the branch point (winding 0)."
                    : report.ContinuationCut is { } c
                        ? $"{label}: the factor takes arg(z − b) in ({FormatAngle(report.Cut)} − 2π, {FormatAngle(report.Cut)}] on the contour, with the cut along the ray from it at angle {FormatAngle(report.Cut)}. The deformation crosses that cut but does not sweep the branch point (winding 0), so the branch is continued onto the descent paths with the cut along the ray at angle {FormatAngle(c)}; no cut term arises."
                        : $"{label}: the factor takes arg(z − b) in ({FormatAngle(report.Cut)} − 2π, {FormatAngle(report.Cut)}], with the cut along the ray from it at angle {FormatAngle(report.Cut)}. The deformation does not sweep across the branch point (winding 0).");
                continue;
            }

            // The right-side argument at the start of L_b, from a point just right of the traced path.
            var path = branchPaths.First(p => Complex.Abs(p.Samples[0] - b) <= 1e-12 * (1 + Complex.Abs(b)));
            var phi0 = RightSideStartArg(sheets, k, b, path.Samples, geometry);
            if (phi0 is null)
                return BranchAnalysis.Refuse($"{SaddleBranchCodes.SheetAmbiguous} (the branch just right of the cut from {Format(b)} continued from the two ends of the contour disagrees)");
            var taylor = PoleResidues.TaylorShift(geometry.Coefficients, b);
            var regular = amplitude.Regular(b, rational.At(b, terms + 1), terms + 1, k);
            var coefficients = CutCoefficients(taylor, regular, alpha, report.Winding, phi0.Value, terms);
            var v1 = -1 / geometry.FPrime(b);
            contributions.Add(new(CriticalPointKind.BranchCut, -1, b, geometry.F(b), report.Winding, v1 / Complex.Abs(v1), -(report.Exponent.Re + Rational.One), coefficients, false, true, null, null)
            {
                LeadingPowerImaginary = -report.Exponent.Im,
            });
            crossed.Add($"branch point {Format(b)} with exponent {FormatExponent(report.Exponent)}, winding {report.Winding}");
            notes.Add($"{label}: the factor takes arg(z − b) in ({FormatAngle(report.Cut)} − 2π, {FormatAngle(report.Cut)}] on the contour, with the cut along the ray from it at angle {FormatAngle(report.Cut)}. The deformation sweeps across the branch point (winding {report.Winding}), so the cut is moved onto the steepest-descent path of f from it, and the loop round that cut adds e^(x f(b)) times a series in x^(−(s+α+1)), from Watson's lemma at the branch point, with {terms} terms.");
        }
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals} (the steepest-descent paths from the branch points are traced, and the branch of each factor is chosen, in floating point; certifying them would need interval enclosures). The result is numerical.");
        return new(null, amplitude, contributions, cuts, windings, crossed, notes);
    }

    /// <summary>
    /// The coefficients C_s of K ~ e^{xF(b)} Σ C_s x^{−(s+α+1)}: C_s = w·2πi·e^{−iπα}(−1)^{s+1}·|v₁|^α e^{iαΦ₀}·h_s/Γ(−α − s), with h_s the Taylor coefficients
    /// of H(τ) = (1 + w(τ))^α·G(b + v(τ))·v′(τ), F(b + v) − F(b) = −τ and v = v₁τ(1 + w).
    /// </summary>
    internal static List<Complex> CutCoefficients(Complex[] taylor, Complex[] regular, Complex alpha, int winding, double phi0, int terms)
    {
        var length = terms + 1;
        var tau = new Complex[length + 1];
        for (var k = 1; k <= length; k++) tau[k] = k < taylor.Length ? -taylor[k] : Complex.Zero;
        var v = ComplexSeries.Reversion(tau, length + 1);
        var v1 = v[1];
        var eps = new Complex[length];
        for (var k = 1; k < length; k++) eps[k] = v[k + 1] / v1;
        var h = ComplexSeries.Multiply(ComplexSeries.Multiply(ComplexSeries.BinomialPower(eps, alpha, length), ComplexSeries.Compose(regular, v, length), length),
            ComplexSeries.Derivative(v, length), length);
        var front = winding * new Complex(0, 2 * Math.PI) * Complex.Exp(new Complex(0, -Math.PI) * alpha) * Complex.Exp(alpha * new Complex(Math.Log(Complex.Abs(v1)), phi0));
        var result = new List<Complex>();
        for (var s = 0; s < terms; s++)
            result.Add(front * (s % 2 == 0 ? -1 : 1) * h[s] * HypergeometricGamma.ReciprocalGamma(-alpha - s));
        return result;
    }

    /// <summary>
    /// Φ₀: the argument of z − b on the right side of the cut where it leaves b. It is read at a point offset to the right of a sample a few steps along the path
    /// and carried back to b along the samples.
    /// </summary>
    private static double? RightSideStartArg(BranchSheets sheets, int k, Complex b, IReadOnlyList<Complex> samples, PhaseGeometry geometry)
    {
        if (samples.Count < 3) return null;
        var m = Math.Min(3, samples.Count - 2);
        var chord = samples[m + 1] - samples[m - 1];
        var offset = 0.25 * Math.Min(Complex.Abs(samples[m] - samples[m - 1]), Complex.Abs(samples[m + 1] - samples[m]));
        var q = samples[m] + offset * (-Complex.ImaginaryOne) * chord / Complex.Abs(chord);
        var arg = sheets.Arg(k, q);
        if (double.IsNaN(arg)) return null;
        var phi = arg + ((samples[m] - b) / (q - b)).Phase;
        for (var j = m - 1; j >= 1; j--) phi += ((samples[j] - b) / (samples[j + 1] - b)).Phase;
        var v1 = -1 / geometry.FPrime(b);
        return phi + (v1 / (samples[1] - b)).Phase;
    }

    /// <summary>Directions θ ∓ kπ/12 for k = 1, …, 11, the first of each pair turning clockwise (towards the upper side of a leftward cut).</summary>
    private static IEnumerable<double> Candidates(double theta)
    {
        for (var k = 1; k < 12; k++)
        {
            yield return theta - k * Math.PI / 12;
            yield return theta + k * Math.PI / 12;
        }
    }

    private static bool Clear(List<CutPiece> ray, List<CutPiece> contour, List<CutPiece> loop, double tolerance)
        => CutGeometry.Distance(ray, contour) >= tolerance && CutGeometry.Distance(ray, loop) >= tolerance;

    /// <summary>
    /// The cut along a traced steepest-descent path: its samples, then a ray from the last sample in the direction of its valley's centre. Far out the path
    /// approaches a line in that direction (its angle to the centre falls off like a power of 1/|z|), so this tail stays within a bounded distance of the true
    /// path, where a radial tail would drift away from it linearly.
    /// </summary>
    internal static List<CutPiece> CutOf(DescentPath path, PhaseGeometry geometry)
        => CutGeometry.Path(path.Samples, Complex.FromPolarCoordinates(1, Math.PI * PhaseGeometry.ToDouble(geometry.ValleyCentresOverPi[path.Valley])));

    /// <summary>The original contour with its infinite ends as rays.</summary>
    internal static List<CutPiece> ContourPieces(SaddlePointProblem problem, IReadOnlyList<Complex> original)
    {
        var pieces = new List<CutPiece>();
        for (var i = 0; i + 1 < original.Count; i++)
        {
            if (i == 0 && problem.Start is ContourEnd.AtInfinity s) pieces.Add(new(original[1], PhaseGeometry.UnitPhase(s.AngleOverPi), true));
            else if (i == original.Count - 2 && problem.End is ContourEnd.AtInfinity e) pieces.Add(new(original[i], PhaseGeometry.UnitPhase(e.AngleOverPi), true));
            else if (original[i + 1] != original[i]) pieces.Add(new(original[i], original[i + 1] - original[i], false));
        }
        return pieces;
    }

    /// <summary>Two points on C, one on its first piece and one on its last, about a third of the way in from the outer end.</summary>
    private static List<Complex> References(IReadOnlyList<Complex> original)
    {
        var first = original[0] + 0.7 * (original[1] - original[0]);
        var last = original[^1] + 0.7 * (original[^2] - original[^1]);
        return [first, last];
    }

    internal static Complex ToComplex(ComplexRational z) => new(PhaseGeometry.ToDouble(z.Re), PhaseGeometry.ToDouble(z.Im));

    internal static string Format(Complex p) => $"{p.Real:G6}{(p.Imaginary < 0 ? "-" : "+")}{Math.Abs(p.Imaginary):G6}i";

    internal static string FormatExponent(ComplexRational a) => a.Im == Rational.Zero ? a.Re.ToString() : $"{a.Re}{(a.Im < Rational.Zero ? "-" : "+")}{(a.Im < Rational.Zero ? -a.Im : a.Im)}i";

    /// <summary>An angle in (−π, π], as a rational multiple of π when it is a multiple of π/12, otherwise in radians.</summary>
    internal static string FormatAngle(double theta)
    {
        var t = Math.IEEERemainder(theta, 2 * Math.PI);
        if (t <= -Math.PI) t += 2 * Math.PI;
        var twelfths = t / Math.PI * 12;
        var n = Math.Round(twelfths);
        if (Math.Abs(twelfths - n) > 1e-9) return $"{t:G6} rad";
        var r = new Rational((long)n, 12);
        if (r == Rational.Zero) return "0";
        var sign = r < Rational.Zero ? "−" : "";
        var abs = r < Rational.Zero ? -r : r;
        var numerator = abs.Numerator.IsOne ? "" : abs.Numerator.ToString();
        return abs.Denominator.IsOne ? $"{sign}{numerator}π" : $"{sign}{numerator}π/{abs.Denominator}";
    }
}
