using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>One end of an integration contour: a finite point, or infinity along the ray arg z = π·AngleOverPi.</summary>
internal abstract record ContourEnd
{
    internal sealed record AtInfinity(Rational AngleOverPi) : ContourEnd;

    internal sealed record AtPoint(ComplexRational Point) : ContourEnd;
}

/// <summary>
/// I(x) = ∫_C g(z) e^{x f(z)} dz with f a rational polynomial of degree at least two and g = P·e^{Q} for rational polynomials P and Q, so the integrand is entire.
/// The large parameter is x = |x|·e^{iπ·RotationOverPi} with |x| → +∞; the rotation is absorbed into the phase as e^{iπ·RotationOverPi}·f, which moves the
/// valleys and descent paths but not the saddles. <see cref="Terms"/> asks for that many terms of each local expansion.
/// </summary>
internal sealed record SaddlePointProblem(RPoly Phase, RPoly Amplitude, ContourEnd Start, ContourEnd End)
{
    internal RPoly AmplitudeExponent { get; init; } = RPoly.Zero;
    internal Rational RotationOverPi { get; init; } = Rational.Zero;
    internal int Terms { get; init; } = 1;

    /// <summary>The denominator D of g = P·e^Q/D, already reduced against P. The roots of D are the poles of the integrand; one is never a root of P.</summary>
    internal RPoly Denominator { get; init; } = RPoly.One;

    /// <summary>
    /// Finite points the original contour passes through, in order from start to end, joined by straight segments. Only used when g has poles, where the
    /// side of each pole the contour runs on matters. Null means straight rays to the origin when both ends are at infinity, or the straight segment otherwise.
    /// </summary>
    internal IReadOnlyList<ComplexRational>? ContourWaypoints { get; init; }

    /// <summary>
    /// Branch factors (z − b_k)^{α_k} multiplying P·e^Q/D, with distinct points that are not roots of D and exponents that are not integers. The original contour
    /// matters here as it does for poles (<see cref="ContourWaypoints"/>), and the branch of each factor is stated in the result (<see cref="SaddlePointBranches"/>).
    /// </summary>
    internal IReadOnlyList<BranchFactor> BranchFactors { get; init; } = [];

    /// <summary>A constant multiplying the amplitude: a^α for each branch factor written as (a·z + c)^α.</summary>
    internal Complex AmplitudeScale { get; init; } = Complex.One;
}

/// <summary>Numerical limits of the saddle search; the default is what production uses, and a test may lower it to exercise the incomplete path.</summary>
internal sealed record SaddlePointOptions(int RootIterationLimit = 500);

/// <summary>A simple saddle of the rotated phase F = e^{iβ} f: F′(z₀) = 0, F″(z₀) = |F″|e^{iα} ≠ 0, with descent directions θ = (π − α)/2 and θ + π.</summary>
internal sealed record SaddleData(int Index, Complex Point, ComplexRational? ExactPoint, Complex Value, Complex Second, double BaseDirection);

internal enum DescentTermination { Valley, HitSaddle, Failed }

/// <summary>Which point a descent path leaves from: a saddle (by index), one of the two finite contour ends, or a branch point of the amplitude.</summary>
internal enum DescentSource { Saddle, StartPoint, EndPoint, BranchPoint }

/// <summary>
/// A steepest-descent path traced numerically: Im F stays at its starting value and Re F decreases. <see cref="Samples"/> are the accepted points, starting at
/// (or just off) the source. A path ends in a valley, runs into another saddle (a Stokes-line condition), or fails to trace.
/// </summary>
internal sealed record DescentPath(DescentSource Source, int SaddleIndex, int Branch, Complex InitialDirection, Complex SourceValue, DescentTermination Termination, int Valley,
    int HitSaddle, double ImaginaryGap, IReadOnlyList<Complex> Samples, string? Failure);

/// <summary>
/// A descent path that runs into another saddle. Im F agrees at both points to within the recorded gap, so the configuration lies on (or within tolerance of) a
/// Stokes line for the stated rotation of x. <see cref="AffectsContour"/> says whether the decomposition of this contour depends on which side of the line is taken.
/// </summary>
internal sealed record StokesEvent(DescentSource Source, int SourceSaddle, int Branch, int HitSaddle, Rational RotationOverPi, Complex SourceValue, Complex HitValue, double ImaginaryGap, bool AffectsContour);

internal enum CriticalPointKind { Saddle, StartPoint, EndPoint, Pole, BranchCut }

/// <summary>
/// One term group of the expansion: e^{|x|·Exponent} · Σ_k Coefficients[k] · |x|^{LeadingPower − k}. For a saddle the leading coefficient is
/// g(z₀)·e^{iθ}·√(2π/|F″(z₀)|) with θ the descent direction selected by the contour's orientation; for a contour end it is ∓g(e)/F′(e).
/// Coefficients are complex doubles (the saddle locations are algebraic numbers in general); <see cref="ExactLeading"/> carries an exact leading term when the
/// saddle is a Gaussian-rational point, x is unrotated, Q = 0 and arg F″ is a multiple of π/4. An ambiguous contribution has orientation 0: its multiplicity
/// changes across the Stokes line and its coefficients are given for the base direction θ.
/// </summary>
internal sealed record SaddleContribution(CriticalPointKind Kind, int SaddleIndex, Complex Point, Complex Exponent, int Orientation, Complex Direction, Rational LeadingPower,
    IReadOnlyList<Complex> Coefficients, bool Dominant, bool Unambiguous, ComplexRational? ExactExponent, AsymptoticExpansion? ExactLeading)
{
    /// <summary>The imaginary part q of a complex leading power: each term carries |x|^{LeadingPower − k}·|x|^{iq}. Nonzero only for a cut term with complex α.</summary>
    internal Rational LeadingPowerImaginary { get; init; } = Rational.Zero;
}

/// <summary>
/// The record that justifies replacing C by steepest-descent paths. Valleys are the open sectors |arg z − φ_m| &lt; π/(2n) about the centres φ_m where
/// e^{iβ}·lead(f)·z^n is negative real, stored exactly as rational multiples of π. The chain lists the saddles whose full descent paths, joined at infinity,
/// are homologous to C (with orientation +1 for travel along θ, −1 along θ+π); finite ends are joined through their own descent paths. When g has
/// singularities, <see cref="Windings"/> lists every one with the winding number of C − D about it, which the replay recomputes independently
/// (<see cref="SaddleWindingVerifier"/>); the homotopy sweeps exactly the singularities with nonzero winding. The certificate is complete exactly when
/// <see cref="Missing"/> is empty.
/// </summary>
internal sealed record DeformationCertificate(int Degree, Rational LeadAngleOverPi, IReadOnlyList<Rational> ValleyCentresOverPi, int? StartValley, int? EndValley,
    int? StartVertex, int? EndVertex, IReadOnlyList<SaddleData> Saddles, bool RootfindingComplete, IReadOnlyList<DescentPath> Paths,
    IReadOnlyList<(int Saddle, int Orientation)>? Chain, IReadOnlyList<string> CrossedSingularities, string ArcHypothesis, IReadOnlyList<string> Missing)
{
    internal bool Complete => Missing.Count == 0;

    /// <summary>Every singularity of g with the producer's winding number of C − D about it (zero windings included).</summary>
    internal IReadOnlyList<SweptSingularity> Windings { get; init; } = [];
}

/// <summary>
/// The outcome of a saddle-point expansion. A refusal carries a reason and nothing else. Otherwise <see cref="Status"/> is
/// <see cref="RemainderStatus.OProven"/> only when the deformation certificate is complete, its independent replay is valid, and every local hypothesis (simple
/// saddles, nonzero F′ at contour ends) holds; it is <see cref="RemainderStatus.Formal"/> otherwise. The claim is about the dominant contributions: the
/// integral equals their sum times (1 + O(|x|^{−1})) relative to the leading power, with every other relevant contribution exponentially smaller.
/// </summary>
internal sealed record SaddlePointResult(string? Refusal, RemainderStatus Status, bool Incomplete, IReadOnlyList<SaddleContribution> Contributions, IReadOnlyList<StokesEvent> Stokes,
    DeformationCertificate? Certificate, VerificationResult? Replay, IReadOnlyList<string> Notes)
{
    internal static SaddlePointResult Refuse(string reason) => new(reason, RemainderStatus.Formal, false, [], [], null, null, []);

    /// <summary>The branch stated for each branch factor of the amplitude, with its winding number.</summary>
    internal IReadOnlyList<BranchCutReport> Cuts { get; init; } = [];

    /// <summary>True when part of the result rests on floating-point geometry that is not certified (branch cuts traced numerically).</summary>
    internal bool Numerical { get; init; }

    internal IEnumerable<SaddleContribution> Dominant => Contributions.Where(c => c.Dominant);

    /// <summary>A numerical view of one contribution at |x| = x with the first <paramref name="terms"/> coefficients.</summary>
    internal static Complex Evaluate(SaddleContribution c, double x, int terms)
    {
        var p = c.LeadingPower.ToDouble();
        var sum = Complex.Zero;
        for (var k = 0; k < terms && k < c.Coefficients.Count; k++) sum += c.Coefficients[k] * Math.Pow(x, p - k);
        if (c.LeadingPowerImaginary != Rational.Zero) sum *= Complex.Exp(new Complex(0, PhaseGeometry.ToDouble(c.LeadingPowerImaginary) * Math.Log(x)));
        return Complex.Exp(x * c.Exponent) * sum;
    }

    /// <summary>The sum of the dominant contributions at |x| = x (numerical view only).</summary>
    internal Complex EvaluateDominant(double x, int terms) => Dominant.Aggregate(Complex.Zero, (s, c) => s + Evaluate(c, x, terms));
}

/// <summary>
/// The exact geometry the certificate and its replay share: rotated coefficients, valley centres as rational multiples of π, and the radius beyond which a
/// descent path is certified to stay in the valley it is in.
/// </summary>
internal sealed class PhaseGeometry
{
    private PhaseGeometry(RPoly phase, Rational rotation)
    {
        Phase = phase;
        Degree = phase.Degree;
        RotationOverPi = Reduce(rotation);
        Rotation = UnitPhase(RotationOverPi);
        Coefficients = phase.Coefficients.Select(c => Rotation * ToDouble(c)).ToArray();
        Derivative = Enumerable.Range(1, Degree).Select(k => Coefficients[k] * k).ToArray();
        LeadAngleOverPi = Reduce(RotationOverPi + (phase.Lead < Rational.Zero ? Rational.One : Rational.Zero));
        var centres = new Rational[Degree];
        for (var m = 0; m < Degree; m++) centres[m] = Reduce((Rational.One - LeadAngleOverPi + new Rational(2 * m, 1)) / new Rational(Degree, 1));
        ValleyCentresOverPi = centres;
        var lead = Complex.Abs(Coefficients[Degree]);
        double lower = 0, weighted = 0;
        for (var k = 0; k < Degree; k++)
        {
            lower += Complex.Abs(Coefficients[k]);
            weighted += k * Complex.Abs(Coefficients[k]);
        }
        // For |z| ≥ R: |F − A z^n| ≤ |A||z|^n/4 and |F′ − nA z^{n−1}| ≤ |nA||z|^{n−1}/2, so no saddle lies beyond R.
        TerminalRadius = Math.Max(1 + 4 * lower / lead, 1 + 2 * weighted / (Degree * lead));
        DiskBound = BoundOnDisk(TerminalRadius);
    }

    /// <summary>Σ|c_k|·r^k, an upper bound for |F| on the disk |z| ≤ r.</summary>
    internal double BoundOnDisk(double r) => Coefficients.Select((c, k) => Complex.Abs(c) * Math.Pow(r, k)).Sum();

    internal RPoly Phase { get; }
    internal int Degree { get; }
    internal Rational RotationOverPi { get; }
    internal Complex Rotation { get; }
    internal Complex[] Coefficients { get; }
    internal Complex[] Derivative { get; }
    internal Rational LeadAngleOverPi { get; }
    internal IReadOnlyList<Rational> ValleyCentresOverPi { get; }
    internal double TerminalRadius { get; }

    /// <summary>An upper bound for |F| on the disk |z| ≤ <see cref="TerminalRadius"/>.</summary>
    internal double DiskBound { get; }

    internal static PhaseGeometry Create(RPoly phase, Rational rotationOverPi) => new(phase, rotationOverPi);

    internal Complex F(Complex z) => Horner(Coefficients, z);
    internal Complex FPrime(Complex z) => Horner(Derivative, z);

    /// <summary>Σ|b_k||z|^k, the scale of the rounding error in evaluating F at z.</summary>
    internal double Magnitude(Complex z) => Coefficients.Select((c, k) => Complex.Abs(c) * Math.Pow(Complex.Abs(z), k)).Sum();

    internal static Complex Horner(Complex[] c, Complex z)
    {
        var v = Complex.Zero;
        for (var i = c.Length - 1; i >= 0; i--) v = v * z + c[i];
        return v;
    }

    /// <summary>The valley containing the ray at angle π·ρ: (index, false) strictly inside, (index, true) on that valley's boundary, or null inside a hill.</summary>
    internal (int Valley, bool OnBoundary)? Classify(Rational angleOverPi)
    {
        var half = new Rational(1, 2 * Degree);
        for (var m = 0; m < Degree; m++)
        {
            var d = Signed(angleOverPi - ValleyCentresOverPi[m]);
            var a = d < Rational.Zero ? -d : d;
            if (a < half) return (m, false);
            if (a == half) return (m, true);
        }
        return null;
    }

    /// <summary>
    /// True when z certifies that a descent path through it ends in valley m: |z| ≥ R, arg z within π/(4n) of the centre, and Re F(z) below −max_{|w|≤R}|F(w)|.
    /// Re F only decreases along the path, so it can never re-enter the disk; outside the disk every hill centre ray has Re F &gt; 0, so it cannot cross into a
    /// neighbouring valley; and no saddle lies outside the disk, so it continues to infinity.
    /// </summary>
    internal bool IsTerminal(Complex z, out int valley)
    {
        valley = -1;
        if (Complex.Abs(z) < TerminalRadius) return false;
        if (!(F(z).Real < -DiskBound)) return false;
        var arg = z.Phase;
        for (var m = 0; m < Degree; m++)
        {
            var centre = Math.PI * ToDouble(ValleyCentresOverPi[m]);
            var d = Math.IEEERemainder(arg - centre, 2 * Math.PI);
            if (Math.Abs(d) <= Math.PI / (4 * Degree)) { valley = m; return true; }
        }
        return false;
    }

    internal static double ToDouble(Rational r) => r.ToDouble();

    /// <summary>ρ reduced into [0, 2).</summary>
    internal static Rational Reduce(Rational rho)
    {
        var two = new Rational(2, 1);
        return rho - two * new Rational(AConst.Floor(rho / two), BigInteger.One);
    }

    /// <summary>ρ reduced into (−1, 1].</summary>
    internal static Rational Signed(Rational rho)
    {
        var r = Reduce(rho);
        return r > Rational.One ? r - new Rational(2, 1) : r;
    }

    /// <summary>e^{iπρ}, exact on the axes so that an unrotated real phase stays real in floating point.</summary>
    internal static Complex UnitPhase(Rational rho)
    {
        var r = Reduce(rho);
        if (r == Rational.Zero) return Complex.One;
        if (r == new Rational(1, 2)) return Complex.ImaginaryOne;
        if (r == Rational.One) return -Complex.One;
        if (r == new Rational(3, 2)) return -Complex.ImaginaryOne;
        var t = Math.PI * ToDouble(r);
        return new Complex(Math.Cos(t), Math.Sin(t));
    }
}

/// <summary>
/// Saddle-point (steepest-descent) asymptotics of ∫_C g(z) e^{x f(z)} dz for entire integrands with a polynomial phase. Saddles are the roots of f′ (coalescence
/// is decided exactly by gcd(f′, f″)); descent paths are traced numerically along the field dz/dτ = −1/F′(z) = −conj(F′)/|F′|², the steepest-descent field
/// dz/ds = −conj(F′)/|F′| reparametrised by the drop τ = F(z₀) − F(z) so that a Newton corrector holds the path on the exact level set Im F = Im F(z₀); a path
/// that runs into another saddle is stopped there and reported as a Stokes-line condition. Which saddles contribute is decided by the deformation topology (the
/// tree of descent paths joining the valleys), never by proximity or height; competition between relevant saddles and contour ends is decided on Re F.
/// </summary>
internal static class AsymptoticSaddlePoint
{
    private const string Direction = "x→+∞";
    private const int MaxTerms = 12;
    private const int MaxSteps = 200_000;
    private const int MaxStokesCombinations = 64;

    /// <summary>
    /// The entry for g = numerator/denominator. Common factors are cancelled first. When a root of the denominator remains, the integrand has poles; those the
    /// deformation to the descent paths sweeps across add residue terms (<see cref="SaddlePointPoles"/>), and the original contour is then taken from
    /// <paramref name="waypoints"/> (see <see cref="SaddlePointProblem.ContourWaypoints"/>).
    /// </summary>
    internal static SaddlePointResult ExpandRational(RPoly phase, RPoly numerator, RPoly denominator, ContourEnd start, ContourEnd end, Rational rotationOverPi, int terms,
        IReadOnlyList<ComplexRational>? waypoints = null)
    {
        if (denominator.IsZero) return SaddlePointResult.Refuse("unsupported:zero-denominator");
        var gcd = RPoly.Gcd(numerator.IsZero ? denominator : numerator, denominator);
        var reduced = denominator.DivRem(gcd).Quotient;
        if (reduced.Degree >= 1)
            return Expand(new SaddlePointProblem(phase, numerator.DivRem(gcd).Quotient, start, end) { RotationOverPi = rotationOverPi, Terms = terms, Denominator = reduced, ContourWaypoints = waypoints });
        var amplitude = numerator.DivRem(gcd).Quotient.Scale(Rational.One / reduced[0]);
        return Expand(new SaddlePointProblem(phase, amplitude, start, end) { RotationOverPi = rotationOverPi, Terms = terms });
    }

    internal static SaddlePointResult Expand(SaddlePointProblem problem, SaddlePointOptions? options = null)
    {
        options ??= new SaddlePointOptions();
        var f = problem.Phase;
        if (f.Degree < 2) return SaddlePointResult.Refuse("unsupported:phase-degree-below-two");
        if (problem.Terms < 1 || problem.Terms > MaxTerms) return SaddlePointResult.Refuse("unsupported:term-count");
        if (problem.Amplitude.IsZero) return SaddlePointResult.Refuse("unsupported:zero-amplitude");
        if (problem.AmplitudeExponent.Degree >= f.Degree)
            return SaddlePointResult.Refuse("unsupported:amplitude-growth-not-dominated-by-the-valleys (deg Q ≥ deg f, so the arcs at infinity are not controlled)");
        var fp = f.Derivative();
        if (RPoly.Gcd(fp, fp.Derivative()).Degree >= 1)
            return SaddlePointResult.Refuse("unsupported:coalescing-saddles (f′ and f″ share a root; a uniform expansion would be required)");
        if (ValidateBranchFactors(problem) is { } factorRefusal) return SaddlePointResult.Refuse(factorRefusal);

        var geometry = PhaseGeometry.Create(f, problem.RotationOverPi);
        var n = geometry.Degree;
        var notes = new List<string>();
        var missing = new List<string>();

        // Contour ends at infinity: exact valley membership.
        var startEnd = ClassifyEnd(geometry, problem.Start, missing, out var startValley);
        if (startEnd is not null) return SaddlePointResult.Refuse(startEnd);
        var endEnd = ClassifyEnd(geometry, problem.End, missing, out var endValley);
        if (endEnd is not null) return SaddlePointResult.Refuse(endEnd);
        if (startValley is { } sv && endValley is { } ev && sv == ev)
            return SaddlePointResult.Refuse("unsupported:contour-is-null-homologous (both ends lie in one valley, so the integral of the entire integrand is zero)");

        // Saddles.
        var (saddles, rootsComplete) = FindSaddles(f, geometry, options.RootIterationLimit);
        var lengthScale = 1 + saddles.Select(s => Complex.Abs(s.Point)).DefaultIfEmpty(0).Max();
        if (!rootsComplete)
        {
            missing.Add("saddle-rootfinding-incomplete");
            var incompleteCertificate = new DeformationCertificate(n, geometry.LeadAngleOverPi, geometry.ValleyCentresOverPi, startValley, endValley, null, null, saddles, false, [], null, [],
                ArcHypothesis(problem), missing);
            return new(null, RemainderStatus.Formal, true, [], [], incompleteCertificate, null, ["The roots of f′ were not all located; no descent topology was built."]);
        }
        for (var i = 0; i < saddles.Count; i++)
            for (var j = i + 1; j < saddles.Count; j++)
                if (Complex.Abs(saddles[i].Point - saddles[j].Point) < 1e-6 * lengthScale)
                    return SaddlePointResult.Refuse("unsupported:near-coalescing-saddles (two saddles are closer than the numerical resolution of the descent paths)");

        var tracer = new Tracer(geometry, saddles, lengthScale);
        // A pole or branch point outside the disk on which descent tails are certified: every path of the deformed contour is traced until it is certified
        // to stay outside a disk through all of them, so that the winding of C − D about each one is decided by the traced paths. The margin 1.02 keeps
        // every singularity inside 0.99 of the traced radius, as the pole analysis requires.
        var singularRadius = 1.02 * SingularRadius(problem);
        var clearRadius = singularRadius >= geometry.TerminalRadius ? singularRadius : 0;
        var paths = new List<DescentPath>();
        var plus = new DescentPath[saddles.Count];
        var minus = new DescentPath[saddles.Count];
        foreach (var s in saddles)
        {
            var d = Complex.FromPolarCoordinates(1, s.BaseDirection);
            plus[s.Index] = tracer.FromSaddle(s, +1, d, clearRadius);
            minus[s.Index] = tracer.FromSaddle(s, -1, -d, clearRadius);
            paths.Add(plus[s.Index]);
            paths.Add(minus[s.Index]);
        }

        DescentPath? startPath = null, endPath = null;
        foreach (var (end, source) in new[] { (problem.Start, DescentSource.StartPoint), (problem.End, DescentSource.EndPoint) })
        {
            if (end is not ContourEnd.AtPoint point) continue;
            var e = ToComplex(point.Point);
            if (saddles.Any(s => Complex.Abs(s.Point - e) < 1e-6 * lengthScale))
                return SaddlePointResult.Refuse("unsupported:contour-end-at-or-near-a-saddle (the endpoint expansion needs F′ ≠ 0 there)");
            var path = tracer.FromPoint(source, e, 0, clearRadius);
            paths.Add(path);
            if (source == DescentSource.StartPoint) startPath = path; else endPath = path;
        }

        // Branch points: never at or near a saddle (the cut term needs f′(b) ≠ 0), and each gets its steepest-descent path, onto which the cut is moved when
        // the deformation sweeps across the point. The path is traced well beyond the contour's vertices so that its straight tail stays clear of the contour.
        var branchPaths = new List<DescentPath>();
        if (problem.BranchFactors.Count > 0)
        {
            var extent = lengthScale;
            foreach (var w in problem.ContourWaypoints ?? []) extent = Math.Max(extent, 1 + Complex.Abs(ToComplex(w)));
            foreach (var end in new[] { problem.Start, problem.End }.OfType<ContourEnd.AtPoint>()) extent = Math.Max(extent, 1 + Complex.Abs(ToComplex(end.Point)));
            foreach (var factor in problem.BranchFactors) extent = Math.Max(extent, 1 + Complex.Abs(ToComplex(factor.Point)));
            var minRadius = Math.Max(2 * geometry.TerminalRadius, 4 * extent);
            foreach (var factor in problem.BranchFactors)
            {
                var b = ToComplex(factor.Point);
                var slope = ComplexRational.Evaluate(fp, factor.Point);
                if (slope.Re == Rational.Zero && slope.Im == Rational.Zero)
                    return SaddlePointResult.Refuse($"{SaddleBranchCodes.AtSaddle} (branch point {SaddlePointBranches.Format(b)} is a saddle of f; the expansion there needs a uniform treatment of the saddle and the branch point together)");
                if (saddles.Any(s => Complex.Abs(s.Point - b) < 1e-3 * (1 + Complex.Abs(b))))
                    return SaddlePointResult.Refuse($"{SaddleBranchCodes.NearPath} (branch point {SaddlePointBranches.Format(b)} is within tolerance of a saddle)");
                branchPaths.Add(tracer.FromPoint(DescentSource.BranchPoint, b, minRadius));
            }
        }

        if (paths.Any(p => p.Termination == DescentTermination.Failed)) notes.Add("At least one descent path could not be traced.");

        // Valley graph and chain.
        var decomposition = Decompose(n, saddles.Count, plus, minus, startValley, endValley, startPath, endPath);
        foreach (var m in decomposition.Missing) missing.Add(m);
        var stokes = new List<StokesEvent>();
        foreach (var p in paths.Where(p => p.Termination == DescentTermination.HitSaddle))
        {
            var affects = decomposition.AffectedSources.Contains((p.Source, p.SaddleIndex));
            stokes.Add(new(p.Source, p.SaddleIndex, p.Branch, p.HitSaddle, problem.RotationOverPi, p.SourceValue, saddles[p.HitSaddle].Value, p.ImaginaryGap, affects));
        }

        // Poles and branch points of g swept by the homotopy from C to the descent paths.
        PoleAnalysis poleAnalysis = new(null, [], [], []);
        if (problem.Denominator.Degree >= 1 || problem.BranchFactors.Count > 0)
        {
            var onBoundary = missing.Any(m => m.StartsWith("contour-end-on-a-valley-boundary", StringComparison.Ordinal));
            poleAnalysis = SaddlePointPoles.Analyse(problem, geometry, saddles, plus, minus, startPath, endPath, decomposition.Chain, decomposition.Saddles.Any(d => !d.Unambiguous), startValley, endValley, onBoundary, branchPaths);
            if (poleAnalysis.Refusal is { } poleRefusal) return SaddlePointResult.Refuse(poleRefusal);
            notes.AddRange(poleAnalysis.Notes);
            // The descent paths that carry a cut term go into the certificate, so the replay checks them like any other path.
            foreach (var swept in poleAnalysis.Windings.Where(w => w.Kind == SweptSingularityKind.BranchPoint && w.Winding != 0))
                paths.Add(branchPaths.First(p => Complex.Abs(p.Samples[0] - swept.Point) <= 1e-12 * (1 + Complex.Abs(swept.Point))));
        }

        // Contributions.
        var amplitude = poleAnalysis.Amplitude ?? new SaddleAmplitude(new RationalAmplitude(problem.Amplitude, problem.AmplitudeExponent, problem.Denominator), null, problem.AmplitudeScale);
        var contributions = new List<SaddleContribution>();
        foreach (var (index, orientation, unambiguous) in decomposition.Saddles)
        {
            var s = saddles[index];
            var chosen = Complex.FromPolarCoordinates(1, s.BaseDirection) * (orientation == -1 ? -1 : 1);
            var taylor = Taylor(geometry.Coefficients, s.Point);
            var coefficients = SaddleCoefficients(taylor, amplitude.At(s.Point, 2 * problem.Terms + 3), chosen, Complex.Abs(s.Second), problem.Terms);
            contributions.Add(new(CriticalPointKind.Saddle, index, s.Point, s.Value, unambiguous ? orientation : 0, chosen, new Rational(-1, 2), coefficients, false, unambiguous, null, null));
        }
        foreach (var (path, kind, sign) in new[] { (startPath, CriticalPointKind.StartPoint, 1), (endPath, CriticalPointKind.EndPoint, -1) })
        {
            if (path is null) continue;
            var e = path.Samples[0];
            var taylor = Taylor(geometry.Coefficients, e);
            var coefficients = EndpointCoefficients(taylor, amplitude.At(e, problem.Terms + 2), problem.Terms).Select(c => c * sign).ToList();
            contributions.Add(new(kind, -1, e, geometry.F(e), sign, path.InitialDirection, -Rational.One, coefficients, false, true, null, null));
        }

        contributions.AddRange(poleAnalysis.Contributions);

        // Dominance on Re F; ties are kept together, never broken by a tolerance in favour of one contribution.
        if (contributions.Count > 0)
        {
            var top = contributions.Max(c => c.Exponent.Real);
            var tie = 1e-12 * (1 + Math.Abs(top));
            for (var i = 0; i < contributions.Count; i++)
                contributions[i] = contributions[i] with { Dominant = contributions[i].Exponent.Real >= top - tie };
            if (contributions.Any(c => c.Dominant && !c.Unambiguous))
            {
                missing.Add("leading-term-ambiguous-on-a-stokes-line");
                notes.Add("A dominant contribution changes multiplicity across the Stokes line.");
            }
        }
        else if (decomposition.Missing.Count == 0) notes.Add("No contribution: the contour is homologous to zero.");

        var certificate = new DeformationCertificate(n, geometry.LeadAngleOverPi, geometry.ValleyCentresOverPi, startValley, endValley, decomposition.StartVertex, decomposition.EndVertex,
            saddles, true, paths, decomposition.Chain, poleAnalysis.Crossed, ArcHypothesis(problem), missing.Distinct().ToList()) { Windings = poleAnalysis.Windings };
        // A residue term is only as good as its winding number, so a winding the independent replay cannot confirm refuses the whole result.
        if (certificate.Windings.Count > 0 && SaddleWindingVerifier.Check(problem, certificate) is { } windingRefusal) return SaddlePointResult.Refuse(windingRefusal);
        var replay = DeformationCertificateVerifier.Verify(problem, certificate);
        // A branched amplitude rests on numerically traced cuts and a numerically chosen branch, so it is never more than numerical.
        var numerical = problem.BranchFactors.Count > 0;
        var status = !numerical && certificate.Complete && replay.Verdict == VerificationVerdict.Valid ? RemainderStatus.OProven : RemainderStatus.Formal;
        if (replay.Verdict != VerificationVerdict.Valid) notes.Add("Certificate replay: " + replay.Reason);

        // Exact leading terms where every ingredient is exact.
        if (problem.RotationOverPi == Rational.Zero && problem.AmplitudeExponent.IsZero && !numerical && problem.AmplitudeScale == Complex.One)
            for (var i = 0; i < contributions.Count; i++)
                contributions[i] = WithExactLeading(contributions[i], f, problem.Amplitude, saddles, problem, status);

        return new(null, status, false, contributions, stokes, certificate, replay, notes) { Cuts = poleAnalysis.Cuts, Numerical = numerical };
    }

    /// <summary>An upper bound for the modulus of every pole and branch point of g: the Cauchy bound 1 + max|d_k/d_m| on the roots of D, and each |b_k|.</summary>
    private static double SingularRadius(SaddlePointProblem problem)
    {
        var radius = 0.0;
        var d = problem.Denominator;
        if (d.Degree >= 1)
        {
            var lead = Math.Abs(PhaseGeometry.ToDouble(d.Lead));
            radius = 1 + Enumerable.Range(0, d.Degree).Select(k => Math.Abs(PhaseGeometry.ToDouble(d[k])) / lead).Max();
        }
        foreach (var factor in problem.BranchFactors) radius = Math.Max(radius, Complex.Abs(ToComplex(factor.Point)));
        return radius;
    }

    private static string ArcHypothesis(SaddlePointProblem problem) =>
        "g = P·e^Q/D" + (problem.BranchFactors.Count > 0 ? "·∏(z − b_k)^α_k" : "") + " with P, D polynomials (the roots of D are poles, whose residues are added" +
        (problem.BranchFactors.Count > 0 ? "; the branch points b_k add cut terms where the deformation sweeps across them" : "") + ") and deg Q = " + Math.Max(problem.AmplitudeExponent.Degree, 0) + " < deg f = " + problem.Phase.Degree +
        "; every infinite end lies strictly inside a valley, so on an arc of radius R between two rays of one valley |g e^{xF}| ≤ poly(R)·e^{O(R^{deg Q}) − c|x|R^n} → 0.";

    /// <summary>Branch factors need exponents that are not integers, distinct points, and points that are not poles.</summary>
    private static string? ValidateBranchFactors(SaddlePointProblem problem)
    {
        var factors = problem.BranchFactors;
        for (var i = 0; i < factors.Count; i++)
        {
            var a = factors[i].Exponent;
            if (a.Im == Rational.Zero && a.Re.Denominator.IsOne)
                return $"{SaddleBranchCodes.IntegerExponent} (an integer power of z − b is rational and belongs in the numerator or denominator)";
            for (var j = 0; j < i; j++)
                if (factors[j].Point.Re == factors[i].Point.Re && factors[j].Point.Im == factors[i].Point.Im)
                    return $"{SaddleBranchCodes.RepeatedPoint} (two branch factors share the point {SaddlePointBranches.Format(ToComplex(factors[i].Point))}; combine their exponents)";
            if (problem.Denominator.Degree >= 1)
            {
                var d = ComplexRational.Evaluate(problem.Denominator, factors[i].Point);
                if (d.Re == Rational.Zero && d.Im == Rational.Zero)
                    return $"{SaddleBranchCodes.PoleAtBranchPoint} (the denominator vanishes at the branch point {SaddlePointBranches.Format(ToComplex(factors[i].Point))}; combine the pole into the exponent)";
            }
        }
        return null;
    }

    private static string? ClassifyEnd(PhaseGeometry geometry, ContourEnd end, List<string> missing, out int? valley)
    {
        valley = null;
        if (end is not ContourEnd.AtInfinity ray) return null;
        var c = geometry.Classify(ray.AngleOverPi);
        if (c is null) return "unsupported:contour-end-in-a-hill (Re(x f) → +∞ along that end, so the integral diverges)";
        valley = c.Value.Valley;
        if (c.Value.OnBoundary) missing.Add("contour-end-on-a-valley-boundary (the arc at infinity into the valley is not certified to vanish)");
        return null;
    }

    private static Complex ToComplex(ComplexRational z) => new(PhaseGeometry.ToDouble(z.Re), PhaseGeometry.ToDouble(z.Im));

    // ---------------------------------------------------------------- saddles

    private static (List<SaddleData> Saddles, bool Complete) FindSaddles(RPoly f, PhaseGeometry geometry, int iterationLimit)
    {
        var fp = f.Derivative();
        var coefficients = fp.Coefficients.Select(c => new Complex(PhaseGeometry.ToDouble(c), 0)).ToArray();
        var (roots, converged) = PolynomialRoots(coefficients, iterationLimit);
        var exact = ExactGaussianRoots(fp);
        var fpp = fp.Derivative();
        var scale = 1 + roots.Select(Complex.Abs).DefaultIfEmpty(0).Max();
        var complete = converged && roots.Length == fp.Degree;
        var saddles = new List<SaddleData>();
        for (var i = 0; i < roots.Length; i++)
        {
            var z = roots[i];
            ComplexRational? exactPoint = null;
            foreach (var candidate in exact)
                if (Complex.Abs(ToComplex(candidate) - z) < 1e-8 * scale) { exactPoint = candidate; z = ToComplex(candidate); break; }
            var second = PhaseGeometry.Horner(fpp.Coefficients.Select(c => new Complex(PhaseGeometry.ToDouble(c), 0)).ToArray(), z);
            var newton = PhaseGeometry.Horner(coefficients, z) / second;
            if (exactPoint is null && !(Complex.Abs(newton) <= 1e-10 * scale)) complete = false;
            var rotatedSecond = geometry.Rotation * second;
            var value = geometry.F(z);
            var theta = (Math.PI - rotatedSecond.Phase) / 2;
            saddles.Add(new(i, z, exactPoint, value, rotatedSecond, theta));
        }
        for (var i = 0; i < roots.Length; i++)
            for (var j = i + 1; j < roots.Length; j++)
                if (Complex.Abs(roots[i] - roots[j]) <= 1e-12 * scale) complete = false;
        return (saddles, complete);
    }

    /// <summary>The Gaussian-rational roots of a rational polynomial: rational roots and roots of quadratic factors with a negative rational-square discriminant.</summary>
    private static List<ComplexRational> ExactGaussianRoots(RPoly p)
    {
        var result = new List<ComplexRational>();
        PolyFactorization factorization;
        try { factorization = PolynomialFactoring.Factor(p); }
        catch (ArgumentException) { return result; }
        foreach (var factor in factorization.Factors)
        {
            var q = factor.Poly;
            if (q.Degree == 1) result.Add(ComplexRational.Real(-q[0] / q[1]));
            else if (q.Degree == 2)
            {
                var a = q[2];
                var disc = q[1] * q[1] - new Rational(4, 1) * a * q[0];
                if (disc < Rational.Zero && PolynomialFactoring.TryRationalSquareRoot(-disc, out var root))
                {
                    var re = -q[1] / (new Rational(2, 1) * a);
                    var im = root / (new Rational(2, 1) * a);
                    result.Add(new(re, im));
                    result.Add(new(re, -im));
                }
            }
        }
        return result;
    }

    /// <summary>All roots by the Durand–Kerner iteration with a Newton polish; converged is false when the iteration limit is reached first.</summary>
    private static (Complex[] Roots, bool Converged) PolynomialRoots(Complex[] p, int iterationLimit)
    {
        var n = p.Length - 1;
        if (n < 1) return ([], true);
        if (n == 1) return ([-p[0] / p[1]], true);
        var monic = p.Select(c => c / p[n]).ToArray();
        var radius = 1 + monic.Take(n).Max(Complex.Abs);
        var z = Enumerable.Range(0, n).Select(k => Complex.FromPolarCoordinates(radius, 2 * Math.PI * k / n + 0.4)).ToArray();
        var converged = false;
        for (var iteration = 0; iteration < iterationLimit; iteration++)
        {
            var change = 0.0;
            for (var i = 0; i < n; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < n; j++) if (j != i) denominator *= z[i] - z[j];
                if (denominator == Complex.Zero) denominator = new Complex(1e-300, 0);
                var step = PhaseGeometry.Horner(monic, z[i]) / denominator;
                z[i] -= step;
                change = Math.Max(change, Complex.Abs(step));
            }
            if (change <= 1e-13 * radius) { converged = true; break; }
        }
        if (!converged) return (z, false);
        var derivative = Enumerable.Range(1, n).Select(k => monic[k] * k).ToArray();
        for (var i = 0; i < n; i++)
            for (var k = 0; k < 3; k++)
            {
                var d = PhaseGeometry.Horner(derivative, z[i]);
                if (d == Complex.Zero) break;
                z[i] -= PhaseGeometry.Horner(monic, z[i]) / d;
            }
        return (z, true);
    }

    // ---------------------------------------------------------------- descent paths

    private sealed class Tracer(PhaseGeometry geometry, IReadOnlyList<SaddleData> saddles, double lengthScale)
    {
        private const double Eta = 0.05;
        private readonly double _hitRadius = 1e-6 * lengthScale;
        private readonly double _imaginaryTolerance = 1e-9 * (1 + saddles.Select(s => Complex.Abs(s.Value)).DefaultIfEmpty(0).Max());

        /// <summary>The descent path from a saddle; it is not stopped in a valley before it is certified to stay outside |z| ≤ <paramref name="clearRadius"/>.</summary>
        internal DescentPath FromSaddle(SaddleData s, int branch, Complex direction, double clearRadius = 0)
        {
            var nearest = NearestOther(s.Point, s.Index);
            var h = Math.Min(1e-3 * lengthScale, 0.05 * nearest);
            var tau = Complex.Abs(s.Second) * h * h / 2;
            var guess = s.Point + h * direction;
            if (!Correct(ref guess, s.Value - tau) || Complex.Abs(guess - (s.Point + h * direction)) > 0.1 * h)
                return Fail(DescentSource.Saddle, s.Index, branch, direction, s.Value, [s.Point], "could not leave the saddle along the descent direction");
            return Trace(DescentSource.Saddle, s.Index, branch, direction, s.Value, guess, tau, s.Point, 0, clearRadius);
        }

        /// <summary>
        /// The descent path from a contour end or branch point; it is not stopped in a valley before |z| reaches <paramref name="minRadius"/>, nor before it is
        /// certified to stay outside |z| ≤ <paramref name="clearRadius"/>.
        /// </summary>
        internal DescentPath FromPoint(DescentSource source, Complex e, double minRadius = 0, double clearRadius = 0)
        {
            var fp = geometry.FPrime(e);
            var direction = -Complex.Conjugate(fp) / Complex.Abs(fp);
            return Trace(source, -1, 0, direction, geometry.F(e), e, 0, null, minRadius, clearRadius);
        }

        private DescentPath Trace(DescentSource source, int index, int branch, Complex direction, Complex f0, Complex z, double tau, Complex? origin, double minRadius = 0,
            double clearRadius = 0)
        {
            var samples = new List<Complex> { z };
            // |F| ≤ Σ|c_k|·r^k on the disk |z| ≤ r and Re F only decreases along the path, so once Re F is below −Σ|c_k|·r^k the path is outside that disk
            // and never returns to it.
            var clearBound = clearRadius > 0 ? geometry.BoundOnDisk(clearRadius) : 0;
            for (var step = 0; step < MaxSteps; step++)
            {
                if (Complex.Abs(z) >= minRadius && geometry.IsTerminal(z, out var valley) && (clearRadius <= 0 || geometry.F(z).Real < -clearBound))
                    return new(source, index, branch, direction, f0, DescentTermination.Valley, valley, -1, 0, samples, null);
                foreach (var k in saddles)
                {
                    if (k.Index == index || Complex.Abs(z - k.Point) >= _hitRadius) continue;
                    var gap = Math.Abs(k.Value.Imaginary - f0.Imaginary);
                    if (gap <= _imaginaryTolerance && k.Value.Real < f0.Real)
                        return new(source, index, branch, direction, f0, DescentTermination.HitSaddle, -1, k.Index, gap, samples, null);
                    return Fail(source, index, branch, direction, f0, samples, "approached a saddle off its level set");
                }
                var fp = geometry.FPrime(z);
                var ds = Math.Min(Eta * (1 + Complex.Abs(z)), 0.25 * NearestOther(z, index));
                if (origin is { } o) ds = Math.Min(ds, 0.5 * Complex.Abs(z - o));
                var accepted = false;
                while (ds > 1e-15 * (1 + Complex.Abs(z)))
                {
                    var dtau = ds * Complex.Abs(fp);
                    var predicted = z - dtau / fp;
                    var corrected = predicted;
                    if (Correct(ref corrected, f0 - (tau + dtau)) && Complex.Abs(corrected - predicted) <= 0.25 * ds)
                    {
                        z = corrected;
                        tau += dtau;
                        accepted = true;
                        break;
                    }
                    ds /= 2;
                }
                if (!accepted) return Fail(source, index, branch, direction, f0, samples, "step size underflow");
                samples.Add(z);
            }
            return Fail(source, index, branch, direction, f0, samples, "step limit reached before a valley was certified");
        }

        private static DescentPath Fail(DescentSource source, int index, int branch, Complex direction, Complex f0, List<Complex> samples, string reason)
            => new(source, index, branch, direction, f0, DescentTermination.Failed, -1, -1, double.NaN, samples, reason);

        /// <summary>Newton's method for F(z) = target from the given start.</summary>
        private bool Correct(ref Complex z, Complex target)
        {
            for (var i = 0; i < 12; i++)
            {
                var d = geometry.FPrime(z);
                if (d == Complex.Zero) return false;
                var delta = (geometry.F(z) - target) / d;
                z -= delta;
                if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return false;
                if (Complex.Abs(delta) <= 1e-14 * (1 + Complex.Abs(z))) return true;
                // Near a saddle F′ is small and the step stalls at rounding level; accept once the residual itself is at rounding level.
                if (Complex.Abs(geometry.F(z) - target) <= 1e-14 * geometry.Magnitude(z)) return true;
            }
            return false;
        }

        private double NearestOther(Complex z, int exclude)
        {
            var best = double.PositiveInfinity;
            foreach (var s in saddles) if (s.Index != exclude) best = Math.Min(best, Complex.Abs(z - s.Point));
            return best;
        }
    }

    // ---------------------------------------------------------------- topology

    private sealed record Decomposition(IReadOnlyList<(int Saddle, int Orientation, bool Unambiguous)> Saddles, IReadOnlyList<(int Saddle, int Orientation)>? Chain,
        int? StartVertex, int? EndVertex, IReadOnlyList<string> Missing, HashSet<(DescentSource, int)> AffectedSources);

    /// <summary>
    /// Builds the valley graph (one edge per saddle, joining the valleys its two half-paths reach) and finds the chain from the start vertex to the end vertex.
    /// With no Stokes condition the edges must form a spanning tree and the chain is unique. When paths run into other saddles, those edges are first left out;
    /// if the ends are still joined the chain does not depend on the Stokes line. Otherwise each blocked path is continued along either half-path of the saddle
    /// it hit (the two sides of the Stokes line), and a saddle is unambiguous only when its orientation agrees on every side.
    /// </summary>
    private static Decomposition Decompose(int n, int saddleCount, DescentPath[] plus, DescentPath[] minus, int? startValley, int? endValley, DescentPath? startPath, DescentPath? endPath)
    {
        var missing = new List<string>();
        var affected = new HashSet<(DescentSource, int)>();
        var anyFailure = plus.Concat(minus).Concat(new[] { startPath, endPath }.OfType<DescentPath>()).Any(p => p.Termination == DescentTermination.Failed);
        var anyHit = plus.Concat(minus).Concat(new[] { startPath, endPath }.OfType<DescentPath>()).Any(p => p.Termination == DescentTermination.HitSaddle);

        var edges = new List<(int Saddle, int Tail, int Head)>();
        for (var j = 0; j < saddleCount; j++)
            if (plus[j].Termination == DescentTermination.Valley && minus[j].Termination == DescentTermination.Valley)
                edges.Add((j, minus[j].Valley, plus[j].Valley));
        int? s = startValley ?? (startPath?.Termination == DescentTermination.Valley ? startPath.Valley : null);
        int? t = endValley ?? (endPath?.Termination == DescentTermination.Valley ? endPath.Valley : null);

        if (!anyHit && !anyFailure)
        {
            if (!IsSpanningTree(n, edges)) missing.Add("valley-graph-is-not-a-tree");
            var chain = Chain(n, edges, s!.Value, t!.Value);
            if (chain is null) return new([], null, s, t, ["valley-graph-does-not-join-the-contour-ends"], affected);
            return new(chain.Select(c => (c.Saddle, c.Orientation, true)).ToList(), chain, s, t, missing, affected);
        }

        if (s is { } s0 && t is { } t0 && Chain(n, edges, s0, t0) is { } direct)
        {
            if (HasCycle(n, edges)) missing.Add("valley-graph-has-a-cycle");
            if (anyFailure) missing.Add("descent-path-tracing-failed (the chain avoids the failed paths, but the valley graph is not fully verified)");
            return new(direct.Select(c => (c.Saddle, c.Orientation, true)).ToList(), direct, s, t, missing, affected);
        }

        if (anyFailure)
        {
            missing.Add("descent-path-tracing-failed");
            return new([], null, s, t, missing, affected);
        }

        // Stokes line in the deformation: resolve each blocked path on both sides.
        missing.Add("stokes-line-in-the-deformation");
        List<int> Terminals(DescentPath p, int depth)
        {
            if (p.Termination == DescentTermination.Valley) return [p.Valley];
            if (p.Termination != DescentTermination.HitSaddle || depth > saddleCount) return [];
            return Terminals(plus[p.HitSaddle], depth + 1).Concat(Terminals(minus[p.HitSaddle], depth + 1)).Distinct().ToList();
        }
        var choicePaths = new List<(int Saddle, bool Plus)>();
        for (var j = 0; j < saddleCount; j++)
        {
            if (plus[j].Termination == DescentTermination.HitSaddle) choicePaths.Add((j, true));
            if (minus[j].Termination == DescentTermination.HitSaddle) choicePaths.Add((j, false));
        }
        var options = new List<List<int>>();
        foreach (var (j, isPlus) in choicePaths) options.Add(Terminals(isPlus ? plus[j] : minus[j], 0));
        var startOptions = s is { } sFixed ? [sFixed] : Terminals(startPath!, 0);
        var endOptions = t is { } tFixed ? [tFixed] : Terminals(endPath!, 0);
        var endpointHit = new HashSet<int>();
        if (startPath?.Termination == DescentTermination.HitSaddle) { endpointHit.Add(startPath.HitSaddle); affected.Add((DescentSource.StartPoint, -1)); }
        if (endPath?.Termination == DescentTermination.HitSaddle) { endpointHit.Add(endPath.HitSaddle); affected.Add((DescentSource.EndPoint, -1)); }

        long combinations = startOptions.Count * (long)endOptions.Count;
        foreach (var o in options) combinations *= Math.Max(o.Count, 1);
        if (options.Any(o => o.Count == 0) || startOptions.Count == 0 || endOptions.Count == 0 || combinations > MaxStokesCombinations)
            return new([], null, s, t, missing, affected);

        var seen = new List<Dictionary<int, int>>();
        foreach (var assignment in Assignments(options.Append(startOptions).Append(endOptions).ToList()))
        {
            var local = new List<(int Saddle, int Tail, int Head)>(edges);
            var tails = new Dictionary<int, int>();
            var heads = new Dictionary<int, int>();
            for (var c = 0; c < choicePaths.Count; c++)
            {
                if (choicePaths[c].Plus) heads[choicePaths[c].Saddle] = assignment[c]; else tails[choicePaths[c].Saddle] = assignment[c];
            }
            for (var j = 0; j < saddleCount; j++)
            {
                if (!heads.ContainsKey(j) && !tails.ContainsKey(j)) continue;
                var tail = tails.TryGetValue(j, out var tv) ? tv : minus[j].Valley;
                var head = heads.TryGetValue(j, out var hv) ? hv : plus[j].Valley;
                local.Add((j, tail, head));
            }
            var chain = Chain(n, local, assignment[^2], assignment[^1]);
            if (chain is null) return new([], null, s, t, missing, affected);
            seen.Add(chain.ToDictionary(c => c.Saddle, c => c.Orientation));
        }
        var involved = seen.SelectMany(d => d.Keys).Distinct().OrderBy(k => k).ToList();
        var result = new List<(int, int, bool)>();
        foreach (var j in involved)
        {
            var orientations = seen.Select(d => d.TryGetValue(j, out var o) ? o : 0).Distinct().ToList();
            var unambiguous = orientations.Count == 1 && !endpointHit.Contains(j);
            result.Add((j, unambiguous ? orientations[0] : orientations.FirstOrDefault(o => o != 0, 1), unambiguous));
            if (orientations.Any(o => o != 0)) affected.Add((DescentSource.Saddle, j));
        }
        foreach (var j in endpointHit) if (!involved.Contains(j)) result.Add((j, 1, false));
        return new(result, null, s, t, missing, affected);
    }

    private static IEnumerable<int[]> Assignments(List<List<int>> options)
    {
        var index = new int[options.Count];
        while (true)
        {
            yield return index.Select((k, i) => options[i][k]).ToArray();
            var position = options.Count - 1;
            while (position >= 0 && ++index[position] == options[position].Count) { index[position] = 0; position--; }
            if (position < 0) yield break;
        }
    }

    private static bool IsSpanningTree(int n, List<(int Saddle, int Tail, int Head)> edges) => edges.Count == n - 1 && !HasCycle(n, edges);

    private static bool HasCycle(int n, List<(int Saddle, int Tail, int Head)> edges)
    {
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int v) => parent[v] == v ? v : parent[v] = Find(parent[v]);
        foreach (var (_, tail, head) in edges)
        {
            var a = Find(tail);
            var b = Find(head);
            if (a == b) return true;
            parent[a] = b;
        }
        return false;
    }

    /// <summary>A path in the valley graph from one vertex to another; each saddle edge is oriented +1 when traversed tail → head (along θ) and −1 otherwise.</summary>
    private static List<(int Saddle, int Orientation)>? Chain(int n, List<(int Saddle, int Tail, int Head)> edges, int from, int to)
    {
        if (from == to) return [];
        var previous = new (int Vertex, int Saddle, int Orientation)?[n];
        var visited = new bool[n];
        var queue = new Queue<int>();
        queue.Enqueue(from);
        visited[from] = true;
        while (queue.Count > 0)
        {
            var v = queue.Dequeue();
            foreach (var (saddle, tail, head) in edges)
            {
                if (tail == head) continue;
                int next, orientation;
                if (tail == v) { next = head; orientation = 1; }
                else if (head == v) { next = tail; orientation = -1; }
                else continue;
                if (visited[next]) continue;
                visited[next] = true;
                previous[next] = (v, saddle, orientation);
                if (next == to)
                {
                    var chain = new List<(int, int)>();
                    var w = to;
                    while (w != from) { var p = previous[w]!.Value; chain.Add((p.Saddle, p.Orientation)); w = p.Vertex; }
                    chain.Reverse();
                    return chain;
                }
                queue.Enqueue(next);
            }
        }
        return null;
    }

    // ---------------------------------------------------------------- local expansions

    /// <summary>Taylor coefficients of a complex polynomial about z (synthetic division).</summary>
    private static Complex[] Taylor(Complex[] coefficients, Complex z)
    {
        var c = (Complex[])coefficients.Clone();
        var n = c.Length - 1;
        for (var k = 0; k < n; k++)
            for (var j = n - 1; j >= k; j--)
                c[j] += z * c[j + 1];
        return c;
    }

    /// <summary>
    /// Laplace along the descent path through a simple saddle. With F − F₀ = F₂v²(1 + ε(v)), u = v(1 + ε)^{1/2} and v(u) its reversion, G(u) = g(z₀ + v(u))·v′(u)
    /// = Σ G_j u^j. On the path F − F₀ = −w² with u = σw, σ = e^{iθ}√(2/|F″|) (σ² = −2/F″, and the sign of σ is the selected direction), so
    /// ∫ g e^{x(F − F₀)} dz ~ Σ_k G_{2k} σ^{2k+1} Γ(k + 1/2) x^{−(k+1/2)} by Watson's lemma in τ = w².
    /// </summary>
    private static List<Complex> SaddleCoefficients(Complex[] taylor, Complex[] amplitude, Complex direction, double secondModulus, int terms)
    {
        var length = 2 * terms + 2;
        Complex T(int k) => k < taylor.Length ? taylor[k] : Complex.Zero;
        var eps = new Complex[length];
        for (var k = 1; k < length; k++) eps[k] = T(k + 2) / T(2);
        var root = ComplexSeries.BinomialPower(eps, 0.5, length);
        var u = new Complex[length];
        for (var k = 1; k < length; k++) u[k] = root[k - 1];
        var v = ComplexSeries.Reversion(u, length);
        var g = ComplexSeries.Multiply(ComplexSeries.Compose(amplitude, v, length), ComplexSeries.Derivative(v, length), length);
        var sigma = direction * Math.Sqrt(2 / secondModulus);
        var result = new List<Complex>();
        var gamma = Math.Sqrt(Math.PI);
        for (var k = 0; k < terms; k++)
        {
            result.Add(g[2 * k] * Complex.Pow(sigma, 2 * k + 1) * gamma);
            gamma *= k + 0.5;
        }
        return result;
    }

    /// <summary>
    /// Watson's lemma along the descent path leaving a contour end e: F(e + v) − F(e) = −τ, v(τ) by reversion, G(τ) = g(e + v(τ))·v′(τ) = Σ G_k τ^k, and
    /// ∫_0^∞ G(τ) e^{−xτ} dτ ~ Σ_k G_k k! x^{−(k+1)}. The leading coefficient is −g(e)/F′(e).
    /// </summary>
    private static List<Complex> EndpointCoefficients(Complex[] taylor, Complex[] amplitude, int terms)
    {
        var length = terms + 2;
        var tau = new Complex[length];
        for (var k = 1; k < length; k++) tau[k] = k < taylor.Length ? -taylor[k] : Complex.Zero;
        var v = ComplexSeries.Reversion(tau, length);
        var g = ComplexSeries.Multiply(ComplexSeries.Compose(amplitude, v, length), ComplexSeries.Derivative(v, length), length);
        var result = new List<Complex>();
        var factorial = 1.0;
        for (var k = 0; k < terms; k++)
        {
            result.Add(g[k] * factorial);
            factorial *= k + 1;
        }
        return result;
    }

    /// <summary>
    /// The exact leading term for an unrotated problem with Q = 0: at a Gaussian-rational saddle with arg f″ a multiple of π/4 it is
    /// g(z₀)·(4/|f″|²)^{1/4}·√π·e^{iθ}·x^{−1/2}; at a Gaussian-rational contour end it is ∓g(e)/f′(e)·x^{−1}. The exponent f(z₀) is exact in both cases.
    /// </summary>
    private static SaddleContribution WithExactLeading(SaddleContribution c, RPoly f, RPoly p, IReadOnlyList<SaddleData> saddles, SaddlePointProblem problem, RemainderStatus status)
    {
        ComplexRational point;
        if (c.Kind == CriticalPointKind.Saddle)
        {
            if (saddles[c.SaddleIndex].ExactPoint is not { } z0 || c.Orientation == 0) return c;
            point = z0;
            var second = ComplexRational.Evaluate(f.Derivative().Derivative(), point);
            if (ArgumentOverPi(second) is not { } alpha) return c;
            var theta = (Rational.One - alpha) / new Rational(2, 1) + (c.Orientation == -1 ? Rational.One : Rational.Zero);
            var modulus = AConst.Of(new Rational(4, 1) / second.NormSquared).Power(new Rational(1, 4));
            if (modulus is null) return c;
            var lead = Gaussian(ComplexRational.Evaluate(p, point) / ComplexRational.Evaluate(problem.Denominator, point)).Multiply(modulus).Multiply(AConst.SqrtPi).Multiply(AConst.Phase(theta));
            var expansion = AsymptoticExpansion.Create([(new AScale(new Rational(-1, 2), 0), lead)], new AScale(new Rational(-3, 2), 0), status, Direction, "saddle point along the steepest-descent path");
            return c with { ExactExponent = ComplexRational.Evaluate(f, point), ExactLeading = expansion };
        }
        var end = c.Kind == CriticalPointKind.StartPoint ? problem.Start : problem.End;
        if (end is not ContourEnd.AtPoint at) return c;
        point = at.Point;
        var slope = ComplexRational.Evaluate(f.Derivative(), point);
        var value = ComplexRational.Evaluate(p, point) / ComplexRational.Evaluate(problem.Denominator, point) / slope;
        var leadEnd = Gaussian(c.Kind == CriticalPointKind.StartPoint ? ComplexRational.Zero - value : value);
        var endExpansion = AsymptoticExpansion.Create([(new AScale(-Rational.One, 0), leadEnd)], new AScale(new Rational(-2, 1), 0), status, Direction, "contour end along its steepest-descent path");
        return c with { ExactExponent = ComplexRational.Evaluate(f, point), ExactLeading = endExpansion };
    }

    private static AConst Gaussian(ComplexRational z) => AConst.Of(z.Re).Add(AConst.I.Scale(z.Im));

    /// <summary>arg z / π when it is a multiple of 1/4 (z on an axis or a diagonal), otherwise null.</summary>
    private static Rational? ArgumentOverPi(ComplexRational z)
    {
        var re = z.Re;
        var im = z.Im;
        if (im == Rational.Zero) return re > Rational.Zero ? Rational.Zero : re < Rational.Zero ? Rational.One : null;
        if (re == Rational.Zero) return im > Rational.Zero ? new Rational(1, 2) : new Rational(-1, 2);
        if (re != im && re != -im) return null;
        if (re > Rational.Zero) return im > Rational.Zero ? new Rational(1, 4) : new Rational(-1, 4);
        return im > Rational.Zero ? new Rational(3, 4) : new Rational(-3, 4);
    }
}

/// <summary>Truncated power series with complex double coefficients (index = power), the floating-point counterpart of <see cref="PowerSeriesToolkit"/>.</summary>
internal static class ComplexSeries
{
    internal static Complex[] Multiply(Complex[] a, Complex[] b, int length)
    {
        var r = new Complex[length];
        for (var i = 0; i < a.Length && i < length; i++)
            for (var j = 0; j < b.Length && i + j < length; j++)
                r[i + j] += a[i] * b[j];
        return r;
    }

    internal static Complex[] Derivative(Complex[] a, int length)
    {
        var d = new Complex[length];
        for (var i = 0; i < length; i++) d[i] = i + 1 < a.Length ? a[i + 1] * (i + 1) : Complex.Zero;
        return d;
    }

    /// <summary>(1 + ε)^q for ε(0) = 0.</summary>
    internal static Complex[] BinomialPower(Complex[] eps, double q, int length)
    {
        var result = new Complex[length];
        var power = new Complex[length];
        power[0] = Complex.One;
        var coefficient = 1.0;
        for (var k = 0; k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += coefficient * power[i];
            coefficient = coefficient * (q - k) / (k + 1);
            power = Multiply(power, eps, length);
        }
        return result;
    }

    /// <summary>(1 + ε)^q for ε(0) = 0 and a complex exponent q.</summary>
    internal static Complex[] BinomialPower(Complex[] eps, Complex q, int length)
    {
        var result = new Complex[length];
        var power = new Complex[length];
        power[0] = Complex.One;
        var coefficient = Complex.One;
        for (var k = 0; k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += coefficient * power[i];
            coefficient = coefficient * (q - k) / (k + 1);
            power = Multiply(power, eps, length);
        }
        return result;
    }

    /// <summary>exp(ε) for ε(0) = 0.</summary>
    internal static Complex[] Exp(Complex[] eps, int length)
    {
        var result = new Complex[length];
        var power = new Complex[length];
        power[0] = Complex.One;
        var factorial = 1.0;
        for (var k = 0; k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += power[i] / factorial;
            factorial *= k + 1;
            power = Multiply(power, eps, length);
        }
        return result;
    }

    /// <summary>f(g(u)) with g(0) = 0.</summary>
    internal static Complex[] Compose(Complex[] f, Complex[] g, int length)
    {
        var result = new Complex[length];
        var power = new Complex[length];
        power[0] = Complex.One;
        for (var k = 0; k < f.Length && k < length; k++)
        {
            for (var i = 0; i < length; i++) result[i] += f[k] * power[i];
            power = Multiply(power, g, length);
        }
        return result;
    }

    /// <summary>Series reversion of y = a₁x + a₂x² + … (a₀ = 0, a₁ ≠ 0).</summary>
    internal static Complex[] Reversion(Complex[] a, int length)
    {
        var b = new Complex[length];
        if (length > 1) b[1] = 1 / a[1];
        for (var n = 2; n < length; n++)
        {
            var composed = Compose(a, b, n + 1);
            b[n] = -composed[n] / a[1];
        }
        return b;
    }
}

/// <summary>
/// Replays a deformation certificate against the problem using only the exact valley geometry and pointwise evaluation of F: valley centres and end membership
/// are recomputed exactly; every recorded path must keep Im F at its starting value, decrease Re F monotonically, start at its source, and end where it says
/// (a certified valley point, or within the hit radius of the saddle it names); the chain's boundary must equal the contour's; and every listed singularity's
/// winding number is recomputed by integrating d arg(z − p) along the rebuilt loop (<see cref="SaddleWindingVerifier"/>). It shares no code with the tracer,
/// the graph search or the producer's ray-crossing winding count.
/// </summary>
internal static class DeformationCertificateVerifier
{
    internal static VerificationResult Verify(SaddlePointProblem problem, DeformationCertificate cert)
    {
        var g = PhaseGeometry.Create(problem.Phase, problem.RotationOverPi);
        if (cert.Degree != g.Degree || cert.ValleyCentresOverPi.Count != g.Degree) return Bad("The valley count does not match the phase degree.");
        for (var m = 0; m < g.Degree; m++)
            if (cert.ValleyCentresOverPi[m] != g.ValleyCentresOverPi[m]) return Bad("A valley centre does not match the rotated leading coefficient.");
        if (!CheckEnd(g, problem.Start, cert.StartValley, cert.Missing, out var startReason)) return Bad(startReason);
        if (!CheckEnd(g, problem.End, cert.EndValley, cert.Missing, out var endReason)) return Bad(endReason);

        var lengthScale = 1 + cert.Saddles.Select(s => Complex.Abs(s.Point)).DefaultIfEmpty(0).Max();
        var valueScale = 1 + cert.Saddles.Select(s => Complex.Abs(s.Value)).DefaultIfEmpty(0).Max();
        if (cert.RootfindingComplete && cert.Saddles.Count != g.Degree - 1) return Bad("The saddle count is not deg f − 1.");
        foreach (var s in cert.Saddles)
            if (Complex.Abs(g.FPrime(s.Point)) > 1e-8 * valueScale * (1 + Math.Pow(Complex.Abs(s.Point), g.Degree))) return Bad($"Saddle {s.Index} is not a root of F′.");

        var second = Enumerable.Range(1, g.Degree - 1).Select(k => g.Derivative[k] * k).ToArray();
        foreach (var p in cert.Paths)
        {
            if (p.Samples.Count == 0) return Bad("A descent path has no samples.");
            if (p.Termination == DescentTermination.Failed) continue;
            var origin = p.Source == DescentSource.Saddle ? cert.Saddles[p.SaddleIndex].Point : p.Samples[0];
            if (p.Source == DescentSource.Saddle && Complex.Abs(p.Samples[0] - origin) > 1e-2 * lengthScale) return Bad("A descent path does not start at its saddle.");
            if (p.Source == DescentSource.Saddle)
            {
                // The branch label fixes the sign of the saddle's coefficient, so it must match the departure direction recomputed from F″ (θ = (π − arg F″)/2).
                var s = cert.Saddles[p.SaddleIndex];
                var theta = (Math.PI - PhaseGeometry.Horner(second, s.Point).Phase) / 2;
                var axis = Complex.FromPolarCoordinates(1, theta);
                if (Complex.Abs(Complex.FromPolarCoordinates(1, s.BaseDirection) - axis) > 1e-8) return Bad("A saddle's recorded descent direction does not match F″.");
                var departure = p.Samples[0] - s.Point;
                if (p.Branch is not (1 or -1) || (Complex.Conjugate(departure) * axis * p.Branch).Real < 0.9 * Complex.Abs(departure))
                    return Bad("A descent path's branch label does not match the direction it leaves the saddle.");
            }
            var f0 = p.Source == DescentSource.Saddle ? cert.Saddles[p.SaddleIndex].Value : g.F(origin);
            var previous = double.PositiveInfinity;
            foreach (var z in p.Samples)
            {
                var v = g.F(z);
                if (Math.Abs(v.Imaginary - f0.Imaginary) > 1e-8 * (valueScale + Complex.Abs(v))) return Bad("Im F drifts along a descent path.");
                if (v.Real > previous + 1e-12 * (valueScale + Complex.Abs(v))) return Bad("Re F increases along a descent path.");
                previous = v.Real;
            }
            if (p.Source == DescentSource.Saddle && !(previous < f0.Real)) return Bad("A descent path does not descend from its saddle.");
            var last = p.Samples[^1];
            if (p.Termination == DescentTermination.Valley)
            {
                if (!g.IsTerminal(last, out var valley) || valley != p.Valley) return Bad("A descent path's last point does not certify the valley it names.");
            }
            else if (Complex.Abs(last - cert.Saddles[p.HitSaddle].Point) > 1e-5 * lengthScale) return Bad("A Stokes path does not end at the saddle it names.");
        }

        if (cert.Chain is { } chain)
        {
            if (cert.StartVertex is not { } s || cert.EndVertex is not { } t) return Bad("A chain is recorded without its end vertices.");
            if (cert.StartValley is { } sv && sv != s) return Bad("The chain does not start in the start valley.");
            if (cert.EndValley is { } ev && ev != t) return Bad("The chain does not end in the end valley.");
            foreach (var (source, vertex) in new[] { (DescentSource.StartPoint, cert.StartValley is null ? s : -1), (DescentSource.EndPoint, cert.EndValley is null ? t : -1) })
            {
                if (vertex < 0) continue;
                var path = cert.Paths.FirstOrDefault(p => p.Source == source);
                if (path is null || path.Termination != DescentTermination.Valley || path.Valley != vertex) return Bad("A finite contour end is not joined to the chain by its descent path.");
            }
            var boundary = new int[g.Degree];
            foreach (var (saddle, orientation) in chain)
            {
                var head = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.Saddle && p.SaddleIndex == saddle && p.Branch == 1);
                var tail = cert.Paths.FirstOrDefault(p => p.Source == DescentSource.Saddle && p.SaddleIndex == saddle && p.Branch == -1);
                if (head?.Termination != DescentTermination.Valley || tail?.Termination != DescentTermination.Valley) return Bad("A chain saddle has a half-path that does not reach a valley.");
                if (orientation is not (1 or -1)) return Bad("A chain orientation is not ±1.");
                boundary[head.Valley] += orientation;
                boundary[tail.Valley] -= orientation;
            }
            if (s != t) { boundary[t] -= 1; boundary[s] += 1; }
            if (boundary.Any(b => b != 0)) return Bad("The chain's boundary is not the contour's boundary.");
        }
        else if (cert.Complete) return Bad("A complete certificate must record its chain.");
        if (cert.Windings.Count > 0 || problem.Denominator.Degree >= 1 || problem.BranchFactors.Count > 0)
        {
            if (SaddleWindingVerifier.Check(problem, cert) is { } winding)
                return winding.StartsWith(SaddleWindingVerifier.MismatchCode, StringComparison.Ordinal) || winding.StartsWith(SaddleBranchCodes.CutCrossesContour, StringComparison.Ordinal)
                    ? Bad(winding) : new(VerificationVerdict.VerificationResourceLimited, winding);
            if (cert.Windings.Count > 0)
                return new(VerificationVerdict.Valid, "The valleys, descent paths, chain boundary and every winding number replay against the phase.");
        }
        return new(VerificationVerdict.Valid, "The valleys, descent paths and chain boundary replay against the phase.");
    }

    private static bool CheckEnd(PhaseGeometry g, ContourEnd end, int? recorded, IReadOnlyList<string> missing, out string reason)
    {
        reason = "";
        if (end is not ContourEnd.AtInfinity ray)
        {
            if (recorded is not null) { reason = "A finite end is recorded as a valley."; return false; }
            return true;
        }
        var c = g.Classify(ray.AngleOverPi);
        if (c is null || recorded != c.Value.Valley) { reason = "An infinite end is not in the valley the certificate records."; return false; }
        if (c.Value.OnBoundary && !missing.Any(m => m.StartsWith("contour-end-on-a-valley-boundary", StringComparison.Ordinal)))
        {
            reason = "An end on a valley boundary is recorded as certified.";
            return false;
        }
        return true;
    }

    private static VerificationResult Bad(string reason) => new(VerificationVerdict.Invalid, reason);
}
