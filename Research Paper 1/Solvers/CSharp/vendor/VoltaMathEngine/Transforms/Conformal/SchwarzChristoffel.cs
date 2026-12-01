using System.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>
/// The finite prevertices x₁ &lt; … &lt; x_m of a Schwarz-Christoffel map, held by their consecutive gaps rather than by their positions. On a long thin
/// polygon the prevertices crowd together exponentially (a 30:1 rectangle has x₃ − x₂ ≈ 3.7e-40), so their positions are not distinct doubles, but every
/// difference x_j − x_k is a sum of positive gaps and keeps full relative precision. Every quantity the map needs is formed from these differences, which is
/// the remedy for crowding in Banjai, "Revisiting the crowding phenomenon in Schwarz-Christoffel mapping". The positions are also kept as an unevaluated
/// pair hi + lo, used only to locate a point given in absolute coordinates.
/// </summary>
internal sealed class ScPrevertexLine
{
    private readonly double[,] _difference;

    private ScPrevertexLine(double first, double[] gaps)
    {
        Gaps = gaps;
        Count = gaps.Length + 1;
        _difference = new double[Count, Count];
        for (var k = 0; k < Count; k++)
        {
            var sum = 0.0;
            for (var j = k + 1; j < Count; j++)
            {
                sum += gaps[j - 1];
                _difference[j, k] = sum;
                _difference[k, j] = -sum;
            }
        }
        Hi = new double[Count];
        Lo = new double[Count];
        Hi[0] = first;
        for (var k = 1; k < Count; k++)
        {
            // Two-sum of (hi, lo) + gap, renormalised, so the pair carries about 32 digits of each position.
            var s = Hi[k - 1] + gaps[k - 1];
            var bb = s - Hi[k - 1];
            var error = (Hi[k - 1] - (s - bb)) + (gaps[k - 1] - bb);
            var lo = Lo[k - 1] + error;
            Hi[k] = s + lo;
            Lo[k] = lo - (Hi[k] - s);
        }
        Nearest = new double[Count];
        for (var k = 0; k < Count; k++)
            Nearest[k] = Math.Min(k > 0 ? gaps[k - 1] : double.PositiveInfinity, k + 1 < Count ? gaps[k] : double.PositiveInfinity);
    }

    /// <summary>The line with x₁ = <paramref name="first"/> and the given positive gaps.</summary>
    internal static ScPrevertexLine FromGaps(double first, double[] gaps) => new(first, gaps);

    /// <summary>
    /// The line through increasing positions that are exact doubles. The positions are kept as given (lo = 0) and each difference is the correctly rounded
    /// x_j − x_k, so the gaps are only as accurate as the differences of those doubles.
    /// </summary>
    internal static ScPrevertexLine FromAbsolute(double[] x)
    {
        var gaps = new double[x.Length - 1];
        for (var k = 0; k + 1 < x.Length; k++) gaps[k] = x[k + 1] - x[k];
        var line = new ScPrevertexLine(x[0], gaps);
        for (var k = 0; k < x.Length; k++)
        {
            line.Hi[k] = x[k];
            line.Lo[k] = 0;
            for (var j = 0; j < x.Length; j++) line._difference[j, k] = x[j] - x[k];
        }
        return line;
    }

    internal int Count { get; }

    /// <summary>x_{k+1} − x_k.</summary>
    internal double[] Gaps { get; }

    /// <summary>The leading part of each position.</summary>
    internal double[] Hi { get; }

    /// <summary>The trailing part of each position, so that x_k = Hi[k] + Lo[k] to about 32 digits.</summary>
    internal double[] Lo { get; }

    /// <summary>The distance from each prevertex to its nearest neighbour.</summary>
    internal double[] Nearest { get; }

    /// <summary>x_j − x_k to full relative precision.</summary>
    internal double Difference(int j, int k) => _difference[j, k];

    /// <summary>z − x_k for a point z given in absolute coordinates.</summary>
    internal Complex From(int k, Complex z) => new((z.Real - Hi[k]) - Lo[k], z.Imaginary + 0.0);

    /// <summary>The prevertex nearest to the absolute point z, with z − x_k.</summary>
    internal (int Anchor, Complex Offset) NearestAnchor(Complex z)
    {
        var best = 0;
        var offset = From(0, z);
        for (var k = 1; k < Count; k++)
        {
            var d = From(k, z);
            if (d.Magnitude < offset.Magnitude) { best = k; offset = d; }
        }
        return (best, offset);
    }

    /// <summary>Re-expresses the point x_k + offset relative to whichever prevertex is now nearest.</summary>
    internal (int Anchor, Complex Offset) Reanchor(int k, Complex offset)
    {
        var best = k;
        var bestOffset = offset;
        for (var j = 0; j < Count; j++)
        {
            if (j == k) continue;
            var d = offset - _difference[j, k];
            if (d.Magnitude < bestOffset.Magnitude) { best = j; bestOffset = d; }
        }
        return (best, bestOffset);
    }

    /// <summary>The absolute point x_k + offset, rounded to doubles.</summary>
    internal Complex Absolute(int k, Complex offset) => new(Hi[k] + (Lo[k] + offset.Real), offset.Imaginary);
}

/// <summary>
/// The Schwarz-Christoffel map f(z) = w₁ + C ∫ from x₁ to z of Π (ζ − x_j)^(α_j − 1) dζ from the upper half-plane onto a bounded simple polygon, where
/// α_j π are the interior angles. The last vertex has its prevertex at infinity, x₁ = −1 and x₂ = 1 fix the Möbius freedom, and x₃ … x_{n−1} are the
/// n − 3 unknowns found by the parameter solve. A point of the half-plane can be given relative to a prevertex, as x_k + offset, which reaches the parts
/// of a crowded polygon whose preimages are closer to a prevertex than a double near it can resolve. Every figure here is floating point, so the map is
/// labelled numerical.
/// </summary>
internal sealed class SchwarzChristoffelMap
{
    private readonly ScPrevertexLine _line;
    private readonly double[] _epsilon;
    private readonly Complex _constant;
    private readonly int _nodes;

    internal SchwarzChristoffelMap(IReadOnlyList<Complex> vertices, double[] alpha, ScPrevertexLine line, Complex constant, int nodes)
    {
        Vertices = vertices;
        Alpha = alpha;
        _line = line;
        _epsilon = alpha.Select(static a => a - 1).ToArray();
        _constant = constant;
        _nodes = nodes;
    }

    /// <summary>The polygon corners, counterclockwise, with the last corner at the prevertex at infinity.</summary>
    internal IReadOnlyList<Complex> Vertices { get; }

    /// <summary>The interior angles divided by π.</summary>
    internal double[] Alpha { get; }

    /// <summary>The finite prevertices x₁ &lt; … &lt; x_{n−1} on the real axis, each rounded to a double; the last corner's prevertex is at infinity.</summary>
    internal IReadOnlyList<double> Prevertices => _line.Hi;

    /// <summary>The gaps x_{k+1} − x_k to full relative precision, which still separate prevertices whose rounded positions coincide.</summary>
    internal IReadOnlyList<double> Gaps => _line.Gaps;

    internal ScPrevertexLine Line => _line;

    internal Complex Constant => _constant;

    /// <summary>The largest relative error in a gap recomputed from the positions rounded to doubles.</summary>
    internal double RoundedGapError() => SchwarzChristoffel.RoundedGapError(_line);

    /// <summary>True when the prevertex positions are exact doubles, so the rounded prevertices are the map's own.</summary>
    internal bool PositionsExact => RoundedGapError() == 0 && _line.Lo.All(static lo => lo == 0);

    /// <summary>Π (ζ − x_j)^(α_j − 1) at ζ = x_k + offset, with every difference formed from the gaps.</summary>
    private Complex Integrand(int k, Complex offset)
    {
        var sum = _epsilon[k] * Complex.Log(offset);
        for (var j = 0; j < _line.Count; j++) if (j != k) sum += _epsilon[j] * Complex.Log(_line.Difference(k, j) + offset);
        return Complex.Exp(sum);
    }

    /// <summary>The derivative f′(z) = C Π (z − x_j)^(α_j − 1) at z = x_k + offset.</summary>
    internal Complex Derivative(int k, Complex offset) => _constant * Integrand(k, offset);

    /// <summary>The derivative at a point given in absolute coordinates.</summary>
    internal Complex Derivative(Complex z)
    {
        var (k, d) = _line.NearestAnchor(z);
        return Derivative(k, d);
    }

    /// <summary>The map at a point of the closed upper half-plane given in absolute coordinates.</summary>
    internal Complex Evaluate(Complex z)
    {
        var (k, d) = _line.NearestAnchor(z);
        return Evaluate(k, d);
    }

    /// <summary>
    /// The map at x_k + offset. The integral runs in a straight line from x_k, which should be the nearest prevertex: Gauss-Jacobi takes the singular first
    /// piece out to half the distance to x_k's neighbour, and panels doubling in length take the rest, so the cost grows with the logarithm of the crowding.
    /// </summary>
    internal Complex Evaluate(int k, Complex offset)
    {
        var d = new Complex(offset.Real, offset.Imaginary + 0.0);
        if (d == Complex.Zero) return Vertices[k];
        var logD = Complex.Log(d);
        var epsilon = _epsilon[k];
        Complex Smooth(double t)
        {
            var rest = epsilon * logD;
            for (var j = 0; j < _line.Count; j++) if (j != k) rest += _epsilon[j] * Complex.Log(_line.Difference(k, j) + t * d);
            return Complex.Exp(rest) * d;
        }
        var first = Math.Min(1.0, _line.Nearest[k] / (2 * d.Magnitude));
        var integral = ScQuadrature.Graded(Smooth, epsilon, first, 1, _nodes, new ScPanelBudget());
        return Vertices[k] + _constant * integral;
    }

    /// <summary>The preimage of a point inside the polygon in absolute coordinates, rounded to doubles, with the miss of that rounded point. Null when it did not converge.</summary>
    internal Complex? Inverse(Complex w, out double residual)
    {
        var found = InverseAnchored(w);
        residual = found?.RoundTrip ?? double.NaN;
        return found?.Absolute;
    }

    /// <summary>
    /// The preimage of a point inside the polygon, found relative to the nearest prevertex. It starts just inside a corner that the target can see, follows
    /// the straight segment to the target by a predictor-corrector march (the tangent from 1/f′, then Newton steps), and finishes with Newton's method.
    /// Null when no corner gives a converging path.
    /// </summary>
    internal ScPreimage? InverseAnchored(Complex w)
    {
        var diameter = Diameter();
        var candidates = Enumerable.Range(0, _line.Count).OrderBy(k => (Vertices[k] - w).Magnitude).ThenBy(k => k);
        foreach (var k in candidates)
        {
            var start = new Complex(0, 1e-3 * Math.Min(_line.Nearest[k], 1.0));
            var w0 = Evaluate(k, start);
            if (!Sees(w0, w)) continue;
            var path = March(k, start, w0, w, diameter);
            if (path is null) continue;
            var (anchor, offset, error) = path.Value;
            var absolute = _line.Absolute(anchor, offset);
            var roundTrip = (Evaluate(absolute) - w).Magnitude / diameter;
            return new ScPreimage(anchor, offset, absolute, error / diameter, roundTrip);
        }
        return null;
    }

    private (int Anchor, Complex Offset, double Error)? March(int k, Complex offset, Complex w0, Complex w, double diameter)
    {
        var s = 0.0;
        var ds = 0.125;
        var direction = w - w0;
        while (s < 1)
        {
            var step = Math.Min(ds, 1 - s);
            var target = s + step >= 1 ? w : w0 + (s + step) * direction;
            var predicted = offset + step * direction / Derivative(k, offset);
            var final = s + step >= 1;
            var corrected = Correct(k, predicted, target, diameter, final ? 1e-13 : 1e-7 * Math.Max(step * direction.Magnitude, 1e-300) / diameter, final);
            if (corrected is null)
            {
                ds = step / 2;
                if (ds < 1e-7) return null;
                continue;
            }
            (k, offset) = (corrected.Value.Anchor, corrected.Value.Offset);
            s += step;
            if (final) return (corrected.Value.Anchor, corrected.Value.Offset, corrected.Value.Error);
            if (corrected.Value.Iterations <= 3) ds = Math.Min(2 * step, 0.5);
        }
        return null;
    }

    private (int Anchor, Complex Offset, double Error, int Iterations)? Correct(int k, Complex offset, Complex target, double diameter, double relative, bool final)
    {
        if (offset.Imaginary <= 0) return null;
        (k, offset) = _line.Reanchor(k, offset);
        var value = Evaluate(k, offset);
        for (var iteration = 0; iteration < 60; iteration++)
        {
            var error = (value - target).Magnitude;
            if (error <= relative * diameter) return (k, offset, error, iteration);
            var newton = (value - target) / Derivative(k, offset);
            var scale = 1.0;
            var moved = false;
            for (var halving = 0; halving < 40; halving++)
            {
                var trial = offset - scale * newton;
                if (trial.Imaginary > 0)
                {
                    var (tk, toff) = _line.Reanchor(k, trial);
                    var tv = Evaluate(tk, toff);
                    if ((tv - target).Magnitude < error) { k = tk; offset = toff; value = tv; moved = true; break; }
                }
                scale /= 2;
            }
            if (!moved) return final && error <= 1e-9 * diameter ? (k, offset, error, iteration) : null;
            if (!final && iteration >= 8) return null;
        }
        var last = (value - target).Magnitude;
        return final && last <= 1e-9 * diameter ? (k, offset, last, 60) : null;
    }

    /// <summary>True when the segment from a to b crosses or touches no side of the polygon.</summary>
    private bool Sees(Complex a, Complex b)
    {
        var n = Vertices.Count;
        for (var i = 0; i < n; i++)
            if (SegmentsMeet(a, b, Vertices[i], Vertices[(i + 1) % n])) return false;
        return true;
    }

    private static bool SegmentsMeet(Complex p1, Complex p2, Complex q1, Complex q2)
    {
        static double Cross(Complex o, Complex a, Complex b) => (a.Real - o.Real) * (b.Imaginary - o.Imaginary) - (a.Imaginary - o.Imaginary) * (b.Real - o.Real);
        var d1 = Cross(q1, q2, p1);
        var d2 = Cross(q1, q2, p2);
        var d3 = Cross(p1, p2, q1);
        var d4 = Cross(p1, p2, q2);
        return ((d1 >= 0 && d2 <= 0) || (d1 <= 0 && d2 >= 0)) && ((d3 >= 0 && d4 <= 0) || (d3 <= 0 && d4 >= 0));
    }

    internal double Diameter()
    {
        var d = 0.0;
        for (var i = 0; i < Vertices.Count; i++)
            for (var j = i + 1; j < Vertices.Count; j++) d = Math.Max(d, Complex.Abs(Vertices[i] - Vertices[j]));
        return d;
    }
}

/// <summary>
/// A preimage found by the inverse map: x_Anchor + Offset to full relative precision, the same point rounded to absolute doubles, the miss of the anchored
/// point and the miss of the rounded point, both relative to the polygon's diameter.
/// </summary>
internal sealed record ScPreimage(int Anchor, Complex Offset, Complex Absolute, double Residual, double RoundTrip);

/// <summary>What the Schwarz-Christoffel parameter solve found.</summary>
internal sealed record SchwarzChristoffelResult(
    SchwarzChristoffelMap? Map,
    string? Refusal,
    string Message,
    ApproximationStatus Status,
    double SideResidual,
    double VertexResidual,
    double QuadratureDifference,
    int Iterations)
{
    internal bool IsRefused => Refusal is not null;
    internal static SchwarzChristoffelResult Refuse(string code, string message) => new(null, code, message, ApproximationStatus.Unverified, double.NaN, double.NaN, double.NaN, 0);
}

/// <summary>The closed-form modulus of a rectangle, with the prevertex it implies in the half-plane normalisation the solver uses.</summary>
internal sealed record RectangleModulus(
    double Aspect,
    double Modulus,
    double ComplementaryParameter,
    double K,
    double KPrime,
    double PrevertexGap,
    double Residual,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    internal bool IsRefused => Refusal is not null;
    internal static RectangleModulus Refuse(double aspect, string code, string message)
        => new(aspect, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, ApproximationStatus.Unverified, code, message);
}

/// <summary>
/// The rectangle with prevertices -1/k, -1, 1, 1/k is the image of the upper half-plane under the elliptic integral of the first kind, with sides 2K(m)
/// and K(1 - m) where m = k^2. A rectangle of width/height ratio A therefore has 2K(m)/K(1 - m) = A, which is solved here for m with the complete
/// elliptic integral, so long thin rectangles that the numerical parameter solve cannot separate still get their modulus and prevertex.
/// </summary>
internal static class RectangleClosedForm
{
    private const double MaximumLogRatio = 700;

    /// <summary>The modulus for a rectangle of width/height ratio <paramref name="aspect"/>, and the gap x3 - 1 in the normalisation -1, 1, x3, infinity.</summary>
    internal static RectangleModulus Solve(double aspect)
    {
        if (!double.IsFinite(aspect) || aspect <= 0)
            return RectangleModulus.Refuse(aspect, "invalid:aspect", "The width/height ratio must be a positive finite number.");
        // t = ln(m / (1 - m)); 2K(m)/K(1 - m) increases with t. m and 1 - m are both formed from t so neither loses digits to cancellation.
        double Ratio(double t) { var (m, mc) = Parameters(t); return 2 * K(mc) / K(m); }
        var lo = -MaximumLogRatio;
        var hi = MaximumLogRatio;
        if (aspect < Ratio(lo) || aspect > Ratio(hi))
            return RectangleModulus.Refuse(aspect, "resource-limited:modulus-underflow",
                $"A ratio of {aspect:G6} needs a modulus or complementary parameter below about e^-{MaximumLogRatio:G3}, which a double cannot hold.");
        for (var i = 0; i < 400 && hi - lo > 4 * double.Epsilon; i++)
        {
            var mid = 0.5 * (lo + hi);
            if (mid <= lo || mid >= hi) break;
            if (Ratio(mid) < aspect) lo = mid; else hi = mid;
        }
        var t = 0.5 * (lo + hi);
        var (mFinal, mcFinal) = Parameters(t);
        var k = K(mcFinal);
        var kPrime = K(mFinal);
        var modulus = Math.Sqrt(mFinal);
        var onePlusK = 1 + modulus;
        var p = onePlusK * onePlusK;
        // x3 = (r + 1)/(r - 1) with r = ((1 + k)/(1 - k))^2 and 1 - k = (1 - m)/(1 + k), so x3 - 1 = 2 (1 - m)^2 / ((1 + k)^4 - (1 - m)^2) without cancellation.
        var gap = 2 * mcFinal * mcFinal / (p * p - mcFinal * mcFinal);
        var residual = Math.Abs(2 * k / kPrime - aspect) / aspect;
        var status = ApproximationStatus.Numerical;
        return new(aspect, modulus, mcFinal, k, kPrime, gap, residual, status, null,
            $"Rectangle {aspect:G10}:1 has k = {modulus:R}, 1 - k^2 = {mcFinal:R}, K = {k:R}, K' = {kPrime:R}; prevertices -1, 1, 1 + {gap:R}, infinity. "
            + $"Relative residual of 2K/K' = {residual:G3}. {ApproximationStatuses.StatusLine(status)}");
    }

    private static (double M, double Mc) Parameters(double t)
        => t >= 0 ? (1 / (1 + Math.Exp(-t)), Math.Exp(-t) / (1 + Math.Exp(-t))) : (Math.Exp(t) / (1 + Math.Exp(t)), 1 / (1 + Math.Exp(t)));

    /// <summary>K at parameter 1 - mc, given mc, as R_F(0, mc, 1) so the complementary parameter keeps its digits.</summary>
    private static double K(double mc) => SpecialFunctions.Named.CarlsonIntegrals.Rf(0, mc, 1).Real;
}

/// <summary>The Schwarz-Christoffel parameter problem and its quadrature.</summary>
internal static class SchwarzChristoffel
{
    internal const int MaximumCorners = 40;
    private const double AcceptResidual = 1e-10;
    private const double AcceptQuadrature = 1e-9;

    /// <summary>
    /// The largest |ln(gap)| the solve allows. A gap of e^-700 is close to the smallest normal double, and the products of differences in the integrand
    /// would overflow soon after, so a polygon that needs a smaller or larger gap (a rectangle longer than about 220:1) is refused rather than approximated.
    /// </summary>
    internal const double MaximumLogGap = 700;

    internal const string GapRangeCode = "resource-limited:prevertex-gap-range";

    /// <summary>The largest relative change in a gap that rounding the prevertex positions to doubles may cause for the map to be built on the rounded positions.</summary>
    internal const double SnapGapError = 5e-11;

    /// <summary>The largest relative error in a gap recomputed from the positions rounded to doubles; zero when the positions are exact doubles.</summary>
    internal static double RoundedGapError(ScPrevertexLine line)
    {
        var worst = 0.0;
        for (var k = 0; k + 1 < line.Count; k++)
            worst = Math.Max(worst, Math.Abs((line.Hi[k + 1] - line.Hi[k]) - line.Gaps[k]) / line.Gaps[k]);
        return worst;
    }

    /// <summary>Solves for the prevertices of the polygon with the given corners, in order, and builds the map.</summary>
    internal static SchwarzChristoffelResult Solve(IReadOnlyList<Complex> corners)
    {
        try { return SolveCore(corners); }
        catch (ConformalRefusal refused) { return SchwarzChristoffelResult.Refuse(refused.Code, refused.Detail); }
    }

    private static SchwarzChristoffelResult SolveCore(IReadOnlyList<Complex> corners)
    {
        var n = corners.Count;
        if (n < 3) return SchwarzChristoffelResult.Refuse("invalid:polygon", "A polygon needs at least three corners.");
        if (n > MaximumCorners) return SchwarzChristoffelResult.Refuse("resource-limited:polygon-too-large", $"At most {MaximumCorners} corners are supported.");
        if (corners.Any(c => !double.IsFinite(c.Real) || !double.IsFinite(c.Imaginary))) return SchwarzChristoffelResult.Refuse("unsupported:vertex-at-infinity", "Every corner must be finite; a polygon with a corner at infinity is not supported.");

        var vertices = corners.ToArray();
        var angles = Angles(vertices, out var total, out var refusal);
        if (refusal is not null) return SchwarzChristoffelResult.Refuse(refusal.Value.Code, refusal.Value.Message);
        if (total < 0) { Array.Reverse(vertices); angles = Angles(vertices, out total, out refusal); if (refusal is not null) return SchwarzChristoffelResult.Refuse(refusal.Value.Code, refusal.Value.Message); }
        if (Math.Abs(total - 2 * Math.PI) > 1e-9 || Math.Abs(angles.Sum() - (n - 2)) > 1e-9)
            return SchwarzChristoffelResult.Refuse("invalid:angle-sum", $"The interior angles divided by pi add up to {angles.Sum():G10}, not {n - 2}, so this is not the boundary of a simple polygon.");
        try { Contour.Polygon(vertices); }
        catch (ConformalRefusal refused) { return SchwarzChristoffelResult.Refuse(refused.Code, refused.Detail); }

        var unknowns = n - 3;
        var sides = new double[n];
        for (var k = 0; k < n; k++) sides[k] = Complex.Abs(vertices[(k + 1) % n] - vertices[k]);
        var targets = new double[unknowns];
        for (var k = 1; k <= unknowns; k++) targets[k - 1] = Math.Log(sides[k] / sides[0]);
        var rangeHit = false;
        var capHit = false;

        ScPrevertexLine Line(double[] logGaps)
        {
            var gaps = new double[n - 2];
            gaps[0] = 2;
            for (var k = 0; k < logGaps.Length; k++)
            {
                if (!(Math.Abs(logGaps[k]) <= MaximumLogGap)) { rangeHit = true; throw new NonFiniteValueException(0); }
                gaps[k + 1] = Math.Exp(logGaps[k]);
            }
            return ScPrevertexLine.FromGaps(-1, gaps);
        }

        // ln(J_k / J_0) for k = 1 … n − 3, the side-length ratios of the image of the half-plane under the map with these gaps.
        double[] Ratios(double[] logGaps, int nodes) => LineRatios(Line(logGaps), nodes);

        double[] LineRatios(ScPrevertexLine line, int nodes)
        {
            var j0 = ScQuadrature.Side(line, angles, 0, nodes);
            var r = new double[unknowns];
            for (var k = 1; k <= unknowns; k++)
            {
                r[k - 1] = Math.Log(ScQuadrature.Side(line, angles, k, nodes) / j0);
                if (!double.IsFinite(r[k - 1])) { rangeHit = true; throw new NonFiniteValueException(0); }
            }
            return r;
        }

        double[] Residual(double[] logGaps, double[] goal)
        {
            try
            {
                var r = Ratios(logGaps, ScQuadrature.DefaultNodes);
                for (var k = 0; k < r.Length; k++) r[k] -= goal[k];
                return r;
            }
            catch (ConformalRefusal refused) when (refused.Code == ScQuadrature.CapCode) { capHit = true; throw new NonFiniteValueException(0); }
        }

        double[]? NewtonTo(double[] from, double[] goal, int iterations)
        {
            NumericalOutcome<double[]> outcome;
            try { outcome = NonlinearSystems.Newton(u => Residual(u, goal), null, from, new NumericalTolerance(1e-13, 1e-13), new NumericalBudget(iterations, 40 * iterations * (unknowns + 1))); }
            catch (NonFiniteValueException) { return null; }
            if (outcome.Value is not { } near) return null;
            if (outcome.Converged) return near;
            try { return Residual(near, goal).Max(Math.Abs) <= AcceptResidual / 2 ? near : null; }
            catch (NonFiniteValueException) { return null; }
        }

        var start = InitialGaps(n);
        double[] solution = [];
        var steps = 0;
        if (unknowns > 0)
        {
            var found = NewtonTo(start, targets, 60);
            if (found is null)
            {
                // Continuation in the shape. With the angles fixed, a positive combination of two side-length vectors that both close up also closes up, so
                // the polygons (1 − s)·P₀ + s·P, from the image P₀ of the starting gaps to the target P, all exist, and the solve follows s from 0 to 1. This
                // is what reaches the very negative log gaps of an elongated polygon, which Newton's method from the equally spaced start does not.
                double[] startRatios;
                try { startRatios = Ratios(start, ScQuadrature.DefaultNodes); }
                catch (NonFiniteValueException) { startRatios = []; }
                catch (ConformalRefusal refused) when (refused.Code == ScQuadrature.CapCode) { capHit = true; startRatios = []; }
                if (startRatios.Length == unknowns) found = Continue(start, startRatios, targets, sides, NewtonTo, ref steps);
            }
            if (found is null)
            {
                if (capHit) return SchwarzChristoffelResult.Refuse(ScQuadrature.CapCode, "A side integral hit the adaptive quadrature panel limit during the prevertex search, so the side lengths could not be resolved. No map was produced.");
                if (rangeHit) return SchwarzChristoffelResult.Refuse(GapRangeCode, $"The prevertex search needed a gap between neighbouring prevertices outside e^-{MaximumLogGap:G3} to e^{MaximumLogGap:G3}, which a double cannot hold. This happens for a polygon whose arms are longer than about 220 times their width. No map was produced.");
                return SchwarzChristoffelResult.Refuse("failed:no-convergence", "The Newton solve for the prevertices did not converge, from the equally spaced start or along the continuation in the polygon's shape. No map was produced.");
            }
            solution = found;
        }

        ScPrevertexLine line;
        double[] coarse, fine;
        double side;
        try
        {
            line = Line(solution);
            coarse = LineRatios(line, ScQuadrature.DefaultNodes);
            side = coarse.Length == 0 ? 0 : coarse.Zip(targets, (a, b) => Math.Abs(a - b)).Max();
            // When rounding every position to a double moves no gap by more than SnapGapError, which is below what the solve resolves, the map is built on
            // the rounded positions so that the prevertices it reports are exactly the ones it uses. A crowded polygon keeps its gaps.
            if (line.Count > 1 && RoundedGapError(line) <= SnapGapError)
            {
                var snapped = ScPrevertexLine.FromAbsolute(line.Hi);
                var snappedRatios = LineRatios(snapped, ScQuadrature.DefaultNodes);
                var snappedSide = snappedRatios.Length == 0 ? 0 : snappedRatios.Zip(targets, (a, b) => Math.Abs(a - b)).Max();
                if (snappedSide <= AcceptResidual) (line, coarse, side) = (snapped, snappedRatios, snappedSide);
            }
            fine = LineRatios(line, 2 * ScQuadrature.DefaultNodes);
        }
        catch (NonFiniteValueException) { return SchwarzChristoffelResult.Refuse(GapRangeCode, "The solved prevertex gaps fall outside what a double can hold."); }
        var difference = coarse.Length == 0 ? 0 : coarse.Zip(fine, (a, b) => Math.Abs(a - b)).Max();
        if (side > AcceptResidual) return SchwarzChristoffelResult.Refuse("failed:no-convergence", $"The side length conditions are met only to {side:G3}, worse than {AcceptResidual:G1}.");
        if (difference > AcceptQuadrature) return SchwarzChristoffelResult.Refuse("failed:quadrature", $"Doubling the quadrature nodes changed the side conditions by {difference:G3}, so the integrals are not resolved.");

        // The constant C from the first side, whose direction is fixed by the angles.
        var j0 = ScQuadrature.Side(line, angles, 0, ScQuadrature.DefaultNodes);
        var phase = 0.0;
        for (var j = 1; j < n - 1; j++) phase += angles[j] - 1;
        var constant = (vertices[1] - vertices[0]) / (Complex.FromPolarCoordinates(1, Math.PI * phase) * j0);
        var map = new SchwarzChristoffelMap(vertices, angles, line, constant, ScQuadrature.DefaultNodes);

        // Independent check: every finite corner reached by integrating along the real axis from the first one.
        var scale = map.Diameter();
        var vertexError = 0.0;
        for (var k = 1; k < n - 1; k++)
        {
            var reached = vertices[0] + Cumulative(line, angles, constant, k);
            vertexError = Math.Max(vertexError, Complex.Abs(reached - vertices[k]) / scale);
        }
        if (vertexError > 1e-8) return SchwarzChristoffelResult.Refuse("failed:no-convergence", $"A corner is missed by {vertexError:G3} of the polygon size after the solve.");
        var how = steps > 0 ? $" along a continuation of {steps} step(s) in the polygon's shape" : "";
        return new(map, null, $"Solved {n - 3} prevertex unknown(s){how}; the prevertices are held by their gaps, the smallest being {(line.Gaps.Length == 0 ? double.NaN : line.Gaps.Min()):G6}.",
            ApproximationStatus.Numerical, side, vertexError, difference, steps);
    }

    private static double[]? Continue(double[] start, double[] startRatios, double[] targets, double[] sides, Func<double[], double[], int, double[]?> newton, ref int steps)
    {
        // Side k of P₀ relative to side 0, scaled so that side 0 matches the target's.
        var unknowns = targets.Length;
        var p0 = startRatios.Select(Math.Exp).ToArray();
        var p1 = targets.Select(Math.Exp).ToArray();
        double[] Goal(double s)
        {
            var g = new double[unknowns];
            for (var k = 0; k < unknowns; k++) g[k] = Math.Log((1 - s) * p0[k] + s * p1[k]);
            return g;
        }
        var s = 0.0;
        var ds = 0.125;
        var current = start;
        double[]? previous = null;
        var previousS = 0.0;
        while (s < 1)
        {
            var next = Math.Min(1, s + ds);
            var guess = current;
            if (previous is not null)
            {
                var factor = (next - s) / (s - previousS);
                guess = current.Select((c, i) => c + factor * (c - previous[i])).ToArray();
            }
            var solved = newton(guess, Goal(next), 30) ?? (previous is null ? null : newton(current, Goal(next), 30));
            if (solved is null)
            {
                ds /= 2;
                if (ds < 1e-4) return null;
                continue;
            }
            steps++;
            previous = current;
            previousS = s;
            current = solved;
            s = next;
            ds = Math.Min(2 * ds, 0.5);
        }
        return current;
    }

    private static Complex Cumulative(ScPrevertexLine line, double[] alpha, Complex constant, int upTo)
    {
        var total = Complex.Zero;
        for (var k = 0; k < upTo; k++)
        {
            var phase = 0.0;
            for (var j = k + 1; j < line.Count; j++) phase += alpha[j] - 1;
            total += constant * Complex.FromPolarCoordinates(ScQuadrature.Side(line, alpha, k, ScQuadrature.DefaultNodes), Math.PI * phase);
        }
        return total;
    }

    /// <summary>Interior angles over π for counterclockwise corners, with the total turning. Refuses a straight corner or a cusp.</summary>
    private static double[] Angles(Complex[] v, out double totalTurn, out (string Code, string Message)? refusal)
    {
        var n = v.Length;
        var alpha = new double[n];
        totalTurn = 0;
        refusal = null;
        for (var k = 0; k < n; k++)
        {
            var incoming = v[k] - v[(k + n - 1) % n];
            var outgoing = v[(k + 1) % n] - v[k];
            if (incoming == Complex.Zero || outgoing == Complex.Zero) { refusal = ("invalid:polygon", "Two consecutive corners coincide."); return alpha; }
            var turn = Math.Atan2((outgoing / incoming).Imaginary, (outgoing / incoming).Real);
            totalTurn += turn;
            alpha[k] = 1 - turn / Math.PI;
            if (Math.Abs(turn) < 1e-12) { refusal = ("invalid:collinear-vertex", $"Corner {k + 1} lies on a straight line between its neighbours, so its angle is pi and it is not a corner."); return alpha; }
            if (Math.Abs(Math.Abs(turn) - Math.PI) < 1e-9) { refusal = ("unsupported:cusp", $"Corner {k + 1} is a cusp, an angle of 0 or 2 pi, which puts a corner at infinity."); return alpha; }
        }
        return alpha;
    }

    /// <summary>Equally spaced points on the unit circle, with the last corner at the point 1, taken to the real line and scaled so the first two prevertices are −1 and 1.</summary>
    private static double[] InitialGaps(int n)
    {
        var x = new double[n - 1];
        for (var k = 0; k < n - 1; k++) x[k] = -1 / Math.Tan(Math.PI * (k + 1) / n);
        var scale = 2 / (x[1] - x[0]);
        var gaps = new double[Math.Max(0, n - 3)];
        for (var k = 2; k < n - 1; k++) gaps[k - 2] = Math.Log((x[k] - x[k - 1]) * scale);
        return gaps;
    }
}

/// <summary>The panels one integral has examined, shared by all the pieces of a graded integral so the limit applies to the integral as a whole.</summary>
internal sealed class ScPanelBudget
{
    internal int Used { get; set; }
    internal int Limit { get; } = ScQuadrature.PanelLimitOverride > 0 ? ScQuadrature.PanelLimitOverride : ScQuadrature.MaximumPanels;
    internal bool Exhausted => Used >= Limit;
}

/// <summary>Quadrature rules for the Schwarz-Christoffel integrals: Gauss-Jacobi at singular ends, panels graded geometrically away from them, and adaptive Gauss-Legendre on each panel.</summary>
internal static class ScQuadrature
{
    internal const int DefaultNodes = 16;
    /// <summary>The most panels one integral may examine; a piece that still disagrees is accepted and reported incomplete.</summary>
    internal const int MaximumPanels = 20000;

    /// <summary>A smaller panel limit for the current thread, set only by tests that force the cap. Zero means the default.</summary>
    [ThreadStatic]
    internal static int PanelLimitOverride;

    internal const string CapCode = "resource-limited:quadrature-panel-cap";

    internal static ConformalRefusal CapRefusal() => new(CapCode, "An integral needed more adaptive quadrature panels than the limit allows, so it was not resolved and no result is given.");
    private static readonly Dictionary<(int, double), (double[] Nodes, double[] Weights)> Cache = [];

    /// <summary>The Gauss rule for the weight (1 + t)^epsilon on [−1, 1].</summary>
    internal static (double[] Nodes, double[] Weights) Jacobi(int n, double epsilon)
    {
        lock (Cache)
        {
            if (Cache.TryGetValue((n, epsilon), out var cached)) return cached;
            var rule = OrthogonalPolynomialRules.Gauss(OrthogonalPolynomialRules.Jacobi(n, 0, epsilon), n);
            var value = (rule.Nodes.ToArray(), rule.Weights.ToArray());
            Cache[(n, epsilon)] = value;
            return value;
        }
    }

    /// <summary>Adaptive Gauss-Legendre of a complex function over [a, b], splitting a piece when one rule and its two halves disagree.</summary>
    internal static (Complex Value, bool Complete) Adaptive(Func<double, Complex> f, double a, double b, int nodes) => Adaptive(f, a, b, nodes, new ScPanelBudget());

    private static (Complex Value, bool Complete) Adaptive(Func<double, Complex> f, double a, double b, int nodes, ScPanelBudget budget)
    {
        var rule = Jacobi(nodes, 0);
        Complex Panel(double lo, double hi)
        {
            var half = (hi - lo) / 2;
            var mid = (hi + lo) / 2;
            var sum = Complex.Zero;
            for (var i = 0; i < rule.Nodes.Length; i++) sum += rule.Weights[i] * f(mid + half * rule.Nodes[i]);
            return sum * half;
        }
        var scale = Panel(a, b).Magnitude;
        var total = Complex.Zero;
        var complete = true;
        var stack = new Stack<(double Lo, double Hi, Complex Whole, int Depth)>();
        stack.Push((a, b, Panel(a, b), 0));
        while (stack.Count > 0)
        {
            var (lo, hi, whole, depth) = stack.Pop();
            var mid = (lo + hi) / 2;
            var left = Panel(lo, mid);
            var right = Panel(mid, hi);
            var split = left + right;
            var tolerance = 1e-13 * split.Magnitude + 1e-12 * scale * (hi - lo) / Math.Max(b - a, 1e-300);
            budget.Used++;
            var exhausted = depth >= 60 || budget.Used > budget.Limit;
            if ((split - whole).Magnitude <= tolerance || exhausted)
            {
                if (exhausted && (split - whole).Magnitude > 1e-9 * (split.Magnitude + scale)) complete = false;
                total += split;
                continue;
            }
            stack.Push((lo, mid, left, depth + 1));
            stack.Push((mid, hi, right, depth + 1));
        }
        return (total, complete);
    }

    /// <summary>
    /// The integral over [0, top] of t^epsilon · smooth(t), where smooth is analytic at distance at least <paramref name="first"/> from every point of
    /// [0, first] and at distance at least t from each t beyond. Gauss-Jacobi takes [0, first] with the singular weight, then panels [first, 2·first],
    /// [2·first, 4·first], … each resolved adaptively, so a singularity crowded against the end costs one panel per halving of the distance to it. The panel
    /// limit applies to the whole integral: a graded panel that cannot be started within the limit makes the integral incomplete, which is refused.
    /// </summary>
    internal static Complex Graded(Func<double, Complex> smooth, double epsilon, double first, double top, int nodes, ScPanelBudget budget)
    {
        var rule = Jacobi(nodes, epsilon);
        var head = Complex.Zero;
        for (var i = 0; i < rule.Nodes.Length; i++) head += rule.Weights[i] * smooth(first * (1 + rule.Nodes[i]) / 2);
        var total = head * Math.Pow(first / 2, epsilon + 1);
        var lo = first;
        while (lo < top)
        {
            if (budget.Exhausted) throw CapRefusal();
            var hi = Math.Min(2 * lo, top);
            var from = lo;
            var (value, complete) = Adaptive(t => Math.Pow(t, epsilon) * smooth(t), from, hi, nodes, budget);
            if (!complete) throw CapRefusal();
            total += value;
            lo = hi;
        }
        return total;
    }

    /// <summary>The side integral for prevertices given by absolute position; see the overload on a prevertex line.</summary>
    internal static double Side(double[] x, double[] alpha, int k, int nodes) => Side(ScPrevertexLine.FromAbsolute(x), alpha, k, nodes);

    /// <summary>
    /// The integral of Π|ζ − x_j|^(α_j − 1) over the side from x_k to x_{k+1}. Each half is integrated from its own end, with ζ − x_j formed as
    /// (x_end − x_j) ± t from the gaps, so neither the crowding of the prevertices nor a point close to the far end loses digits.
    /// </summary>
    internal static double Side(ScPrevertexLine line, double[] alpha, int k, int nodes)
    {
        var half = line.Gaps[k] / 2;
        var budget = new ScPanelBudget();
        double FromEnd(int anchor, double direction)
        {
            Complex Smooth(double t)
            {
                var sum = 0.0;
                for (var j = 0; j < line.Count; j++)
                    if (j != anchor) sum += (alpha[j] - 1) * Math.Log(Math.Abs(line.Difference(anchor, j) + direction * t));
                return Math.Exp(sum);
            }
            var first = Math.Min(half, line.Nearest[anchor] / 2);
            return Graded(Smooth, alpha[anchor] - 1, first, half, nodes, budget).Real;
        }
        return FromEnd(k, 1) + FromEnd(k + 1, -1);
    }
}
