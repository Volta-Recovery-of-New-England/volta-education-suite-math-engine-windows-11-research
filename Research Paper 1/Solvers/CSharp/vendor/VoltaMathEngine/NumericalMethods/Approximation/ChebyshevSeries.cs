using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>Settings for adaptive Chebyshev construction. The defaults follow the usual practice for double precision.</summary>
public sealed record ChebyshevOptions
{
    /// <summary>The default settings.</summary>
    public static ChebyshevOptions Default { get; } = new();

    /// <summary>Relative tolerance handed to the chopping rule; machine epsilon by default.</summary>
    public double Tolerance { get; init; } = Math.Pow(2, -52);

    /// <summary>The largest number of sample points for one series. Lengths 17, 33, 65, ... (2^k + 1) are tried up to this bound.</summary>
    public int MaxLength { get; init; } = 65537;

    /// <summary>With splitting, the largest number of sample points for one piece before the piece is bisected.</summary>
    public int PieceMaxLength { get; init; } = 129;

    /// <summary>With splitting, the largest number of bisections from the whole interval to one piece.</summary>
    public int MaxSplitDepth { get; init; } = 50;

    /// <summary>With splitting, the largest number of pieces produced before merging.</summary>
    public int MaxPieces { get; init; } = 4000;
}

/// <summary>
/// The outcome of an adaptive Chebyshev construction. Exactly one of <see cref="Series"/> and <see cref="Piecewise"/> is the primary result (a construction
/// with splitting always fills <see cref="Piecewise"/>, and also <see cref="Series"/> when only one piece remains); both are null when the request is refused.
/// </summary>
/// <param name="Series">The single series, when the construction did not split or produced one piece.</param>
/// <param name="Piecewise">The piecewise result of a construction with splitting.</param>
/// <param name="Status">
/// <see cref="ApproximationStatus.Numerical"/> when the chopping rule found a plateau everywhere; <see cref="ApproximationStatus.ResourceLimited"/> when a length,
/// depth or piece limit stopped it first; <see cref="ApproximationStatus.Unverified"/> for a refusal.
/// </param>
/// <param name="Refusal">One of the <see cref="ApproximationCodes"/>, or null.</param>
/// <param name="Message">A plain account of what happened.</param>
/// <param name="SampleCount">The number of times the function was evaluated.</param>
public sealed record ChebyshevConstruction(ChebyshevSeries? Series, PiecewiseChebyshev? Piecewise, ApproximationStatus Status, string? Refusal, string Message, int SampleCount)
{
    /// <summary>True only when the construction finished with a plateau in every piece. A resource-limited result is never converged.</summary>
    public bool IsConverged => Refusal is null && Status == ApproximationStatus.Numerical;
}

/// <summary>
/// Real roots of a Chebyshev series, found as eigenvalues of colleague matrices and polished by Newton's method. The set is never certified: a root is a
/// polished eigenvalue whose residual is at rounding level, and a root closer than <see cref="EndpointTolerance"/> outside the interval is moved onto the end.
/// </summary>
/// <param name="Roots">The roots in increasing order, each reported once.</param>
/// <param name="PossiblyMultiple">The roots that looked multiple (several eigenvalues met there); each is also in <see cref="Roots"/>, once.</param>
/// <param name="EndpointTolerance">Distance outside the interval, in the units of x, within which a root is accepted and placed on the end point.</param>
/// <param name="Status">At best <see cref="ApproximationStatus.Numerical"/>; weaker when the series itself is weaker or an eigenvalue problem failed.</param>
/// <param name="Warnings">Multiplicity warnings and any failure notes.</param>
public sealed record ChebyshevRootSet(ImmutableArray<double> Roots, ImmutableArray<double> PossiblyMultiple, double EndpointTolerance, ApproximationStatus Status, ImmutableArray<string> Warnings);

/// <summary>
/// A polynomial p(x) = Σ c_k T_k(t) on [a, b], with t = (2x − a − b) / (b − a), built adaptively from samples of a smooth function (in the manner of Chebfun).
/// Construction samples at Chebyshev points of the second kind, takes coefficients by a DCT-I through the radix-2 FFT, and stops when the
/// Aurentz–Trefethen chopping rule (ACM TOMS 2017) finds a plateau.
/// </summary>
public sealed class ChebyshevSeries
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>Asymmetric split point used when subdividing for roots, so that a root at the centre of a symmetric problem does not land on a split.</summary>
    private const double RootSplitPoint = -0.004849834917525;

    /// <summary>
    /// Degree at or below which roots are taken from the colleague matrix directly. Chebfun uses 50; the general complex QR iteration used here costs about
    /// d³ per matrix, so smaller leaves (more of them) are cheaper overall, and the subdivision is exact, so accuracy does not suffer.
    /// </summary>
    private const int ColleagueDegree = 32;

    /// <summary>Distance outside [−1, 1], in the normalized variable, within which a root is accepted and moved onto the end point.</summary>
    private const double EndpointSlack = 1e-10;

    private readonly double[] _c;
    private double[]? _dt;
    private double[]? _ddt;
    private ImmutableArray<double>? _coefficients;

    /// <summary>A series with the given Chebyshev coefficients on [lower, upper]. Its status is <see cref="ApproximationStatus.Numerical"/>.</summary>
    public ChebyshevSeries(IReadOnlyList<double> coefficients, double lower = -1, double upper = 1)
        : this(Validate(coefficients), lower, upper, ApproximationStatus.Numerical)
    {
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) throw new ArgumentOutOfRangeException(nameof(lower), "The interval must be finite with lower < upper.");
    }

    internal ChebyshevSeries(double[] coefficients, double lower, double upper, ApproximationStatus status)
    {
        _c = coefficients.Length == 0 ? [0.0] : coefficients;
        Lower = lower;
        Upper = upper;
        Status = status;
    }

    private static double[] Validate(IReadOnlyList<double> coefficients)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        var c = coefficients.ToArray();
        if (c.Any(v => !double.IsFinite(v))) throw new ArgumentException("Every coefficient must be finite.", nameof(coefficients));
        return c;
    }

    /// <summary>The coefficients c_0, ..., c_n of T_0, ..., T_n in the normalized variable.</summary>
    public ImmutableArray<double> Coefficients => _coefficients ??= [.. _c];

    /// <summary>Left end of the interval.</summary>
    public double Lower { get; }

    /// <summary>Right end of the interval.</summary>
    public double Upper { get; }

    /// <summary>The polynomial degree, one less than the number of coefficients.</summary>
    public int Degree => _c.Length - 1;

    /// <summary>How far the series can be trusted as a representation of the function it was built from.</summary>
    public ApproximationStatus Status { get; }

    private double HalfWidth => (Upper - Lower) / 2;

    /// <summary>The value at x by Clenshaw's recurrence; NaN outside [Lower, Upper], since the series is not an approximation there.</summary>
    public double Evaluate(double x)
    {
        if (double.IsNaN(x) || x < Lower || x > Upper) return double.NaN;
        return Clenshaw(_c, ToUnit(x));
    }

    /// <summary>The derivative with respect to x, computed in coefficient space.</summary>
    public ChebyshevSeries Derivative()
    {
        var d = DerivativeCoefficients(_c);
        var scale = 1 / HalfWidth;
        return new(d.Select(v => v * scale).ToArray(), Lower, Upper, Status);
    }

    /// <summary>The indefinite integral that is zero at <see cref="Lower"/>, computed in coefficient space.</summary>
    public ChebyshevSeries Integral()
    {
        var n = _c.Length - 1;
        double At(int k) => k <= n ? _c[k] : 0;
        var integral = new double[n + 2];
        integral[1] = At(0) - At(2) / 2;
        for (var k = 2; k <= n + 1; k++) integral[k] = (At(k - 1) - At(k + 1)) / (2.0 * k);
        var atLeft = 0.0;
        for (var k = 1; k <= n + 1; k++) atLeft += (k % 2 == 0 ? 1 : -1) * integral[k];
        integral[0] = -atLeft;
        var h = HalfWidth;
        return new(integral.Select(v => v * h).ToArray(), Lower, Upper, Status);
    }

    /// <summary>The integral over [Lower, Upper], from ∫ T_k = 2 / (1 − k²) for even k and 0 for odd k.</summary>
    public double DefiniteIntegral()
    {
        var sum = 0.0;
        for (var k = 0; k < _c.Length; k += 2) sum += _c[k] * 2 / (1.0 - (double)k * k);
        return sum * HalfWidth;
    }

    /// <summary>
    /// The product of two series on the same interval: both are sampled on a Chebyshev grid fine enough to hold the product exactly, multiplied, transformed
    /// back, and chopped again.
    /// </summary>
    public ChebyshevSeries Multiply(ChebyshevSeries other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (other.Lower != Lower || other.Upper != Upper) throw new ArgumentException("Both series must be on the same interval.", nameof(other));
        var degree = Degree + other.Degree;
        var n = 1;
        while (n < Math.Max(degree, 1)) n <<= 1;
        var left = CoefficientsToValues(Pad(_c, n + 1));
        var right = CoefficientsToValues(Pad(other._c, n + 1));
        var values = new double[n + 1];
        for (var j = 0; j <= n; j++) values[j] = left[j] * right[j];
        var coefficients = ValuesToCoefficients(values);
        return new(Simplify(coefficients[..(degree + 1)]), Lower, Upper, ApproximationStatuses.Weakest(Status, other.Status));
    }

    /// <summary>The series cut to the given degree (coefficients above it dropped).</summary>
    public ChebyshevSeries Truncate(int degree)
    {
        if (degree < 0) throw new ArgumentOutOfRangeException(nameof(degree), "The degree must not be negative.");
        return degree >= Degree ? this : new(_c[..(degree + 1)], Lower, Upper, Status);
    }

    /// <summary>The largest |p(x)| on the interval, taken over the end points and the interior critical points (the roots of the derivative).</summary>
    public double MaxAbs()
    {
        var best = Math.Max(Math.Abs(Clenshaw(_c, -1)), Math.Abs(Clenshaw(_c, 1)));
        foreach (var x in Extrema().Roots) best = Math.Max(best, Math.Abs(Evaluate(x)));
        return best;
    }

    /// <summary>The interior critical points: the real roots of the derivative.</summary>
    public ChebyshevRootSet Extrema() => Derivative().Roots();

    /// <summary>
    /// The real roots in [Lower, Upper]. Degree up to 50 uses the colleague matrix; higher degree is restricted to two subintervals and recursed until the
    /// pieces are small (Boyd's subdivision). Each candidate is polished by Newton's method on the whole series, and copies found on both sides of a
    /// subdivision are reported once.
    /// </summary>
    public ChebyshevRootSet Roots()
    {
        var endpointTolerance = EndpointSlack * HalfWidth;
        var scale = _c.Sum(Math.Abs);
        var warnings = new List<string>();
        if (scale == 0)
            return new([], [], endpointTolerance, ApproximationStatus.Unverified, ["The series is identically zero, so every point is a root; none is listed."]);
        var candidates = new List<Candidate>();
        var failures = 0;
        var leafCounter = 0;
        FindCandidates(Trim(_c), -1, 1, 0, candidates, ref leafCounter, ref failures);
        if (failures > 0) warnings.Add($"The eigenvalue iteration failed on {failures} subinterval(s); roots there may be missing.");

        var residualLimit = 1e3 * Eps * scale;
        foreach (var candidate in candidates) candidate.T = PolishOnValue(candidate.T);
        candidates.Sort(static (p, q) => p.T.CompareTo(q.T));

        var roots = new List<double>();
        var multiple = new List<double>();
        const double groupGap = 1e-6;
        var i = 0;
        while (i < candidates.Count)
        {
            var j = i;
            while (j + 1 < candidates.Count && candidates[j + 1].T - candidates[j].T <= groupGap) j++;
            var group = candidates.GetRange(i, j - i + 1);
            i = j + 1;
            var best = group.MinBy(g => Math.Abs(Clenshaw(_c, g.T)))!.T;
            var spread = group[^1].T - group[0].T;
            var sameLeaf = group.GroupBy(static g => g.Leaf).Any(static g => g.Count() > 1);
            var isMultiple = sameLeaf || spread > 1e-12;
            if (isMultiple)
            {
                var refined = PolishOnSlope(group.Average(static g => g.T));
                if (Math.Abs(Clenshaw(_c, refined)) <= Math.Max(residualLimit, Math.Abs(Clenshaw(_c, best)))) best = refined;
            }
            if (Math.Abs(Clenshaw(_c, best)) > residualLimit) continue;
            if (best < -1 - EndpointSlack || best > 1 + EndpointSlack) continue;
            best = Math.Clamp(best, -1, 1);
            var x = FromUnit(best);
            if (roots.Count > 0 && x == roots[^1]) continue;
            roots.Add(x);
            if (isMultiple)
            {
                multiple.Add(x);
                warnings.Add($"The root near {x.ToString("G12", CultureInfo.InvariantCulture)} looks multiple (several eigenvalues met there); it is reported once.");
            }
        }
        var status = ApproximationStatuses.Weakest(Status, ApproximationStatus.Numerical, failures > 0 ? ApproximationStatus.Unverified : ApproximationStatus.Numerical);
        return new([.. roots], [.. multiple], endpointTolerance, status, [.. warnings]);
    }

    private sealed class Candidate(double t, int leaf)
    {
        public double T { get; set; } = t;
        public int Leaf { get; } = leaf;
    }

    /// <summary>
    /// Collects root candidates of the polynomial with coefficients c on the subinterval [lo, hi] of the normalized variable. Candidates are real parts of
    /// eigenvalues with a small imaginary part; whether they are roots is decided later from the residual on the whole series.
    /// </summary>
    private static void FindCandidates(double[] c, double lo, double hi, int depth, List<Candidate> output, ref int leafCounter, ref int failures)
    {
        const double leafSlack = 1e-6;
        const double imaginaryLimit = 1e-6;
        var degree = c.Length - 1;
        if (degree <= 0) return;
        double Map(double u) => lo + (hi - lo) * (u + 1) / 2;
        if (degree == 1)
        {
            var u = -c[0] / c[1];
            if (Math.Abs(u) <= 1 + leafSlack) output.Add(new(Map(u), leafCounter++));
            return;
        }
        if (degree <= ColleagueDegree || depth >= 40)
        {
            var eigen = DenseSpectral.Eigenvalues(Colleague(c));
            if (eigen.IsOk)
            {
                var leaf = leafCounter++;
                foreach (var lambda in eigen.Value!)
                    if (Math.Abs(lambda.Imaginary) <= imaginaryLimit && Math.Abs(lambda.Real) <= 1 + leafSlack) output.Add(new(Map(lambda.Real), leaf));
                return;
            }
            if (degree <= 4 || depth >= 40) { failures++; return; }
        }
        var mid = Map(RootSplitPoint);
        FindCandidates(Trim(Restrict(c, -1, RootSplitPoint)), lo, mid, depth + 1, output, ref leafCounter, ref failures);
        FindCandidates(Trim(Restrict(c, RootSplitPoint, 1)), mid, hi, depth + 1, output, ref leafCounter, ref failures);
    }

    /// <summary>
    /// The colleague matrix of p = Σ c_k T_k, written in upper Hessenberg form (the transpose of the usual form, tridiagonal with the coefficient column last),
    /// so the QR iteration keeps its zero pattern. Its eigenvalues are the roots of p.
    /// </summary>
    private static DenseMatrix Colleague(double[] c)
    {
        var n = c.Length - 1;
        var m = new double[n, n];
        m[0, 1] = 1;
        for (var k = 1; k < n - 1; k++) { m[k, k - 1] = 0.5; m[k, k + 1] = 0.5; }
        m[n - 1, n - 2] += 0.5;
        for (var j = 0; j < n; j++) m[n - 1, j] -= c[j] / (2 * c[n]);
        var a = new double[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) a[i, j] = m[j, i];
        Balance(a);
        var data = new double[n * n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) data[i * n + j] = a[i, j];
        return new DenseMatrix(n, n, data);
    }

    /// <summary>
    /// Parlett–Reinsch balancing by powers of two: a diagonal similarity that makes each row and column of similar size. A small leading coefficient puts
    /// entries near 1e13 in the last column of a colleague matrix, and without balancing the QR iteration loses about that factor in eigenvalue accuracy.
    /// The scaling is exact in binary and keeps the zero pattern.
    /// </summary>
    private static void Balance(double[,] a)
    {
        var n = a.GetLength(0);
        for (var sweep = 0; sweep < 100; sweep++)
        {
            var done = true;
            for (var i = 0; i < n; i++)
            {
                double column = 0, row = 0;
                for (var j = 0; j < n; j++)
                {
                    if (j == i) continue;
                    column += Math.Abs(a[j, i]);
                    row += Math.Abs(a[i, j]);
                }
                if (column == 0 || row == 0) continue;
                var total = column + row;
                var f = 1.0;
                while (column < row / 2) { f *= 2; column *= 4; }
                while (column > row * 2) { f /= 2; column /= 4; }
                if ((column + row) / f >= 0.95 * total) continue;
                done = false;
                for (var j = 0; j < n; j++) { a[i, j] /= f; a[j, i] *= f; }
            }
            if (done) break;
        }
    }

    /// <summary>The coefficients of the same polynomial on the subinterval [u0, u1] of [−1, 1], by sampling it there; exact at the same degree.</summary>
    private static double[] Restrict(double[] c, double u0, double u1)
    {
        var degree = c.Length - 1;
        var n = 2;
        while (n < degree) n <<= 1;
        var values = new double[n + 1];
        var points = UnitPoints(n);
        var (mid, half) = ((u0 + u1) / 2, (u1 - u0) / 2);
        for (var j = 0; j <= n; j++)
        {
            var u = j == 0 ? u1 : j == n ? u0 : mid + half * points[j];
            values[j] = Clenshaw(c, u);
        }
        return ValuesToCoefficients(values);
    }

    /// <summary>Drops trailing coefficients at or below machine epsilon times the 1-norm of the coefficients.</summary>
    private static double[] Trim(double[] c)
    {
        var tail = Eps * c.Sum(Math.Abs);
        var last = c.Length - 1;
        while (last > 0 && Math.Abs(c[last]) <= tail) last--;
        return c[..(last + 1)];
    }

    /// <summary>Newton's method on p from t, kept only while it reduces |p| and stays near the start, so it cannot jump to a neighbouring root.</summary>
    private double PolishOnValue(double t)
    {
        _dt ??= DerivativeCoefficients(_c);
        return Polish(_c, _dt, t);
    }

    /// <summary>Newton's method on p′, which converges quickly to a double root where Newton on p is slow and stalls near √eps.</summary>
    private double PolishOnSlope(double t)
    {
        _dt ??= DerivativeCoefficients(_c);
        _ddt ??= DerivativeCoefficients(_dt);
        return Polish(_dt, _ddt, t);
    }

    private static double Polish(double[] f, double[] df, double t)
    {
        var start = t;
        var value = Clenshaw(f, t);
        for (var iteration = 0; iteration < 30 && value != 0; iteration++)
        {
            var slope = Clenshaw(df, t);
            if (slope == 0 || !double.IsFinite(slope)) break;
            var step = value / slope;
            var next = t - step;
            if (!double.IsFinite(next) || Math.Abs(next - start) > 1e-4) break;
            var nextValue = Clenshaw(f, next);
            if (Math.Abs(nextValue) >= Math.Abs(value)) break;
            (t, value) = (next, nextValue);
            if (Math.Abs(step) <= 2 * Eps * Math.Max(1, Math.Abs(t))) break;
        }
        return t;
    }

    private double ToUnit(double x) => x == Upper ? 1 : x == Lower ? -1 : (2 * x - Lower - Upper) / (Upper - Lower);

    private double FromUnit(double t) => t == 1 ? Upper : t == -1 ? Lower : Lower + (Upper - Lower) * (t + 1) / 2;

    // ---- construction --------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Builds a Chebyshev series for f on [a, b]. Without splitting, one series of up to <see cref="ChebyshevOptions.MaxLength"/> points is tried; no plateau
    /// within that length gives <see cref="ApproximationStatus.ResourceLimited"/>. With splitting, a piece that reaches
    /// <see cref="ChebyshevOptions.PieceMaxLength"/> points without a plateau is bisected, and afterwards adjacent pieces are merged where one series holds both.
    /// A non-finite sample, or samples that keep growing as the grid is refined, give the refusal <see cref="ApproximationCodes.NonBoundedFunction"/>.
    /// </summary>
    public static ChebyshevConstruction Construct(Func<double, double> f, double a, double b, ChebyshevOptions? options = null, bool split = false)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b) throw new ArgumentOutOfRangeException(nameof(a), "The interval must be finite with a < b.");
        options ??= ChebyshevOptions.Default;
        if (options.MaxLength < 17 || options.PieceMaxLength < 17) throw new ArgumentOutOfRangeException(nameof(options), "Lengths below 17 points are not supported.");
        if (!(options.Tolerance > 0 && options.Tolerance < 1)) throw new ArgumentOutOfRangeException(nameof(options), "The tolerance must lie strictly between 0 and 1.");
        var context = new BuildContext(f, options, split);
        return split ? ConstructSplit(context, a, b) : ConstructSingle(context, a, b);
    }

    private static ChebyshevConstruction ConstructSingle(BuildContext context, double a, double b)
    {
        var attempt = Sample(context, a, b, context.Options.MaxLength);
        if (attempt.Refusal is not null) return Refused(attempt.Detail!, context.Samples);
        if (!attempt.Happy)
        {
            // Samples that keep growing as the grid doubles point to a singularity between the sample points rather than a slowly converging series.
            var v = attempt.Vscales;
            if (v.Length >= 9 && v[^1] >= 8 * v[^9] && v[^1] >= 2 * v[^5])
                return Refused($"The largest sample grew from {v[^9]:G3} to {v[^1]:G3} over the last eight doublings of the grid and was still growing, so the function does not look bounded on [{a:G6}, {b:G6}].", context.Samples);
            var limited = new ChebyshevSeries(attempt.Coefficients, a, b, ApproximationStatus.ResourceLimited);
            return new(limited, null, ApproximationStatus.ResourceLimited, null,
                $"No plateau in the Chebyshev coefficients within {attempt.Length} points; the series is the last interpolant and is not converged.", context.Samples);
        }
        var series = new ChebyshevSeries(attempt.Coefficients, a, b, ApproximationStatus.Numerical);
        return new(series, null, ApproximationStatus.Numerical, null,
            $"Converged: the coefficients reached a plateau at {attempt.Length} points and were chopped to degree {series.Degree}.", context.Samples);
    }

    private static ChebyshevConstruction ConstructSplit(BuildContext context, double a, double b)
    {
        var pieces = new List<ChebyshevSeries>();
        Build(context, a, b, 0, pieces);
        if (context.Refusal is not null) return Refused(context.Refusal, context.Samples);
        // A limit was reached and the samples have grown far beyond the first look at the whole interval: the pieces were closing in on a singularity.
        if (pieces.Any(static p => p.Status != ApproximationStatus.Numerical) && context.GlobalVscale >= 1e6 * Math.Max(context.InitialVscale, double.Epsilon))
            return Refused($"Splitting reached its limits with samples as large as {context.GlobalVscale:G3}, far beyond the {context.InitialVscale:G3} seen on the whole interval, so the function does not look bounded on [{a:G6}, {b:G6}].", context.Samples);
        var beforeMerge = pieces.Count;
        Merge(context, pieces);
        var status = ApproximationStatuses.Weakest(pieces.Select(static p => p.Status));
        var piecewise = new PiecewiseChebyshev(pieces);
        var message = status == ApproximationStatus.Numerical
            ? $"Converged in {pieces.Count} piece(s) ({beforeMerge} before merging)."
            : $"A depth or piece limit stopped the splitting before every piece reached a plateau; {pieces.Count} piece(s), not converged.";
        return new(pieces.Count == 1 ? pieces[0] : null, piecewise, status, null, message, context.Samples);
    }

    private static void Build(BuildContext context, double a, double b, int depth, List<ChebyshevSeries> pieces)
    {
        if (context.Refusal is not null) return;
        var attempt = Sample(context, a, b, context.Options.PieceMaxLength);
        if (attempt.Refusal is not null) { context.Refusal = attempt.Detail; return; }
        if (depth == 0) context.InitialVscale = attempt.Vscales[^1];
        if (attempt.Happy) { pieces.Add(new(attempt.Coefficients, a, b, ApproximationStatus.Numerical)); return; }
        var mid = a + (b - a) / 2;
        if (depth >= context.Options.MaxSplitDepth || pieces.Count + 2 > context.Options.MaxPieces || mid <= a || mid >= b)
        {
            // A piece that cannot be resolved down at the size limit, and whose samples dwarf those of the first look at the whole interval, sits on a
            // singularity: bisection keeps sampling closer to it and the values keep growing.
            if (attempt.Vscales[^1] >= 1e6 * Math.Max(context.InitialVscale, double.Epsilon))
            {
                context.Refusal = $"Near [{a:G10}, {b:G10}] the samples reach {attempt.Vscales[^1]:G3}, far beyond the {context.InitialVscale:G3} seen on the whole interval, and keep growing as the pieces shrink, so the function does not look bounded.";
                return;
            }
            pieces.Add(new(attempt.Coefficients, a, b, ApproximationStatus.ResourceLimited));
            return;
        }
        Build(context, a, mid, depth + 1, pieces);
        Build(context, mid, b, depth + 1, pieces);
    }

    /// <summary>
    /// Removes a breakpoint when one series on the union of its two pieces reaches a plateau and agrees with both pieces at their sample points to a few
    /// hundred rounding units of the function's scale. The agreement check stops a kink just inside the end of the union from being absorbed as noise.
    /// </summary>
    private static void Merge(BuildContext context, List<ChebyshevSeries> pieces)
    {
        var agreement = 100 * Eps * Math.Max(context.GlobalVscale, double.Epsilon);
        var i = 0;
        while (i < pieces.Count - 1)
        {
            var (left, right) = (pieces[i], pieces[i + 1]);
            if (left.Status != ApproximationStatus.Numerical || right.Status != ApproximationStatus.Numerical) { i++; continue; }
            var attempt = Sample(context, left.Lower, right.Upper, context.Options.PieceMaxLength);
            if (attempt.Refusal is null && attempt.Happy)
            {
                var union = new ChebyshevSeries(attempt.Coefficients, left.Lower, right.Upper, ApproximationStatus.Numerical);
                if (Agrees(union, left, agreement) && Agrees(union, right, agreement))
                {
                    pieces[i] = union;
                    pieces.RemoveAt(i + 1);
                    continue;
                }
            }
            i++;
        }
    }

    private static bool Agrees(ChebyshevSeries union, ChebyshevSeries piece, double limit)
    {
        // four times as many points as the piece needs, so the check also falls between the points the union was built from
        var n = 64;
        while (n < 4 * piece.Degree) n <<= 1;
        var points = UnitPoints(n);
        for (var j = 0; j <= n; j++)
        {
            var x = piece.FromUnit(j == 0 ? 1 : j == n ? -1 : points[j]);
            if (Math.Abs(union.Evaluate(x) - piece.Evaluate(x)) > limit) return false;
        }
        return true;
    }

    private static ChebyshevConstruction Refused(string detail, int samples)
        => new(null, null, ApproximationStatus.Unverified, ApproximationCodes.NonBoundedFunction, detail, samples);

    private sealed class BuildContext(Func<double, double> f, ChebyshevOptions options, bool split)
    {
        public Func<double, double> F { get; } = f;
        public ChebyshevOptions Options { get; } = options;
        public bool Split { get; } = split;
        public int Samples { get; set; }
        public double GlobalVscale { get; set; }
        public double InitialVscale { get; set; }
        public string? Refusal { get; set; }
    }

    private sealed record Attempt(double[] Coefficients, bool Happy, int Length, double[] Vscales, string? Refusal, string? Detail);

    /// <summary>
    /// Samples f on [a, b] at 17, 33, 65, ... nested Chebyshev points (reusing earlier samples) until the chopping rule finds a plateau or the next length
    /// would exceed maxLength. The largest sample at each length is kept for the growth check, and the largest seen anywhere is the global scale used by
    /// <see cref="ResolvedLength"/>.
    /// </summary>
    private static Attempt Sample(BuildContext context, double a, double b, int maxLength)
    {
        var (mid, half) = (a / 2 + b / 2, b / 2 - a / 2);
        double[]? values = null;
        var vscales = new List<double>();
        for (var n = 16; n + 1 <= maxLength; n <<= 1)
        {
            var next = new double[n + 1];
            var points = UnitPoints(n);
            for (var j = 0; j <= n; j++)
            {
                if (values is not null && j % 2 == 0) { next[j] = values[j / 2]; continue; }
                var x = j == 0 ? b : j == n ? a : mid + half * points[j];
                var y = context.F(x);
                context.Samples++;
                if (!double.IsFinite(y))
                    return new([], false, n + 1, [.. vscales], ApproximationCodes.NonBoundedFunction,
                        $"The function is not finite at x = {x.ToString("G17", CultureInfo.InvariantCulture)} (value {y}), so it cannot be approximated by a polynomial on [{a:G6}, {b:G6}].");
                next[j] = y;
            }
            values = next;
            var vscale = values.Max(Math.Abs);
            vscales.Add(vscale);
            context.GlobalVscale = Math.Max(context.GlobalVscale, vscale);
            var coefficients = ValuesToCoefficients(values);
            var cutoff = ResolvedLength(coefficients, context, vscale);
            if (cutoff < n + 1) return new(coefficients[..cutoff], true, n + 1, [.. vscales], null, null);
            if (2 * n + 1 > maxLength) return new(coefficients, false, n + 1, [.. vscales], null, null);
        }
        throw new InvalidOperationException("The maximum length admits no sampling grid.");
    }

    /// <summary>
    /// The number of coefficients to keep, or the full length when the samples are not resolved. A series is resolved when the chopping rule finds a plateau
    /// relative to its own scale. With splitting, a piece that is small against the whole function is also resolved when the rule finds a plateau with the
    /// tolerance scaled by the ratio of the scales and the discarded coefficients sum to at most 100 tolerances of the global scale. The scaled rule alone
    /// is too lenient: with a tolerance near 1e-5 it accepts the slowly decaying tail of a kink and leaves an error far above rounding level.
    /// </summary>
    private static int ResolvedLength(double[] coefficients, BuildContext context, double vscale)
    {
        var n = coefficients.Length;
        var tolerance = context.Options.Tolerance;
        var cutoff = StandardChop(coefficients, tolerance);
        if (cutoff < n || !context.Split || vscale <= 0 || context.GlobalVscale <= vscale) return cutoff;
        var scaled = StandardChop(coefficients, tolerance * context.GlobalVscale / vscale);
        if (scaled >= n) return n;
        var tail = 0.0;
        for (var k = scaled; k < n; k++) tail += Math.Abs(coefficients[k]);
        return tail <= 100 * tolerance * context.GlobalVscale ? scaled : n;
    }

    // ---- shared kernels ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Chebyshev points of the second kind t_j = cos(jπ/n), j = 0..n, written as sin(π(n − 2j)/(2n)) so the set is exactly symmetric, the middle point is
    /// exactly 0, and each grid contains the coarser grids bit for bit (the ratio (n − 2j)/(2n) is a dyadic rational).
    /// </summary>
    private static double[] UnitPoints(int n)
    {
        var t = new double[n + 1];
        for (var j = 0; j <= n; j++) t[j] = Math.Sin(Math.PI * ((double)(n - 2 * j) / (2.0 * n)));
        return t;
    }

    /// <summary>Clenshaw's recurrence for Σ c_k T_k(t).</summary>
    internal static double Clenshaw(double[] c, double t)
    {
        double b1 = 0, b2 = 0;
        var twoT = 2 * t;
        for (var k = c.Length - 1; k >= 1; k--)
        {
            var b0 = c[k] + twoT * b1 - b2;
            b2 = b1;
            b1 = b0;
        }
        return c[0] + t * b1 - b2;
    }

    /// <summary>Coefficients of the derivative in the normalized variable, from c′_{k−1} = c′_{k+1} + 2k c_k with c′_0 halved.</summary>
    private static double[] DerivativeCoefficients(double[] c)
    {
        var n = c.Length - 1;
        if (n == 0) return [0.0];
        var d = new double[n + 2];
        for (var k = n; k >= 1; k--) d[k - 1] = d[k + 1] + 2.0 * k * c[k];
        d[0] /= 2;
        return d[..n];
    }

    /// <summary>
    /// The DCT-I that takes values at t_j = cos(jπ/n), j = 0..n (n a power of two), to Chebyshev coefficients: the values are extended evenly to length 2n,
    /// transformed by the radix-2 FFT, and scaled (c_0 and c_n by 1/(2n), the rest by 1/n).
    /// </summary>
    internal static double[] ValuesToCoefficients(double[] values)
    {
        var n = values.Length - 1;
        if (n == 0) return [values[0]];
        var transformed = TransformOperations.RadixTwo(EvenExtension(values));
        var c = new double[n + 1];
        for (var k = 0; k <= n; k++) c[k] = transformed[k].Re / (k == 0 || k == n ? 2.0 * n : n);
        return c;
    }

    /// <summary>The inverse of <see cref="ValuesToCoefficients"/>: values at t_j = cos(jπ/n) of Σ c_k T_k, n + 1 a power of two plus one.</summary>
    private static double[] CoefficientsToValues(double[] c)
    {
        var n = c.Length - 1;
        if (n == 0) return [c[0]];
        var scaled = new double[n + 1];
        for (var k = 0; k <= n; k++) scaled[k] = k == 0 || k == n ? 2 * c[k] : c[k];
        var transformed = TransformOperations.RadixTwo(EvenExtension(scaled));
        var values = new double[n + 1];
        for (var j = 0; j <= n; j++) values[j] = transformed[j].Re / 2;
        return values;
    }

    private static (double Re, double Im)[] EvenExtension(double[] v)
    {
        var n = v.Length - 1;
        var extended = new (double Re, double Im)[2 * n];
        for (var j = 0; j <= n; j++) extended[j] = (v[j], 0);
        for (var j = 1; j < n; j++) extended[2 * n - j] = (v[j], 0);
        return extended;
    }

    private static double[] Pad(double[] c, int length)
    {
        var padded = new double[length];
        Array.Copy(c, padded, Math.Min(c.Length, length));
        return padded;
    }

    /// <summary>Chops a coefficient vector that is known to be exact up to rounding, padding it with zeros first so the chopping rule sees a plateau.</summary>
    private static double[] Simplify(double[] c)
    {
        var padded = Pad(c, Math.Max(17, (int)Math.Round(1.25 * c.Length + 5, MidpointRounding.AwayFromZero)));
        var cutoff = StandardChop(padded, Math.Pow(2, -52));
        return padded[..Math.Min(cutoff, c.Length)];
    }

    /// <summary>
    /// The chopping rule of Aurentz and Trefethen ("Chopping a Chebyshev series", ACM TOMS 43, 2017), translated from its one-based statement. Returns the
    /// number of coefficients to keep; a return equal to the input length means no plateau was found. Fewer than 17 coefficients are never chopped.
    /// </summary>
    internal static int StandardChop(IReadOnlyList<double> coefficients, double tol)
    {
        if (tol >= 1) return 1;
        var n = coefficients.Count;
        var cutoff = n;
        if (n < 17) return cutoff;

        // Step 1: a nonincreasing envelope of |c_k| that starts at 1.
        var envelope = new double[n];
        envelope[n - 1] = Math.Abs(coefficients[n - 1]);
        for (var j = n - 2; j >= 0; j--) envelope[j] = Math.Max(Math.Abs(coefficients[j]), envelope[j + 1]);
        if (envelope[0] == 0) return 1;
        var top = envelope[0];
        for (var j = 0; j < n; j++) envelope[j] /= top;

        // Step 2: the first point j − 1 that is followed by a plateau, a stretch over which the envelope falls by less than the ratio r. The ratio allowed
        // is larger when the envelope is already close to tol, so a plateau high above tol must be very flat.
        var plateauPoint = 0;
        var j2 = 0;
        for (var j = 2; j <= n; j++)
        {
            j2 = (int)Math.Round(1.25 * j + 5, MidpointRounding.AwayFromZero);
            if (j2 > n) return cutoff;
            var e1 = envelope[j - 1];
            var e2 = envelope[j2 - 1];
            var r = 3 * (1 - Math.Log(e1) / Math.Log(tol));
            if (e1 == 0 || e2 / e1 > r)
            {
                plateauPoint = j - 1;
                break;
            }
        }
        if (plateauPoint == 0) return cutoff;

        // Step 3: the cut is where the log envelope plus a line rising by −(1/3) log10(tol) over the first j2 entries is smallest, which may move it a
        // little either side of the plateau point to gain a digit cheaply.
        if (envelope[plateauPoint - 1] == 0) return plateauPoint;
        var floor = Math.Pow(tol, 7.0 / 6.0);
        var j3 = envelope.Count(e => e >= floor);
        if (j3 < j2)
        {
            j2 = j3 + 1;
            envelope[j2 - 1] = floor;
        }
        var rise = -Math.Log10(tol) / 3;
        var best = double.PositiveInfinity;
        var d = 1;
        for (var i = 1; i <= j2; i++)
        {
            var cc = Math.Log10(envelope[i - 1]) + rise * (i - 1) / (j2 - 1);
            if (cc < best) { best = cc; d = i; }
        }
        return Math.Max(d - 1, 1);
    }
}

/// <summary>
/// A function represented by Chebyshev series on adjacent pieces [x_0, x_1], [x_1, x_2], ..., as produced by construction with splitting.
/// </summary>
public sealed class PiecewiseChebyshev
{
    internal PiecewiseChebyshev(IReadOnlyList<ChebyshevSeries> pieces)
    {
        if (pieces.Count == 0) throw new ArgumentException("At least one piece is needed.", nameof(pieces));
        for (var i = 1; i < pieces.Count; i++)
            if (pieces[i].Lower != pieces[i - 1].Upper) throw new ArgumentException("The pieces must be adjacent and in order.", nameof(pieces));
        Pieces = [.. pieces];
        Breakpoints = [pieces[0].Lower, .. pieces.Select(static p => p.Upper)];
        Status = ApproximationStatuses.Weakest(pieces.Select(static p => p.Status));
    }

    /// <summary>The pieces in order.</summary>
    public ImmutableArray<ChebyshevSeries> Pieces { get; }

    /// <summary>The end points of the pieces, from the left end of the interval to the right end.</summary>
    public ImmutableArray<double> Breakpoints { get; }

    /// <summary>The weakest status of any piece.</summary>
    public ApproximationStatus Status { get; }

    /// <summary>Left end of the interval.</summary>
    public double Lower => Breakpoints[0];

    /// <summary>Right end of the interval.</summary>
    public double Upper => Breakpoints[^1];

    /// <summary>The value at x from the piece that contains it (the left piece at a shared breakpoint); NaN outside the interval.</summary>
    public double Evaluate(double x)
    {
        if (double.IsNaN(x) || x < Lower || x > Upper) return double.NaN;
        var (lo, hi) = (0, Pieces.Length - 1);
        while (lo < hi)
        {
            var mid = (lo + hi) / 2;
            if (x <= Pieces[mid].Upper) hi = mid; else lo = mid + 1;
        }
        return Pieces[lo].Evaluate(x);
    }

    /// <summary>The derivative of each piece.</summary>
    public PiecewiseChebyshev Derivative() => new(Pieces.Select(static p => p.Derivative()).ToArray());

    /// <summary>The integral over the whole interval, the sum over the pieces.</summary>
    public double DefiniteIntegral() => Pieces.Sum(static p => p.DefiniteIntegral());

    /// <summary>The largest |f(x)| over the pieces.</summary>
    public double MaxAbs() => Pieces.Max(static p => p.MaxAbs());

    /// <summary>The real roots of every piece, with a root at a shared breakpoint reported once.</summary>
    public ChebyshevRootSet Roots()
    {
        var roots = new List<double>();
        var multiple = new List<double>();
        var warnings = new List<string>();
        var statuses = new List<ApproximationStatus>();
        var tolerance = 0.0;
        foreach (var piece in Pieces)
        {
            var set = piece.Roots();
            statuses.Add(set.Status);
            warnings.AddRange(set.Warnings);
            tolerance = Math.Max(tolerance, set.EndpointTolerance);
            foreach (var x in set.Roots)
            {
                if (roots.Count > 0 && Math.Abs(x - roots[^1]) <= 2 * set.EndpointTolerance) continue;
                roots.Add(x);
                if (set.PossiblyMultiple.Contains(x)) multiple.Add(x);
            }
        }
        return new([.. roots], [.. multiple], tolerance, ApproximationStatuses.Weakest(statuses), [.. warnings]);
    }
}
