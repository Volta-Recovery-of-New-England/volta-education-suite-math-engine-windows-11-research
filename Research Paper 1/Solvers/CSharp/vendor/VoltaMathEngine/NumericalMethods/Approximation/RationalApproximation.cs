using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// An exact Padé table entry [m/n] of a power series with rational coefficients. The numerator and denominator are in lowest terms with Q(0) = 1, so
/// their degrees (<see cref="ReducedM"/>, <see cref="ReducedN"/>) can be below the requested ones. <see cref="MatchedOrder"/> is the k with
/// f − P/Q = O(x^k): the index of the first nonzero coefficient of f·Q − P, or one past the last supplied coefficient when every supplied one cancels
/// (<see cref="OrderBeyondData"/>). The entry lies in a block of the Padé table when the reduced type differs from the requested one or the order exceeds
/// m′ + n′ + 1; <see cref="BlockSize"/> is the side of that square block (a lower bound when the order runs past the data).
/// </summary>
public sealed record ExactPadeApproximant(
    ImmutableArray<Rational> Numerator,
    ImmutableArray<Rational> Denominator,
    int RequestedM,
    int RequestedN,
    int ReducedM,
    int ReducedN,
    int MatchedOrder,
    bool OrderBeyondData,
    bool MeetsOrder,
    bool NonNormal,
    int BlockSize,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    public bool IsRefused => Refusal is not null;

    /// <summary>P(x)/Q(x) in floating point.</summary>
    public double Evaluate(double x) => RationalApproximation.Horner(Numerator.Select(static c => c.ToDouble()).ToArray(), x)
        / RationalApproximation.Horner(Denominator.Select(static c => c.ToDouble()).ToArray(), x);
}

/// <summary>Poles with their residues, and zeros, of a rational function, found as generalized eigenvalues of a pencil.</summary>
public sealed record PoleZeroReport(ImmutableArray<Complex> Poles, ImmutableArray<Complex> Residues, ImmutableArray<Complex> Zeros, ApproximationStatus Status, string Message)
{
    public static PoleZeroReport Empty { get; } = new([], [], [], ApproximationStatus.Numerical, "There are no finite poles or zeros.");
}

/// <summary>
/// A floating-point Padé approximant from the SVD-based robust method: coefficients in ascending order with Q(0) = 1, the degrees after rank reduction and
/// trimming (<see cref="M"/>, <see cref="N"/>), and the poles, residues and zeros.
/// </summary>
public sealed record NumericalPadeApproximant(
    ImmutableArray<double> Numerator,
    ImmutableArray<double> Denominator,
    int RequestedM,
    int RequestedN,
    int M,
    int N,
    double Tolerance,
    PoleZeroReport PolesAndZeros,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    public bool IsRefused => Refusal is not null;

    public double Evaluate(double x) => RationalApproximation.Horner([.. Numerator], x) / RationalApproximation.Horner([.. Denominator], x);
}

/// <summary>
/// A rational approximant from the AAA algorithm in barycentric form r(z) = Σ wⱼfⱼ/(z − zⱼ) / Σ wⱼ/(z − zⱼ). It interpolates the data at the support
/// points. <see cref="SampleError"/> is the largest |F − r| over the supplied samples; it says nothing about the error between them.
/// </summary>
public sealed record AaaApproximant(
    ImmutableArray<Complex> Support,
    ImmutableArray<Complex> Values,
    ImmutableArray<Complex> Weights,
    int Degree,
    double SampleError,
    double Tolerance,
    int SampleCount,
    ImmutableArray<double> ErrorHistory,
    PoleZeroReport PolesAndZeros,
    ImmutableArray<Complex> PolesNearSamples,
    int DoubletsRemoved,
    int DoubletsRemaining,
    double CleanupTolerance,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    /// <summary>The label every AAA error figure carries.</summary>
    public const string ErrorLabel = "sample error: the largest deviation over the supplied points, not a bound between them";

    public bool IsRefused => Refusal is not null;

    public Complex Evaluate(Complex z) => RationalApproximation.Barycentric(Support, Values, Weights, z);

    public double Evaluate(double x) => Evaluate(new Complex(x, 0)).Real;
}

/// <summary>
/// Rational approximation. Padé approximants come from power series coefficients: exactly over the rationals by the linearized (Frobenius) system, with
/// common factors cancelled so that non-normal entries of the Padé table come back as their block's reduced approximant, or in floating point by the
/// SVD-based robust method of Gonnet, Güttel and Trefethen, which lowers the type until the Toeplitz block has full numerical rank. AAA (Nakatsukasa,
/// Sète and Trefethen) builds a barycentric approximant to samples on any real or complex point set by greedy support points and a Loewner least-squares
/// problem, then removes numerical Froissart doublets. Poles and zeros come from generalized eigenvalue pencils solved by QZ.
/// </summary>
public static class RationalApproximation
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>The largest Padé type m + n accepted.</summary>
    public const int MaximumPadeOrder = 200;

    /// <summary>The largest AAA degree accepted.</summary>
    public const int MaximumAaaDegree = 200;

    /// <summary>The largest AAA sample set accepted.</summary>
    public const int MaximumAaaSamples = 100_000;

    // ---- Exact Padé -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The [m/n] Padé table entry of the series Σ cₖxᵏ from at least m + n + 1 rational coefficients. The denominator coefficients q solve
    /// Σⱼ qⱼ c_{i−j} = 0 for i = m + 1, ..., m + n; any nonzero solution gives the same rational function, which is reduced to lowest terms and
    /// normalized to Q(0) = 1.
    /// </summary>
    public static ExactPadeApproximant PadeExact(IReadOnlyList<Rational> coefficients, int m, int n)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        if (m < 0 || n < 0)
            return ExactRefusal(m, n, ApproximationCodes.InvalidArgument, "The degrees m and n must be nonnegative.");
        if (m + n > MaximumPadeOrder)
            return ExactRefusal(m, n, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"m + n is limited to {MaximumPadeOrder}."));
        if (coefficients.Count < m + n + 1)
            return ExactRefusal(m, n, ApproximationCodes.InvalidArgument,
                string.Create(CultureInfo.InvariantCulture, $"The [{m}/{n}] approximant needs {m + n + 1} series coefficients; {coefficients.Count} were given."));

        Rational C(int k) => k < 0 || k >= coefficients.Count ? Rational.Zero : coefficients[k];

        // The n × (n + 1) Toeplitz system for q, solved by exact row reduction; the null vector puts 1 at the first free column.
        var rows = new Rational[n][];
        for (var i = 0; i < n; i++)
        {
            rows[i] = new Rational[n + 1];
            for (var j = 0; j <= n; j++) rows[i][j] = C(m + 1 + i - j);
        }
        var q = ExactNullVector(rows, n + 1);

        var p = new Rational[m + 1];
        for (var i = 0; i <= m; i++)
        {
            var sum = Rational.Zero;
            for (var j = 0; j <= Math.Min(i, n); j++) sum += q[j] * C(i - j);
            p[i] = sum;
        }

        var num = Trim(p);
        var den = Trim(q);
        var g = Gcd(num, den);
        if (g.Length > 1)
        {
            num = DivideExact(num, g);
            den = DivideExact(den, g);
        }
        if (den.Length == 0 || den[0] == Rational.Zero)
            return ExactRefusal(m, n, ApproximationCodes.PadeSingular,
                "After common factors are cancelled the denominator still vanishes at 0, so no approximant with Q(0) = 1 exists for this entry.");
        var lead = den[0];
        num = num.Select(c => c / lead).ToArray();
        den = den.Select(c => c / lead).ToArray();
        if (num.Length == 0) num = [Rational.Zero];

        // f·Q − P coefficient by coefficient over the supplied data.
        var order = coefficients.Count;
        for (var k = 0; k < coefficients.Count; k++)
        {
            var sum = Rational.Zero;
            for (var j = 0; j < den.Length && j <= k; j++) sum += den[j] * C(k - j);
            if (k < num.Length) sum -= num[k];
            if (sum != Rational.Zero) { order = k; break; }
        }
        var beyond = order == coefficients.Count;
        var reducedM = Degree(num);
        var reducedN = den.Length - 1;
        var meets = order >= m + n + 1;
        var blockSize = Math.Max(1, order - (reducedM + reducedN));
        var nonNormal = reducedM != m || reducedN != n || blockSize > 1;

        var notes = new List<string>();
        if (meets && !nonNormal)
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The [{m}/{n}] entry is normal: f − P/Q = O(x^{order}){(beyond ? " at least, as far as the supplied coefficients go" : "")}."));
        else
        {
            notes.Add(string.Create(CultureInfo.InvariantCulture,
                $"The [{m}/{n}] entry lies in a block of the Padé table: in lowest terms the approximant has type [{reducedM}/{reducedN}] and f − P/Q = O(x^{order}){(beyond ? " at least" : "")}, so the block has side {blockSize}{(beyond ? " or more" : "")} with corner [{reducedM}/{reducedN}]."));
            if (!meets)
                notes.Add(string.Create(CultureInfo.InvariantCulture,
                    $"No P/Q with Q(0) = 1 satisfies f·Q − P = O(x^{m + n + 1}); the returned function is the table entry, and it matches only through O(x^{order})."));
        }
        return new([.. num], [.. den], m, n, reducedM, reducedN, order, beyond, meets, nonNormal, blockSize, ApproximationStatus.Exact, null, string.Join(" ", notes));
    }

    /// <summary>Poles, residues and zeros of an exact Padé approximant, found in floating point from its coefficients.</summary>
    public static PoleZeroReport PolesAndZeros(ExactPadeApproximant pade)
    {
        ArgumentNullException.ThrowIfNull(pade);
        if (pade.IsRefused) return PoleZeroReport.Empty;
        return PolynomialRatioPolesAndZeros(pade.Numerator.Select(ToDouble).ToArray(), pade.Denominator.Select(ToDouble).ToArray());
    }

    // ---- Robust Padé ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The robust [m/n] Padé approximant from floating-point series coefficients (Gonnet, Güttel and Trefethen, as in Chebfun's padeapprox). With
    /// τ = tol·‖c‖₂ the Toeplitz block C = Z(m+2 : m+n+1, :) is tested for rank: while it has ρ &lt; n singular values above τ, the type is lowered to
    /// [m − (n − ρ) / ρ]. The denominator is the null vector of C, refined once by reweighting with diag(|b| + √ε); the numerator follows from the top rows.
    /// Leading and trailing coefficients of b below tol and trailing coefficients of a below τ are removed. tol = 0 turns the reduction off.
    /// </summary>
    public static NumericalPadeApproximant PadeRobust(IReadOnlyList<double> coefficients, int m, int n, double tolerance = 1e-14)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        if (m < 0 || n < 0 || tolerance < 0 || double.IsNaN(tolerance))
            return NumericRefusal(m, n, tolerance, ApproximationCodes.InvalidArgument, "The degrees must be nonnegative and the tolerance must be a nonnegative number.");
        if (m + n > MaximumPadeOrder)
            return NumericRefusal(m, n, tolerance, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"m + n is limited to {MaximumPadeOrder}."));
        if (coefficients.Any(static c => !double.IsFinite(c)))
            return NumericRefusal(m, n, tolerance, ApproximationCodes.NonFiniteValue, "Every series coefficient must be finite.");

        var requestedM = m;
        var requestedN = n;
        var c = new double[m + n + 1];
        for (var i = 0; i < c.Length && i < coefficients.Count; i++) c[i] = coefficients[i];
        var cNorm = Math.Sqrt(c.Sum(static x => x * x));
        var ts = tolerance * cNorm;
        var cInf = c.Max(Math.Abs);
        var notes = new List<string>();

        if (c.Take(m + 1).Select(Math.Abs).DefaultIfEmpty(0).Max() <= tolerance * cInf)
        {
            return new([0.0], [1.0], requestedM, requestedN, 0, 0, tolerance, PoleZeroReport.Empty, ApproximationStatus.Numerical, null,
                "The first m + 1 coefficients are negligible relative to the rest, so the approximant is 0.");
        }

        double[] a;
        double[] b;
        double Z(int i, int j) => i - j >= 0 && i - j < c.Length ? c[i - j] : 0;
        while (true)
        {
            if (m < 0)
                return NumericRefusal(requestedM, requestedN, tolerance, ApproximationCodes.PadeSingular,
                    "The Toeplitz system stays rank deficient until the numerator degree would be negative, so no reduced approximant exists at this tolerance.");
            if (n == 0)
            {
                a = c.Take(m + 1).ToArray();
                b = [1.0];
                break;
            }
            var block = new double[n, n + 1];
            for (var i = 0; i < n; i++)
                for (var j = 0; j <= n; j++) block[i, j] = Z(m + 1 + i, j);
            var (_, singular) = MinimumRightSingularVector(block, n, n + 1);
            // the padded square matrix carries one extra zero singular value; C itself has n of them
            var rho = singular.Take(n).Count(s => s > ts);
            if (rho == n)
            {
                var (nullVector, _) = MinimumRightSingularVector(block, n, n + 1);
                var weights = nullVector.Select(static x => Math.Abs(x) + Math.Sqrt(Eps)).ToArray();
                var scaled = new double[n, n + 1];
                for (var i = 0; i < n; i++)
                    for (var j = 0; j <= n; j++) scaled[i, j] = block[i, j] * weights[j];
                var (refined, _) = MinimumRightSingularVector(scaled, n, n + 1);
                b = refined.Select((x, j) => x * weights[j]).ToArray();
                var norm = Math.Sqrt(b.Sum(static x => x * x));
                b = b.Select(x => x / norm).ToArray();
                a = new double[m + 1];
                for (var i = 0; i <= m; i++)
                {
                    double sum = 0;
                    for (var j = 0; j <= n; j++) sum += Z(i, j) * b[j];
                    a[i] = sum;
                }
                break;
            }
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The Toeplitz block for [{m}/{n}] has numerical rank {rho}, so the type is lowered to [{m - (n - rho)}/{rho}]."));
            m -= n - rho;
            n = rho;
        }

        if (b.Length > 1)
        {
            var first = Array.FindIndex(b, x => Math.Abs(x) > tolerance);
            if (first < 0) first = 0;
            b = b.Skip(first).ToArray();
            a = a.Skip(first).ToArray();
            var lastB = Array.FindLastIndex(b, x => Math.Abs(x) > tolerance);
            b = b.Take(Math.Max(lastB, 0) + 1).ToArray();
        }
        var lastA = Array.FindLastIndex(a, x => Math.Abs(x) > ts);
        a = lastA < 0 ? [0.0] : a.Take(lastA + 1).ToArray();
        var b0 = b[0];
        a = a.Select(x => x / b0).ToArray();
        b = b.Select(x => x / b0).ToArray();

        var poles = PolynomialRatioPolesAndZeros(a, b);
        if (a.Length - 1 != requestedM || b.Length - 1 != requestedN)
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"After rank reduction and trimming the approximant has type [{a.Length - 1}/{b.Length - 1}]."));
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Tolerance {tolerance:G3} relative to ‖c‖₂ = {cNorm:G6}."));
        return new([.. a], [.. b], requestedM, requestedN, a.Length - 1, b.Length - 1, tolerance, poles,
            ApproximationStatuses.Weakest(ApproximationStatus.Numerical, poles.Status), null, string.Join(" ", notes));
    }

    // ---- AAA -------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>AAA on real samples.</summary>
    public static AaaApproximant Aaa(IReadOnlyList<double> points, IReadOnlyList<double> values, double tolerance = 1e-13, int maximumDegree = 99,
        bool cleanup = true, double cleanupTolerance = 1e-13)
    {
        ArgumentNullException.ThrowIfNull(points);
        ArgumentNullException.ThrowIfNull(values);
        return Aaa(points.Select(static x => new Complex(x, 0)).ToArray(), values.Select(static x => new Complex(x, 0)).ToArray(), tolerance, maximumDegree, cleanup, cleanupTolerance);
    }

    /// <summary>
    /// AAA (Nakatsukasa, Sète and Trefethen), following Chebfun's aaa: start from R = mean(F); at each step add the sample with the largest |F − R| as a
    /// support point, take the weights as the right singular vector of the Loewner matrix (rows at the remaining samples) for the smallest singular value,
    /// with columns scaled to unit norm once the matrix is ill conditioned, and stop when max |F − R| ≤ tol·‖F‖∞ or the degree limit is reached. Samples with
    /// non-finite values are dropped and repeated points keep their first value. Cleanup removes, in one pass, the support point nearest each pole whose
    /// |residue| / (distance to the nearest sample) is below cleanupTolerance times the geometric mean of the nonzero |F|, and recomputes the weights by SVD
    /// with the removed points returned to the sample set.
    /// </summary>
    public static AaaApproximant Aaa(IReadOnlyList<Complex> points, IReadOnlyList<Complex> values, double tolerance = 1e-13, int maximumDegree = 99,
        bool cleanup = true, double cleanupTolerance = 1e-13)
    {
        ArgumentNullException.ThrowIfNull(points);
        ArgumentNullException.ThrowIfNull(values);
        if (points.Count != values.Count)
            return AaaRefusal(ApproximationCodes.InvalidArgument, "The points and values must have the same length.", tolerance, cleanupTolerance);
        if (tolerance < 0 || double.IsNaN(tolerance) || cleanupTolerance < 0 || double.IsNaN(cleanupTolerance))
            return AaaRefusal(ApproximationCodes.InvalidArgument, "The tolerances must be nonnegative numbers.", tolerance, cleanupTolerance);
        if (maximumDegree < 0 || maximumDegree > MaximumAaaDegree)
            return AaaRefusal(ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"The degree limit must be between 0 and {MaximumAaaDegree}."), tolerance, cleanupTolerance);
        if (points.Count > MaximumAaaSamples)
            return AaaRefusal(ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"At most {MaximumAaaSamples} samples are accepted."), tolerance, cleanupTolerance);
        if (points.Any(static z => !IsFinite(z)))
            return AaaRefusal(ApproximationCodes.NonFiniteValue, "Every sample point must be finite.", tolerance, cleanupTolerance);

        var notes = new List<string>();
        var seen = new HashSet<Complex>();
        var zList = new List<Complex>();
        var fList = new List<Complex>();
        var dropped = 0;
        var repeated = 0;
        for (var i = 0; i < points.Count; i++)
        {
            if (!IsFinite(values[i])) { dropped++; continue; }
            if (!seen.Add(points[i])) { repeated++; continue; }
            zList.Add(points[i]);
            fList.Add(values[i]);
        }
        if (dropped > 0) notes.Add(string.Create(CultureInfo.InvariantCulture, $"{dropped} samples with non-finite values were dropped."));
        if (repeated > 0) notes.Add(string.Create(CultureInfo.InvariantCulture, $"{repeated} repeated points were dropped."));
        if (zList.Count == 0)
            return AaaRefusal(ApproximationCodes.InvalidArgument, "No usable samples remain.", tolerance, cleanupTolerance);

        var zAll = zList.ToArray();
        var fAll = fList.ToArray();
        var count = zAll.Length;
        var fInf = fAll.Max(Complex.Abs);
        var absTol = tolerance * fInf;
        var real = zAll.All(static z => z.Imaginary == 0) && fAll.All(static f => f.Imaginary == 0);

        var remaining = Enumerable.Range(0, count).ToList();
        var r = Enumerable.Repeat(fAll.Aggregate(Complex.Zero, static (s, x) => s + x) / count, count).ToArray();
        var support = new List<int>();
        var cauchy = new List<Complex[]>();
        var weights = Array.Empty<Complex>();
        var history = new List<double>();
        var scaleColumns = false;
        var converged = false;
        var maxSteps = Math.Min(maximumDegree + 1, count);
        for (var step = 1; step <= maxSteps; step++)
        {
            var pick = remaining.MaxBy(i => Complex.Abs(fAll[i] - r[i]));
            support.Add(pick);
            remaining.Remove(pick);
            var column = new Complex[count];
            for (var i = 0; i < count; i++) column[i] = i == pick ? Complex.Zero : 1 / (zAll[i] - zAll[pick]);
            cauchy.Add(column);

            weights = LoewnerWeights(zAll, fAll, remaining, support, cauchy, real, ref scaleColumns);
            r = EvaluateOnSamples(fAll, support, cauchy, weights, remaining, count);
            var err = Enumerable.Range(0, count).Max(i => Complex.Abs(fAll[i] - r[i]));
            history.Add(err);
            if (err <= absTol) { converged = true; break; }
        }

        var supportZ = support.Select(i => zAll[i]).ToArray();
        var supportF = support.Select(i => fAll[i]).ToArray();
        DropZeroWeights(ref supportZ, ref supportF, ref weights);
        var prz = BarycentricPolesAndZeros(supportZ, supportF, weights);

        var removed = 0;
        var gm = GeometricMeanNonzero(fAll);
        if (cleanup && supportZ.Length > 1)
        {
            var spurious = Spurious(prz, zAll, gm, cleanupTolerance);
            if (spurious.Count > 0)
            {
                var keepZ = supportZ.ToList();
                var keepF = supportF.ToList();
                foreach (var pole in spurious)
                {
                    if (keepZ.Count <= 1) break;
                    var nearest = Enumerable.Range(0, keepZ.Count).MinBy(j => Complex.Abs(keepZ[j] - pole));
                    keepZ.RemoveAt(nearest);
                    keepF.RemoveAt(nearest);
                    removed++;
                }
                supportZ = [.. keepZ];
                supportF = [.. keepF];
                var keepSet = new HashSet<Complex>(supportZ);
                var sampleIdx = Enumerable.Range(0, count).Where(i => !keepSet.Contains(zAll[i])).ToList();
                weights = CleanupWeights(zAll, fAll, sampleIdx, supportZ, supportF, real);
                DropZeroWeights(ref supportZ, ref supportF, ref weights);
                prz = BarycentricPolesAndZeros(supportZ, supportF, weights);
                notes.Add(string.Create(CultureInfo.InvariantCulture, $"Cleanup removed {removed} support points next to spurious poles and recomputed the weights."));
            }
        }

        var sampleError = 0.0;
        for (var i = 0; i < count; i++) sampleError = Math.Max(sampleError, Complex.Abs(fAll[i] - Barycentric(supportZ, supportF, weights, zAll[i])));
        var leftover = Spurious(prz, zAll, gm, cleanupTolerance).Count;

        // A pole closer to a sample than the widest gap between neighbouring samples sits inside the sampled region.
        var gap = WidestNeighbourGap(zAll);
        var near = prz.Poles.Where(p => zAll.Min(z => Complex.Abs(z - p)) <= gap).ToImmutableArray();

        var status = ApproximationStatuses.Weakest(ApproximationStatus.Estimate, prz.Status);
        if (!converged)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.ResourceLimited);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The degree limit {maximumDegree} was reached before the sample error fell to {absTol:G3}."));
        }
        if (near.Length > 0)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"{near.Length} poles lie inside the sampled region; between the samples the approximant is unbounded near them."));
        }
        if (leftover > 0)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"{leftover} poles still have residues below the doublet threshold{(cleanup ? " after cleanup" : "; cleanup was off")}."));
        }
        notes.Insert(0, string.Create(CultureInfo.InvariantCulture,
            $"Degree {supportZ.Length - 1} from {count} samples; sample error {sampleError:G3} against the target {absTol:G3} (tol {tolerance:G3} times max |F|). The error is a sample error: it is the largest deviation over the supplied points and is not a bound between them."));
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Doublet threshold: |residue| / distance to the nearest sample below {cleanupTolerance:G3} times the geometric mean of |F| ({gm:G3})."));
        return new([.. supportZ], [.. supportF], [.. weights], supportZ.Length - 1, sampleError, tolerance, count, [.. history], prz, near, removed, leftover,
            cleanupTolerance, status, null, string.Join(" ", notes));
    }

    // ---- Shared numerics -------------------------------------------------------------------------------------------------------------------------

    internal static double Horner(double[] ascending, double x)
    {
        double s = 0;
        for (var i = ascending.Length - 1; i >= 0; i--) s = s * x + ascending[i];
        return s;
    }

    private static Complex Horner(double[] ascending, Complex x)
    {
        var s = Complex.Zero;
        for (var i = ascending.Length - 1; i >= 0; i--) s = s * x + ascending[i];
        return s;
    }

    internal static Complex Barycentric(IReadOnlyList<Complex> support, IReadOnlyList<Complex> values, IReadOnlyList<Complex> weights, Complex z)
    {
        Complex num = 0, den = 0;
        for (var j = 0; j < support.Count; j++)
        {
            if (z == support[j]) return values[j];
            var c = weights[j] / (z - support[j]);
            num += c * values[j];
            den += c;
        }
        if (double.IsInfinity(z.Real) || double.IsInfinity(z.Imaginary))
        {
            Complex sw = 0, swf = 0;
            for (var j = 0; j < support.Count; j++) { sw += weights[j]; swf += weights[j] * values[j]; }
            return swf / sw;
        }
        return num / den;
    }

    /// <summary>
    /// Roots of Σ aₖxᵏ as the finite eigenvalues of the companion pencil λB − A with B = diag(a_d, 1, ..., 1), so the leading coefficient is never divided.
    /// </summary>
    internal static (Complex[] Roots, ApproximationStatus Status, string Note) PolynomialRoots(double[] ascending)
    {
        var a = ascending.ToArray();
        var d = Array.FindLastIndex(a, static x => x != 0);
        if (d <= 0) return ([], ApproximationStatus.Numerical, "");
        var zeroRoots = Array.FindIndex(a, static x => x != 0);
        var reduced = a.Skip(zeroRoots).Take(d - zeroRoots + 1).ToArray();
        var degree = reduced.Length - 1;
        var roots = new List<Complex>(Enumerable.Repeat(Complex.Zero, zeroRoots));
        if (degree == 0) return ([.. roots], ApproximationStatus.Numerical, "");
        if (degree == 1)
        {
            roots.Add(-reduced[0] / reduced[1]);
            return ([.. roots], ApproximationStatus.Numerical, "");
        }
        var scale = reduced.Max(Math.Abs);
        var am = new Complex[degree, degree];
        var bm = new Complex[degree, degree];
        for (var j = 0; j < degree; j++) am[0, j] = -reduced[degree - 1 - j] / scale;
        for (var i = 1; i < degree; i++) am[i, i - 1] = 1;
        bm[0, 0] = reduced[degree] / scale;
        for (var i = 1; i < degree; i++) bm[i, i] = 1;
        var qz = GeneralizedEigen.Qz(am, bm);
        if (qz.IsRefused) return ([.. roots], ApproximationStatus.Unverified, qz.Message);
        roots.AddRange(qz.Pairs.Where(static p => !p.Infinite).Select(static p => p.Eigenvalue!.Value));
        return ([.. roots], qz.Status, "");
    }

    private static PoleZeroReport PolynomialRatioPolesAndZeros(double[] numerator, double[] denominator)
    {
        var (poles, poleStatus, poleNote) = PolynomialRoots(denominator);
        var (zeros, zeroStatus, zeroNote) = PolynomialRoots(numerator);
        var derivative = denominator.Skip(1).Select((c, k) => c * (k + 1)).ToArray();
        var residues = poles.Select(p => Horner(numerator, p) / Horner(derivative, p)).ToImmutableArray();
        var message = string.Join(" ", new[]
        {
            string.Create(CultureInfo.InvariantCulture, $"{poles.Length} poles and {zeros.Length} zeros from companion pencils solved by QZ; residues P(p)/Q′(p) assume simple poles."),
            poleNote, zeroNote,
        }.Where(static s => s.Length > 0));
        return new([.. poles], residues, [.. zeros], ApproximationStatuses.Weakest(poleStatus, zeroStatus), message);
    }

    /// <summary>
    /// Poles and zeros of a barycentric rational function from the (m + 1) × (m + 1) arrowhead pencils [0 wᵀ; 1 diag(z)] and [0 (w∘f)ᵀ; 1 diag(z)]
    /// against diag(0, 1, ..., 1), whose two infinite eigenvalues are discarded. Residues are N(p) / D′(p) from the barycentric sums.
    /// </summary>
    private static PoleZeroReport BarycentricPolesAndZeros(Complex[] z, Complex[] f, Complex[] w)
    {
        var m = z.Length;
        if (m <= 1) return PoleZeroReport.Empty;
        var poles = ArrowheadEigenvalues(z, w, out var poleStatus);
        var zeros = ArrowheadEigenvalues(z, w.Select((x, j) => x * f[j]).ToArray(), out var zeroStatus);
        var residues = poles.Select(p =>
        {
            Complex n = 0, dd = 0;
            for (var j = 0; j < m; j++)
            {
                var inv = 1 / (p - z[j]);
                n += inv * w[j] * f[j];
                dd -= inv * inv * w[j];
            }
            return n / dd;
        }).ToImmutableArray();
        return new([.. poles], residues, [.. zeros], ApproximationStatuses.Weakest(poleStatus, zeroStatus),
            string.Create(CultureInfo.InvariantCulture, $"{poles.Length} poles and {zeros.Length} zeros from arrowhead pencils of size {m + 1} solved by QZ."));
    }

    private static Complex[] ArrowheadEigenvalues(Complex[] z, Complex[] top, out ApproximationStatus status)
    {
        var m = z.Length;
        var scale = top.Max(Complex.Abs);
        if (scale == 0) { status = ApproximationStatus.Numerical; return []; }
        var e = new Complex[m + 1, m + 1];
        var b = new Complex[m + 1, m + 1];
        for (var j = 0; j < m; j++)
        {
            e[0, j + 1] = top[j] / scale;
            e[j + 1, 0] = 1;
            e[j + 1, j + 1] = z[j];
            b[j + 1, j + 1] = 1;
        }
        var qz = GeneralizedEigen.Qz(e, b);
        status = qz.IsRefused ? ApproximationStatus.Unverified : qz.Status;
        return qz.Pairs.Where(static p => !p.Infinite).Select(static p => p.Eigenvalue!.Value).Where(IsFinite).ToArray();
    }

    private static Complex[] LoewnerWeights(Complex[] z, Complex[] f, List<int> rowsIdx, List<int> support, List<Complex[]> cauchy, bool real, ref bool scaleColumns)
    {
        var m = support.Count;
        if (rowsIdx.Count == 0) return Enumerable.Repeat(new Complex(1 / Math.Sqrt(m), 0), m).ToArray();
        var a = new Complex[rowsIdx.Count, m];
        for (var k = 0; k < m; k++)
        {
            var fj = f[support[k]];
            for (var i = 0; i < rowsIdx.Count; i++) a[i, k] = (f[rowsIdx[i]] - fj) * cauchy[k][rowsIdx[i]];
        }
        return MinimumVectorWithScaling(a, rowsIdx.Count, m, real, ref scaleColumns);
    }

    private static Complex[] CleanupWeights(Complex[] z, Complex[] f, List<int> rowsIdx, Complex[] supportZ, Complex[] supportF, bool real)
    {
        var m = supportZ.Length;
        var a = new Complex[rowsIdx.Count, m];
        for (var k = 0; k < m; k++)
            for (var i = 0; i < rowsIdx.Count; i++)
                a[i, k] = (f[rowsIdx[i]] - supportF[k]) / (z[rowsIdx[i]] - supportZ[k]);
        var scale = false;
        return MinimumVectorWithScaling(a, rowsIdx.Count, m, real, ref scale);
    }

    private static Complex[] MinimumVectorWithScaling(Complex[,] a, int rows, int cols, bool real, ref bool scaleColumns)
    {
        if (!scaleColumns)
        {
            var (v, s) = ComplexMinimumRightSingularVector(a, rows, cols, real);
            var smallest = s.Length >= cols ? s[cols - 1] : 0;
            if (s.Length == 0 || smallest <= 0 || s[0] / smallest <= 1 / (3 * Eps)) return v;
            scaleColumns = true;
        }
        var norms = new double[cols];
        for (var k = 0; k < cols; k++)
        {
            double sum = 0;
            for (var i = 0; i < rows; i++) sum += Complex.Abs(a[i, k]) * Complex.Abs(a[i, k]);
            norms[k] = sum > 0 ? Math.Sqrt(sum) : 1;
        }
        var scaled = new Complex[rows, cols];
        for (var i = 0; i < rows; i++)
            for (var k = 0; k < cols; k++) scaled[i, k] = a[i, k] / norms[k];
        var (w, _) = ComplexMinimumRightSingularVector(scaled, rows, cols, real);
        var result = w.Select((x, k) => x / norms[k]).ToArray();
        var len = Math.Sqrt(result.Sum(static x => x.Real * x.Real + x.Imaginary * x.Imaginary));
        return result.Select(x => x / len).ToArray();
    }

    /// <summary>
    /// The right singular vector for the smallest singular value of a complex matrix, and its singular values in descending order. A complex matrix goes
    /// through its real embedding [Re −Im; Im Re], whose singular values are those of the matrix, each twice; any unit vector of the doubled smallest pair
    /// gives a minimizing complex vector.
    /// </summary>
    private static (Complex[] Vector, double[] Singular) ComplexMinimumRightSingularVector(Complex[,] a, int rows, int cols, bool real)
    {
        if (real)
        {
            var ar = new double[rows, cols];
            for (var i = 0; i < rows; i++)
                for (var k = 0; k < cols; k++) ar[i, k] = a[i, k].Real;
            var (v, s) = MinimumRightSingularVector(ar, rows, cols);
            return (v.Select(static x => new Complex(x, 0)).ToArray(), s);
        }
        var embedded = new double[2 * rows, 2 * cols];
        for (var i = 0; i < rows; i++)
            for (var k = 0; k < cols; k++)
            {
                var x = a[i, k];
                embedded[i, k] = x.Real;
                embedded[i, k + cols] = -x.Imaginary;
                embedded[i + rows, k] = x.Imaginary;
                embedded[i + rows, k + cols] = x.Real;
            }
        var (ve, se) = MinimumRightSingularVector(embedded, 2 * rows, 2 * cols);
        var vector = new Complex[cols];
        for (var k = 0; k < cols; k++) vector[k] = new Complex(ve[k], ve[k + cols]);
        var norm = Math.Sqrt(vector.Sum(static x => x.Real * x.Real + x.Imaginary * x.Imaginary));
        return (vector.Select(x => x / norm).ToArray(), se.Where((_, i) => i % 2 == 0).ToArray());
    }

    /// <summary>
    /// The right singular vector for the smallest singular value of a real matrix, and all singular values in descending order. A tall matrix is first
    /// reduced to its triangular factor by Householder reflections (same singular values and right vectors); a wide one is padded with zero rows so that
    /// the null vector is part of the computed basis.
    /// </summary>
    internal static (double[] Vector, double[] Singular) MinimumRightSingularVector(double[,] a, int rows, int cols)
    {
        double[,] square;
        if (rows > cols) square = HouseholderR(a, rows, cols);
        else
        {
            square = new double[cols, cols];
            for (var i = 0; i < rows; i++)
                for (var k = 0; k < cols; k++) square[i, k] = a[i, k];
        }
        var (sv, v) = RelativeJacobi(square, cols);
        var index = Array.IndexOf(sv, sv.Min());
        var vector = new double[cols];
        for (var i = 0; i < cols; i++) vector[i] = v[i, index];
        return (vector, sv.OrderByDescending(static x => x).ToArray());
    }

    /// <summary>
    /// One-sided Jacobi SVD of a small square matrix with a relative stopping test: a column pair is left alone only when |aᵢ·aⱼ| ≤ ε‖aᵢ‖‖aⱼ‖, so the
    /// smallest singular vectors are resolved to the accuracy of their own size and not of the largest column's. That accuracy is what the Loewner and
    /// Toeplitz null vectors need.
    /// </summary>
    private static (double[] Singular, double[,] V) RelativeJacobi(double[,] a, int n)
    {
        var u = (double[,])a.Clone();
        var v = new double[n, n];
        for (var i = 0; i < n; i++) v[i, i] = 1;
        for (var sweep = 0; sweep < 80; sweep++)
        {
            var rotated = false;
            for (var p = 0; p < n - 1; p++)
                for (var q = p + 1; q < n; q++)
                {
                    double alpha = 0, beta = 0, gamma = 0;
                    for (var i = 0; i < n; i++) { alpha += u[i, p] * u[i, p]; beta += u[i, q] * u[i, q]; gamma += u[i, p] * u[i, q]; }
                    if (gamma == 0 || Math.Abs(gamma) <= Eps * Math.Sqrt(alpha * beta)) continue;
                    rotated = true;
                    var zeta = (beta - alpha) / (2 * gamma);
                    var t = Math.Sign(zeta == 0 ? 1 : zeta) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    var c = 1 / Math.Sqrt(1 + t * t);
                    var s = c * t;
                    for (var i = 0; i < n; i++) { var (x, y) = (u[i, p], u[i, q]); u[i, p] = c * x - s * y; u[i, q] = s * x + c * y; }
                    for (var i = 0; i < n; i++) { var (x, y) = (v[i, p], v[i, q]); v[i, p] = c * x - s * y; v[i, q] = s * x + c * y; }
                }
            if (!rotated) break;
        }
        var sigma = new double[n];
        for (var j = 0; j < n; j++)
        {
            double sum = 0;
            for (var i = 0; i < n; i++) sum += u[i, j] * u[i, j];
            sigma[j] = Math.Sqrt(sum);
        }
        return (sigma, v);
    }

    private static double[,] HouseholderR(double[,] a, int rows, int cols)
    {
        var w = (double[,])a.Clone();
        for (var k = 0; k < cols; k++)
        {
            double norm = 0;
            for (var i = k; i < rows; i++) norm += w[i, k] * w[i, k];
            norm = Math.Sqrt(norm);
            if (norm == 0) continue;
            var alpha = w[k, k] > 0 ? -norm : norm;
            var v = new double[rows - k];
            for (var i = k; i < rows; i++) v[i - k] = w[i, k];
            v[0] -= alpha;
            var vv = v.Sum(static x => x * x);
            if (vv == 0) continue;
            for (var j = k; j < cols; j++)
            {
                double dot = 0;
                for (var i = k; i < rows; i++) dot += v[i - k] * w[i, j];
                var f = 2 * dot / vv;
                for (var i = k; i < rows; i++) w[i, j] -= f * v[i - k];
            }
        }
        var r = new double[cols, cols];
        for (var i = 0; i < cols; i++)
            for (var j = i; j < cols; j++) r[i, j] = w[i, j];
        return r;
    }

    private static Complex[] EvaluateOnSamples(Complex[] f, List<int> support, List<Complex[]> cauchy, Complex[] w, List<int> remaining, int count)
    {
        var r = (Complex[])f.Clone();
        foreach (var i in remaining)
        {
            Complex n = 0, d = 0;
            for (var k = 0; k < support.Count; k++)
            {
                if (w[k] == Complex.Zero) continue;
                var c = cauchy[k][i] * w[k];
                n += c * f[support[k]];
                d += c;
            }
            var value = n / d;
            r[i] = IsFinite(value) ? value : f[i];
        }
        return r;
    }

    private static void DropZeroWeights(ref Complex[] z, ref Complex[] f, ref Complex[] w)
    {
        var (zz, ff, ww) = (z, f, w);
        var keep = Enumerable.Range(0, ww.Length).Where(i => ww[i] != Complex.Zero).ToArray();
        if (keep.Length == ww.Length || keep.Length == 0) return;
        z = keep.Select(i => zz[i]).ToArray();
        f = keep.Select(i => ff[i]).ToArray();
        w = keep.Select(i => ww[i]).ToArray();
    }

    private static List<Complex> Spurious(PoleZeroReport prz, Complex[] samples, double gm, double tol)
    {
        var list = new List<Complex>();
        for (var i = 0; i < prz.Poles.Length; i++)
        {
            var distance = samples.Min(z => Complex.Abs(z - prz.Poles[i]));
            if (Complex.Abs(prz.Residues[i]) / distance < tol * gm) list.Add(prz.Poles[i]);
        }
        return list;
    }

    private static double GeometricMeanNonzero(Complex[] f)
    {
        var nonzero = f.Select(Complex.Abs).Where(static x => x > 0).ToArray();
        return nonzero.Length == 0 ? 0 : Math.Exp(nonzero.Average(Math.Log));
    }

    private static double WidestNeighbourGap(Complex[] z)
    {
        if (z.Length < 2) return 0;
        if (z.All(static x => x.Imaginary == 0))
        {
            var sorted = z.Select(static x => x.Real).OrderBy(static x => x).ToArray();
            return Enumerable.Range(1, sorted.Length - 1).Max(i => sorted[i] - sorted[i - 1]);
        }
        // nearest-neighbour distances by brute force for general point sets, capped to keep the cost bounded
        var limit = Math.Min(z.Length, 4000);
        double widest = 0;
        for (var i = 0; i < limit; i++)
        {
            var best = double.PositiveInfinity;
            for (var j = 0; j < z.Length; j++)
                if (j != i) best = Math.Min(best, Complex.Abs(z[i] - z[j]));
            widest = Math.Max(widest, best);
        }
        return widest;
    }

    private static bool IsFinite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    private static double ToDouble(Rational r) => r.ToDouble();

    // ---- Exact polynomial arithmetic --------------------------------------------------------------------------------------------------------------

    private static Rational[] ExactNullVector(Rational[][] rows, int cols)
    {
        var m = rows.Select(static r => r.ToArray()).ToArray();
        var pivotCols = new List<int>();
        var rank = 0;
        for (var col = 0; col < cols && rank < m.Length; col++)
        {
            var pivot = -1;
            for (var i = rank; i < m.Length; i++) if (m[i][col] != Rational.Zero) { pivot = i; break; }
            if (pivot < 0) continue;
            (m[rank], m[pivot]) = (m[pivot], m[rank]);
            var inv = Rational.One / m[rank][col];
            for (var j = 0; j < cols; j++) m[rank][j] *= inv;
            for (var i = 0; i < m.Length; i++)
            {
                if (i == rank || m[i][col] == Rational.Zero) continue;
                var factor = m[i][col];
                for (var j = 0; j < cols; j++) m[i][j] -= factor * m[rank][j];
            }
            pivotCols.Add(col);
            rank++;
        }
        var free = Enumerable.Range(0, cols).First(c => !pivotCols.Contains(c));
        var x = Enumerable.Repeat(Rational.Zero, cols).ToArray();
        x[free] = Rational.One;
        for (var r = 0; r < pivotCols.Count; r++) x[pivotCols[r]] = -m[r][free];
        return x;
    }

    private static Rational[] Trim(Rational[] p)
    {
        var last = Array.FindLastIndex(p, static c => c != Rational.Zero);
        return p.Take(last + 1).ToArray();
    }

    private static int Degree(Rational[] p) => Math.Max(0, Array.FindLastIndex(p, static c => c != Rational.Zero));

    private static Rational[] Gcd(Rational[] a, Rational[] b)
    {
        var x = Trim(a);
        var y = Trim(b);
        if (x.Length == 0) return y.Length == 0 ? [Rational.One] : Monic(y);
        while (y.Length > 0)
        {
            var r = Remainder(x, y);
            x = y;
            y = r;
        }
        return Monic(x);
    }

    private static Rational[] Monic(Rational[] p)
    {
        var lead = p[^1];
        return p.Select(c => c / lead).ToArray();
    }

    private static Rational[] Remainder(Rational[] a, Rational[] b)
    {
        var r = a.ToArray();
        var db = b.Length - 1;
        for (var k = r.Length - 1; k >= db; k--)
        {
            if (r[k] == Rational.Zero) continue;
            var factor = r[k] / b[db];
            for (var j = 0; j <= db; j++) r[k - db + j] -= factor * b[j];
        }
        return Trim(r.Take(Math.Max(db, 0)).ToArray());
    }

    private static Rational[] DivideExact(Rational[] a, Rational[] b)
    {
        var r = Trim(a).ToArray();
        if (r.Length == 0) return [];
        var db = b.Length - 1;
        var q = new Rational[Math.Max(r.Length - db, 1)];
        for (var i = 0; i < q.Length; i++) q[i] = Rational.Zero;
        for (var k = r.Length - 1; k >= db; k--)
        {
            var factor = r[k] / b[db];
            q[k - db] = factor;
            for (var j = 0; j <= db; j++) r[k - db + j] -= factor * b[j];
        }
        return q;
    }

    private static ExactPadeApproximant ExactRefusal(int m, int n, string code, string message) =>
        new([], [], m, n, 0, 0, 0, false, false, false, 0, ApproximationStatus.Unverified, code, message);

    private static NumericalPadeApproximant NumericRefusal(int m, int n, double tol, string code, string message) =>
        new([], [], m, n, 0, 0, tol, PoleZeroReport.Empty, ApproximationStatus.Unverified, code, message);

    private static AaaApproximant AaaRefusal(string code, string message, double tol, double cleanupTol) =>
        new([], [], [], 0, double.NaN, tol, 0, [], PoleZeroReport.Empty, [], 0, 0, cleanupTol, ApproximationStatus.Unverified, code, message);
}
