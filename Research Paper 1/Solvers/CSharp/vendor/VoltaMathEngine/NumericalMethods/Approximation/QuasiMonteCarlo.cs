namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>The point set a quasi-Monte Carlo request asks for.</summary>
public enum QmcMethod
{
    /// <summary>Sobol' points with the Joe and Kuo direction numbers, in Gray-code order.</summary>
    Sobol,
    /// <summary>Halton points: the radical inverse of the point index in the first d primes.</summary>
    Halton,
    /// <summary>A rank-1 lattice rule whose generating vector is found component by component.</summary>
    Lattice,
    /// <summary>Plain Monte Carlo. Needs a random number generator provider, which this engine does not have, so it is always refused.</summary>
    MonteCarlo,
    /// <summary>Sobol' points with Owen scrambling. Needs a random number generator provider, so it is always refused.</summary>
    ScrambledSobol,
    /// <summary>A lattice rule with a random shift. Needs a random number generator provider, so it is always refused.</summary>
    RandomShiftLattice,
}

/// <summary>How the unit cube is carried onto the integration region.</summary>
public enum QmcIntervalKind
{
    /// <summary>No mapping was made, because the request was refused.</summary>
    None,
    /// <summary>The affine map x_j = a_j + (b_j - a_j) u_j from [0, 1)^d onto the box [a, b].</summary>
    AffineUnitCube,
}

/// <summary>Settings for <see cref="QuasiMonteCarlo.Integrate"/>.</summary>
/// <param name="IncludeZeroPoint">
/// Sobol' and Halton only: start at point index 0 (the origin of the unit cube, so the lower corner of the box) when true, or at index 1 when false.
/// The first 2^m Sobol' points form a net only when the zero point is included. Skip it when f cannot be evaluated at the lower corner. A lattice rule
/// always contains the origin, and this setting does not change it.
/// </param>
/// <param name="Weights">Lattice only: the product weights γ_1 ... γ_d, each positive and finite. When omitted, γ_j = 1 / j².</param>
/// <param name="CompareWithHalf">Also report the difference between the N-point estimate and the estimate from ⌊N/2⌋ points.</param>
public sealed record QmcOptions(bool IncludeZeroPoint = true, IReadOnlyList<double>? Weights = null, bool CompareWithHalf = true);

/// <summary>A rank-1 lattice rule: the points {k z / N} for k = 0 ... N - 1.</summary>
/// <param name="N">The number of points.</param>
/// <param name="GeneratingVector">The generating vector z, one component per dimension.</param>
/// <param name="Weights">The product weights the vector was chosen for.</param>
/// <param name="WorstCaseError">The worst-case error of the rule in the weighted Korobov space with α = 2 and these weights.</param>
public sealed record LatticeRule(int N, IReadOnlyList<int> GeneratingVector, IReadOnlyList<double> Weights, double WorstCaseError);

/// <summary>The result of a quasi-Monte Carlo integration on a box.</summary>
/// <param name="Value">The estimate of the integral, or NaN when the request was refused.</param>
/// <param name="Method">The point set used or requested.</param>
/// <param name="N">The number of points (and of evaluations of f, not counting the half-size comparison for a lattice).</param>
/// <param name="Dimension">The dimension d.</param>
/// <param name="IntervalKind">How the unit cube was mapped onto the box.</param>
/// <param name="IntervalMapping">The mapping written out, with the box volume the average of f was multiplied by.</param>
/// <param name="DirectionNumberSource">For Sobol' points, where the direction numbers come from; otherwise null.</param>
/// <param name="DirectionNumberDimensions">For Sobol' points, how many dimensions the embedded table provides; otherwise 0.</param>
/// <param name="IncludesZeroPoint">Whether the origin of the unit cube is one of the points.</param>
/// <param name="PowerOfTwo">Whether N is a power of two.</param>
/// <param name="BalancedNet">
/// Whether the point set is a Sobol' (t, m, d)-net, which is so only for the first 2^m points with the zero point included.
/// </param>
/// <param name="HalfDifferenceEstimate">
/// The N-point estimate minus the ⌊N/2⌋-point estimate, or null when it was not computed. It is an estimate of how much the value still moves, not an
/// error bound.
/// </param>
/// <param name="GeneratingVector">For a lattice rule, the generating vector; otherwise null.</param>
/// <param name="WorstCaseError">For a lattice rule, its worst-case error in the weighted Korobov space with α = 2; otherwise null. This is not an error bar for f.</param>
/// <param name="Status">How far the value can be trusted.</param>
/// <param name="Refusal">The refusal code when the request was refused; otherwise null.</param>
/// <param name="Message">What was done and what the value does and does not mean.</param>
/// <param name="Evaluations">How many times f was evaluated.</param>
public sealed record QmcResult(
    double Value,
    QmcMethod Method,
    int N,
    int Dimension,
    QmcIntervalKind IntervalKind,
    string? IntervalMapping,
    string? DirectionNumberSource,
    int DirectionNumberDimensions,
    bool IncludesZeroPoint,
    bool PowerOfTwo,
    bool BalancedNet,
    double? HalfDifferenceEstimate,
    IReadOnlyList<int>? GeneratingVector,
    double? WorstCaseError,
    ApproximationStatus Status,
    string? Refusal,
    string Message,
    int Evaluations)
{
    /// <summary>Whether the request was refused, in which case <see cref="Value"/> is NaN and f was not used to give a value.</summary>
    public bool Refused => Refusal is not null;
}

/// <summary>
/// Deterministic quasi-Monte Carlo cubature on a finite box: Sobol' points, Halton points and component-by-component rank-1 lattice rules.
/// The variation of the integrand is never known, so no result carries an error bar: every value is labelled
/// <see cref="ApproximationStatus.Unverified"/>, and the Koksma-Hlawka inequality is not used to produce one. Randomized methods (Monte Carlo, Owen
/// scrambling, random shifts) need a random number generator provider, which this engine does not have, so they are refused.
/// </summary>
public static class QuasiMonteCarlo
{
    /// <summary>Refusal code for a malformed request: an invalid box, dimension, point count or weight.</summary>
    public const string InvalidArgument = ApproximationCodes.InvalidArgument;

    /// <summary>Refusal code for an integrand that returned a value that is not a finite number.</summary>
    public const string NonFiniteValue = ApproximationCodes.NonFiniteValue;

    /// <summary>Refusal code for a request above a size limit of this implementation.</summary>
    public const string SizeLimit = ApproximationCodes.SizeLimit;

    /// <summary>The largest number of points accepted for any method.</summary>
    public const int MaximumPoints = 1 << 24;

    /// <summary>The largest dimension accepted for any method (the number of embedded Sobol' dimensions).</summary>
    public const int MaximumDimension = SobolDirectionNumbers.Dimensions;

    /// <summary>
    /// The component-by-component search makes about d·N²/2 kernel look-ups. Requests with d·N² above this limit (2^30) are refused as resource-limited;
    /// for d = 5 that allows N up to 14,654.
    /// </summary>
    public const long MaximumLatticeWork = 1L << 30;

    private const int SobolBits = 32;

    /// <summary>
    /// Integrates f over the box [lower, upper] with N points of the chosen set. The unit cube is mapped onto the box affinely and the average of f is
    /// multiplied by the box volume.
    /// </summary>
    public static QmcResult Integrate(Func<double[], double> f, double[] lower, double[] upper, QmcMethod method, int n, QmcOptions? options = null)
    {
        options ??= new QmcOptions();
        var d = lower?.Length ?? 0;
        if (method is QmcMethod.MonteCarlo or QmcMethod.ScrambledSobol or QmcMethod.RandomShiftLattice)
        {
            var what = method switch
            {
                QmcMethod.MonteCarlo => "Monte Carlo integration",
                QmcMethod.ScrambledSobol => "Owen scrambling of Sobol' points",
                _ => "a randomly shifted lattice rule",
            };
            return Refuse(method, n, d, ApproximationStatus.Unverified, ApproximationCodes.RngUnavailable,
                $"Refused: {what} needs a random number generator provider, and none is registered in this engine. No local generator is substituted. " +
                "Use the deterministic Sobol', Halton or lattice rule instead.");
        }

        if (f is null) return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, "Refused: no integrand was given.");
        if (lower is null || upper is null) return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, "Refused: both corners of the box are needed.");
        if (lower.Length != upper.Length)
            return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: the lower corner has {lower.Length} coordinates and the upper corner has {upper.Length}; they must match.");
        if (d < 1) return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, "Refused: the dimension must be at least 1.");
        if (n < 1) return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: the number of points must be at least 1 (got {n}).");
        var volume = 1.0;
        for (var j = 0; j < d; j++)
        {
            if (!double.IsFinite(lower[j]) || !double.IsFinite(upper[j]))
                return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: coordinate {j + 1} of the box is not finite. Quasi-Monte Carlo here works on finite boxes only.");
            if (!(lower[j] < upper[j]))
                return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: in coordinate {j + 1} the lower limit {lower[j]:G17} is not below the upper limit {upper[j]:G17}.");
            volume *= upper[j] - lower[j];
        }
        if (!double.IsFinite(volume) || volume <= 0)
            return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, "Refused: the volume of the box is not a positive finite number in double precision.");
        if (d > MaximumDimension)
            return Refuse(method, n, d, ApproximationStatus.ResourceLimited, SizeLimit, $"Refused: this implementation handles at most {MaximumDimension} dimensions (the number of embedded Sobol' dimensions); got {d}.");
        if (n > MaximumPoints)
            return Refuse(method, n, d, ApproximationStatus.ResourceLimited, SizeLimit, $"Refused: at most {MaximumPoints:N0} points are accepted; got {n:N0}.");

        double[]? gamma = null;
        if (method == QmcMethod.Lattice)
        {
            if (options.Weights is not null)
            {
                if (options.Weights.Count != d)
                    return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: {options.Weights.Count} weights were given for {d} dimensions; give one weight per dimension.");
                for (var j = 0; j < d; j++)
                    if (!double.IsFinite(options.Weights[j]) || options.Weights[j] <= 0)
                        return Refuse(method, n, d, ApproximationStatus.Unverified, InvalidArgument, $"Refused: weight {j + 1} must be positive and finite.");
                gamma = [.. options.Weights];
            }
            else gamma = DefaultWeights(d);
            if ((long)d * n * n > MaximumLatticeWork)
                return Refuse(method, n, d, ApproximationStatus.ResourceLimited, SizeLimit,
                    $"Refused: the component-by-component search costs about d·N² kernel evaluations and is limited to d·N² ≤ 2^30; d = {d}, N = {n} gives {(long)d * n * n:N0}. " +
                    "Use fewer points, fewer dimensions, or Sobol' points.");
        }

        var mapping = $"x_j = a_j + (b_j - a_j) u_j for u in [0, 1)^{d}; the average of f over the points is multiplied by the box volume {volume:G17}.";
        var powerOfTwo = (n & (n - 1)) == 0;
        var half = n / 2;
        var x = new double[d];
        var calls = 0;
        double MapAndEvaluate(double[] u)
        {
            for (var j = 0; j < d; j++) x[j] = lower[j] + (upper[j] - lower[j]) * u[j];
            calls++;
            var value = f(x);
            if (!double.IsFinite(value)) throw new NonFiniteIntegrandException(x);
            return value;
        }

        const string noErrorBar = "The variation of f is unknown, so no error bar is given; the Koksma-Hlawka inequality would need it and is not reported as one.";
        try
        {
            switch (method)
            {
                case QmcMethod.Sobol:
                {
                    var include = options.IncludeZeroPoint;
                    var sequence = new SobolSequence(d);
                    var u = new double[d];
                    if (!include) sequence.Next(u);
                    var (total, halfTotal) = Accumulate(n, half, () => { sequence.Next(u); return MapAndEvaluate(u); });
                    var value = volume * total / n;
                    double? difference = options.CompareWithHalf && half >= 1 ? value - volume * halfTotal / half : null;
                    var balanced = powerOfTwo && include;
                    var notes = new List<string>
                    {
                        $"Sobol' points (Gray-code order, {SobolBits}-bit integers), N = {n}, d = {d}, points {(include ? "0" : "1")} to {(include ? n - 1 : n)}{(include ? " (the zero point is included)" : " (the zero point is skipped)")}.",
                        $"Direction numbers: {SobolDirectionNumbers.Source}.",
                    };
                    if (!powerOfTwo) notes.Add($"N = {n} is not a power of two, so the points are not a balanced net: the net property holds only for N = 2^m points.");
                    else if (!include) notes.Add("The zero point is skipped, so these 2^m points are not a net; the net property holds for the first 2^m points counted from the zero point.");
                    else notes.Add($"N = 2^{Log2(n)} with the zero point included, so the points form a (t, m, d)-net.");
                    notes.Add(noErrorBar);
                    if (difference is { } dSobol) notes.Add(HalfNote(n, half, dSobol));
                    return new(value, method, n, d, QmcIntervalKind.AffineUnitCube, mapping, SobolDirectionNumbers.Source, SobolDirectionNumbers.Dimensions, include, powerOfTwo, balanced,
                        difference, null, null, ApproximationStatus.Unverified, null, string.Join(" ", notes), n);
                }
                case QmcMethod.Halton:
                {
                    var include = options.IncludeZeroPoint;
                    var primes = FirstPrimes(d);
                    var u = new double[d];
                    long index = include ? 0 : 1;
                    var (total, halfTotal) = Accumulate(n, half, () => { HaltonPoint(index++, primes, u); return MapAndEvaluate(u); });
                    var value = volume * total / n;
                    double? difference = options.CompareWithHalf && half >= 1 ? value - volume * halfTotal / half : null;
                    var notes = new List<string>
                    {
                        $"Halton points (radical inverse in the first {d} primes), N = {n}, d = {d}, indices {(include ? 0 : 1)} to {(include ? n - 1 : n)}.",
                        "Plain Halton points degrade in high dimensions: coordinates with large prime bases stay strongly correlated until N is very large, so beyond about 10 dimensions prefer Sobol' points or a lattice rule.",
                        noErrorBar,
                    };
                    if (difference is { } dHalton) notes.Add(HalfNote(n, half, dHalton));
                    return new(value, method, n, d, QmcIntervalKind.AffineUnitCube, mapping, null, 0, include, powerOfTwo, false,
                        difference, null, null, ApproximationStatus.Unverified, null, string.Join(" ", notes), n);
                }
                default:
                {
                    var rule = CbcLattice(n, d, gamma);
                    var total = LatticeSum(rule, MapAndEvaluate, d);
                    var value = volume * total / n;
                    var evaluations = n;
                    double? difference = null;
                    LatticeRule? halfRule = null;
                    if (options.CompareWithHalf && half >= 1)
                    {
                        halfRule = CbcLattice(half, d, gamma);
                        difference = value - volume * LatticeSum(halfRule, MapAndEvaluate, d) / half;
                        evaluations += half;
                    }
                    var notes = new List<string>
                    {
                        $"Rank-1 lattice rule, N = {n}, d = {d}, generating vector ({string.Join(", ", rule.GeneratingVector)}) found component by component for the weighted Korobov space with α = 2 and product weights {(options.Weights is null ? "γ_j = 1/j²" : "as given")}.",
                        $"Its worst-case error in that space is {rule.WorstCaseError:G3}. That figure describes the point set, not f: it bounds the error only for a periodic f whose weighted Korobov norm is at most 1, which is not checked, so it is not an error bar.",
                    };
                    if (!options.IncludeZeroPoint) notes.Add("A lattice rule always contains the origin; the setting to skip the zero point does not apply to it.");
                    notes.Add(noErrorBar);
                    if (difference is { } dLattice) notes.Add(HalfNote(n, half, dLattice) + $" The {half}-point rule is a separate component-by-component lattice, not part of the {n}-point rule, and cost {half} more evaluations.");
                    return new(value, method, n, d, QmcIntervalKind.AffineUnitCube, mapping, null, 0, true, powerOfTwo, false,
                        difference, rule.GeneratingVector, rule.WorstCaseError, ApproximationStatus.Unverified, null, string.Join(" ", notes), evaluations);
                }
            }
        }
        catch (NonFiniteIntegrandException e)
        {
            return Refuse(method, n, d, ApproximationStatus.Unverified, NonFiniteValue, $"Refused: the integrand was not a finite number at ({string.Join(", ", e.At.Select(v => v.ToString("G17")))}) (evaluation {calls}).", calls);
        }
    }

    private static string HalfNote(int n, int half, double difference)
        => $"The {n}-point estimate minus the {half}-point estimate is {difference:G3}; this difference is an estimate of how much the value still moves, not an error bound.";

    private static QmcResult Refuse(QmcMethod method, int n, int d, ApproximationStatus status, string code, string message, int evaluations = 0)
        => new(double.NaN, method, n, d, QmcIntervalKind.None, null, null, 0, false, false, false, null, null, null, status, code, message, evaluations);

    private sealed class NonFiniteIntegrandException(double[] at) : Exception
    {
        public double[] At { get; } = [.. at];
    }

    /// <summary>Sums count values with Neumaier compensation and also returns the sum of the first half of them.</summary>
    private static (double Total, double HalfTotal) Accumulate(int count, int half, Func<double> next)
    {
        double sum = 0, compensation = 0, halfTotal = 0;
        for (var i = 0; i < count; i++)
        {
            var v = next();
            var t = sum + v;
            compensation += Math.Abs(sum) >= Math.Abs(v) ? (sum - t) + v : (v - t) + sum;
            sum = t;
            if (i + 1 == half) halfTotal = sum + compensation;
        }
        return (sum + compensation, halfTotal);
    }

    private static int Log2(int n) => System.Numerics.BitOperations.Log2((uint)n);

    // ---------------------------------------------------------------- Sobol' points

    /// <summary>
    /// The first n Sobol' points in d dimensions, in Gray-code order. With includeZeroPoint the list starts at the origin (point 0); otherwise it starts
    /// at point 1.
    /// </summary>
    public static double[][] SobolPoints(int n, int d, bool includeZeroPoint = true)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        ArgumentOutOfRangeException.ThrowIfLessThan(d, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(d, SobolDirectionNumbers.Dimensions);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(n, MaximumPoints);
        var sequence = new SobolSequence(d);
        var scratch = new double[d];
        if (!includeZeroPoint) sequence.Next(scratch);
        var points = new double[n][];
        for (var i = 0; i < n; i++) { points[i] = new double[d]; sequence.Next(points[i]); }
        return points;
    }

    /// <summary>
    /// Sobol' points by the Gray-code recurrence X_0 = 0, X_i = X_(i-1) xor V_c, where c is the position of the lowest zero bit of i - 1, and
    /// u = X / 2^32. The direction numbers V follow the construction in Joe and Kuo's sobol.cc.
    /// </summary>
    private sealed class SobolSequence
    {
        private readonly uint[][] directions;
        private readonly uint[] state;
        private long index;

        public SobolSequence(int d)
        {
            directions = new uint[d][];
            for (var j = 0; j < d; j++) directions[j] = DirectionTable.Value[j];
            state = new uint[d];
        }

        /// <summary>Writes the next point (starting with point 0, the origin) into u.</summary>
        public void Next(double[] u)
        {
            if (index > 0)
            {
                var c = System.Numerics.BitOperations.TrailingZeroCount(~(ulong)(index - 1));
                if (c >= SobolBits) throw new InvalidOperationException("The 32-bit Sobol' sequence has no more points.");
                for (var j = 0; j < state.Length; j++) state[j] ^= directions[j][c];
            }
            const double scale = 1.0 / 4294967296.0;
            for (var j = 0; j < state.Length; j++) u[j] = state[j] * scale;
            index++;
        }
    }

    private static readonly Lazy<uint[][]> DirectionTable = new(BuildDirections);

    private static uint[][] BuildDirections()
    {
        var all = new uint[SobolDirectionNumbers.Dimensions][];
        var first = new uint[SobolBits];
        for (var i = 0; i < SobolBits; i++) first[i] = 1u << (SobolBits - 1 - i);
        all[0] = first;
        var rows = SobolDirectionNumbers.Rows;
        var at = 0;
        for (var j = 1; j < all.Length; j++)
        {
            var s = rows[at]; var a = rows[at + 1];
            var v = new uint[SobolBits];
            // v[i] holds V_(i+1) of Joe and Kuo: m_(i+1) shifted to the top of the 32-bit word.
            for (var i = 0; i < Math.Min(s, SobolBits); i++) v[i] = (uint)rows[at + 2 + i] << (SobolBits - 1 - i);
            for (var i = s; i < SobolBits; i++)
            {
                v[i] = v[i - s] ^ (v[i - s] >> s);
                for (var k = 1; k <= s - 1; k++)
                    if (((a >> (s - 1 - k)) & 1) != 0) v[i] ^= v[i - k];
            }
            all[j] = v;
            at += 2 + s;
        }
        return all;
    }

    // ---------------------------------------------------------------- Halton points

    /// <summary>The Halton points with indices start ... start + n - 1 in d dimensions: coordinate j is the radical inverse of the index in the j-th prime.</summary>
    public static double[][] HaltonPoints(int n, int d, long start = 0)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        ArgumentOutOfRangeException.ThrowIfLessThan(d, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(d, MaximumDimension);
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        var primes = FirstPrimes(d);
        var points = new double[n][];
        for (var i = 0; i < n; i++) { points[i] = new double[d]; HaltonPoint(start + i, primes, points[i]); }
        return points;
    }

    private static void HaltonPoint(long index, int[] primes, double[] u)
    {
        for (var j = 0; j < primes.Length; j++)
        {
            var p = primes[j];
            var i = index;
            var digitValue = 1.0 / p;
            var r = 0.0;
            while (i > 0)
            {
                r += digitValue * (i % p);
                i /= p;
                digitValue /= p;
            }
            u[j] = r;
        }
    }

    private static int[] FirstPrimes(int count)
    {
        var primes = new List<int>(count);
        for (var candidate = 2; primes.Count < count; candidate++)
        {
            var prime = true;
            foreach (var p in primes)
            {
                if (p * p > candidate) break;
                if (candidate % p == 0) { prime = false; break; }
            }
            if (prime) primes.Add(candidate);
        }
        return [.. primes];
    }

    // ---------------------------------------------------------------- Lattice rules

    /// <summary>The default product weights γ_j = 1 / j².</summary>
    public static double[] DefaultWeights(int d)
    {
        var gamma = new double[d];
        for (var j = 0; j < d; j++) gamma[j] = 1.0 / ((j + 1.0) * (j + 1.0));
        return gamma;
    }

    /// <summary>
    /// The rank-1 lattice rule with n points in d dimensions whose generating vector is chosen component by component to minimize the worst-case error
    /// in the weighted Korobov space with α = 2. Candidates for each component are 1 ... ⌊n/2⌋ coprime to n (z and n - z give the same error); ties go to
    /// the smallest candidate, and the first component is 1. The cost is about d·n²/2 kernel look-ups, so the request must satisfy d·n² ≤
    /// <see cref="MaximumLatticeWork"/>. Weights default to γ_j = 1 / j².
    /// </summary>
    public static LatticeRule CbcLattice(int n, int d, IReadOnlyList<double>? weights = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(d, 1);
        if ((long)d * n * n > MaximumLatticeWork) throw new ArgumentOutOfRangeException(nameof(n), "d·n² is above the component-by-component limit.");
        var gamma = CheckWeights(weights, d);
        var omega = KorobovKernel(n);
        var product = new double[n];
        Array.Fill(product, 1.0);
        var z = new int[d];
        for (var j = 0; j < d; j++)
        {
            var best = 1;
            if (j > 0 && n > 2)
            {
                var bestSum = double.PositiveInfinity;
                for (var candidate = 1; candidate <= n / 2; candidate++)
                {
                    if (Gcd(candidate, n) != 1) continue;
                    double sum = 0;
                    var r = 0;
                    for (var k = 0; k < n; k++)
                    {
                        sum += product[k] * (1 + gamma[j] * omega[r]);
                        r += candidate; if (r >= n) r -= n;
                    }
                    if (sum < bestSum) { bestSum = sum; best = candidate; }
                }
            }
            z[j] = best;
            var rr = 0;
            for (var k = 0; k < n; k++)
            {
                product[k] *= 1 + gamma[j] * omega[rr];
                rr += best % n; if (rr >= n) rr -= n;
            }
        }
        return new LatticeRule(n, z, gamma, WorstCaseErrorFromProducts(product));
    }

    /// <summary>
    /// The worst-case error of the rank-1 lattice rule (n, z) in the weighted Korobov space with α = 2 and product weights γ:
    /// e² = -1 + (1/n) Σ_k Π_j (1 + γ_j 2π² B₂({k z_j / n})), where B₂(x) = x² - x + 1/6.
    /// </summary>
    public static double LatticeWorstCaseError(int n, IReadOnlyList<int> z, IReadOnlyList<double>? weights = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        ArgumentNullException.ThrowIfNull(z);
        ArgumentOutOfRangeException.ThrowIfLessThan(z.Count, 1);
        var gamma = CheckWeights(weights, z.Count);
        var omega = KorobovKernel(n);
        var product = new double[n];
        Array.Fill(product, 1.0);
        for (var j = 0; j < z.Count; j++)
        {
            var step = ((z[j] % n) + n) % n;
            var r = 0;
            for (var k = 0; k < n; k++)
            {
                product[k] *= 1 + gamma[j] * omega[r];
                r += step; if (r >= n) r -= n;
            }
        }
        return WorstCaseErrorFromProducts(product);
    }

    /// <summary>The points {k z / n}, k = 0 ... n - 1, of a rank-1 lattice rule.</summary>
    public static double[][] LatticePoints(LatticeRule rule)
    {
        ArgumentNullException.ThrowIfNull(rule);
        var d = rule.GeneratingVector.Count;
        var points = new double[rule.N][];
        for (var k = 0; k < rule.N; k++)
        {
            points[k] = new double[d];
            for (var j = 0; j < d; j++) points[k][j] = (double)((long)k * rule.GeneratingVector[j] % rule.N) / rule.N;
        }
        return points;
    }

    private static double LatticeSum(LatticeRule rule, Func<double[], double> evaluate, int d)
    {
        var u = new double[d];
        var z = rule.GeneratingVector;
        var k = 0;
        var (total, _) = Accumulate(rule.N, 0, () =>
        {
            for (var j = 0; j < d; j++) u[j] = (double)((long)k * z[j] % rule.N) / rule.N;
            k++;
            return evaluate(u);
        });
        return total;
    }

    private static double WorstCaseErrorFromProducts(double[] product)
    {
        double sum = 0, compensation = 0;
        foreach (var p in product)
        {
            var t = sum + p;
            compensation += Math.Abs(sum) >= Math.Abs(p) ? (sum - t) + p : (p - t) + sum;
            sum = t;
        }
        var squared = (sum + compensation) / product.Length - 1;
        return Math.Sqrt(Math.Max(squared, 0));
    }

    /// <summary>ω(r/n) = 2π² B₂(r/n) for r = 0 ... n - 1, the α = 2 Korobov kernel Σ_(h≠0) e^(2πihx) / h² at the lattice abscissae.</summary>
    private static double[] KorobovKernel(int n)
    {
        var omega = new double[n];
        for (var r = 0; r < n; r++)
        {
            var x = (double)r / n;
            omega[r] = 2 * Math.PI * Math.PI * (x * x - x + 1.0 / 6.0);
        }
        return omega;
    }

    private static double[] CheckWeights(IReadOnlyList<double>? weights, int d)
    {
        if (weights is null) return DefaultWeights(d);
        if (weights.Count != d) throw new ArgumentException($"Give one weight per dimension ({d}).", nameof(weights));
        foreach (var w in weights)
            if (!double.IsFinite(w) || w <= 0) throw new ArgumentException("Every weight must be positive and finite.", nameof(weights));
        return [.. weights];
    }

    private static int Gcd(int a, int b)
    {
        while (b != 0) (a, b) = (b, a % b);
        return a;
    }
}
