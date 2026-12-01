using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>How the differences between successive discretizations shrink as N doubles.</summary>
public enum ConvergenceKind
{
    /// <summary>No rate can be read: too few differences lie above the roundoff floor, or the differences do not fall steadily as N doubles.</summary>
    Indeterminate,

    /// <summary>The exponent of reduction per doubling grows with N: geometric (spectral) convergence, as for analytic data.</summary>
    Geometric,

    /// <summary>The exponent of reduction per doubling stays roughly constant: algebraic convergence of the reported order, as for data of limited smoothness.</summary>
    Algebraic,

    /// <summary>
    /// The differences reach the roundoff floor before a rate can be read from them: the data are resolved at the requested N (a polynomial of low
    /// degree, or a constant) or at a later N of the doubling, and the first difference is then the observed error at the requested N.
    /// </summary>
    Resolved,
}

/// <summary>
/// The convergence observed over a sequence of doublings N, 2N, 4N, ...: the differences between successive levels, the exponents
/// log₂(eₖ/eₖ₊₁) between them, and the classification read from those exponents. Nothing is assumed about the data; the label is what the numbers show.
/// </summary>
public sealed record ObservedConvergence(ConvergenceKind Kind, double Order, IReadOnlyList<int> Sizes, IReadOnlyList<double> Differences, IReadOnlyList<double> Exponents, double Floor)
{
    /// <summary>The position of the first difference at or below the roundoff floor, or the number of differences when none is.</summary>
    public int ResolvedIndex
    {
        get
        {
            var k = 0;
            while (k < Differences.Count && Differences[k] > Floor) k++;
            return k;
        }
    }

    /// <summary>One sentence for the notes of a result.</summary>
    public string Describe()
    {
        var pairs = string.Join(", ", Sizes.Zip(Differences, static (n, e) => $"{n}: {SpectralFormat.G3(e)}"));
        return Kind switch
        {
            ConvergenceKind.Geometric => $"Observed convergence: geometric; the differences between successive N ({pairs}) fall faster with each doubling.",
            ConvergenceKind.Resolved when ResolvedIndex == 0 => $"Observed convergence: resolved at N = {Sizes[0]}; the difference to the next N ({pairs}) is already at the roundoff floor {SpectralFormat.G3(Floor)}.",
            ConvergenceKind.Resolved => $"Observed convergence: resolved at N = {Sizes[ResolvedIndex]}; the differences between successive N ({pairs}) reach the roundoff floor {SpectralFormat.G3(Floor)} there, so the values at N = {Sizes[0]} are off by about {SpectralFormat.G3(Differences[0])}.",
            ConvergenceKind.Algebraic => $"Observed convergence: algebraic of order about {Order:0.0}; the differences between successive N ({pairs}) fall by a roughly constant factor 2^{Order:0.0} per doubling, so the data are not smooth enough for spectral accuracy.",
            _ when Exponents.Count >= 2 => $"Observed convergence: none; the differences between successive N ({pairs}) do not fall steadily as N doubles, so no rate can be read.",
            _ => $"Observed convergence: indeterminate; too few differences between successive N ({pairs}) lie above the roundoff floor {SpectralFormat.G3(Floor)} to classify.",
        };
    }
}

/// <summary>Shared formatting for the spectral modules.</summary>
internal static class SpectralFormat
{
    internal static string G3(double value) => value.ToString("G3", System.Globalization.CultureInfo.InvariantCulture);

    internal static string G6(double value) => value.ToString("G6", System.Globalization.CultureInfo.InvariantCulture);
}

/// <summary>A derivative on a spectral grid: the nodes, the values, the roundoff estimate ε‖Dᵏ‖ max|f| and the size of the differentiation operator.</summary>
public sealed record SpectralDerivative(int N, int Order, double[] Nodes, double[] Values, double RoundoffEstimate, double OperatorNorm, double LargestImaginaryPart);

/// <summary>
/// Chebyshev and Fourier spectral differentiation. Chebyshev–Gauss–Lobatto points are xⱼ = cos(πj/N), j = 0..N, ordered from 1 down to −1, and the
/// differentiation matrix is Dᵢⱼ = (cᵢ/cⱼ)(−1)^(i+j)/(xᵢ − xⱼ) for i ≠ j with c₀ = c_N = 2 and cₖ = 1 otherwise, its diagonal fixed by the row-sum
/// identity Dᵢᵢ = −Σⱼ≠ᵢ Dᵢⱼ so that constants differentiate to zero. Fourier differentiation on xⱼ = 2πj/N multiplies by (ik)^m in Fourier space with
/// the transforms provider's FFT and sets the Nyquist mode to zero for an odd derivative.
/// </summary>
public static class SpectralDifferentiation
{
    /// <summary>The unit roundoff of IEEE double.</summary>
    public const double Epsilon = 2.220446049250313e-16;

    /// <summary>The smallest N: one interval cannot carry two boundary conditions, so N = 1 is refused.</summary>
    public const int MinimumN = 2;

    /// <summary>The largest N the modules build a dense Chebyshev matrix for: (N + 1)² doubles is about 8 MB at this size.</summary>
    public const int MaximumChebyshevN = 1024;

    /// <summary>The largest Fourier grid.</summary>
    public const int MaximumFourierN = 65536;

    /// <summary>The highest derivative order offered.</summary>
    public const int MaximumOrder = 4;

    /// <summary>The Chebyshev–Gauss–Lobatto points cos(πj/N), j = 0..N, from 1 down to −1, computed as sin(π(N − 2j)/(2N)) so that they are exactly symmetric.</summary>
    public static double[] ChebyshevPoints(int n)
    {
        RequireN(n, MaximumChebyshevN);
        var x = new double[n + 1];
        for (var j = 0; j <= n; j++) x[j] = Math.Sin(Math.PI * (n - 2 * j) / (2.0 * n));
        return x;
    }

    /// <summary>The (N + 1) × (N + 1) Chebyshev differentiation matrix on [−1, 1], with the diagonal from the negative row sum.</summary>
    public static double[,] ChebyshevMatrix(int n)
    {
        RequireN(n, MaximumChebyshevN);
        var d = new double[n + 1, n + 1];
        for (var i = 0; i <= n; i++)
        {
            var sum = 0.0;
            for (var j = 0; j <= n; j++)
            {
                if (i == j) continue;
                var ci = i == 0 || i == n ? 2.0 : 1.0;
                var cj = j == 0 || j == n ? 2.0 : 1.0;
                var sign = ((i + j) & 1) == 0 ? 1.0 : -1.0;
                // xᵢ − xⱼ = 2 sin(π(j + i)/(2N)) sin(π(j − i)/(2N)), which keeps its relative accuracy when the points are close
                var difference = 2 * Math.Sin(Math.PI * (j + i) / (2.0 * n)) * Math.Sin(Math.PI * (j - i) / (2.0 * n));
                d[i, j] = ci / cj * sign / difference;
                sum += d[i, j];
            }
            d[i, i] = -sum;
        }
        return d;
    }

    /// <summary>The nodes of the grid mapped affinely from [−1, 1] to [a, b]: x = (a + b)/2 + (b − a)/2·ξ, so x₀ = b and x_N = a.</summary>
    public static double[] MappedPoints(int n, double a, double b)
    {
        RequireInterval(a, b);
        var xi = ChebyshevPoints(n);
        var x = new double[n + 1];
        for (var j = 0; j <= n; j++) x[j] = j == 0 ? b : j == n ? a : 0.5 * (a + b) + 0.5 * (b - a) * xi[j];
        return x;
    }

    /// <summary>The differentiation matrix on [a, b]: the Jacobian dξ/dx = 2/(b − a) times the matrix on [−1, 1].</summary>
    public static double[,] MappedMatrix(int n, double a, double b)
    {
        RequireInterval(a, b);
        return Scale(2.0 / (b - a), ChebyshevMatrix(n));
    }

    /// <summary>The m-th derivative of f at the Chebyshev points of [a, b], by the m-th power of the differentiation matrix, with a roundoff estimate.</summary>
    public static SpectralDerivative Chebyshev(Func<double, double> f, double a, double b, int n, int order)
    {
        RequireOrder(order);
        var x = MappedPoints(n, a, b);
        var values = Sample(f, x);
        var d = MappedMatrix(n, a, b);
        var power = d;
        for (var k = 1; k < order; k++) power = Multiply(power, d);
        var derivative = Apply(power, values);
        var norm = NormInfinity(power);
        var scale = values.Max(Math.Abs);
        return new SpectralDerivative(n, order, x, derivative, Epsilon * norm * Math.Max(scale, double.Epsilon), norm, 0);
    }

    /// <summary>The m-th derivative of a 2π-periodic f at xⱼ = 2πj/N by FFT: (ik)^m in Fourier space, with the Nyquist mode zeroed for odd m.</summary>
    public static SpectralDerivative Fourier(Func<double, double> f, int n, int order)
    {
        RequireN(n, MaximumFourierN);
        RequireOrder(order);
        var x = new double[n];
        for (var j = 0; j < n; j++) x[j] = 2 * Math.PI * j / n;
        var samples = Sample(f, x);
        var transform = Transform(samples.Select(static v => (v, 0.0)).ToArray());
        for (var j = 0; j < n; j++)
        {
            var k = j <= n / 2 ? j : j - n;
            if ((n & 1) == 0 && j == n / 2 && (order & 1) == 1)
            {
                // the Nyquist mode of a real signal has no sign for its wavenumber, so an odd derivative of it is set to zero; keeping either sign would
                // give a spurious imaginary part
                transform[j] = (0, 0);
                continue;
            }
            // (ik)^m = k^m · i^m
            var magnitude = Math.Pow(k, order);
            var (re, im) = transform[j];
            transform[j] = (order % 4) switch
            {
                0 => (magnitude * re, magnitude * im),
                1 => (-magnitude * im, magnitude * re),
                2 => (-magnitude * re, -magnitude * im),
                _ => (magnitude * im, -magnitude * re),
            };
        }
        var back = Inverse(transform);
        var largestImaginary = back.Max(static z => Math.Abs(z.Im));
        var scale = samples.Max(Math.Abs);
        var norm = Math.Pow(n / 2.0, order);
        return new SpectralDerivative(n, order, x, back.Select(static z => z.Re).ToArray(), Epsilon * norm * Math.Log2(Math.Max(n, 2)) * Math.Max(scale, double.Epsilon), norm, largestImaginary);
    }

    /// <summary>
    /// Chebyshev derivatives at N, 2N, 4N, ... compared on the shared nodes (the points of N are every second point of 2N), with the observed
    /// convergence. Stops when a difference falls to the roundoff floor or the next level would exceed the largest N.
    /// </summary>
    public static (SpectralDerivative Result, ObservedConvergence Convergence) ChebyshevWithConvergence(Func<double, double> f, double a, double b, int n, int order, int levels = 5)
    {
        var results = new List<SpectralDerivative> { Chebyshev(f, a, b, n, order) };
        for (var level = 1; level < levels && results[^1].N * 2 <= MaximumChebyshevN; level++)
        {
            results.Add(Chebyshev(f, a, b, results[^1].N * 2, order));
            if (Difference(results[^2], results[^1]) <= 10 * results[^1].RoundoffEstimate) break;
        }
        return (results[0], Observe(results));
    }

    /// <summary>Fourier derivatives at N, 2N, 4N, ... compared on the shared nodes, with the observed convergence.</summary>
    public static (SpectralDerivative Result, ObservedConvergence Convergence) FourierWithConvergence(Func<double, double> f, int n, int order, int levels = 5)
    {
        var results = new List<SpectralDerivative> { Fourier(f, n, order) };
        for (var level = 1; level < levels && results[^1].N * 2 <= MaximumFourierN; level++)
        {
            results.Add(Fourier(f, results[^1].N * 2, order));
            if (Difference(results[^2], results[^1]) <= 10 * results[^1].RoundoffEstimate) break;
        }
        return (results[0], Observe(results));
    }

    private static ObservedConvergence Observe(IReadOnlyList<SpectralDerivative> results)
    {
        var sizes = new List<int>();
        var differences = new List<double>();
        for (var k = 0; k + 1 < results.Count; k++)
        {
            sizes.Add(results[k].N);
            differences.Add(Difference(results[k], results[k + 1]));
        }
        return Classify(sizes, differences, 10 * results[^1].RoundoffEstimate);
    }

    /// <summary>
    /// Classifies differences eₖ at sizes Nₖ = N₀·2ᵏ. Between doublings the exponent pₖ = log₂(eₖ/eₖ₊₁) is constant for algebraic convergence
    /// (e ~ N^(−p)) and doubles for geometric convergence (e ~ ρ^(−N), since Nₖ₊₁ − Nₖ = Nₖ). Differences at or below the floor carry no information
    /// and are left out, except that reaching the floor after a steep step counts as resolved geometric convergence; reaching it before a rate can be read
    /// counts as resolved, with the first difference as the observed error at the requested N. Both of the last two exponents must be positive for a
    /// rate to be read: differences that grow before they fall (an unresolved layer, for instance) are still pre-asymptotic and stay indeterminate.
    /// </summary>
    public static ObservedConvergence Classify(IReadOnlyList<int> sizes, IReadOnlyList<double> differences, double floor)
    {
        var usable = 0;
        while (usable < differences.Count && differences[usable] > floor) usable++;
        var exponents = new List<double>();
        for (var k = 0; k + 1 < usable; k++) exponents.Add(Math.Log2(differences[k] / differences[k + 1]));
        var reachedFloor = usable < differences.Count;
        var kind = ConvergenceKind.Indeterminate;
        var order = exponents.Count > 0 ? exponents[^1] : double.NaN;
        if (exponents.Count >= 2)
        {
            var growing = exponents[^2] > 0 && exponents[^1] >= 1.5 * exponents[^2] && exponents[^1] > 2;
            if (growing) kind = ConvergenceKind.Geometric;
            else if (exponents[^2] > 0.25 && exponents[^1] > 0.25)
            {
                kind = ConvergenceKind.Algebraic;
                order = 0.5 * (exponents[^1] + exponents[^2]);
            }
        }
        else if (exponents.Count == 1 && reachedFloor && exponents[0] >= 10) kind = ConvergenceKind.Geometric;
        else if (exponents.Count == 0 && usable == 1 && reachedFloor && differences[0] > 1e6 * floor) kind = ConvergenceKind.Geometric;
        else if (reachedFloor) kind = ConvergenceKind.Resolved;
        return new ObservedConvergence(kind, order, sizes, differences, exponents, floor);
    }

    /// <summary>The largest difference on the shared nodes: point j of the coarse grid is point 2j of the fine grid, for both grid families.</summary>
    private static double Difference(SpectralDerivative coarse, SpectralDerivative fine)
    {
        var largest = 0.0;
        for (var j = 0; j < coarse.Values.Length; j++) largest = Math.Max(largest, Math.Abs(coarse.Values[j] - fine.Values[2 * j]));
        return largest;
    }

    /// <summary>The barycentric interpolant through values at the Chebyshev points of [a, b], evaluated at t (weights (−1)ʲ, halved at the ends).</summary>
    public static double Interpolate(double[] nodes, double[] values, double t)
    {
        var n = nodes.Length - 1;
        double numerator = 0, denominator = 0;
        for (var j = 0; j <= n; j++)
        {
            if (t == nodes[j]) return values[j];
            var weight = ((j & 1) == 0 ? 1.0 : -1.0) * (j == 0 || j == n ? 0.5 : 1.0) / (t - nodes[j]);
            numerator += weight * values[j];
            denominator += weight;
        }
        return numerator / denominator;
    }

    // ---- dense helpers -----------------------------------------------------------------------------------------------------------------------------

    internal static double[] Sample(Func<double, double> f, IReadOnlyList<double> x)
    {
        var values = new double[x.Count];
        for (var j = 0; j < x.Count; j++)
        {
            values[j] = f(x[j]);
            if (!double.IsFinite(values[j]))
                throw new SpectralException(SpectralCodes.NonFiniteValue, $"the function is not finite at the node x = {SpectralFormat.G6(x[j])}.");
        }
        return values;
    }

    internal static double[,] Multiply(double[,] a, double[,] b)
    {
        var (n, m, p) = (a.GetLength(0), a.GetLength(1), b.GetLength(1));
        var c = new double[n, p];
        for (var i = 0; i < n; i++)
            for (var k = 0; k < m; k++)
            {
                var aik = a[i, k];
                if (aik == 0) continue;
                for (var j = 0; j < p; j++) c[i, j] += aik * b[k, j];
            }
        return c;
    }

    internal static double[] Apply(double[,] a, IReadOnlyList<double> v)
    {
        var result = new double[a.GetLength(0)];
        for (var i = 0; i < result.Length; i++)
        {
            var sum = 0.0;
            for (var j = 0; j < v.Count; j++) sum += a[i, j] * v[j];
            result[i] = sum;
        }
        return result;
    }

    internal static double[,] Scale(double s, double[,] a)
    {
        var c = new double[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) c[i, j] = s * a[i, j];
        return c;
    }

    internal static double NormInfinity(double[,] a)
    {
        var largest = 0.0;
        for (var i = 0; i < a.GetLength(0); i++)
        {
            var sum = 0.0;
            for (var j = 0; j < a.GetLength(1); j++) sum += Math.Abs(a[i, j]);
            largest = Math.Max(largest, sum);
        }
        return largest;
    }

    private static (double Re, double Im)[] Transform((double Re, double Im)[] x)
        => (x.Length & (x.Length - 1)) == 0 ? TransformOperations.RadixTwo(x) : TransformOperations.DirectDft(x);

    /// <summary>The inverse transform by conjugation: ifft(X) = conj(fft(conj(X)))/N.</summary>
    private static (double Re, double Im)[] Inverse((double Re, double Im)[] spectrum)
    {
        var forward = Transform(spectrum.Select(static z => (z.Re, -z.Im)).ToArray());
        var n = spectrum.Length;
        return forward.Select(z => (z.Re / n, -z.Im / n)).ToArray();
    }

    internal static void RequireN(int n, int maximum)
    {
        if (n < MinimumN)
            throw new SpectralException(SpectralCodes.InvalidArgument, $"N = {n} is too small; N = 1 cannot impose a condition at each end, so N must be at least {MinimumN}.");
        if (n > maximum)
            throw new SpectralException(SpectralCodes.ResourceLimited, $"N = {n} exceeds the largest grid of {maximum} points this feature builds.");
    }

    private static void RequireOrder(int order)
    {
        if (order < 1 || order > MaximumOrder)
            throw new SpectralException(SpectralCodes.InvalidArgument, $"the derivative order must be a whole number from 1 to {MaximumOrder}.");
    }

    internal static void RequireInterval(double a, double b)
    {
        if (!double.IsFinite(a) || !double.IsFinite(b) || !(a < b))
            throw new SpectralException(SpectralCodes.InvalidArgument, "the interval needs finite ends with a < b.");
    }
}

/// <summary>A refusal from a spectral module, carrying its code; the calls layer writes it as "code: sentence".</summary>
public sealed class SpectralException(string code, string message) : Exception(message)
{
    /// <summary>The code from <see cref="SpectralCodes"/>.</summary>
    public string Code { get; } = code;
}
