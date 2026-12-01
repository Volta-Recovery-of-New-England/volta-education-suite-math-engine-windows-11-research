using System.Globalization;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// A Gauss–Kronrod pair: the 2n + 1 Kronrod nodes in ascending order, the Kronrod weights, and the weights of the embedded n-point Gauss rule aligned with
/// them (zero at the n + 1 nodes Kronrod added). The Gauss nodes are the nodes at the odd positions 1, 3, ..., 2n − 1.
/// </summary>
public sealed record KronrodRule(
    int GaussPoints,
    IReadOnlyList<double> Nodes,
    IReadOnlyList<double> KronrodWeights,
    IReadOnlyList<double> GaussWeights,
    int KronrodExactness,
    int GaussExactness,
    string Weight,
    string Interval,
    ApproximationStatus Status,
    string? Refusal = null,
    string Message = "")
{
    public bool IsRefused => Refusal is not null;

    /// <summary>The Kronrod and Gauss sums Σ w_i f(x_i), each from the same evaluations.</summary>
    public (double Kronrod, double Gauss) Apply(Func<double, double> f)
    {
        ArgumentNullException.ThrowIfNull(f);
        double k = 0, g = 0;
        for (var i = 0; i < Nodes.Count; i++)
        {
            var v = f(Nodes[i]);
            k += KronrodWeights[i] * v;
            g += GaussWeights[i] * v;
        }
        return (k, g);
    }
}

/// <summary>An interpolatory rule on [−1, 1] (Clenshaw–Curtis or Fejér), with nodes in ascending order and the route that produced the weights.</summary>
public sealed record InterpolatoryRule(string Kind, IReadOnlyList<double> Nodes, IReadOnlyList<double> Weights, int ExactnessDegree, string Route, ApproximationStatus Status, string? Refusal = null, string Message = "")
{
    public bool IsRefused => Refusal is not null;

    /// <summary>Σ w_i f(x_i).</summary>
    public double Apply(Func<double, double> f)
    {
        ArgumentNullException.ThrowIfNull(f);
        var sum = 0.0;
        for (var i = 0; i < Nodes.Count; i++) sum += Weights[i] * f(Nodes[i]);
        return sum;
    }
}

/// <summary>
/// A local rule for the adaptive kernel on [−1, 1]: a primary rule and an embedded rule on a subset of its nodes (weight zero elsewhere). The panel value is
/// the primary sum and the panel error estimate is |primary − embedded|.
/// </summary>
public sealed record LocalRule(string Name, IReadOnlyList<double> Nodes, IReadOnlyList<double> PrimaryWeights, IReadOnlyList<double> EmbeddedWeights, int PrimaryExactness, int EmbeddedExactness);

/// <summary>The result of a quadrature: the value, an error figure with its label, and what was done to get it.</summary>
/// <param name="Value">The integral, or NaN when refused.</param>
/// <param name="ErrorEstimate">The error figure. It is an estimate (the difference of two rules or two levels), never a bound.</param>
/// <param name="ErrorLabel">How the error figure is to be read: "estimate", or "none" when refused.</param>
/// <param name="Status">How far the value can be trusted.</param>
/// <param name="Evaluations">How many times the integrand was evaluated.</param>
/// <param name="Rule">The rule family used.</param>
/// <param name="Level">For a double-exponential rule, the last level (step 2^−level); otherwise 0.</param>
/// <param name="Panels">For the adaptive kernel, the number of panels at the end; otherwise 1.</param>
/// <param name="Refusal">The refusal code when refused; otherwise null.</param>
/// <param name="Message">What was done and what the figures mean.</param>
public sealed record QuadratureResult(double Value, double ErrorEstimate, string ErrorLabel, ApproximationStatus Status, int Evaluations, string Rule, int Level, int Panels, string? Refusal, string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>The three double-exponential substitutions.</summary>
public enum DoubleExponentialKind
{
    /// <summary>x = tanh((π/2) sinh t) on a finite interval.</summary>
    TanhSinh,
    /// <summary>x = a + exp((π/2) sinh t) on (a, ∞), or x = b − exp((π/2) sinh t) on (−∞, b).</summary>
    ExpSinh,
    /// <summary>x = sinh((π/2) sinh t) on (−∞, ∞).</summary>
    SinhSinh,
}

/// <summary>
/// Local quadrature rules and an adaptive kernel that uses them: Gauss–Kronrod pairs by Laurie's algorithm, Clenshaw–Curtis and Fejér rules,
/// and tanh–sinh, exp–sinh and sinh–sinh quadrature. Every error figure is an estimate; nothing here produces a bound.
/// </summary>
public static class QuadratureRules
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>The largest Gauss point count accepted for a Kronrod extension.</summary>
    public const int MaximumKronrodPoints = 2000;

    /// <summary>The largest n accepted for a Clenshaw–Curtis rule whose weights come from the FFT (n a power of two).</summary>
    public const int MaximumFftLength = 1 << 20;

    /// <summary>The largest n accepted for a rule whose weights come from an explicit cosine sum, which costs O(n²).</summary>
    public const int MaximumCosineSumLength = 4096;

    // ---------------------------------------------------------------- Gauss–Kronrod

    /// <summary>
    /// The Kronrod extension of the n-point Gauss rule for the measure of <paramref name="rc"/>, by Laurie's algorithm: the Jacobi–Kronrod matrix of order
    /// 2n + 1 is built from the first ⌊3n/2⌋ + 1 recurrence coefficients, and its eigenvalues and first eigenvector components give the nodes and weights.
    /// When an entry of that matrix would need the square root of a negative number, the extension has complex nodes or negative weights and is refused.
    /// The rule is exact for degree 3n + 1, and for 3n + 2 when n is odd and the weight is symmetric.
    /// </summary>
    public static KronrodRule GaussKronrod(RecurrenceCoefficients rc, int n)
    {
        ArgumentNullException.ThrowIfNull(rc);
        KronrodRule Refuse(string message, string code) => new(n, [], [], [], 0, 0, rc.Weight, rc.Interval, ApproximationStatus.Unverified, code, message);
        if (rc.IsRefused) return Refuse("The recurrence coefficients were refused: " + rc.Message, rc.Refusal!);
        if (n < 1 || n > MaximumKronrodPoints) return Refuse($"The Gauss point count must be between 1 and {MaximumKronrodPoints}.", ApproximationCodes.InvalidArgument);
        int needAlpha = 3 * n / 2 + 1, needBeta = (3 * n + 1) / 2 + 1;
        if (rc.Alpha.Count < needAlpha || rc.Beta.Count < needBeta)
            return Refuse($"A Kronrod extension of the {n}-point Gauss rule needs {Math.Max(needAlpha, needBeta)} recurrence coefficients; {rc.Count} were given.", ApproximationCodes.InvalidArgument);

        var a = new double[2 * n + 1];
        var b = new double[2 * n + 1];
        for (var k = 0; k < needAlpha; k++) a[k] = rc.Alpha[k];
        b[0] = rc.Mu0;
        for (var k = 1; k < needBeta; k++) b[k] = rc.Beta[k];

        // s and t are indexed from −1 in Laurie's description; position i here is index i − 1 there.
        var size = n / 2 + 3;
        var s = new double[size];
        var t = new double[size];
        t[1] = b[n + 1];
        for (var m = 0; m <= n - 2; m++)
        {
            var u = 0.0;
            for (var k = (m + 1) / 2; k >= 0; k--)
            {
                var l = m - k;
                u += (a[k + n + 1] - a[l]) * t[k + 1] + b[k + n + 1] * s[k] - b[l] * s[k + 1];
                s[k + 1] = u;
            }
            (s, t) = (t, s);
        }
        for (var j = n / 2; j >= 0; j--) s[j + 1] = s[j];
        for (var m = n - 1; m <= 2 * n - 3; m++)
        {
            var u = 0.0;
            var j = 0;
            for (var k = m + 1 - n; k <= (m - 1) / 2; k++)
            {
                var l = m - k;
                j = n - 1 - l;
                u += -(a[k + n + 1] - a[l]) * t[j + 1] - b[k + n + 1] * s[j + 1] + b[l] * s[j + 2];
                s[j + 1] = u;
            }
            if (m % 2 == 0)
            {
                var k = m / 2;
                a[k + n + 1] = a[k] + (s[j + 1] - b[k + n + 1] * s[j + 2]) / t[j + 2];
            }
            else
            {
                var k = (m + 1) / 2;
                b[k + n + 1] = s[j + 1] / s[j + 2];
            }
            (s, t) = (t, s);
        }
        a[2 * n] = a[n - 1] - b[2 * n] * s[1] / t[1];

        for (var k = 1; k <= 2 * n; k++)
            if (!(b[k] > 0) || !double.IsFinite(b[k]))
                return Refuse(string.Create(CultureInfo.InvariantCulture,
                    $"The Kronrod extension of the {n}-point Gauss rule for the weight {rc.Weight} is not real with positive weights: entry {k} of the Jacobi–Kronrod matrix squared is {b[k]:G6}, not positive."),
                    ApproximationCodes.KronrodNotReal);
        for (var k = 0; k <= 2 * n; k++)
            if (!double.IsFinite(a[k])) return Refuse("Laurie's algorithm produced a value that is not finite.", ApproximationCodes.KronrodNotReal);

        var eigen = SymmetricTridiagonal.Solve(a, Enumerable.Range(1, 2 * n).Select(k => Math.Sqrt(b[k])).ToArray());
        var gauss = OrthogonalPolynomialRules.GolubWelsch(rc.Alpha, rc.Beta, rc.Mu0, n);
        if (eigen is null || gauss is null)
            return new(n, [], [], [], 0, 0, rc.Weight, rc.Interval, ApproximationStatus.ResourceLimited, "resource-limited", "The tridiagonal eigenvalue iteration did not converge within its limit.");
        var nodes = eigen.Values;
        var kronrodWeights = eigen.FirstComponents.Select(v => rc.Mu0 * v * v).ToArray();
        var gaussWeights = new double[2 * n + 1];
        var scale = Math.Max(1, nodes.Max(Math.Abs));
        var gap = 0.0;
        for (var i = 0; i < n; i++)
        {
            gap = Math.Max(gap, Math.Abs(nodes[2 * i + 1] - gauss.Value.Nodes[i]) / scale);
            gaussWeights[2 * i + 1] = gauss.Value.Weights[i];
        }
        var spread = Math.Sqrt(Math.Max(rc.Beta.Count > 1 ? rc.Beta[1] : 0, 0)) + Math.Abs(rc.Alpha[0]);
        var symmetric = Enumerable.Range(0, needAlpha).All(k => Math.Abs(rc.Alpha[k] - rc.Alpha[0]) <= 1e-14 * Math.Max(spread, Eps));
        var exactness = 3 * n + 1 + (symmetric && n % 2 == 1 ? 1 : 0);
        var interlaced = gap <= 1e-12;
        var status = ApproximationStatuses.Weakest(rc.Status, interlaced ? ApproximationStatus.Numerical : ApproximationStatus.Unverified);
        var degreeNote = symmetric && n % 2 == 1 ? " (3n + 2, since n is odd and the weight is symmetric)" : " (3n + 1)";
        var gapNote = interlaced
            ? string.Create(CultureInfo.InvariantCulture, $"Every Gauss node is a Kronrod node to {gap:G3}.")
            : string.Create(CultureInfo.InvariantCulture, $"The Gauss nodes and the Kronrod nodes at odd positions differ by {gap:G3}, so the pair is not consistent.");
        var message = $"Kronrod extension of the {n}-point Gauss rule ({2 * n + 1} nodes) by Laurie's algorithm and the tridiagonal eigenvalue problem. Exact for degree {exactness}{degreeNote}; the embedded Gauss rule is exact for degree {2 * n - 1}. {gapNote}";
        return new(n, nodes, kronrodWeights, gaussWeights, exactness, 2 * n - 1, rc.Weight, rc.Interval, status, null, message);
    }

    /// <summary>The Gauss–Legendre–Kronrod pair G_n / K_{2n+1} on [−1, 1].</summary>
    public static KronrodRule GaussKronrodLegendre(int n) => GaussKronrod(OrthogonalPolynomialRules.Legendre(Math.Max(1, 3 * n / 2 + 2)), n);

    // ---------------------------------------------------------------- Clenshaw–Curtis and Fejér

    /// <summary>
    /// The Clenshaw–Curtis rule with n + 1 nodes at the Chebyshev extrema cos(jπ/n), j = 0..n, which nest when n doubles. When n is a power of two the
    /// weights come from Waldvogel's construction as one FFT; otherwise from the explicit cosine sum, which costs O(n²) and is limited to
    /// <see cref="MaximumCosineSumLength"/>. Exact for degree n, and n + 1 when n is even.
    /// </summary>
    public static InterpolatoryRule ClenshawCurtis(int n)
    {
        const string kind = "Clenshaw–Curtis";
        var power = n >= 2 && (n & (n - 1)) == 0;
        if (n < 1 || n > (power ? MaximumFftLength : MaximumCosineSumLength))
            return new(kind, [], [], 0, "", ApproximationStatus.ResourceLimited, "resource-limited",
                $"n must be between 1 and {MaximumCosineSumLength}, or a power of two up to {MaximumFftLength}.");
        var nodes = new double[n + 1];
        // sin(π(2j − n)/(2n)) is cos(jπ/n) in ascending order, written so that nodes next to ±1 keep their relative accuracy.
        for (var j = 0; j <= n; j++) nodes[j] = Math.Sin(Math.PI * (2.0 * j - n) / (2.0 * n));
        nodes[0] = -1;
        nodes[n] = 1;
        if (n % 2 == 0) nodes[n / 2] = 0;
        var weights = n == 1 ? [1.0, 1.0] : power ? WaldvogelClenshawCurtis(n) : CosineSumClenshawCurtis(n);
        var exactness = n % 2 == 0 ? n + 1 : n;
        var route = n == 1 ? "trapezoid" : power ? "Waldvogel's construction by one radix-2 FFT" : "explicit cosine sum (O(n²); n is not a power of two)";
        return new(kind, nodes, weights, exactness, route, ApproximationStatus.Numerical, null,
            $"{n + 1}-point Clenshaw–Curtis rule at the Chebyshev extrema, weights by {route}; exact for degree {exactness}.");
    }

    /// <summary>Fejér's first rule: n nodes at the Chebyshev roots cos((2k + 1)π/(2n)), weights by the explicit sum. Exact for degree n − 1, and n when n is odd.</summary>
    public static InterpolatoryRule FejerFirst(int n)
    {
        const string kind = "Fejér's first rule";
        if (n < 1 || n > MaximumCosineSumLength)
            return new(kind, [], [], 0, "", ApproximationStatus.ResourceLimited, "resource-limited", $"n must be between 1 and {MaximumCosineSumLength}.");
        var nodes = new double[n];
        var weights = new double[n];
        for (var k = 0; k < n; k++)
        {
            var theta = (2.0 * (n - 1 - k) + 1) * Math.PI / (2.0 * n);
            nodes[k] = Math.Sin(Math.PI / 2 - theta);
            var sum = 0.0;
            for (var j = 1; j <= n / 2; j++) sum += Math.Cos(2 * j * theta) / (4.0 * j * j - 1);
            weights[k] = 2.0 / n * (1 - 2 * sum);
        }
        if (n % 2 == 1) nodes[n / 2] = 0;
        var exactness = n % 2 == 1 ? n : n - 1;
        return new(kind, nodes, weights, exactness, "explicit cosine sum", ApproximationStatus.Numerical, null, $"{n}-point Fejér rule at the Chebyshev roots; exact for degree {exactness}.");
    }

    /// <summary>Fejér's second rule: the n − 1 interior extrema cos(kπ/n), k = 1..n − 1, weights by the explicit sum. Exact for degree n − 2, and n − 1 when n is even.</summary>
    public static InterpolatoryRule FejerSecond(int n)
    {
        const string kind = "Fejér's second rule";
        if (n < 2 || n > MaximumCosineSumLength)
            return new(kind, [], [], 0, "", ApproximationStatus.ResourceLimited, "resource-limited", $"n must be between 2 and {MaximumCosineSumLength}.");
        var nodes = new double[n - 1];
        var weights = new double[n - 1];
        for (var i = 0; i < n - 1; i++)
        {
            var k = n - 1 - i;
            var theta = k * Math.PI / n;
            nodes[i] = Math.Sin(Math.PI / 2 - theta);
            var sum = 0.0;
            for (var j = 1; j <= n / 2; j++) sum += Math.Sin((2 * j - 1) * theta) / (2 * j - 1);
            weights[i] = 4 * Math.Sin(theta) / n * sum;
        }
        if (n % 2 == 0) nodes[(n - 1) / 2] = 0;
        var exactness = n % 2 == 0 ? n - 1 : n - 2;
        return new(kind, nodes, weights, exactness, "explicit sine sum", ApproximationStatus.Numerical, null, $"{n - 1}-point Fejér rule at the interior Chebyshev extrema; exact for degree {exactness}.");
    }

    /// <summary>Waldvogel (2003): the Clenshaw–Curtis weights are the inverse DFT of an explicit vector. n must be a power of two, at least 2.</summary>
    internal static double[] WaldvogelClenshawCurtis(int n)
    {
        var l = n / 2;
        var m = n - l;
        var v0 = new double[n + 1];
        for (var i = 0; i < l; i++)
        {
            double odd = 2 * i + 1;
            v0[i] = 2 / (odd * (odd - 2));
        }
        v0[l] = 1.0 / (2 * l - 1);
        var v = new (double Re, double Im)[n];
        var g = 1.0 / ((double)n * n - 1 + n % 2);
        for (var k = 0; k < n; k++)
        {
            var gk = -1.0 + (k == l ? n : 0) + (k == m ? n : 0);
            v[k] = (-v0[k] - v0[n - k] + gk * g, 0);
        }
        // The vector is real and even (v_k = v_{n−k}), so its inverse DFT is real and equals the forward DFT divided by n.
        var transform = TransformOperations.RadixTwo(v);
        var weights = new double[n + 1];
        // The DFT index j is the node cos(jπ/n); nodes are stored ascending, so index j goes to position n − j.
        for (var j = 0; j < n; j++) weights[n - j] = transform[j].Re / n;
        weights[0] = weights[n];
        return weights;
    }

    /// <summary>The Clenshaw–Curtis weights from the explicit cosine sum (Trefethen's clencurt), in ascending node order.</summary>
    internal static double[] CosineSumClenshawCurtis(int n)
    {
        var w = new double[n + 1];
        w[0] = w[n] = n % 2 == 0 ? 1.0 / ((double)n * n - 1) : 1.0 / ((double)n * n);
        for (var i = 1; i < n; i++)
        {
            var theta = Math.PI * i / n;
            var v = 1.0;
            if (n % 2 == 0)
            {
                for (var k = 1; k < n / 2; k++) v -= 2 * Math.Cos(2 * k * theta) / (4.0 * k * k - 1);
                v -= Math.Cos(n * theta) / ((double)n * n - 1);
            }
            else
            {
                for (var k = 1; k <= (n - 1) / 2; k++) v -= 2 * Math.Cos(2 * k * theta) / (4.0 * k * k - 1);
            }
            w[i] = 2 * v / n;
        }
        // Index i is the node cos(iπ/n); reverse into ascending order.
        Array.Reverse(w);
        return w;
    }

    // ---------------------------------------------------------------- local rules for the adaptive kernel

    /// <summary>G_n / K_{2n+1} on [−1, 1] as a local rule: the panel value is the Kronrod sum and the estimate |K − G|.</summary>
    public static LocalRule KronrodLocalRule(int n)
    {
        var pair = GaussKronrodLegendre(n);
        if (pair.IsRefused) throw new InvalidOperationException(pair.Message);
        return new($"Gauss–Kronrod G{n}/K{2 * n + 1}", pair.Nodes, pair.KronrodWeights, pair.GaussWeights, pair.KronrodExactness, pair.GaussExactness);
    }

    /// <summary>Clenshaw–Curtis with n + 1 points and the embedded n/2 + 1 point rule on its even-indexed nodes (n even).</summary>
    public static LocalRule ClenshawCurtisLocalRule(int n)
    {
        if (n < 2 || n % 2 != 0) throw new ArgumentOutOfRangeException(nameof(n), "The nested Clenshaw–Curtis pair needs an even n.");
        var fine = ClenshawCurtis(n);
        var coarse = ClenshawCurtis(n / 2);
        if (fine.IsRefused || coarse.IsRefused) throw new InvalidOperationException(fine.Message);
        var embedded = new double[n + 1];
        for (var j = 0; j <= n / 2; j++) embedded[2 * j] = coarse.Weights[j];
        return new($"Clenshaw–Curtis {n + 1}/{n / 2 + 1}", fine.Nodes, fine.Weights, embedded, fine.ExactnessDegree, coarse.ExactnessDegree);
    }

    // ---------------------------------------------------------------- adaptive kernel

    private sealed record Panel(double A, double B, double Value, double Error, int SignChanges);

    /// <summary>
    /// Globally adaptive quadrature on a finite interval: the panel with the largest error estimate is halved until the total estimate meets
    /// max(<paramref name="absoluteTolerance"/>, <paramref name="relativeTolerance"/>·|I|) or <paramref name="maximumPanels"/> is reached. Interior points
    /// in <paramref name="breakpoints"/> start a new panel, which is how an interior singularity or kink must be given, since no rule handles one inside a
    /// panel. The default local rule is G7/K15.
    /// </summary>
    public static QuadratureResult Adaptive(Func<double, double> f, double a, double b, LocalRule? rule = null, double relativeTolerance = 1e-10, double absoluteTolerance = 0,
        int maximumPanels = 2000, IReadOnlyList<double>? breakpoints = null)
    {
        ArgumentNullException.ThrowIfNull(f);
        rule ??= KronrodLocalRule(7);
        if (!double.IsFinite(a) || !double.IsFinite(b))
            return RefusedResult(rule.Name, ApproximationCodes.InvalidArgument, "The adaptive kernel needs finite limits; the exp–sinh and sinh–sinh rules take infinite ranges.");
        if (!(relativeTolerance >= 0) || !(absoluteTolerance >= 0) || relativeTolerance + absoluteTolerance <= 0 || maximumPanels < 1 || maximumPanels > 1_000_000)
            return RefusedResult(rule.Name, ApproximationCodes.InvalidArgument, "The tolerances must be non-negative and not both zero, and the panel limit between 1 and 1,000,000.");
        if (a == b) return new(0, 0, Word(ApproximationStatus.Estimate), ApproximationStatus.Numerical, 0, rule.Name, 0, 0, null, "The interval is empty.");
        var sign = a < b ? 1.0 : -1.0;
        var (lo, hi) = a < b ? (a, b) : (b, a);
        var cuts = new List<double> { lo };
        if (breakpoints is not null) cuts.AddRange(breakpoints.Where(p => double.IsFinite(p) && p > lo && p < hi).Distinct().OrderBy(p => p));
        cuts.Add(hi);

        var evaluations = 0;
        double? badAt = null;
        Panel Evaluate(double pa, double pb)
        {
            double mid = 0.5 * (pa + pb), half = 0.5 * (pb - pa);
            double primary = 0, embedded = 0, previous = double.NaN;
            var changes = 0;
            for (var i = 0; i < rule.Nodes.Count; i++)
            {
                var x = mid + half * rule.Nodes[i];
                var v = f(x);
                evaluations++;
                if (!double.IsFinite(v)) { badAt ??= x; v = 0; }
                if (v != 0)
                {
                    if (!double.IsNaN(previous) && Math.Sign(v) != Math.Sign(previous)) changes++;
                    previous = v;
                }
                primary += rule.PrimaryWeights[i] * v;
                embedded += rule.EmbeddedWeights[i] * v;
            }
            return new(pa, pb, half * primary, Math.Abs(half * (primary - embedded)), changes);
        }

        var queue = new PriorityQueue<Panel, double>();
        for (var i = 0; i + 1 < cuts.Count; i++)
        {
            var p = Evaluate(cuts[i], cuts[i + 1]);
            queue.Enqueue(p, -p.Error);
        }
        double Total(Func<Panel, double> pick) => queue.UnorderedItems.Sum(item => pick(item.Element));
        if (badAt is { } x0) return NonFinite(rule.Name, x0, evaluations);
        var value = Total(p => p.Value);
        var error = Total(p => p.Error);
        while (error > Math.Max(absoluteTolerance, relativeTolerance * Math.Abs(value)) && queue.Count < maximumPanels)
        {
            var worst = queue.Dequeue();
            var mid = 0.5 * (worst.A + worst.B);
            if (!(mid > worst.A && mid < worst.B))
            {
                // The panel cannot be halved in double precision; put it back and stop.
                queue.Enqueue(worst, double.PositiveInfinity);
                break;
            }
            var left = Evaluate(worst.A, mid);
            var right = Evaluate(mid, worst.B);
            if (badAt is { } x1) return NonFinite(rule.Name, x1, evaluations);
            queue.Enqueue(left, -left.Error);
            queue.Enqueue(right, -right.Error);
            value += left.Value + right.Value - worst.Value;
            error += left.Error + right.Error - worst.Error;
        }
        // Recompute the totals from the panels so that the running sums do not carry rounding from the updates.
        value = Total(p => p.Value);
        error = Total(p => p.Error);
        var target = Math.Max(absoluteTolerance, relativeTolerance * Math.Abs(value));
        var panels = queue.Count;
        if (error <= target)
            return new(sign * value, error, Word(ApproximationStatus.Estimate), ApproximationStatus.Estimate, evaluations, rule.Name, 0, panels, null,
                string.Create(CultureInfo.InvariantCulture, $"{rule.Name} on {panels} panels; the error figure is the sum of |primary − embedded| over the panels, an estimate and not a bound."));
        var oscillating = queue.UnorderedItems.Count(item => item.Element.SignChanges >= 3);
        if (panels >= maximumPanels && oscillating * 2 >= panels)
            return RefusedResult(rule.Name, ApproximationCodes.OscillatoryHighFrequency,
                string.Create(CultureInfo.InvariantCulture,
                    $"After {panels} panels, {oscillating} of them still see the integrand change sign three or more times, so it oscillates faster than this rule can resolve within the limit. The last estimate was {sign * value:G6} with an error estimate of {error:G3}; an oscillatory method is needed."),
                evaluations);
        return new(sign * value, error, Word(ApproximationStatus.Estimate), ApproximationStatus.ResourceLimited, evaluations, rule.Name, 0, panels, "resource-limited",
            string.Create(CultureInfo.InvariantCulture, $"{rule.Name} stopped at {panels} panels with an error estimate of {error:G3}, above the target {target:G3}."));
    }

    // ---------------------------------------------------------------- double-exponential rules

    /// <summary>
    /// Tanh–sinh quadrature on a finite interval for an integrand given as f(x). Abscissas that round onto an end in double precision are skipped, so a
    /// singularity at an end other than 0 is better given through <see cref="TanhSinh(Func{double, double, double, double}, double, double, double, int)"/>.
    /// </summary>
    public static QuadratureResult TanhSinh(Func<double, double> f, double a, double b, double tolerance = 1e-12, int maximumLevel = 10)
    {
        ArgumentNullException.ThrowIfNull(f);
        return DoubleExponential((x, _, _) => f(x), a, b, DoubleExponentialKind.TanhSinh, tolerance, maximumLevel, plain: true);
    }

    /// <summary>
    /// Tanh–sinh quadrature for an integrand given as f(x, x − a, b − x). The distances to the ends are computed directly from the substitution (stored as
    /// 1 − x rather than x), so log(b − x) or (b − x)^(−1/2) can be evaluated accurately right up to the end.
    /// </summary>
    public static QuadratureResult TanhSinh(Func<double, double, double, double> f, double a, double b, double tolerance = 1e-12, int maximumLevel = 10)
        => DoubleExponential(f, a, b, DoubleExponentialKind.TanhSinh, tolerance, maximumLevel, plain: false);

    /// <summary>Exp–sinh quadrature on (a, ∞) when <paramref name="b"/> is +∞, or on (−∞, b) when <paramref name="a"/> is −∞.</summary>
    public static QuadratureResult ExpSinh(Func<double, double> f, double a, double b, double tolerance = 1e-12, int maximumLevel = 10)
    {
        ArgumentNullException.ThrowIfNull(f);
        return DoubleExponential((x, _, _) => f(x), a, b, DoubleExponentialKind.ExpSinh, tolerance, maximumLevel, plain: true);
    }

    /// <summary>Sinh–sinh quadrature on (−∞, ∞).</summary>
    public static QuadratureResult SinhSinh(Func<double, double> f, double tolerance = 1e-12, int maximumLevel = 10)
    {
        ArgumentNullException.ThrowIfNull(f);
        return DoubleExponential((x, _, _) => f(x), double.NegativeInfinity, double.PositiveInfinity, DoubleExponentialKind.SinhSinh, tolerance, maximumLevel, plain: true);
    }

    /// <summary>Chooses tanh–sinh, exp–sinh or sinh–sinh from which limits are finite.</summary>
    public static QuadratureResult DoubleExponential(Func<double, double> f, double a, double b, double tolerance = 1e-12, int maximumLevel = 10)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (double.IsNaN(a) || double.IsNaN(b)) return RefusedResult("double-exponential", ApproximationCodes.InvalidArgument, "The limits must be numbers.");
        if (a > b)
        {
            var flipped = DoubleExponential(f, b, a, tolerance, maximumLevel);
            // A resource-limited result carries a code and still a value, so the sign follows the value rather than the code.
            return double.IsFinite(flipped.Value) ? flipped with { Value = -flipped.Value } : flipped;
        }
        var kind = double.IsFinite(a) && double.IsFinite(b) ? DoubleExponentialKind.TanhSinh
            : double.IsFinite(a) || double.IsFinite(b) ? DoubleExponentialKind.ExpSinh : DoubleExponentialKind.SinhSinh;
        return DoubleExponential((x, _, _) => f(x), a, b, kind, tolerance, maximumLevel, plain: true);
    }

    private static string KindName(DoubleExponentialKind kind) => kind switch
    {
        DoubleExponentialKind.TanhSinh => "tanh–sinh",
        DoubleExponentialKind.ExpSinh => "exp–sinh",
        _ => "sinh–sinh",
    };

    /// <summary>
    /// The shared level loop. Level k uses step h = 2^−k; level 0 takes every integer t and fixes how far out each side goes, and each later level adds
    /// only the odd multiples of h inside that range, so the even-indexed points are the previous levels' and are never evaluated again.
    /// </summary>
    private static QuadratureResult DoubleExponential(Func<double, double, double, double> f, double a, double b, DoubleExponentialKind kind, double tolerance, int maximumLevel, bool plain)
    {
        ArgumentNullException.ThrowIfNull(f);
        var name = KindName(kind);
        if (!(tolerance > 0) || maximumLevel < 3 || maximumLevel > 16)
            return RefusedResult(name, ApproximationCodes.InvalidArgument, "The tolerance must be positive and the maximum level between 3 and 16.");
        switch (kind)
        {
            case DoubleExponentialKind.TanhSinh when !(double.IsFinite(a) && double.IsFinite(b) && a < b):
                return RefusedResult(name, ApproximationCodes.InvalidArgument, "Tanh–sinh needs finite limits a < b.");
            case DoubleExponentialKind.ExpSinh when !(double.IsFinite(a) && b == double.PositiveInfinity) && !(a == double.NegativeInfinity && double.IsFinite(b)):
                return RefusedResult(name, ApproximationCodes.InvalidArgument, "Exp–sinh needs one finite limit and one infinite limit, with a < b.");
            case DoubleExponentialKind.SinhSinh when !(a == double.NegativeInfinity && b == double.PositiveInfinity):
                return RefusedResult(name, ApproximationCodes.InvalidArgument, "Sinh–sinh is for the whole real line.");
        }

        var evaluations = 0;
        var skipped = 0;
        double? badAt = null;
        double halfWidth = kind == DoubleExponentialKind.TanhSinh ? 0.5 * (b - a) : 1;
        var leftward = kind == DoubleExponentialKind.ExpSinh && a == double.NegativeInfinity;

        // The term w(t)·f(x(t)) for one t, or null when the abscissa is not usable (it underflows to an end, rounds onto an end in plain mode, or overflows).
        double? Term(double t)
        {
            var u = Math.PI / 2 * Math.Sinh(t);
            var ch = Math.Cosh(t);
            double x, w, dl, dr;
            switch (kind)
            {
                case DoubleExponentialKind.TanhSinh:
                {
                    var cu = Math.Cosh(u);
                    var delta = Math.Exp(-Math.Abs(u)) / cu;   // 1 − |tanh u|, computed without cancellation
                    w = Math.PI / 2 * ch / (cu * cu) * halfWidth;
                    var near = halfWidth * delta;
                    if (!(near > 0) || !(w > 0) || !double.IsFinite(w)) return null;
                    if (t > 0) { dr = near; dl = b - a - near; x = b - near; }
                    else if (t < 0) { dl = near; dr = b - a - near; x = a + near; }
                    else { dl = dr = halfWidth; x = 0.5 * (a + b); }
                    break;
                }
                case DoubleExponentialKind.ExpSinh:
                {
                    var e = Math.Exp(u);
                    w = Math.PI / 2 * ch * e;
                    if (!(e > 0) || !double.IsFinite(e) || !double.IsFinite(w)) return null;
                    if (leftward) { x = b - e; dl = double.PositiveInfinity; dr = e; }
                    else { x = a + e; dl = e; dr = double.PositiveInfinity; }
                    break;
                }
                default:
                {
                    x = Math.Sinh(u);
                    w = Math.PI / 2 * ch * Math.Cosh(u);
                    if (!double.IsFinite(x) || !double.IsFinite(w)) return null;
                    dl = dr = double.PositiveInfinity;
                    break;
                }
            }
            // In plain mode an abscissa that rounds onto a finite end is evaluated there, since the true point is within rounding of it. If the value at
            // the end is not finite (a singularity there), the point cannot be used and the side stops; the tail check below then judges what was lost.
            var onEnd = plain && ((double.IsFinite(a) && x <= a) || (double.IsFinite(b) && x >= b));
            var v = f(x, dl, dr);
            evaluations++;
            if (!double.IsFinite(v))
            {
                if (onEnd) { skipped++; return null; }
                badAt ??= x;
                return 0;
            }
            return w * v;
        }

        // Level 0 fixes the range on each side: outward from t = 0 until a point is unusable, or (from t = 3 on) two terms in a row are negligible.
        const double hardLimit = 8;
        var center = Term(0) ?? 0;
        var sum = center;
        var absolute = Math.Abs(center);
        var limits = new double[2];
        var unresolvedSide = new bool[2];
        var lastTerms = new double[2];
        for (var side = 0; side < 2; side++)
        {
            var direction = side == 0 ? -1 : 1;
            var quiet = 0;
            double last = 0;
            var t = 1.0;
            for (; t <= hardLimit; t += 1)
            {
                var term = Term(direction * t);
                if (term is null) break;
                sum += term.Value;
                absolute += Math.Abs(term.Value);
                last = term.Value;
                if (t >= 3 && Math.Abs(term.Value) <= 1e-20 * Math.Max(absolute, 1e-300)) { if (++quiet == 2) { t += 1; break; } }
                else quiet = 0;
            }
            limits[side] = t - 1;
            lastTerms[side] = last;
            unresolvedSide[side] = quiet < 2 && Math.Abs(last) > 1e-12 * Math.Max(absolute, 1e-300);
        }
        if (badAt is { } x0) return NonFinite(name, x0, evaluations);

        var h = 1.0;
        var estimate = sum * h;
        var change = double.PositiveInfinity;
        var level = 0;
        var converged = false;
        for (level = 1; level <= maximumLevel; level++)
        {
            h /= 2;
            for (var side = 0; side < 2; side++)
            {
                var direction = side == 0 ? -1 : 1;
                for (long j = 1; j * h <= limits[side]; j += 2)
                {
                    var term = Term(direction * j * h);
                    if (term is null) continue;
                    sum += term.Value;
                    absolute += Math.Abs(term.Value);
                }
            }
            if (badAt is { } x1) return NonFinite(name, x1, evaluations);
            var next = sum * h;
            change = Math.Abs(next - estimate);
            estimate = next;
            if (level >= 3 && change <= tolerance * Math.Max(Math.Abs(estimate), absolute * h * 1e-3))
            {
                converged = true;
                break;
            }
        }
        if (level > maximumLevel) level = maximumLevel;

        var detail = string.Create(CultureInfo.InvariantCulture,
            $"{name} with step 2^−{level} ({evaluations} evaluations; each level reused the previous points). The error figure is the change from the previous level, an estimate and not a bound.");
        if (skipped > 0) detail += $" {skipped} abscissas round onto an end in double precision, where the integrand is not finite, and were left out.";
        if (unresolvedSide[0] || unresolvedSide[1])
            return new(estimate, change, Word(ApproximationStatus.Estimate), ApproximationStatus.Unverified, evaluations, name, level, 1, null,
                detail + string.Create(CultureInfo.InvariantCulture,
                    $" The terms at the {(unresolvedSide[0] && unresolvedSide[1] ? "two ends" : unresolvedSide[0] ? "lower end" : "upper end")} do not die away (last term {(unresolvedSide[0] ? lastTerms[0] : lastTerms[1]):G3}), so the integrand may not be integrable there, or it decays or blows up too fast or too slowly for double precision; the value must not be relied on."));
        if (!converged)
            return new(estimate, change, Word(ApproximationStatus.Estimate), ApproximationStatus.ResourceLimited, evaluations, name, level, 1, "resource-limited",
                detail + string.Create(CultureInfo.InvariantCulture, $" The last level still changed the value by {change:G3}, above the tolerance."));
        return new(estimate, change, Word(ApproximationStatus.Estimate), ApproximationStatus.Estimate, evaluations, name, level, 1, null, detail);
    }

    // ---------------------------------------------------------------- helpers

    private static string Word(ApproximationStatus status) => ApproximationStatuses.Word(status);

    private static QuadratureResult RefusedResult(string rule, string code, string message, int evaluations = 0)
        => new(double.NaN, double.NaN, "none", code == "resource-limited" ? ApproximationStatus.ResourceLimited : ApproximationStatus.Unverified, evaluations, rule, 0, 0, code, message);

    private static QuadratureResult NonFinite(string rule, double x, int evaluations)
        => RefusedResult(rule, ApproximationCodes.NonFiniteValue,
            string.Create(CultureInfo.InvariantCulture, $"The integrand was not finite at x = {x:G17}, inside the interval; a singularity inside the interval must be given as a breakpoint, and one that is not integrable has no value."),
            evaluations);
}
