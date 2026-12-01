using VoltaMathEngine.Numerics;
using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.OptimalTransport;

/// <summary>
/// Calculator calls for optimal transport between discrete measures, Gaussian measures and measures on the real line, and for the probability
/// metrics around it. Transport problems with rational data are solved by the engine's exact simplex method and certified in exact arithmetic;
/// Gaussian closed forms, Sinkhorn iterations and quadratures are floating-point results and are labelled as such.
/// </summary>
internal static partial class OptimalTransportOperations
{
    internal const string KantorovichName = "kantorovich-transport";
    internal const string DualName = "kantorovich-rubinstein-dual";
    internal const string WassersteinName = "wasserstein-distance";
    internal const string LineName = "line-transport";
    internal const string QuantileName = "quantile-transport";
    internal const string GaussianName = "gaussian-transport";
    internal const string BrenierName = "brenier-check";
    internal const string InterpolationName = "displacement-interpolation";
    internal const string GaussianInterpolationName = "gaussian-interpolation";
    internal const string LineBarycenterName = "line-barycenter";
    internal const string GaussianBarycenterName = "gaussian-barycenter";
    internal const string GridBarycenterName = "grid-barycenter";
    internal const string SinkhornName = "sinkhorn-transport";
    internal const string TotalVariationName = "total-variation-distance";
    internal const string KullbackLeiblerName = "kullback-leibler-divergence";
    internal const string MmdName = "maximum-mean-discrepancy";
    internal const string EnergyName = "energy-distance";

    /// <summary>The most atoms a measure may have.</summary>
    internal const int MaximumAtoms = 60;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (KantorovichName, "The optimal transport plan between discrete measures a and b for the cost matrix C, solved exactly, with dual potentials and a certificate: kantorovich(vector(a), vector(b), C), with the options f0 (state the anchor f₁ = 0) and merge (merge atoms with identical costs)", (e, _) => Guard(e, KantorovichName, "kantorovich", 3, 5, Kantorovich)),
        (DualName, "W₁ as the largest Σ f(x)(a − b) over 1-Lipschitz f, solved exactly and compared with the transport problem: krdual(vector(x), vector(a), vector(y), vector(b)) on the line or krdual(D, vector(a), vector(b)) for a distance matrix D", (e, _) => Guard(e, DualName, "krdual", 3, 4, KantorovichRubinstein)),
        (WassersteinName, "The p-Wasserstein cost W_p^p and distance W_p between discrete measures with atoms x and y: wasserstein(x, vector(a), y, vector(b), p), or on a common support with distance matrix D: wasserstein(vector(a), vector(b), D, p); a sixth argument merge merges atoms at the same point first", (e, _) => Guard(e, WassersteinName, "wasserstein", 4, 6, Wasserstein)),
        (LineName, "Exact optimal transport on the real line by the monotone (quantile) coupling: otline(vector(x), vector(a), vector(y), vector(b), p) for p ≥ 1", (e, _) => Guard(e, LineName, "otline", 5, 5, Line)),
        (QuantileName, "W_p^p = ∫₀¹ |Q₁(u) − Q₂(u)|^p du for two laws on the line given by their quantile functions, by quadrature: otquantile(Q1, Q2, u, p)", (e, _) => Guard(e, QuantileName, "otquantile", 4, 4, Quantile)),
        (GaussianName, "The Wasserstein-2 distance between Gaussian measures N(m₀, S₀) and N(m₁, S₁) in closed form, with the optimal linear map: gaussot(m0, S0, m1, S1)", (e, _) => Guard(e, GaussianName, "gaussot", 4, 4, GaussianDistanceCall)),
        (BrenierName, "Whether Brenier's theorem applies and what kind of optimal map exists: brenier(x, vector(a), y, vector(b)) for discrete measures, brenier(m0, S0, m1, S1) for Gaussians, or brenier(F, Q, x, u) on the line for a CDF F and a quantile function Q", (e, _) => Guard(e, BrenierName, "brenier", 4, 5, Brenier)),
        (InterpolationName, "McCann's displacement interpolation at time t between discrete measures for the squared distance: mccann(x, vector(a), y, vector(b), t)", (e, _) => Guard(e, InterpolationName, "mccann", 5, 6, McCann)),
        (GaussianInterpolationName, "The Gaussian at time t on the Wasserstein-2 geodesic from N(m₀, S₀) to N(m₁, S₁): gaussinterp(m0, S0, m1, S1, t)", (e, _) => Guard(e, GaussianInterpolationName, "gaussinterp", 5, 5, GaussianInterpolation)),
        (LineBarycenterName, "The exact Wasserstein-2 barycenter of measures on the real line by averaging quantile functions: baryline(vector(λ), vector(x1), vector(a1), vector(x2), vector(a2), …)", (e, _) => Guard(e, LineBarycenterName, "baryline", 3, 41, LineBarycenter)),
        (GaussianBarycenterName, "The Wasserstein-2 barycenter of Gaussian measures by fixed point iteration: barygauss(vector(λ), m1, S1, m2, S2, …)", (e, _) => Guard(e, GaussianBarycenterName, "barygauss", 3, 41, GaussianBarycenterCall)),
        (GridBarycenterName, "The Wasserstein barycenter restricted to a fixed grid, solved exactly as one linear program: barygrid(grid, p, vector(λ), x1, vector(a1), x2, vector(a2), …)", (e, _) => Guard(e, GridBarycenterName, "barygrid", 5, 43, GridBarycenter)),
        (SinkhornName, "Entropic optimal transport by Sinkhorn's algorithm with a bracket on the unregularized cost: sinkhorn(vector(a), vector(b), C, ε) or sinkhorn(vector(a), vector(b), K, kernel), with an optional iteration cap", (e, _) => Guard(e, SinkhornName, "sinkhorn", 4, 5, SinkhornCall)),
        (TotalVariationName, "The total variation distance ½‖a − b‖₁, exactly: tvdist(vector(a), vector(b)) or tvdist(x, vector(a), y, vector(b))", (e, _) => Guard(e, TotalVariationName, "tvdist", 2, 4, TotalVariation)),
        (KullbackLeiblerName, "The Kullback–Leibler divergence Σ aᵢ ln(aᵢ/bᵢ), exactly: kldiv(vector(a), vector(b)) or kldiv(x, vector(a), y, vector(b)), with an optional smoothing weight δ", (e, _) => Guard(e, KullbackLeiblerName, "kldiv", 2, 5, KullbackLeibler)),
        (MmdName, "The maximum mean discrepancy between discrete measures for a stated kernel: mmd(x, vector(a), y, vector(b), gaussian, h), mmd(…, laplace, h) or mmd(…, energy), or mmd(vector(a), vector(b), K) for a kernel matrix K on a common support", (e, _) => Guard(e, MmdName, "mmd", 3, 6, Mmd)),
        (EnergyName, "The energy distance 2E|X − Y| − E|X − X′| − E|Y − Y′| between discrete laws: energydist(x, vector(a), y, vector(b))", (e, _) => Guard(e, EnergyName, "energydist", 4, 4, Energy)),
        (MongeName, "Whether some optimal plan is induced by a map i ↦ σ(i), decided exactly on the tight cells of the optimal potentials: mongemap(vector(a), vector(b), C)", (e, _) => Guard(e, MongeName, "mongemap", 3, 3, MongeMap)),
        (PolytopeName, "The dimension (n′ − 1)(m′ − 1) of the transport polytope U(a, b), with n′ and m′ the atoms of positive weight: otpolytopedim(vector(a), vector(b))", (e, _) => Guard(e, PolytopeName, "otpolytopedim", 2, 2, PolytopeDimension)),
        (CertifyName, "The exact certificate for a given plan P and potentials f, g: primal residual, dual residual and gap, with what they prove: otcertify(P, vector(f), vector(g), vector(a), vector(b), C)", (e, _) => Guard(e, CertifyName, "otcertify", 6, 6, CertifyCall)),
        (LowerBoundName, "The weak-duality lower bound on the transport cost from a given potential f, with g_j = min_i (C_ij − f_i): otlowerbound(vector(f), vector(a), vector(b), C)", (e, _) => Guard(e, LowerBoundName, "otlowerbound", 4, 4, LowerBoundCall)),
        (BuresName, "The Bures distance between covariance matrices, B² = tr(S₀ + S₁ − 2(S₀^½ S₁ S₀^½)^½): bures(S0, S1)", (e, _) => Guard(e, BuresName, "bures", 2, 2, BuresCall)),
        (CyclicalName, "Whether the matching x_i ↦ y_σ(i) is cyclically monotone for the squared distance, with the largest two-point violation: cyclicalcheck(x, y, vector(σ))", (e, _) => Guard(e, CyclicalName, "cyclicalcheck", 3, 3, CyclicalCall)),
        (GeodesicName, "The largest error in W₂²(α_s, α_t) = (t − s)²·W₂²(α₀, α₁) along displacement interpolation: geodesiccheck(x, vector(a), y, vector(b), vector(t)) or geodesiccheck(m0, S0, m1, S1, vector(t))", (e, _) => Guard(e, GeodesicName, "geodesiccheck", 5, 5, GeodesicCall)),
        (CompareName, "TV, KL and W₁ side by side with the slack in Pinsker's inequality and in W₁ ≤ d_max·TV: otcompare(x, vector(a), y, vector(b))", (e, _) => Guard(e, CompareName, "otcompare", 4, 4, CompareCall)),
        (WassersteinMatrixName, "The matrix of pairwise W_p distances between discrete measures, with a triangle-inequality self-test: wassersteinmatrix(p, x1, vector(a1), x2, vector(a2), …)", (e, _) => Guard(e, WassersteinMatrixName, "wassersteinmatrix", 5, 41, WassersteinMatrixCall)),
        (LineMapName, "The monotone transport map T = Q_β ∘ F_α on the line for a source without atoms: otlinemap(F, Q, x, u)", (e, _) => Guard(e, LineMapName, "otlinemap", 4, 4, LineMapCall)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (TransportRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    /// <summary>Reads arguments and remembers whether any value had to be rounded from floating point to a rational.</summary>
    private sealed class Reader
    {
        internal bool Rounded { get; private set; }

        internal Rational Exact(ExpressionNode node, string what)
        {
            if (Ex.TryRational(node, out var value)) return value;
            if (NumericalOperations.TryConstant(node, out var number) && double.IsFinite(number)) { Rounded = true; return FromDouble(number); }
            throw Unreadable(node, what);
        }

        internal void MarkRounded() => Rounded = true;

        internal Rational[] Weights(ExpressionNode node, string what)
        {
            if (node is not FunctionExpression { Name: "vector", Arguments: var items })
            {
                if (IsNumber(node)) return [Exact(node, what)];
                throw Unreadable(node, what);
            }
            if (items.Length == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The {what} is empty.");
            if (items.Length > MaximumAtoms) throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"The {what} has {items.Length} entries; at most {MaximumAtoms} are accepted.");
            return [.. items.Select((item, i) => Exact(item, $"entry {i + 1} of the {what}"))];
        }

        /// <summary>Atoms: a vector of numbers (points on the line), a matrix whose rows are points, or a single number.</summary>
        internal Rational[][] Points(ExpressionNode node, string what)
        {
            if (node is MatrixExpression m)
            {
                var rows = new Rational[m.Rows][];
                for (var i = 0; i < m.Rows; i++)
                {
                    rows[i] = new Rational[m.Columns];
                    for (var j = 0; j < m.Columns; j++) rows[i][j] = Exact(m[i, j], $"entry ({i + 1}, {j + 1}) of the {what}");
                }
                return rows;
            }
            return [.. Weights(node, what).Select(v => new[] { v })];
        }

        internal Rational[,] Matrix(ExpressionNode node, string what)
        {
            if (node is not MatrixExpression m) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The {what} must be a matrix, written matrix(row(…), …).");
            var data = new Rational[m.Rows, m.Columns];
            for (var i = 0; i < m.Rows; i++)
                for (var j = 0; j < m.Columns; j++)
                {
                    if (!Ex.TryRational(m[i, j], out data[i, j]))
                    {
                        if (!NumericalOperations.TryConstant(m[i, j], out var v) || !double.IsFinite(v))
                            throw new TransportRefusal(OptimalTransportCodes.NonfiniteCost, $"Entry ({i + 1}, {j + 1}) of the {what} is not a finite number.");
                        Rounded = true;
                        data[i, j] = FromDouble(v);
                    }
                }
            return data;
        }
    }

    private static bool IsNumber(ExpressionNode node) => Ex.TryRational(node, out _) || NumericalOperations.TryConstant(node, out _);

    private static TransportRefusal Unreadable(ExpressionNode node, string what)
    {
        if (node is FunctionExpression { Name: not "vector" } or SymbolExpression)
            return new TransportRefusal(OptimalTransportCodes.DistributionObjectsMissing, $"The {what} is given as {node.CanonicalForm}, but this engine has no distribution objects; give a discrete measure as atoms and weights, or a law on the line by its quantile function in otquantile.");
        return new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The {what} must be a finite number or a vector of finite numbers.");
    }

    /// <summary>The exact rational equal to the shortest decimal that round-trips the double, or the exact binary value when that fails.</summary>
    internal static Rational FromDouble(double value)
    {
        if (!double.IsFinite(value)) throw new TransportRefusal(OptimalTransportCodes.NonfiniteCost, "A value is not finite.");
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return new Rational((BigInteger)value, BigInteger.One);
        if (decimal.TryParse(value.ToString("R", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var number))
        {
            var bits = decimal.GetBits(number);
            var scale = (bits[3] >> 16) & 0xFF;
            var mantissa = ((BigInteger)(uint)bits[2] << 64) | ((BigInteger)(uint)bits[1] << 32) | (uint)bits[0];
            if (bits[3] < 0) mantissa = -mantissa;
            return new Rational(mantissa, BigInteger.Pow(10, scale));
        }
        var raw = BitConverter.DoubleToInt64Bits(value);
        var exponent = (int)((raw >> 52) & 0x7FF);
        var fraction = raw & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else fraction |= 1L << 52;
        exponent -= 1075;
        var numerator = (BigInteger)fraction * (raw < 0 ? -1 : 1);
        return exponent >= 0 ? new Rational(numerator * BigInteger.Pow(2, exponent), BigInteger.One) : new Rational(numerator, BigInteger.Pow(2, -exponent));
    }

    private static double Real(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) ? value : throw Unreadable(node, what);

    private static double[] Reals(ExpressionNode node, string what)
    {
        if (node is FunctionExpression { Name: "vector", Arguments: var items })
        {
            if (items.Length > MaximumAtoms) throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"The {what} has {items.Length} entries; at most {MaximumAtoms} are accepted.");
            return [.. items.Select((item, i) => Real(item, $"entry {i + 1} of the {what}"))];
        }
        return [Real(node, what)];
    }

    private static DenseMatrix RealMatrix(ExpressionNode node, string what)
    {
        if (node is not MatrixExpression m) return new DenseMatrix(1, 1, [Real(node, what)]);
        var data = new double[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                data[i * m.Columns + j] = NumericalOperations.TryConstant(m[i, j], out var v) && double.IsFinite(v)
                    ? v : throw new TransportRefusal(OptimalTransportCodes.NonfiniteCost, $"Entry ({i + 1}, {j + 1}) of the {what} is not a finite number.");
        return new DenseMatrix(m.Rows, m.Columns, data);
    }

    private static Gaussian ReadGaussian(ExpressionNode mean, ExpressionNode covariance, string which)
    {
        if (covariance is FunctionExpression { Name: "vector" })
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The {which} covariance must be a number or a matrix.");
        return new Gaussian(Reals(mean, $"{which} mean"), RealMatrix(covariance, $"{which} covariance"));
    }

    /// <summary>The exponent p of a Wasserstein cost: a positive rational, with infinity refused.</summary>
    private static Rational Exponent(ExpressionNode node, Reader reader)
    {
        if (node is SymbolExpression { Name: "infinity" or "inf" or "∞" })
            throw new TransportRefusal(OptimalTransportCodes.PInfinity, "W∞, the largest displacement under the best coupling, is not computed here; use a finite p.");
        var p = reader.Exact(node, "exponent p");
        if (p <= Rational.Zero) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "The exponent p must be positive.");
        return p;
    }

    private static int Dimension(Rational[][] points, string what)
    {
        var d = points[0].Length;
        if (points.Any(p => p.Length != d)) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The atoms of the {what} have different dimensions.");
        return d;
    }

    private static void SameLength(int points, int weights, string what)
    {
        if (points != weights) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The {what} has {points} atoms but {weights} weights.");
    }

    /// <summary>‖x − y‖^p: exact when the dimension is 1 and p is whole, when p is an even whole number, or when p is whole and ‖x − y‖ is rational; otherwise rounded from floating point.</summary>
    private static Rational Cost(Rational[] x, Rational[] y, Rational p, Reader reader)
    {
        var squared = Rational.Zero;
        for (var k = 0; k < x.Length; k++) squared += (x[k] - y[k]) * (x[k] - y[k]);
        if (p.Denominator.IsOne && p.Numerator <= 64)
        {
            var whole = (int)p.Numerator;
            if (x.Length == 1) return LineTransport.Power(x[0] - y[0], whole);
            if (whole % 2 == 0)
            {
                var result = Rational.One;
                for (var k = 0; k < whole / 2; k++) result *= squared;
                return result;
            }
            // An odd whole p is still exact when the distance itself is rational, as for a 3-4-5 triangle.
            if (LineTransport.TryRoot(squared, 2, out var norm)) return LineTransport.Power(norm, whole);
        }
        if (squared == Rational.Zero) return Rational.Zero;
        reader.MarkRounded();
        return FromDouble(Math.Pow(squared.ToDouble(), p.ToDouble() / 2));
    }

    private static Rational[,] CostMatrix(Rational[][] x, Rational[][] y, Rational p, Reader reader)
    {
        var cost = new Rational[x.Length, y.Length];
        for (var i = 0; i < x.Length; i++) for (var j = 0; j < y.Length; j++) cost[i, j] = Cost(x[i], y[j], p, reader);
        return cost;
    }

    private static double Distance(Rational[] x, Rational[] y) => Math.Sqrt(x.Zip(y, (u, v) => (u - v).ToDouble() * (u - v).ToDouble()).Sum());

    /// <summary>Whether a square matrix is a metric: zero diagonal, positive and symmetric off the diagonal, and the triangle inequality.</summary>
    internal static string? MetricDefect(Rational[,] d)
    {
        var k = d.GetLength(0);
        if (d.GetLength(1) != k) return "it is not square";
        for (var i = 0; i < k; i++)
        {
            if (d[i, i] != Rational.Zero) return $"entry ({i + 1}, {i + 1}) is not 0";
            for (var j = 0; j < k; j++)
            {
                if (i == j) continue;
                if (d[i, j] != d[j, i]) return $"entries ({i + 1}, {j + 1}) and ({j + 1}, {i + 1}) differ";
                if (d[i, j] <= Rational.Zero) return $"entry ({i + 1}, {j + 1}) is not positive";
            }
        }
        for (var i = 0; i < k; i++)
            for (var j = 0; j < k; j++)
                for (var l = 0; l < k; l++)
                    if (d[i, j] > d[i, l] + d[l, j]) return $"d({i + 1}, {j + 1}) = {d[i, j]} exceeds d({i + 1}, {l + 1}) + d({l + 1}, {j + 1}) = {d[i, l] + d[l, j]}";
        return null;
    }

    // ---- output ------------------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return value switch { double.PositiveInfinity => Ex.Sym("infinity"), _ => Ex.Sym("undefined") };
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        return Ex.Literal(value);
    }

    private static ExpressionNode Vector(params ExpressionNode[] items) => Ex.Fn("vector", items);

    private static ExpressionNode RealMatrixNode(DenseMatrix m)
        => m.Rows == 1 && m.Columns == 1 ? Num(m[0, 0]) : new MatrixExpression(m.Rows, m.Columns, Enumerable.Range(0, m.Rows * m.Columns).Select(k => Num(m[k / m.Columns, k % m.Columns])));

    private static ExpressionNode GaussianNode(Gaussian g)
        => Ex.Fn("normal", g.Dimension == 1 ? Num(g.Mean[0]) : Vector([.. g.Mean.Select(Num)]), RealMatrixNode(g.Covariance));

    /// <summary>A measure as a matrix whose rows are an atom's coordinates followed by its mass.</summary>
    private static ExpressionNode MeasureNode(IReadOnlyList<(Rational[] Point, Rational Mass)> atoms)
    {
        var width = atoms[0].Point.Length + 1;
        return new MatrixExpression(atoms.Count, width, atoms.SelectMany(a => a.Point.Select(Ex.Rat).Append(Ex.Rat(a.Mass))));
    }

    /// <summary>Sums the masses of atoms at the same point and orders the atoms.</summary>
    private static List<(Rational[] Point, Rational Mass)> MergeAtoms(IEnumerable<(Rational[] Point, Rational Mass)> atoms)
        => atoms.Where(a => a.Mass > Rational.Zero)
            .GroupBy(a => string.Join(",", a.Point.Select(v => v.ToString())))
            .Select(g => (g.First().Point, TransportProblem.Sum(g.Select(a => a.Mass))))
            .OrderBy(a => a.Point, PointComparer.Instance)
            .ToList();

    private sealed class PointComparer : IComparer<Rational[]>
    {
        internal static readonly PointComparer Instance = new();

        public int Compare(Rational[]? x, Rational[]? y)
        {
            for (var k = 0; k < Math.Min(x!.Length, y!.Length); k++)
            {
                var c = x[k].CompareTo(y[k]);
                if (c != 0) return c;
            }
            return x.Length.CompareTo(y.Length);
        }
    }

    private static string Text(Rational value) => value.ToString();

    private static string Text(IEnumerable<Rational> values) => "(" + string.Join(", ", values.Select(Text)) + ")";

    private static string Text(Rational[] point) => point.Length == 1 ? Text(point[0]) : Text((IEnumerable<Rational>)point);

    private static string PlanText(Rational[,] plan)
        => "[" + string.Join("; ", Enumerable.Range(0, plan.GetLength(0)).Select(i => string.Join(", ", Enumerable.Range(0, plan.GetLength(1)).Select(j => Text(plan[i, j]))))) + "]";

    private static string MatrixText(DenseMatrix m)
        => "[" + string.Join("; ", Enumerable.Range(0, m.Rows).Select(i => string.Join(", ", Enumerable.Range(0, m.Columns).Select(j => G(m[i, j]))))) + "]";

    /// <summary>The root W_p = (W_p^p)^(1/p) as an exact expression: a rational when it has an exact root, otherwise a radical.</summary>
    private static ExpressionNode Root(Rational value, Rational p)
    {
        if (p == Rational.One || value == Rational.Zero) return Ex.Rat(value);
        if (p.Denominator.IsOne && p.Numerator <= 64 && LineTransport.TryRoot(value, (int)p.Numerator, out var root)) return Ex.Rat(root);
        if (p == new Rational(2, 1)) return Ex.Fn("sqrt", Ex.Rat(value));
        return new BinaryExpression("^", Ex.Rat(value), Ex.Rat(Rational.One / p));
    }
}
