using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal enum CycleStability { Stable, Unstable, Marginal, Undecided }

/// <summary>The kind of loss of hyperbolicity a cycle multiplier on the unit circle signals.</summary>
internal enum MultiplierCrossingKind { None, Fold, Flip, NeimarkSacker }

/// <summary>
/// One cycle of least period k. Points are exact (rational or real algebraic) when the cycle came from exact root isolation. The multiplier is
/// exact when it was identified as a root of the exact multiplier polynomial; otherwise it is a floating-point value and the status says so.
/// </summary>
internal sealed record MapCycle(
    int Period,
    ImmutableArray<ExpressionNode> Points,
    ImmutableArray<double> Approximations,
    ExpressionNode? ExactMultiplier,
    double Multiplier,
    CycleStability Stability,
    AmpStatus Status);

/// <summary>Every real cycle of one least period, with a completeness flag. "No other cycles" is claimed only when <see cref="Complete"/> holds.</summary>
internal sealed record CycleEnumeration(int Period, ImmutableArray<MapCycle> Cycles, bool Complete, AmpStatus Status, string Detail);

/// <summary>A parameter value at which some cycle of the given period has multiplier +1 (fold) or −1 (flip).</summary>
internal sealed record CrossingValue(RealRoot Parameter, ExpressionNode Value, double Approximation, bool RealCycleObserved);

/// <summary>
/// Parameter values solving R(target, p) = 0, where R(m, p) is the exact multiplier polynomial of the least-period-k cycles. The values are exact;
/// whether a real cycle exists at each value is a floating-point observation and is labeled numerical.
/// </summary>
internal sealed record MultiplierCrossings(
    int Period,
    MultiplierCrossingKind Kind,
    ImmutableArray<CrossingValue> Values,
    ImmutableArray<Rational> ExcludedDegenerate,
    bool Complete,
    AmpStatus Status,
    string Detail);

/// <summary>A fixed point of an n-dimensional polynomial map with its multipliers (eigenvalues of the Jacobian).</summary>
internal sealed record MapFixedPoint(
    ImmutableArray<ExpressionNode> Point,
    ImmutableArray<double> Approximation,
    ImmutableArray<Complex> Multipliers,
    CycleStability Stability,
    MultiplierCrossingKind Marginal,
    AmpStatus Status);

internal sealed record FixedPointEnumeration(ImmutableArray<MapFixedPoint> Points, bool Complete, DynamicsDisposition Disposition, string Detail);

/// <summary>
/// A parameter value at which a cycle of period 2^k has multiplier −1, solved in floating point. <see cref="ParameterUncertainty"/> is the parameter
/// component of one further Newton correction at the solution: a first-order error estimate from the residual left there, not a rigorous bound.
/// </summary>
internal sealed record FlipPoint(int Period, double Parameter, double CyclePoint, double Residual, double ParameterUncertainty, int Iterations, AmpStatus Status);

/// <summary>
/// δₙ = (rₙ − rₙ₋₁) / (rₙ₊₁ − rₙ) from three consecutive flips, with the uncertainty propagated from their parameter uncertainties. It is an estimate of
/// the limit of the cascade, not the limit itself.
/// </summary>
internal sealed record CascadeRatio(int Index, double Value, double Uncertainty, AmpStatus Status);

/// <summary>
/// The parameter at which the cascade accumulates (the onset of chaos), extrapolated geometrically from the last three flips:
/// r∞ ≈ rₙ + (rₙ − rₙ₋₁)/(δ − 1) with δ the last gap ratio. <see cref="Uncertainty"/> is the change from the same extrapolation one flip earlier plus the
/// propagated flip uncertainties. It is an estimate of the accumulation point, never a bound on it.
/// </summary>
internal sealed record ChaosOnset(double Value, double Uncertainty, AmpStatus Status);

/// <summary>
/// The flips of a period-doubling cascade found so far, the ratios between successive gaps, the extrapolated onset of chaos when at least four flips
/// were found, and why the search stopped.
/// </summary>
internal sealed record PeriodDoublingCascade(
    ImmutableArray<FlipPoint> Flips,
    ImmutableArray<CascadeRatio> Ratios,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail,
    ChaosOnset? Onset = null);

/// <summary>The attractor observed by iteration at one parameter value: the distinct values visited after the transient.</summary>
internal sealed record OrbitDiagramColumn(double Parameter, ImmutableArray<double> Points, bool Repeats);

/// <summary>An orbit diagram: an observation of the attractor by iteration at each parameter value, not a proof of its period.</summary>
internal sealed record OrbitDiagram(ImmutableArray<OrbitDiagramColumn> Columns, DynamicsDisposition Disposition, AmpStatus Status, string Detail);

/// <summary>
/// Cycles, multipliers and multiplier crossings of polynomial maps. Cycles of a one-dimensional map come from the dynatomic polynomial (the
/// least-period factor of f^k(x) − x) and exact real-root isolation; multipliers and crossing parameters come from resultants over Q[p]. Period-doubling
/// cascades are followed in floating point, each flip solved by the nonlinear-system provider, and orbit diagrams are observed by iteration.
/// </summary>
internal static class MapDynamics
{
    internal const int MaximumPeriod = 6;
    internal const double MarginalTolerance = 1e-9;

    // ---- iteration and dynatomic polynomials --------------------------------------------------------------------------------------------------

    internal static SparsePolynomial Iterate(SparsePolynomial f, string x, int k)
    {
        var result = PolynomialVectorField.Variable(x);
        for (var i = 0; i < k; i++) result = result.Compose(x, f);
        return result;
    }

    /// <summary>The least-period-k factor of f^k(x) − x: the product over d | k of (f^d(x) − x)^μ(k/d), computed by exact division over Q[p].</summary>
    internal static SparsePolynomial Dynatomic(SparsePolynomial f, string x, string? parameter, int k)
    {
        var numerator = BiOne;
        var denominator = BiOne;
        for (var d = 1; d <= k; d++)
        {
            if (k % d != 0) continue;
            var mu = Mobius(k / d);
            if (mu == 0) continue;
            var factor = ToBi(Iterate(f, x, d).Subtract(PolynomialVectorField.Variable(x)), x, parameter);
            if (mu > 0) numerator = Mul(numerator, factor);
            else denominator = Mul(denominator, factor);
        }
        return FromBi(ExactQuotient(numerator, denominator), x, parameter);
    }

    /// <summary>The cycle multiplier along the orbit of x: the product of f′(f^j(x)) for j &lt; k.</summary>
    internal static SparsePolynomial CycleMultiplier(SparsePolynomial f, string x, int k)
    {
        var derivative = f.Derivative(x);
        var product = PolynomialVectorField.Constant(Rational.One);
        for (var j = 0; j < k; j++) product = product.Multiply(derivative.Compose(x, Iterate(f, x, j)));
        return product;
    }

    // ---- cycles of a one-dimensional map at fixed parameter values ----------------------------------------------------------------------------

    internal static CycleEnumeration Cycles(SparsePolynomial f, string x, int k)
    {
        if (k < 1 || k > MaximumPeriod)
            return new(k, [], false, AmpStatus.Formal, $"period {k} is outside the resource profile (1 to {MaximumPeriod})");
        var others = ExactSign.Symbols(f).Where(s => !string.Equals(s, x, StringComparison.OrdinalIgnoreCase)).ToList();
        if (others.Count > 0)
            return new(k, [], false, AmpStatus.Formal, $"the map still contains the parameter {others[0]}; give it a value or use the multiplier-crossing route");

        var q = Dynatomic(f, x, null, k);
        if (q.TotalDegree <= 0)
            return new(k, [], true, AmpStatus.Exact, q.IsZero ? "the dynatomic polynomial vanishes identically (every point is periodic)" : "no point of least period k");
        if (q.IsZero) return new(k, [], false, AmpStatus.Formal, "every point is periodic");
        var analysis = PolynomialRealRoots.Analyze(q, x, CasResourceProfile.Standard);
        var multiplierPolynomial = MultiplierPolynomial(q, CycleMultiplier(f, x, k), x);
        var multiplierRoots = PolynomialRealRoots.Analyze(multiplierPolynomial, "m", CasResourceProfile.Standard);

        var remaining = analysis.Roots.ToList();
        var cycles = new List<MapCycle>();
        var compiled = (Func<double, double>)(value => PolynomialVectorField.EvaluateDouble(f, new Dictionary<string, double> { [x] = value }));
        while (remaining.Count > 0)
        {
            var start = remaining[0];
            var orbit = new List<RealRoot> { start };
            var current = start.Approximate();
            for (var j = 1; j < k; j++)
            {
                current = compiled(current);
                var next = remaining.OrderBy(r => Math.Abs(r.Approximate() - current)).First();
                orbit.Add(next);
            }
            foreach (var point in orbit) remaining.Remove(point);
            cycles.Add(BuildCycle(f, x, k, orbit, multiplierRoots));
        }
        var status = AmpStatusRules.Weakest([AmpStatus.Exact, .. cycles.Select(static c => c.Status)]);
        return new(k, [.. cycles], analysis.Complete, status,
            analysis.Complete ? "real-root isolation of the dynatomic polynomial is complete" : analysis.IncompleteReason ?? "root isolation incomplete");
    }

    private static MapCycle BuildCycle(SparsePolynomial f, string x, int k, List<RealRoot> orbit, RealRootAnalysis multiplierRoots)
    {
        var multiplier = CycleMultiplier(f, x, k);
        var approx = orbit.Select(static r => r.Approximate()).ToImmutableArray();
        var points = orbit.Select(static r => r.ToRadicalExpression()).ToImmutableArray();
        if (orbit[0].Rational is { } exactStart)
        {
            var exact = PolynomialRealRoots.Evaluate(multiplier, x, exactStart);
            var size = exact.Numerator.Sign < 0 ? -exact : exact;
            var stability = size < Rational.One ? CycleStability.Stable : size > Rational.One ? CycleStability.Unstable : CycleStability.Marginal;
            return new(k, points, approx, Ex.Rat(exact), ToDouble(exact), stability, AmpStatus.Exact);
        }

        var value = PolynomialVectorField.EvaluateDouble(multiplier, new Dictionary<string, double> { [x] = approx[0] });
        var nearest = multiplierRoots.Complete
            ? multiplierRoots.Roots.OrderBy(r => Math.Abs(r.Approximate() - value)).ToList()
            : [];
        if (nearest.Count > 0 && (nearest.Count == 1 || Math.Abs(nearest[1].Approximate() - value) > 1e3 * Math.Abs(nearest[0].Approximate() - value) + 1e-9))
        {
            var identified = nearest[0];
            return new(k, points, approx, identified.ToRadicalExpression(), identified.Approximate(), ExactStability(identified), AmpStatus.Exact);
        }
        var floating = Math.Abs(Math.Abs(value) - 1) <= MarginalTolerance ? CycleStability.Marginal
            : Math.Abs(value) < 1 ? CycleStability.Stable : CycleStability.Unstable;
        return new(k, points, approx, null, value, floating, AmpStatus.Numerical);
    }

    /// <summary>Exact stability from an exact real multiplier: |m| compared with 1 by refining its isolating interval away from ±1.</summary>
    private static CycleStability ExactStability(RealRoot multiplier)
    {
        if (multiplier.Rational is { } exact)
        {
            var size = exact.Numerator.Sign < 0 ? -exact : exact;
            return size < Rational.One ? CycleStability.Stable : size > Rational.One ? CycleStability.Unstable : CycleStability.Marginal;
        }
        var number = multiplier.Algebraic!;
        for (var i = 0; i < 400; i++)
        {
            var low = number.LowerBound;
            var high = number.UpperBound;
            if (high < Rational.One && low > -Rational.One) return CycleStability.Stable;
            if (low > Rational.One || high < -Rational.One) return CycleStability.Unstable;
            number = number.Refined();
        }
        return CycleStability.Undecided;
    }

    /// <summary>R(m) = Res_x(q(x), m − M(x)): its real roots are the multipliers of the cycles whose points are the roots of q.</summary>
    private static SparsePolynomial MultiplierPolynomial(SparsePolynomial q, SparsePolynomial multiplier, string x)
    {
        var a = ToBi(q, x, null);
        var b = ToBi(PolynomialVectorField.Variable("m").Subtract(multiplier), x, "m");
        var resultant = Resultant(a, b);
        return SquareFreePart(FromR(resultant, "m"), "m");
    }

    // ---- multiplier crossings in one parameter ------------------------------------------------------------------------------------------------

    /// <summary>
    /// The parameter values at which a least-period-k cycle of x ↦ f(x, p) has multiplier +1 (fold) or −1 (flip), from the exact resultant
    /// Res_x(Φ_k(x, p), M_k(x, p) − target). Values where the leading coefficient of Φ_k vanishes are excluded as degenerate. Whether a real
    /// cycle exists at each value is checked in floating point and labeled as an observation.
    /// </summary>
    internal static MultiplierCrossings Crossings(SparsePolynomial f, string x, string parameter, int k, MultiplierCrossingKind kind)
    {
        if (kind is not (MultiplierCrossingKind.Fold or MultiplierCrossingKind.Flip))
            return new(k, kind, [], [], false, AmpStatus.Formal, "one-dimensional maps have real multipliers, so only fold and flip crossings exist");
        if (k < 1 || k > 3)
            return new(k, kind, [], [], false, AmpStatus.Formal, $"period {k} exceeds the resource profile for exact parametric resultants (1 to 3)");
        var target = kind == MultiplierCrossingKind.Fold ? Rational.One : -Rational.One;
        var q = Dynatomic(f, x, parameter, k);
        var multiplier = CycleMultiplier(f, x, k);
        var a = ToBi(q, x, parameter);
        var b = ToBi(multiplier.Subtract(PolynomialVectorField.Constant(target)), x, parameter);
        var resultant = Resultant(a, b);
        if (resultant.IsZero)
            return new(k, kind, [], [], false, AmpStatus.Formal, "the resultant vanishes identically, so the crossing condition holds on a whole family");

        var leading = a.Lead;
        var excluded = new List<Rational>();
        var cleaned = resultant;
        foreach (var root in RationalRootsOf(leading))
        {
            excluded.Add(root);
            var linear = new RPoly([-root, Rational.One]);
            while (cleaned.Degree > 0 && cleaned.Evaluate(root) == Rational.Zero) cleaned = cleaned.DivRem(linear).Quotient;
        }
        var squareFree = SquareFreePart(FromR(cleaned, parameter), parameter);
        var analysis = PolynomialRealRoots.Analyze(squareFree, parameter, CasResourceProfile.Standard);
        var values = analysis.Roots.Select(root =>
        {
            var value = root.Approximate();
            return new CrossingValue(root, root.ToRadicalExpression(), value, RealCycleWithMultiplier(f, x, parameter, k, value, (double)target.Numerator));
        }).ToImmutableArray();
        return new(k, kind, values, [.. excluded], analysis.Complete, AmpStatus.Exact,
            "exact resultant of the dynatomic polynomial and the multiplier condition; the real-cycle flags are floating-point observations");
    }

    /// <summary>Floating-point observation: does a real least-period-k cycle with multiplier near the target exist at this parameter value?</summary>
    private static bool RealCycleWithMultiplier(SparsePolynomial f, string x, string parameter, int k, double p, double target)
    {
        var map = (Func<double, double>)(value => PolynomialVectorField.EvaluateDouble(f, new Dictionary<string, double> { [x] = value, [parameter] = p }));
        var derivative = f.Derivative(x);
        var q = Dynatomic(f, x, parameter, k);
        var degree = q.DegreeIn(x);
        if (degree < 1) return false;
        var descending = Enumerable.Range(0, degree + 1).Select(power => PolynomialVectorField.EvaluateDouble(q.CoefficientOf(x, degree - power), new Dictionary<string, double> { [parameter] = p })).ToArray();
        if (descending[0] == 0) return false;
        var rows = new double[degree][];
        for (var i = 0; i < degree; i++)
        {
            rows[i] = new double[degree];
            if (i > 0) rows[i][i - 1] = 1;
            rows[i][degree - 1] = -descending[degree - i] / descending[0];
        }
        var companion = DenseMatrix.FromRows(rows);
        var eigen = DenseSpectral.Eigenvalues(companion);
        if (!eigen.IsOk) return false;
        foreach (var root in eigen.Value!)
        {
            if (Math.Abs(root.Imaginary) > 1e-6 * (1 + Math.Abs(root.Real))) continue;
            var product = 1.0;
            var point = root.Real;
            for (var j = 0; j < k; j++)
            {
                product *= PolynomialVectorField.EvaluateDouble(derivative, new Dictionary<string, double> { [x] = point, [parameter] = p });
                point = map(point);
            }
            if (Math.Abs(product - target) < 1e-5 * (1 + Math.Abs(target))) return true;
        }
        return false;
    }

    // ---- n-dimensional fixed points -----------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Fixed points of an n-dimensional polynomial map (components are the images), solved exactly through the polynomial system solver, with the
    /// Jacobian eigenvalues as multipliers. Points are exact; multipliers at irrational points are computed in floating point and labeled numerical.
    /// </summary>
    internal static FixedPointEnumeration FixedPoints(PolynomialVectorField map)
    {
        if (map.Parameters.Length > 0)
            return new([], false, DynamicsDisposition.Refused, $"the map still contains the parameter {map.Parameters[0]}");
        ExpressionNode? relation = null;
        for (var i = 0; i < map.Dimension; i++)
        {
            var residual = map.Components[i].Subtract(PolynomialVectorField.Variable(map.Variables[i]));
            var equation = new BinaryExpression("==", residual.ToExpression(), Ex.Int(0));
            relation = relation is null ? equation : new BinaryExpression("and", relation, equation);
        }
        var solved = SystemSolver.Solve(new SolverRequest(relation!, map.Variables));
        if (solved.Solutions is EmptySolutionSet)
            return new([], solved.Completeness == SolutionCompleteness.ProvenComplete, DynamicsDisposition.Proven, "the map has no real fixed point");
        if (solved.Solutions is not TupleSolutionSet tuples)
            return new([], false, DynamicsDisposition.Unknown, $"the system solver returned {solved.Solutions.GetType().Name} ({solved.FallbackReason ?? solved.Status.ToString()})");

        var jacobian = map.CompileJacobianDouble();
        var points = new List<MapFixedPoint>();
        foreach (var tuple in tuples.Tuples)
        {
            var ordered = map.Variables.Select(v => tuple.Values[tuples.Unknowns.IndexOf(v)]).ToList();
            var approx = ordered.Select(e => e.Approximation ?? (Ex.TryRational(e.Value, out var r) ? ToDouble(r) : double.NaN)).ToImmutableArray();
            var exactPoint = ordered.All(e => Ex.TryRational(e.Value, out _))
                ? ordered.Select(e => { Ex.TryRational(e.Value, out var r); return r; }).ToArray()
                : null;
            var multipliers = Multipliers(map, exactPoint, approx, jacobian, out var status);
            var (stability, marginal) = Classify(multipliers);
            points.Add(new([.. ordered.Select(static e => e.Value)], approx, [.. multipliers], stability, marginal, status));
        }
        var complete = solved.Completeness == SolutionCompleteness.ProvenComplete;
        return new([.. points], complete, DynamicsDisposition.Proven, complete ? "the polynomial system solver reports the solution set complete" : $"completeness: {solved.Completeness}");
    }

    private static Complex[] Multipliers(PolynomialVectorField map, Rational[]? exactPoint, ImmutableArray<double> approx, Func<double[], double[,]> jacobian, out AmpStatus status)
    {
        double[,] values;
        if (exactPoint is not null && map.JacobianAt(exactPoint) is { } exact)
        {
            values = new double[map.Dimension, map.Dimension];
            for (var i = 0; i < map.Dimension; i++) for (var j = 0; j < map.Dimension; j++) values[i, j] = ToDouble(exact[i, j]);
        }
        else values = jacobian([.. approx]);
        status = AmpStatus.Numerical;
        var rows = Enumerable.Range(0, map.Dimension).Select(i => Enumerable.Range(0, map.Dimension).Select(j => values[i, j]).ToArray()).ToArray();
        var eigen = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(rows));
        return eigen.IsOk ? eigen.Value! : [];
    }

    /// <summary>Stability from multipliers, with a marginal band; the marginal kind names which crossing a multiplier on the unit circle signals.</summary>
    internal static (CycleStability Stability, MultiplierCrossingKind Marginal) Classify(IReadOnlyList<Complex> multipliers)
    {
        if (multipliers.Count == 0) return (CycleStability.Undecided, MultiplierCrossingKind.None);
        var marginal = MultiplierCrossingKind.None;
        foreach (var m in multipliers)
        {
            if (Math.Abs(m.Magnitude - 1) > MarginalTolerance) continue;
            marginal = Math.Abs(m.Imaginary) > MarginalTolerance ? MultiplierCrossingKind.NeimarkSacker
                : m.Real > 0 ? MultiplierCrossingKind.Fold : MultiplierCrossingKind.Flip;
        }
        if (marginal != MultiplierCrossingKind.None) return (CycleStability.Marginal, marginal);
        return (multipliers.All(static m => m.Magnitude < 1) ? CycleStability.Stable : CycleStability.Unstable, MultiplierCrossingKind.None);
    }

    // ---- period-doubling cascades and orbit diagrams (floating point) --------------------------------------------------------------------------

    internal const int MaximumCascadeFlips = 12;

    /// <summary>
    /// Follows the period-doubling cascade of x ↦ f(x, p) from a parameter value at which the fixed point reached from <paramref name="startPoint"/>
    /// attracts. For each period P = 2^k in turn, the attracting P-cycle is observed by iteration at a probe parameter, and Newton (the nonlinear-system
    /// provider) solves f^P(x) − x = 0, (f^P)′(x) + 1 = 0 in (x, p) with the exact Jacobian of the P-fold iterate. A solution has least period exactly P:
    /// a point of period d &lt; P dividing 2^k has (f^P)′ = ((f^d)′)^(P/d) ≥ 0 with P/d even, never −1. The search stops, unverified, when no attracting
    /// cycle is seen, Newton does not converge, or the flips stop increasing with shrinking gaps (the solver may have reached a different branch).
    /// The flips are numerical; the gap ratios δₙ are estimates of the cascade limit.
    /// </summary>
    internal static PeriodDoublingCascade PeriodDoublingCascade(SparsePolynomial f, string x, string parameter, double startParameter, double startPoint, int flips)
    {
        ArgumentNullException.ThrowIfNull(f);
        PeriodDoublingCascade Refuse(string detail) => new([], [], DynamicsDisposition.Refused, AmpStatus.Numerical, detail);
        var symbols = f.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Distinct(StringComparer.OrdinalIgnoreCase).ToList();
        if (symbols.FirstOrDefault(s => !s.Equals(x, StringComparison.OrdinalIgnoreCase) && !s.Equals(parameter, StringComparison.OrdinalIgnoreCase)) is { } extra)
            return Refuse($"the map contains the symbol {extra}, which is neither the variable nor the parameter");
        if (f.Derivative(parameter).IsZero) return Refuse($"the map does not depend on the parameter {parameter}");
        if (flips < 1 || flips > MaximumCascadeFlips) return Refuse($"the number of flips must be between 1 and {MaximumCascadeFlips}");
        if (!double.IsFinite(startParameter) || !double.IsFinite(startPoint)) return Refuse("the start parameter and start point must be finite");

        var fx = f.Derivative(x);
        var map = CompileBivariate(f, x, parameter);
        var slope = CompileBivariate(fx, x, parameter);
        var parameterSlope = CompileBivariate(f.Derivative(parameter), x, parameter);
        var curvature = CompileBivariate(fx.Derivative(x), x, parameter);
        var mixed = CompileBivariate(fx.Derivative(parameter), x, parameter);

        double Iterate(double u, double p, int count)
        {
            for (var i = 0; i < count && double.IsFinite(u); i++) u = map(u, p);
            return u;
        }

        // The P-fold iterate and its multiplier with their partial derivatives in (x₀, p). For a one-dimensional map ∂x_P/∂x₀ is the multiplier itself.
        (double End, double Multiplier, double EndByP, double MultiplierByX, double MultiplierByP) Orbit(double x0, double p, int period)
        {
            double u = x0, m = 1, b = 0, mx = 0, mp = 0;
            for (var j = 0; j < period; j++)
            {
                var d = slope(u, p);
                var dd = curvature(u, p);
                var nextMx = mx * d + m * dd * m;
                var nextMp = mp * d + m * (dd * b + mixed(u, p));
                b = d * b + parameterSlope(u, p);
                mx = nextMx;
                mp = nextMp;
                m *= d;
                u = map(u, p);
            }
            return (u, m, b, mx, mp);
        }

        var found = new List<FlipPoint>();
        var previousPoint = startPoint;
        string? stop = null;
        for (var k = 0; k < flips && stop is null; k++)
        {
            var period = 1 << k;
            double probe;
            if (k == 0) probe = startParameter;
            else
            {
                var lastFlip = found[k - 1].Parameter;
                var previousGap = k == 1 ? lastFlip - startParameter : lastFlip - found[k - 2].Parameter;
                var ratio = k >= 3 ? (found[k - 2].Parameter - found[k - 3].Parameter) / previousGap : 4;
                probe = lastFlip + 0.5 * previousGap / Math.Max(ratio, 1);
            }

            var u = Iterate(previousPoint, probe, 2000 + 200 * period);
            var scale = Math.Max(1, Math.Abs(u));
            if (!double.IsFinite(u) || Math.Abs(Iterate(u, probe, period) - u) > 1e-9 * scale || (period > 1 && Math.Abs(Iterate(u, probe, period / 2) - u) <= 1e-6 * scale))
            {
                stop = $"no attracting cycle of period {period} was observed by iteration at {parameter} = {probe:G10}";
                break;
            }
            var probeMultiplier = Orbit(u, probe, period).Multiplier;
            // The doubled cycle is born with multiplier +1 at the previous flip; extrapolate linearly through the probe to multiplier −1.
            var guess = k > 0 && probeMultiplier < 1 - 1e-3 ? found[k - 1].Parameter + (probe - found[k - 1].Parameter) * 2 / (1 - probeMultiplier) : probe;

            var newton = NonlinearSystems.Newton(
                z => { var o = Orbit(z[0], z[1], period); return [o.End - z[0], o.Multiplier + 1]; },
                z => { var o = Orbit(z[0], z[1], period); return new[,] { { o.Multiplier - 1, o.EndByP }, { o.MultiplierByX, o.MultiplierByP } }; },
                [u, guess], new NumericalTolerance(CascadeResidualPerIterate * period, 1e-15), CascadeBudget);
            if (!newton.Converged)
            {
                stop = $"Newton for the period-{period} flip did not converge ({newton.Status}): {newton.Diagnostic}";
                break;
            }
            var (point, value) = (newton.Value![0], newton.Value[1]);
            var lowerBound = k == 0 ? startParameter : found[k - 1].Parameter;
            if (!(value > lowerBound))
            {
                stop = $"the period-{period} flip at {parameter} = {value:G10} is not beyond the previous flip at {lowerBound:G10}; the solver reached a different branch";
                break;
            }
            if (k >= 2 && !(value - found[k - 1].Parameter < found[k - 1].Parameter - found[k - 2].Parameter))
            {
                stop = $"the gap before the period-{period} flip did not shrink; the solver may have reached a different branch";
                break;
            }
            // One more Newton correction at the solution: its parameter component is the first-order error left by the final residual, which at
            // this point is dominated by rounding in the P-fold iterate.
            var final = Orbit(point, value, period);
            var (r0, r1) = (final.End - point, final.Multiplier + 1);
            var (j00, j01, j10, j11) = (final.Multiplier - 1, final.EndByP, final.MultiplierByX, final.MultiplierByP);
            var determinant = j00 * j11 - j01 * j10;
            var uncertainty = Math.Abs((j00 * r1 - j10 * r0) / determinant);
            if (!double.IsFinite(uncertainty))
            {
                stop = $"the flip conditions are singular at the period-{period} solution, so its parameter error cannot be estimated";
                break;
            }
            found.Add(new(period, value, point, newton.Residual, uncertainty, newton.Iterations, AmpStatus.Numerical));
            previousPoint = point;
        }

        var ratios = ImmutableArray.CreateBuilder<CascadeRatio>();
        for (var n = 1; n + 1 < found.Count; n++)
        {
            var before = found[n].Parameter - found[n - 1].Parameter;
            var after = found[n + 1].Parameter - found[n].Parameter;
            var delta = before / after;
            var e0 = found[n - 1].ParameterUncertainty;
            var e1 = found[n].ParameterUncertainty;
            var e2 = found[n + 1].ParameterUncertainty;
            var uncertainty = Math.Abs(delta) * ((e0 + e1) / Math.Abs(before) + (e1 + e2) / Math.Abs(after));
            ratios.Add(new(n, delta, uncertainty, AmpStatus.Estimate));
        }

        var onset = ExtrapolateOnset(found);
        var summary = $"{found.Count} of {flips} flips found by Newton on the {parameter}-extended flip conditions; gap ratios are estimates of the cascade limit"
            + (onset is null ? "" : $"; the onset of chaos is estimated at {parameter} ≈ {onset.Value:G10} ± {onset.Uncertainty:G2}");
        return stop is null
            ? new([.. found], ratios.ToImmutable(), DynamicsDisposition.Proven, AmpStatus.Numerical, summary, onset)
            : new([.. found], ratios.ToImmutable(), DynamicsDisposition.Unverified, AmpStatus.Numerical, $"{summary}; stopped: {stop}", onset);
    }

    /// <summary>
    /// Geometric extrapolation of the flips to their accumulation point. Gaps shrinking by a ratio δ sum to (rₙ − rₙ₋₁)/(δ − 1) beyond rₙ. With four or
    /// more flips the extrapolation from the last three is compared with the one from the three before; their difference, plus the flip
    /// uncertainties carried through, is reported as the uncertainty. Fewer than four flips, or gaps that are not shrinking, give no estimate.
    /// </summary>
    private static ChaosOnset? ExtrapolateOnset(IReadOnlyList<FlipPoint> found)
    {
        if (found.Count < 4) return null;
        double? Extrapolate(int last)
        {
            var before = found[last - 1].Parameter - found[last - 2].Parameter;
            var after = found[last].Parameter - found[last - 1].Parameter;
            var delta = before / after;
            return after > 0 && delta > 1 && double.IsFinite(delta) ? found[last].Parameter + after / (delta - 1) : null;
        }
        if (Extrapolate(found.Count - 1) is not { } value || Extrapolate(found.Count - 2) is not { } earlier) return null;
        // The extrapolation is rₙ + a²/(b − a) with a = rₙ − rₙ₋₁ and b = rₙ₋₁ − rₙ₋₂. Its partial derivative in each of the three flips is at most
        // 1 + 2a/(b − a) + 2a²/(b − a)² in magnitude, which bounds the first-order effect of their uncertainties.
        var a = found[^1].Parameter - found[^2].Parameter;
        var b = found[^2].Parameter - found[^3].Parameter;
        var gain = 1 + 2 * a / (b - a) + 2 * a * a / ((b - a) * (b - a));
        var propagated = gain * (found[^1].ParameterUncertainty + found[^2].ParameterUncertainty + found[^3].ParameterUncertainty);
        return new(value, Math.Abs(value - earlier) + propagated, AmpStatus.Estimate);
    }

    /// <summary>
    /// An orbit diagram of x ↦ f(x, p): at each parameter value, iterate from <paramref name="startPoint"/> through the transient and collect the
    /// distinct values visited in the next <paramref name="samples"/> iterates (values within 1e-7 relative are merged). A column repeats when fewer
    /// distinct values than samples were seen. This is an observation of the attractor, not a proof of its period.
    /// </summary>
    internal static OrbitDiagram BifurcationDiagram(SparsePolynomial f, string x, string parameter, IReadOnlyList<double> parameters, double startPoint, int transient = 2000, int samples = 256)
    {
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(parameters);
        var symbols = f.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Distinct(StringComparer.OrdinalIgnoreCase);
        if (symbols.FirstOrDefault(s => !s.Equals(x, StringComparison.OrdinalIgnoreCase) && !s.Equals(parameter, StringComparison.OrdinalIgnoreCase)) is { } extra)
            return new([], DynamicsDisposition.Refused, AmpStatus.Numerical, $"the map contains the symbol {extra}, which is neither the variable nor the parameter");
        if (transient < 0 || samples < 1 || samples > 100_000 || parameters.Count > 10_000)
            return new([], DynamicsDisposition.Refused, AmpStatus.Numerical, "the transient must be non-negative, with 1 to 100000 samples and at most 10000 parameter values");

        var map = CompileBivariate(f, x, parameter);
        var columns = ImmutableArray.CreateBuilder<OrbitDiagramColumn>(parameters.Count);
        foreach (var p in parameters)
        {
            var u = startPoint;
            for (var i = 0; i < transient && double.IsFinite(u); i++) u = map(u, p);
            var visited = new List<double>();
            for (var i = 0; i < samples && double.IsFinite(u); i++)
            {
                if (!visited.Any(v => Math.Abs(v - u) <= 1e-7 * Math.Max(1, Math.Abs(u)))) visited.Add(u);
                u = map(u, p);
            }
            columns.Add(double.IsFinite(u)
                ? new(p, [.. visited.Order()], visited.Count < samples)
                : new(p, [], false));
        }
        var escaped = columns.Count(static c => c.Points.IsEmpty);
        return escaped == 0
            ? new(columns.ToImmutable(), DynamicsDisposition.Proven, AmpStatus.Numerical, "the attractor observed by iteration at each parameter value")
            : new(columns.ToImmutable(), DynamicsDisposition.Unverified, AmpStatus.Numerical,
                $"the attractor observed by iteration; the orbit escaped or became non-finite at {escaped} of {columns.Count} parameter values, whose columns are empty");
    }

    /// <summary>Rounding in a P-fold iterate grows about linearly with P, so the residual criterion is scaled by the period.</summary>
    private const double CascadeResidualPerIterate = 1e-13;
    private static readonly NumericalBudget CascadeBudget = new(60, 600);

    /// <summary>A polynomial in one variable and one parameter evaluated in double precision without a dictionary per call.</summary>
    private static Func<double, double, double> CompileBivariate(SparsePolynomial polynomial, string x, string parameter)
    {
        var terms = polynomial.Terms.Select(pair => (
            Coefficient: pair.Value.ToDouble(),
            X: pair.Key.Exponents.FirstOrDefault(e => e.Key.Equals(x, StringComparison.OrdinalIgnoreCase)).Value,
            P: pair.Key.Exponents.FirstOrDefault(e => e.Key.Equals(parameter, StringComparison.OrdinalIgnoreCase)).Value)).ToArray();
        static double Power(double value, int exponent)
        {
            var result = 1.0;
            for (var i = 0; i < exponent; i++) result *= value;
            return result;
        }
        return (u, p) =>
        {
            var total = 0.0;
            foreach (var (coefficient, ex, ep) in terms) total += coefficient * Power(u, ex) * Power(p, ep);
            return total;
        };
    }

    // ---- exact helpers over Q[p][x] -----------------------------------------------------------------------------------------------------------

    private static double ToDouble(Rational value) => value.ToDouble();

    private static readonly BiPoly BiOne = new([RPoly.One]);

    private static int Mobius(int n)
    {
        var result = 1;
        for (var p = 2; p * p <= n; p++)
        {
            if (n % p != 0) continue;
            n /= p;
            if (n % p == 0) return 0;
            result = -result;
        }
        return n > 1 ? -result : result;
    }

    internal static BiPoly ToBi(SparsePolynomial polynomial, string x, string? parameter)
    {
        var degree = Math.Max(0, polynomial.DegreeIn(x));
        var coefficients = new List<RPoly>();
        for (var power = 0; power <= degree; power++)
        {
            var c = polynomial.CoefficientOf(x, power);
            coefficients.Add(ToR(c, parameter));
        }
        return new BiPoly(coefficients);
    }

    private static RPoly ToR(SparsePolynomial c, string? parameter)
    {
        if (c.IsZero) return RPoly.Zero;
        var symbols = ExactSign.Symbols(c);
        if (symbols.Count == 0) return RPoly.Const(c.Terms.Values.Single());
        if (parameter is null || symbols.Count > 1 || !string.Equals(symbols[0], parameter, StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException($"unexpected symbol {symbols[0]} in a coefficient");
        var descending = c.CoefficientList(parameter);
        return new RPoly(descending.Reverse());
    }

    internal static SparsePolynomial FromBi(BiPoly bi, string x, string? parameter)
    {
        var result = SparsePolynomial.Zero;
        for (var power = 0; power <= bi.Degree; power++)
        {
            var coefficient = parameter is null ? PolynomialVectorField.Constant(bi[power][0]) : FromR(bi[power], parameter);
            if (bi[power].Degree > 0 && parameter is null) throw new InvalidOperationException("a parameter-dependent coefficient needs a parameter name");
            result = result.Add(coefficient.Multiply(PolynomialVectorField.Variable(x).Power(power)));
        }
        return result;
    }

    private static SparsePolynomial FromR(RPoly r, string variable)
    {
        var result = SparsePolynomial.Zero;
        for (var power = 0; power <= r.Degree; power++)
            if (r[power] != Rational.Zero) result = result.Add(PolynomialVectorField.Variable(variable).Power(power).Scale(r[power]));
        return result;
    }

    private static BiPoly Mul(BiPoly a, BiPoly b)
    {
        if (a.IsZero || b.IsZero) return BiPoly.Zero;
        var result = new RPoly[a.Degree + b.Degree + 1];
        for (var i = 0; i < result.Length; i++) result[i] = RPoly.Zero;
        for (var i = 0; i <= a.Degree; i++)
            for (var j = 0; j <= b.Degree; j++)
                result[i + j] = result[i + j].Add(a[i].Mul(b[j]));
        return new BiPoly(result);
    }

    /// <summary>Exact quotient a / b in Q[p][x]; every long-division step is an exact division in Q[p] because b divides a.</summary>
    private static BiPoly ExactQuotient(BiPoly a, BiPoly b)
    {
        var quotient = new RPoly[Math.Max(0, a.Degree - b.Degree + 1)];
        for (var i = 0; i < quotient.Length; i++) quotient[i] = RPoly.Zero;
        var remainder = a;
        while (!remainder.IsZero && remainder.Degree >= b.Degree)
        {
            var shift = remainder.Degree - b.Degree;
            var coefficient = AmpPoly.ExactDivide(remainder.Lead, b.Lead);
            quotient[shift] = coefficient;
            remainder = remainder.Sub(b.ShiftUp(shift).ScaleBy(coefficient));
        }
        if (!remainder.IsZero) throw new InvalidOperationException("the dynatomic division left a remainder");
        return new BiPoly(quotient);
    }

    private static RPoly Resultant(BiPoly a, BiPoly b)
    {
        if (a.Degree == b.Degree) b = BiPoly.PseudoRemainder(b, a);
        if (b.IsZero) return RPoly.Zero;
        if (b.Degree == 0)
            return b[0].Pow(Math.Max(1, a.Degree));
        return Subresultants.Chain(a, b).Resultant;
    }

    private static SparsePolynomial SquareFreePart(SparsePolynomial polynomial, string variable)
    {
        if (polynomial.TotalDegree <= 0) return polynomial;
        var result = PolynomialVectorField.Constant(Rational.One);
        foreach (var (part, _) in PolynomialRealRoots.SquareFreeDecomposition(polynomial, variable)) result = result.Multiply(part);
        return result;
    }

    private static IEnumerable<Rational> RationalRootsOf(RPoly polynomial)
    {
        if (polynomial.Degree < 1) yield break;
        var sparse = FromR(polynomial, "p");
        foreach (var root in PolynomialRealRoots.Analyze(sparse, "p", CasResourceProfile.Standard).Roots)
            if (root.Rational is { } value) yield return value;
    }
}
