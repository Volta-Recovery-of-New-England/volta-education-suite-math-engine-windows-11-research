using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal enum ContinuationMethod { NaturalParameter, PseudoArclength, BranchSwitching, TwoParameterFold, TwoParameterHopf, PeriodicOrbitBranch }

internal enum SpecialPointKind
{
    /// <summary>The parameter component of the branch tangent changes sign: the branch turns back in the parameter.</summary>
    Fold,
    /// <summary>The determinant of the bordered Jacobian changes sign along the branch: another branch crosses it.</summary>
    BranchPoint,
    /// <summary>A sum of two eigenvalues of F_x crosses zero and the pair is complex: a Hopf point.</summary>
    Hopf,
    /// <summary>A sum of two eigenvalues crosses zero but the pair is real (λ, −λ). Not a bifurcation of the equilibrium.</summary>
    NeutralSaddle,
}

internal enum ContinuationStop
{
    /// <summary>The branch left the requested parameter interval; the last point is the first one outside it.</summary>
    ReachedParameterBound,
    /// <summary>The requested number of points was computed.</summary>
    PointLimit,
    /// <summary>The corrector did not converge even at the minimum step.</summary>
    CorrectorFailed,
    /// <summary>Consecutive tangents turned by more than the allowed angle even at the minimum step.</summary>
    StepTooSmall,
    /// <summary>A condition the route needs along the whole curve stopped holding (for a Hopf curve, ω² > 0).</summary>
    DefiningConditionLost,
    /// <summary>The input violates a precondition; no point was computed.</summary>
    Refused,
}

/// <param name="State">The state part of the point. For a two-parameter curve it is (x, first parameter); for a periodic branch it is (x₀, T).</param>
/// <param name="Tangent">The unit tangent in (state, parameter), oriented in the direction of travel. Empty when it was not computed.</param>
internal sealed record ContinuationPoint(ImmutableArray<double> State, double Parameter, ImmutableArray<double> Tangent, double Residual, int CorrectorIterations);

/// <param name="Located">True when the test function's zero was bracketed and converged (Brent on the arclength); false when only the step that
/// contains it is known, in which case the point given is the end of that step.</param>
internal sealed record SpecialPoint(SpecialPointKind Kind, ImmutableArray<double> State, double Parameter, ImmutableArray<double> Tangent, bool Located,
    double Residual, AmpStatus Status, string Detail);

/// <param name="Disposition">Proven when the branch reached its parameter bound or point limit and every special point found on it was located;
/// Unverified when the corrector or step control stopped the run or a special point was only bracketed; Refused for invalid input.</param>
internal sealed record ContinuationBranch(
    ContinuationMethod Method,
    ImmutableArray<ContinuationPoint> Points,
    ImmutableArray<SpecialPoint> SpecialPoints,
    ContinuationStop Stop,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail)
{
    internal IEnumerable<SpecialPoint> OfKind(SpecialPointKind kind) => SpecialPoints.Where(p => p.Kind == kind);
}

/// <summary>Step control, bounds and detection switches for one continuation run.</summary>
internal sealed record ContinuationSettings
{
    internal double InitialStep { get; init; } = 0.05;
    internal double MinimumStep { get; init; } = 1e-6;
    internal double MaximumStep { get; init; } = 0.5;
    internal int MaximumPoints { get; init; } = 500;
    internal double ParameterMinimum { get; init; } = double.NegativeInfinity;
    internal double ParameterMaximum { get; init; } = double.PositiveInfinity;
    /// <summary>The corrector's tolerance, passed to the Newton provider unchanged.</summary>
    internal NumericalTolerance Tolerance { get; init; } = new(1e-10, 1e-10);
    internal NumericalBudget CorrectorBudget { get; init; } = new(25, 10_000);
    /// <summary>A step is rejected (and halved) when consecutive unit tangents have a smaller inner product than this.</summary>
    internal double MinimumTangentCosine { get; init; } = 0.9;
    internal bool DetectFolds { get; init; } = true;
    internal bool DetectBranchPoints { get; init; } = true;
    /// <summary>Hopf detection uses det(2F_x⊙I), which is formed only for 2 ≤ n ≤ <see cref="Continuation.MaximumHopfDimension"/>.</summary>
    internal bool DetectHopf { get; init; } = true;

    internal static ContinuationSettings Default { get; } = new();

    internal string? Problem()
    {
        if (!(MinimumStep > 0) || !(InitialStep >= MinimumStep) || !(MaximumStep >= InitialStep) || !double.IsFinite(MaximumStep))
            return "the steps must satisfy 0 < minimum ≤ initial ≤ maximum < ∞";
        if (MaximumPoints < 2) return "at least two points are needed";
        if (double.IsNaN(ParameterMinimum) || double.IsNaN(ParameterMaximum) || ParameterMinimum >= ParameterMaximum) return "the parameter interval must be non-empty";
        if (!(MinimumTangentCosine > 0 && MinimumTangentCosine < 1)) return "the minimum tangent cosine must lie in (0, 1)";
        return null;
    }
}

/// <summary>
/// A one-parameter family of n equations F(y) = 0 in y = (x, λ) ∈ Rⁿ⁺¹. The Jacobian DH = [F_x | F_λ] is analytic when supplied; otherwise
/// (or for a missing parameter column) it is formed by central differences and <see cref="JacobianNote"/> says so.
/// </summary>
internal sealed class ContinuationProblem
{
    private readonly Func<double[], double[]> _residual;
    private readonly Func<double[], double[,]>? _jacobian;

    internal ContinuationProblem(int dimension, Func<double[], double[]> residual, Func<double[], double[,]>? jacobian, string description, string? jacobianNote = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        ArgumentNullException.ThrowIfNull(residual);
        Dimension = dimension;
        _residual = residual;
        _jacobian = jacobian;
        Description = description;
        JacobianNote = jacobianNote ?? (jacobian is null ? "central-difference Jacobian" : "analytic Jacobian");
    }

    internal int Dimension { get; }
    internal string Description { get; }
    internal string JacobianNote { get; }

    /// <summary>A problem from F(x, λ) with an optional state Jacobian F_x and parameter derivative F_λ.</summary>
    internal static ContinuationProblem Create(int dimension, Func<double[], double, double[]> residual, Func<double[], double, double[,]>? stateJacobian = null,
        Func<double[], double, double[]>? parameterDerivative = null, string description = "")
    {
        ArgumentNullException.ThrowIfNull(residual);
        var n = dimension;
        double[] Residual(double[] y) => residual(y[..n], y[n]);
        if (stateJacobian is null) return new(n, Residual, null, description);
        double[,] Jacobian(double[] y)
        {
            var x = y[..n];
            var fx = stateJacobian(x, y[n]);
            var fl = parameterDerivative?.Invoke(x, y[n]) ?? ParameterColumn(Residual, y);
            var j = new double[n, n + 1];
            for (var r = 0; r < n; r++)
            {
                for (var c = 0; c < n; c++) j[r, c] = fx[r, c];
                j[r, n] = fl[r];
            }
            return j;
        }
        return new(n, Residual, Jacobian, description, parameterDerivative is null ? "analytic state Jacobian, central-difference parameter column" : "analytic Jacobian");
    }

    /// <summary>The field as F(x, λ) with exact polynomial derivatives evaluated in double precision. Every other parameter must already have a value.</summary>
    internal static ContinuationProblem? FromField(PolynomialVectorField field, string parameter, out string? refusal)
    {
        var compiled = CompiledPolynomialField.TryCompile(field, [parameter], out refusal);
        if (compiled is null) return null;
        if (!field.Parameters.Contains(parameter, StringComparer.OrdinalIgnoreCase))
        {
            refusal = $"the field does not depend on {parameter}, so there is no branch to continue in it";
            return null;
        }
        return Create(field.Dimension, (x, l) => compiled.Values(x, [l]), (x, l) => compiled.StateJacobian(x, [l]),
            (x, l) => compiled.ParameterDerivative(x, [l], 0), $"polynomial field in ({string.Join(", ", field.Variables)}) with parameter {compiled.Parameters[0]}");
    }

    internal double[] Residual(double[] y) => _residual((double[])y.Clone());

    /// <summary>DH at y as an n × (n + 1) matrix, or null when it is not finite or has the wrong shape.</summary>
    internal double[,]? Jacobian(double[] y)
    {
        var j = _jacobian is null ? NonlinearSystems.FiniteDifferenceJacobian(_residual, y) : _jacobian((double[])y.Clone());
        if (j is null || j.GetLength(0) != Dimension || j.GetLength(1) != Dimension + 1) return null;
        foreach (var v in j) if (!double.IsFinite(v)) return null;
        return j;
    }

    private static double[] ParameterColumn(Func<double[], double[]> residual, double[] y)
    {
        var n = y.Length - 1;
        var j = NonlinearSystems.FiniteDifferenceJacobian(v => residual([.. y[..n], v[0]]), [y[n]]);
        var column = new double[n];
        for (var r = 0; r < n; r++) column[r] = j is null ? double.NaN : j[r, 0];
        return column;
    }
}

/// <summary>
/// A two-parameter family F(x, a, b) = 0 for fold and Hopf curves. Derivatives are optional, as for <see cref="ContinuationProblem"/>.
/// </summary>
internal sealed class TwoParameterProblem(int dimension, Func<double[], double, double, double[]> residual, Func<double[], double, double, double[,]>? stateJacobian = null,
    Func<double[], double, double, double[]>? derivativeA = null, Func<double[], double, double, double[]>? derivativeB = null, string description = "")
{
    internal int Dimension { get; } = dimension;
    internal string Description { get; } = description;
    internal Func<double[], double, double, double[]> Residual { get; } = residual;
    internal Func<double[], double, double, double[,]>? StateJacobian { get; } = stateJacobian;
    internal Func<double[], double, double, double[]>? DerivativeA { get; } = derivativeA;
    internal Func<double[], double, double, double[]>? DerivativeB { get; } = derivativeB;

    internal static TwoParameterProblem? FromField(PolynomialVectorField field, string first, string second, out string? refusal)
    {
        if (first.Equals(second, StringComparison.OrdinalIgnoreCase)) { refusal = "the two parameters must differ"; return null; }
        var compiled = CompiledPolynomialField.TryCompile(field, [first, second], out refusal);
        if (compiled is null) return null;
        return new(field.Dimension, (x, a, b) => compiled.Values(x, [a, b]), (x, a, b) => compiled.StateJacobian(x, [a, b]),
            (x, a, b) => compiled.ParameterDerivative(x, [a, b], 0), (x, a, b) => compiled.ParameterDerivative(x, [a, b], 1),
            $"polynomial field in ({string.Join(", ", field.Variables)}) with parameters {compiled.Parameters[0]}, {compiled.Parameters[1]}");
    }
}

/// <summary>
/// Numerical continuation of solution branches of F(x, λ) = 0: natural-parameter and pseudo-arclength continuation of equilibria with fold,
/// branch-point and Hopf detection, branch switching at a simple branch point, two-parameter fold and Hopf curves on minimally extended systems,
/// and periodic-orbit branches by shooting. Every corrector is a call of the nonlinear-system Newton provider; nothing here takes a Newton step of
/// its own. Every result is double precision and labeled numerical.
/// </summary>
/// <remarks>
/// <para>Pseudo-arclength: from a point y_k with unit tangent t_k the predictor is y_k + h·t_k and the corrector solves F(y) = 0 together with
/// t_k·(y − y_k) = h. The next tangent solves [DH(y); t_kᵀ]·τ = e_{n+1}, which orients it along the direction of travel.</para>
/// <para>Test functions, each compared between the two ends of a step: the parameter component of the tangent (fold); det [DH(y); t_kᵀ] with the
/// same border t_k at both ends (branch point: it vanishes exactly where the null space of DH becomes two-dimensional); and det(2F_x⊙I), whose
/// eigenvalues are the pairwise sums λᵢ + λⱼ (Hopf, or a neutral saddle when the pair is real). A sign change is located by Brent's method on the
/// arclength s ∈ [0, h], each evaluation being a corrected point; determinants are scaled by one constant per step so the test is continuous.</para>
/// </remarks>
internal static class Continuation
{
    internal const int MaximumHopfDimension = 12;
    internal const int MaximumHopfCurveDimension = 8;

    private const double DifferenceStep = 6.055454452393343e-6;

    // ---- one-parameter branches of equilibria ----

    internal static ContinuationBranch PseudoArclength(ContinuationProblem problem, double[] start, double startParameter, int direction, ContinuationSettings? settings = null) =>
        PseudoArclength(ContinuationMethod.PseudoArclength, problem, start, startParameter, direction, settings ?? ContinuationSettings.Default, null);

    /// <summary>
    /// The same pseudo-arclength run with a stop condition checked at every accepted point: when <paramref name="guard"/> returns a reason the run stops
    /// with <see cref="ContinuationStop.DefiningConditionLost"/> and that reason in its detail. Curve tracing uses it to stop at a window edge or a
    /// closed loop.
    /// </summary>
    internal static ContinuationBranch PseudoArclength(ContinuationProblem problem, double[] start, double startParameter, int direction, ContinuationSettings settings,
        Func<double[], string?> guard) =>
        PseudoArclength(ContinuationMethod.PseudoArclength, problem, start, startParameter, direction, settings, guard);

    internal static ContinuationBranch NaturalParameter(ContinuationProblem problem, double[] start, double startParameter, int direction, ContinuationSettings? settings = null)
    {
        settings ??= ContinuationSettings.Default;
        const ContinuationMethod method = ContinuationMethod.NaturalParameter;
        if (Validate(problem, start, startParameter, direction, settings) is { } refusal) return Refused(method, refusal);
        var engine = new Engine(problem, settings);
        var n = problem.Dimension;
        var first = engine.CorrectAtParameter(start, startParameter);
        if (!first.Converged) return Failed(method, "the start could not be corrected at the starting parameter: " + first.Diagnostic);

        var y = (double[])[.. first.Value!, startParameter];
        var points = new List<ContinuationPoint> { engine.Point(y, engine.Tangent(y, ParameterBorder(n, direction)), first.Iterations) };
        var specials = new List<SpecialPoint>();
        var h = settings.InitialStep;
        var stop = ContinuationStop.PointLimit;
        var note = "";
        while (points.Count < settings.MaximumPoints)
        {
            var lambda = y[n] + direction * h;
            var corrected = engine.CorrectAtParameter(y[..n], lambda);
            if (!corrected.Converged)
            {
                h /= 2;
                if (h < settings.MinimumStep)
                {
                    stop = ContinuationStop.CorrectorFailed;
                    note = $"the corrector failed at {lambda:G10} even with the minimum step ({corrected.Status}); this is how natural-parameter continuation ends at a fold, where the branch turns back in the parameter and no solution exists beyond it — pseudo-arclength continuation follows the branch round";
                    break;
                }
                continue;
            }
            var next = (double[])[.. corrected.Value!, lambda];
            var from = (double[])y.Clone();
            var step = h;
            double[]? PointAt(double s)
            {
                if (s == 0) return from;
                var c = engine.CorrectAtParameter(from[..n], from[n] + direction * s);
                return c.Converged ? [.. c.Value!, from[n] + direction * s] : null;
            }
            if (settings.DetectBranchPoints)
                engine.ScanDeterminant(SpecialPointKind.BranchPoint, from, next, step, PointAt, engine.StateMatrix, ParameterBorder(n, direction), specials,
                    "det F_x changed sign while the branch continued in the parameter: a branch point, unless the corrector jumped to another branch (pseudo-arclength continuation tells them apart)");
            if (engine.HopfEnabled)
                engine.ScanDeterminant(SpecialPointKind.Hopf, from, next, step, PointAt, engine.BialternateMatrix, ParameterBorder(n, direction), specials, "");
            points.Add(engine.Point(next, engine.Tangent(next, ParameterBorder(n, direction)), corrected.Iterations));
            y = next;
            if (OutOfRange(lambda, settings)) { stop = ContinuationStop.ReachedParameterBound; break; }
            if (corrected.Iterations <= 3) h = Math.Min(1.5 * h, settings.MaximumStep);
        }
        return Finish(method, problem, points, specials, stop, note);
    }

    /// <summary>
    /// Switches onto the second branch through a located branch point. The null space of DH there is two-dimensional; the direction φ in it that is
    /// orthogonal to the incoming tangent is the new branch's tangent to first order. The first point solves F(y) = 0 with φ·(y − y*) = side·h, and
    /// pseudo-arclength continuation carries on from it along side·φ.
    /// </summary>
    internal static ContinuationBranch SwitchBranch(ContinuationProblem problem, SpecialPoint branchPoint, int side, ContinuationSettings? settings = null)
    {
        settings ??= ContinuationSettings.Default;
        const ContinuationMethod method = ContinuationMethod.BranchSwitching;
        ArgumentNullException.ThrowIfNull(branchPoint);
        var n = problem.Dimension;
        if (branchPoint.Kind != SpecialPointKind.BranchPoint) return Refused(method, "branch switching starts from a branch point");
        if (!branchPoint.Located) return Refused(method, "the branch point was only bracketed, not located; switching from an unlocated point would guess the direction");
        if (side is not (1 or -1)) return Refused(method, "the side must be +1 or −1");
        if (branchPoint.State.Length != n || branchPoint.Tangent.Length != n + 1) return Refused(method, "the branch point does not belong to this problem");
        if (settings.Problem() is { } bad) return Refused(method, bad);

        var engine = new Engine(problem, settings);
        var yStar = (double[])[.. branchPoint.State, branchPoint.Parameter];
        var dh = problem.Jacobian(yStar);
        if (dh is null) return Failed(method, "the Jacobian is not finite at the branch point");
        var padded = new double[n + 1, n + 1];
        for (var r = 0; r < n; r++) for (var c = 0; c <= n; c++) padded[r, c] = dh[r, c];
        var svd = DenseSpectral.SingularValueDecomposition(ToDense(padded));
        if (!svd.IsOk) return Failed(method, "the singular value decomposition at the branch point failed: " + svd.Diagnostic);
        var order = Enumerable.Range(0, n + 1).OrderBy(i => svd.Value!.SingularValues[i]).ToArray();
        var incoming = branchPoint.Tangent.ToArray();
        double[] Projected(int column)
        {
            var v = Enumerable.Range(0, n + 1).Select(r => svd.Value!.V[r, column]).ToArray();
            var along = Dot(v, incoming);
            return [.. v.Select((x, i) => x - along * incoming[i])];
        }
        var candidates = new[] { Projected(order[0]), Projected(order[1]) };
        var phi = candidates.OrderByDescending(Norm).First();
        var phiNorm = Norm(phi);
        if (phiNorm < 0.5) return Failed(method, "no direction in the two smallest singular directions of DH is transverse to the incoming branch; the point is not a simple branch point");
        phi = [.. phi.Select(v => side * v / phiNorm)];
        var sigma = svd.Value!.SingularValues;
        var nullity = $"smallest singular values of DH at the branch point {sigma[order[0]]:G3}, {sigma[order[1]]:G3}, next {(n >= 2 ? sigma[order[2]].ToString("G3") : "none")}";

        var h = settings.InitialStep;
        while (true)
        {
            var corrected = engine.Correct(yStar, phi, h);
            if (corrected.Converged)
            {
                var y1 = corrected.Value!;
                var t1 = engine.Tangent(y1, phi);
                if (t1 is not null && Dot(t1, phi) >= settings.MinimumTangentCosine)
                {
                    var branch = engine.Run(method, y1, t1, corrected.Iterations, null);
                    return branch with { Detail = $"switched at {branchPoint.Parameter:G10} along the null direction transverse to the incoming branch ({nullity}); " + branch.Detail };
                }
            }
            h /= 2;
            if (h < settings.MinimumStep) return Failed(method, $"no point on the second branch could be corrected from the branch point even with the minimum step ({nullity})");
        }
    }

    // ---- two-parameter curves ----

    /// <summary>
    /// Continues a fold in two parameters on the minimally extended system F(x, a, b) = 0, g(x, a, b) = 0, where g is the last component of the
    /// solution of [[F_x, B], [Cᵀ, 0]]·(v, g) = (0, 1) and B, C are the left and right singular vectors of F_x's smallest singular value at the start.
    /// g vanishes exactly where F_x is singular and is smooth there; its gradient is formed by central differences. Points carry (x, a) as the
    /// state and b as the parameter.
    /// </summary>
    internal static ContinuationBranch FoldCurve(TwoParameterProblem problem, double[] state, double a, double b, int direction, ContinuationSettings? settings = null) =>
        ExtendedCurve(ContinuationMethod.TwoParameterFold, problem, state, a, b, direction, settings ?? ContinuationSettings.Default, fx => fx, null,
            "fold curve: F = 0 and the bordered test function of F_x = 0");

    /// <summary>
    /// Continues a Hopf point in two parameters on F = 0 with the bordered test function of 2F_x⊙I (whose eigenvalues are λᵢ + λⱼ), for
    /// 2 ≤ n ≤ <see cref="MaximumHopfCurveDimension"/>. Each point is checked from the eigenvalues of F_x: the pair whose sum vanishes must be complex
    /// (ω² = λᵢλⱼ > 0); where it turns real the curve continues as neutral saddles, which are not Hopf points, and the run stops.
    /// </summary>
    internal static ContinuationBranch HopfCurve(TwoParameterProblem problem, double[] state, double a, double b, int direction, ContinuationSettings? settings = null)
    {
        if (problem.Dimension is < 2 or > MaximumHopfCurveDimension)
            return Refused(ContinuationMethod.TwoParameterHopf, $"Hopf curves are formed for 2 ≤ n ≤ {MaximumHopfCurveDimension}; the bialternate product of a larger system is not formed here");
        var n = problem.Dimension;
        string? Guard(double[] y)
        {
            var fx = problem.StateJacobian is { } j ? j(y[..n], y[n], y[n + 1]) : StateJacobianByDifferences(problem, y);
            var pair = SmallestEigenvalueSum(fx);
            if (pair is null) return "the eigenvalues of F_x could not be computed";
            return pair.Value.OmegaSquared > 0 ? null : $"ω² = λᵢλⱼ = {pair.Value.OmegaSquared:G6} ≤ 0 at {y[n + 1]:G10}: the curve continues as neutral saddles, not Hopf points";
        }
        return ExtendedCurve(ContinuationMethod.TwoParameterHopf, problem, state, a, b, direction, settings ?? ContinuationSettings.Default, Bialternate, Guard,
            "Hopf curve: F = 0 and the bordered test function of 2F_x⊙I = 0");
    }

    // ---- periodic orbits ----

    /// <summary>
    /// Continues a periodic orbit of the polynomial field in one parameter by single shooting. The unknowns are (x₀, T) and the parameter; the
    /// equations are φ_T(x₀) − x₀ = 0 and the phase condition v·(x₀ − x̄) = 0 with the anchor x̄ the supplied orbit point and v = f(x̄) at the
    /// starting parameter. The state and period columns of the Jacobian come from the variational equations; the parameter column from central
    /// differences of the flow. Points carry (x₀, T) as the state.
    /// </summary>
    internal static ContinuationBranch PeriodicOrbits(PolynomialVectorField field, string parameter, double[] orbitPoint, double period, double startParameter, int direction,
        ContinuationSettings? settings = null)
    {
        settings ??= ContinuationSettings.Default;
        const ContinuationMethod method = ContinuationMethod.PeriodicOrbitBranch;
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(orbitPoint);
        var compiled = CompiledPolynomialField.TryCompile(field, [parameter], out var refusal);
        if (compiled is null) return Refused(method, refusal!);
        var n = field.Dimension;
        if (orbitPoint.Length != n || orbitPoint.Any(static v => !double.IsFinite(v))) return Refused(method, "the orbit point must have one finite coordinate per state variable");
        if (!(period > 0) || !double.IsFinite(period)) return Refused(method, "the period must be positive and finite");
        var anchor = (double[])orbitPoint.Clone();
        var normal = compiled.Values(anchor, [startParameter]);
        if (Norm(normal) <= 1e-12 * Math.Max(1, Norm(anchor))) return Refused(method, "the orbit point is an equilibrium at the starting parameter, so it fixes no phase");

        Func<double[], double[]> Rhs(double lambda) => x => compiled.Values(x, [lambda]);
        Func<double[], double[,]> Jac(double lambda) => x => compiled.StateJacobian(x, [lambda]);
        double[]? key = null;
        PeriodicShooting.Flow? cached = null;
        PeriodicShooting.Flow? FlowAt(double[] y)
        {
            if (key is not null && key.AsSpan().SequenceEqual(y)) return cached;
            key = (double[])y.Clone();
            var t = y[n];
            cached = t > 0 && double.IsFinite(t) ? PeriodicShooting.Integrate(Rhs(y[n + 1]), Jac(y[n + 1]), y[..n], t) : null;
            if (cached is { Complete: false }) cached = null;
            return cached;
        }
        double[] Residual(double[] y)
        {
            var flow = FlowAt(y);
            var r = new double[n + 1];
            if (flow is null) { Array.Fill(r, double.NaN); return r; }
            for (var i = 0; i < n; i++) r[i] = flow.End[i] - y[i];
            r[n] = Dot(normal, [.. y[..n].Select((v, i) => v - anchor[i])]);
            return r;
        }
        double[,] Jacobian(double[] y)
        {
            var j = new double[n + 1, n + 2];
            var flow = FlowAt(y);
            var hl = DifferenceStep * Math.Max(1, Math.Abs(y[n + 1]));
            var up = flow is null ? null : PeriodicShooting.EndPoint(Rhs(y[n + 1] + hl), y[..n], y[n]);
            var down = flow is null ? null : PeriodicShooting.EndPoint(Rhs(y[n + 1] - hl), y[..n], y[n]);
            if (flow is null || up is null || down is null)
            {
                for (var r = 0; r <= n; r++) for (var c = 0; c <= n + 1; c++) j[r, c] = double.NaN;
                return j;
            }
            var width = (y[n + 1] + hl) - (y[n + 1] - hl);
            for (var r = 0; r < n; r++)
            {
                for (var c = 0; c < n; c++) j[r, c] = flow.Monodromy[r, c] - (r == c ? 1 : 0);
                j[r, n] = flow.EndVelocity[r];
                j[r, n + 1] = (up[r] - down[r]) / width;
            }
            for (var c = 0; c < n; c++) j[n, c] = normal[c];
            return j;
        }

        var problem = new ContinuationProblem(n + 1, Residual, Jacobian, $"periodic orbits of the {field.Dimension}-dimensional field in {compiled.Parameters[0]} by single shooting",
            "variational-equation Jacobian with a central-difference parameter column");
        var shootingSettings = settings with { DetectHopf = false };
        return PseudoArclength(method, problem, [.. orbitPoint, period], startParameter, direction, shootingSettings, null);
    }

    // ---- numerical helpers shared with the other numerical dynamics routes ----

    /// <summary>
    /// The bialternate product 2A⊙I: the action of A ⊗ I + I ⊗ A on the antisymmetric tensors e_p ∧ e_q (p > q), whose eigenvalues are the
    /// pairwise sums λᵢ + λⱼ (i &lt; j) of the eigenvalues of A. Its determinant vanishes at Hopf points and neutral saddles.
    /// </summary>
    internal static double[,] Bialternate(double[,] a)
    {
        var n = a.GetLength(0);
        var size = n * (n - 1) / 2;
        static int Index(int p, int q) => p * (p - 1) / 2 + q;
        var m = new double[size, size];
        for (var p = 1; p < n; p++)
            for (var q = 0; q < p; q++)
            {
                var column = Index(p, q);
                void Add(int i, int j, double v)
                {
                    if (i == j || v == 0) return;
                    if (i > j) m[Index(i, j), column] += v; else m[Index(j, i), column] -= v;
                }
                // A(e_p ∧ e_q) = (A e_p) ∧ e_q + e_p ∧ (A e_q)
                for (var r = 0; r < n; r++)
                {
                    Add(r, q, a[r, p]);
                    Add(p, r, a[r, q]);
                }
            }
        return m;
    }

    /// <summary>The sign and the logarithm of the absolute value of det A; sign 0 when an exact zero pivot occurs.</summary>
    internal static (int Sign, double Log) LogDeterminant(double[,] a)
    {
        var n = a.GetLength(0);
        if (n == 0) return (1, 0);
        var lu = ToDense(a).LuDecomposition(new LinearTolerance(0, 0));
        if (!lu.IsOk) return (0, double.NegativeInfinity);
        var factors = lu.Value!;
        var sign = factors.Sign;
        var log = 0.0;
        for (var i = 0; i < n; i++)
        {
            var pivot = factors.U[i, i];
            if (pivot == 0 || !double.IsFinite(pivot)) return (0, double.NegativeInfinity);
            if (pivot < 0) sign = -sign;
            log += Math.Log(Math.Abs(pivot));
        }
        return (sign, log);
    }

    /// <summary>The eigenvalue pair of A whose sum is smallest in modulus, and ω² = Re(λᵢλⱼ), positive for an imaginary pair ±iω.</summary>
    internal static (Complex First, Complex Second, double OmegaSquared)? SmallestEigenvalueSum(double[,] a)
    {
        var eigen = DenseSpectral.Eigenvalues(ToDense(a));
        if (!eigen.IsOk) return null;
        var values = eigen.Value!;
        (Complex, Complex, double)? best = null;
        var bestSum = double.PositiveInfinity;
        for (var i = 0; i < values.Length; i++)
            for (var j = i + 1; j < values.Length; j++)
            {
                var sum = Complex.Abs(values[i] + values[j]);
                if (sum < bestSum) { bestSum = sum; best = (values[i], values[j], (values[i] * values[j]).Real); }
            }
        return best;
    }

    internal static double Dot(double[] a, double[] b)
    {
        var total = 0.0;
        for (var i = 0; i < a.Length; i++) total += a[i] * b[i];
        return total;
    }

    internal static double Norm(double[] v) => Math.Sqrt(Dot(v, v));

    internal static DenseMatrix ToDense(double[,] a)
    {
        var rows = a.GetLength(0);
        var columns = a.GetLength(1);
        return new DenseMatrix(rows, columns, Enumerable.Range(0, rows * columns).Select(k => a[k / columns, k % columns]));
    }

    /// <summary>Solves A·x = b by LU with partial pivoting; null when A is singular at the precision floor or the solution is not finite.</summary>
    internal static double[]? Solve(double[,] a, double[] b)
    {
        var matrix = ToDense(a);
        var lu = matrix.LuDecomposition(LinearTolerance.PrecisionFloor);
        if (!lu.IsOk) return null;
        var solved = lu.Value!.Solve(matrix, b);
        return solved.IsOk && solved.Value!.All(double.IsFinite) ? solved.Value : null;
    }

    // ---- internals ----

    private static ContinuationBranch PseudoArclength(ContinuationMethod method, ContinuationProblem problem, double[] start, double startParameter, int direction,
        ContinuationSettings settings, Func<double[], string?>? guard)
    {
        if (Validate(problem, start, startParameter, direction, settings) is { } refusal) return Refused(method, refusal);
        var engine = new Engine(problem, settings);
        var n = problem.Dimension;
        var first = engine.CorrectAtParameter(start, startParameter);
        if (!first.Converged) return Failed(method, "the start could not be corrected at the starting parameter: " + first.Diagnostic);
        var y0 = (double[])[.. first.Value!, startParameter];
        if (guard?.Invoke(y0) is { } lost) return Failed(method, "at the start, " + lost);
        var t0 = engine.Tangent(y0, ParameterBorder(n, direction));
        if (t0 is null) return Failed(method, "the branch has no unique tangent at the start (it is a fold or a branch point there); start from a regular point");
        return engine.Run(method, y0, t0, first.Iterations, guard);
    }

    private static ContinuationBranch ExtendedCurve(ContinuationMethod method, TwoParameterProblem problem, double[] state, double a, double b, int direction,
        ContinuationSettings settings, Func<double[,], double[,]> matrixOf, Func<double[], string?>? guard, string description)
    {
        ArgumentNullException.ThrowIfNull(problem);
        ArgumentNullException.ThrowIfNull(state);
        var n = problem.Dimension;
        if (state.Length != n || state.Any(static v => !double.IsFinite(v)) || !double.IsFinite(a) || !double.IsFinite(b))
            return Refused(method, "the start needs one finite coordinate per state variable and finite parameters");
        double[,] Fx(double[] y) => problem.StateJacobian is { } j ? j(y[..n], y[n], y[n + 1]) : StateJacobianByDifferences(problem, y);

        // bordering vectors from the singular vectors of the test matrix's smallest singular value at the start
        var startMatrix = matrixOf(Fx([.. state, a, b]));
        var m = startMatrix.GetLength(0);
        var svd = DenseSpectral.SingularValueDecomposition(ToDense(startMatrix));
        if (!svd.IsOk) return Failed(method, "the singular value decomposition at the start failed: " + svd.Diagnostic);
        var smallest = Enumerable.Range(0, m).MinBy(i => svd.Value!.SingularValues[i]);
        var left = Enumerable.Range(0, m).Select(r => svd.Value!.U[r, smallest]).ToArray();
        var right = Enumerable.Range(0, m).Select(r => svd.Value!.V[r, smallest]).ToArray();

        double Test(double[] y)
        {
            var matrix = matrixOf(Fx(y));
            var bordered = new double[m + 1, m + 1];
            for (var r = 0; r < m; r++)
            {
                for (var c = 0; c < m; c++) bordered[r, c] = matrix[r, c];
                bordered[r, m] = left[r];
                bordered[m, r] = right[r];
            }
            var rhs = new double[m + 1];
            rhs[m] = 1;
            var solved = Solve(bordered, rhs);
            return solved is null ? double.NaN : solved[m];
        }
        double[] Residual(double[] y) => [.. problem.Residual(y[..n], y[n], y[n + 1]), Test(y)];
        double[,]? Jacobian(double[] y)
        {
            var testRow = NonlinearSystems.FiniteDifferenceJacobian(v => [Test(v)], y);
            if (testRow is null) return null;
            var j = new double[n + 1, n + 2];
            if (problem.StateJacobian is { } stateJacobian)
            {
                var x = y[..n];
                var fx = stateJacobian(x, y[n], y[n + 1]);
                var fa = problem.DerivativeA?.Invoke(x, y[n], y[n + 1]);
                var fb = problem.DerivativeB?.Invoke(x, y[n], y[n + 1]);
                var fd = fa is null || fb is null ? NonlinearSystems.FiniteDifferenceJacobian(v => problem.Residual(x, v[0], v[1]), [y[n], y[n + 1]]) : null;
                for (var r = 0; r < n; r++)
                {
                    for (var c = 0; c < n; c++) j[r, c] = fx[r, c];
                    j[r, n] = fa?[r] ?? fd?[r, 0] ?? double.NaN;
                    j[r, n + 1] = fb?[r] ?? fd?[r, 1] ?? double.NaN;
                }
            }
            else
            {
                var fd = NonlinearSystems.FiniteDifferenceJacobian(v => problem.Residual(v[..n], v[n], v[n + 1]), y);
                if (fd is null) return null;
                for (var r = 0; r < n; r++) for (var c = 0; c < n + 2; c++) j[r, c] = fd[r, c];
            }
            for (var c = 0; c < n + 2; c++) j[n, c] = testRow[0, c];
            return j;
        }
        var note = problem.StateJacobian is null ? "central-difference Jacobian" : "analytic Jacobian of F, central-difference gradient of the test function";
        var extended = new ContinuationProblem(n + 1, Residual, y => Jacobian(y)!, $"{description} for {problem.Description}", note);
        var curveSettings = settings with { DetectFolds = false, DetectBranchPoints = false, DetectHopf = false };
        return PseudoArclength(method, extended, [.. state, a], b, direction, curveSettings, guard);
    }

    private static double[,] StateJacobianByDifferences(TwoParameterProblem problem, double[] y)
    {
        var n = problem.Dimension;
        var fd = NonlinearSystems.FiniteDifferenceJacobian(v => problem.Residual(v, y[n], y[n + 1]), y[..n]);
        if (fd is not null) return fd;
        var nan = new double[n, n];
        for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) nan[r, c] = double.NaN;
        return nan;
    }

    private static string? Validate(ContinuationProblem problem, double[] start, double startParameter, int direction, ContinuationSettings settings)
    {
        ArgumentNullException.ThrowIfNull(problem);
        ArgumentNullException.ThrowIfNull(start);
        if (start.Length != problem.Dimension) return $"the start needs {problem.Dimension} coordinates";
        if (start.Any(static v => !double.IsFinite(v)) || !double.IsFinite(startParameter)) return "the start must be finite";
        if (direction is not (1 or -1)) return "the direction must be +1 or −1";
        if (settings.Problem() is { } bad) return bad;
        if (OutOfRange(startParameter, settings)) return "the starting parameter lies outside the requested interval";
        return null;
    }

    private static bool OutOfRange(double lambda, ContinuationSettings settings) => lambda < settings.ParameterMinimum || lambda > settings.ParameterMaximum;

    private static double[] ParameterBorder(int n, int direction)
    {
        var border = new double[n + 1];
        border[n] = direction;
        return border;
    }

    private static ContinuationBranch Refused(ContinuationMethod method, string detail) =>
        new(method, [], [], ContinuationStop.Refused, DynamicsDisposition.Refused, AmpStatus.Numerical, detail);

    private static ContinuationBranch Failed(ContinuationMethod method, string detail) =>
        new(method, [], [], ContinuationStop.CorrectorFailed, DynamicsDisposition.Unverified, AmpStatus.Numerical, detail);

    private static ContinuationBranch Finish(ContinuationMethod method, ContinuationProblem problem, List<ContinuationPoint> points, List<SpecialPoint> specials,
        ContinuationStop stop, string note)
    {
        var complete = stop is ContinuationStop.ReachedParameterBound or ContinuationStop.PointLimit && specials.All(static p => p.Located);
        var summary = string.Join("; ", specials.Select(p => $"{p.Kind} at {p.Parameter:G12}{(p.Located ? "" : " (bracketed only)")}"));
        var detail = $"{points.Count} points, stopped: {stop}{(note.Length > 0 ? " — " + note : "")}; special points: {(summary.Length > 0 ? summary : "none")}; corrector: {NonlinearSystemsName} with {problem.JacobianNote}";
        return new(method, [.. points], [.. specials], stop, complete ? DynamicsDisposition.Proven : DynamicsDisposition.Unverified, AmpStatus.Numerical, detail);
    }

    private const string NonlinearSystemsName = "damped Newton (nonlinear-system provider)";

    /// <summary>The per-run machinery: correctors, tangents, the stepping loop and the located test functions.</summary>
    private sealed class Engine(ContinuationProblem problem, ContinuationSettings settings)
    {
        private readonly int _n = problem.Dimension;

        internal bool HopfEnabled => settings.DetectHopf && _n is >= 2 and <= MaximumHopfDimension;

        /// <summary>Solves F(x, λ) = 0 for x at fixed λ.</summary>
        internal NumericalOutcome<double[]> CorrectAtParameter(double[] guess, double lambda) =>
            NonlinearSystems.Newton(x => problem.Residual([.. x, lambda]), x => StateMatrix([.. x, lambda]) ?? NaNMatrix(_n, _n), guess, settings.Tolerance, settings.CorrectorBudget);

        /// <summary>Solves F(y) = 0 together with border·(y − origin) = s, from the predictor origin + s·border.</summary>
        internal NumericalOutcome<double[]> Correct(double[] origin, double[] border, double s)
        {
            var predictor = origin.Select((v, i) => v + s * border[i]).ToArray();
            double[] G(double[] y)
            {
                var f = problem.Residual(y);
                var constraint = 0.0;
                for (var i = 0; i <= _n; i++) constraint += border[i] * (y[i] - origin[i]);
                return [.. f, constraint - s];
            }
            double[,] J(double[] y) => problem.Jacobian(y) is { } dh ? Bordered(dh, border) : NaNMatrix(_n + 1, _n + 1);
            return NonlinearSystems.Newton(G, J, predictor, settings.Tolerance, settings.CorrectorBudget);
        }

        /// <summary>The unit tangent at y oriented so that border·τ > 0, from [DH; borderᵀ]·τ = e_{n+1}; null when that matrix is singular.</summary>
        internal double[]? Tangent(double[] y, double[] border)
        {
            var tau = RawTangent(y, border);
            if (tau is null) return null;
            var norm = Norm(tau);
            return norm > 0 && double.IsFinite(norm) ? [.. tau.Select(v => v / norm)] : null;
        }

        internal ContinuationPoint Point(double[] y, double[]? tangent, int iterations) =>
            new([.. y[.._n]], y[_n], tangent is null ? [] : [.. tangent], Norm(problem.Residual(y)), iterations);

        internal double[,]? StateMatrix(double[] y)
        {
            var dh = problem.Jacobian(y);
            if (dh is null) return null;
            var fx = new double[_n, _n];
            for (var r = 0; r < _n; r++) for (var c = 0; c < _n; c++) fx[r, c] = dh[r, c];
            return fx;
        }

        internal double[,]? BialternateMatrix(double[] y) => StateMatrix(y) is { } fx ? Bialternate(fx) : null;

        internal ContinuationBranch Run(ContinuationMethod method, double[] y0, double[] t0, int startIterations, Func<double[], string?>? guard)
        {
            var points = new List<ContinuationPoint> { Point(y0, t0, startIterations) };
            var specials = new List<SpecialPoint>();
            var h = settings.InitialStep;
            var y = y0;
            var t = t0;
            var stop = ContinuationStop.PointLimit;
            var note = "";
            while (points.Count < settings.MaximumPoints)
            {
                var corrected = Correct(y, t, h);
                double[]? next = null;
                double[]? tangent = null;
                var failure = ContinuationStop.CorrectorFailed;
                if (corrected.Converged)
                {
                    next = corrected.Value!;
                    tangent = Tangent(next, t);
                    if (tangent is null || Dot(tangent, t) < settings.MinimumTangentCosine) { failure = ContinuationStop.StepTooSmall; next = null; }
                }
                if (next is null)
                {
                    h /= 2;
                    if (h < settings.MinimumStep)
                    {
                        stop = failure;
                        note = failure == ContinuationStop.CorrectorFailed
                            ? $"the corrector did not converge from {y[_n]:G10} even with the minimum step ({corrected.Status}: {corrected.Diagnostic})"
                            : $"the tangent turned too sharply after {y[_n]:G10} even with the minimum step";
                        break;
                    }
                    continue;
                }
                if (guard?.Invoke(next) is { } lost) { stop = ContinuationStop.DefiningConditionLost; note = lost; break; }

                Scan(y, t, next, tangent!, h, specials);
                points.Add(Point(next, tangent, corrected.Iterations));
                if (OutOfRange(next[_n], settings)) { stop = ContinuationStop.ReachedParameterBound; break; }
                if (corrected.Iterations <= 3) h = Math.Min(1.5 * h, settings.MaximumStep);
                y = next;
                t = tangent!;
            }
            return Finish(method, problem, points, specials, stop, note);
        }

        private void Scan(double[] y, double[] t, double[] next, double[] tangent, double h, List<SpecialPoint> specials)
        {
            var from = (double[])y.Clone();
            var border = (double[])t.Clone();
            double[]? PointAt(double s)
            {
                if (s == 0) return from;
                var c = Correct(from, border, s);
                return c.Converged ? c.Value : null;
            }
            if (settings.DetectFolds && t[_n] * tangent[_n] < 0)
                specials.Add(Locate(SpecialPointKind.Fold, PointAt, p => RawTangent(p, border) is { } tau ? tau[_n] : double.NaN, h, next, border,
                    "the parameter component of the tangent changes sign"));
            if (settings.DetectBranchPoints)
                ScanDeterminant(SpecialPointKind.BranchPoint, from, next, h, PointAt, p => problem.Jacobian(p) is { } dh ? Bordered(dh, border) : null, border, specials,
                    "det [DH; t_kᵀ] changes sign: the null space of DH is two-dimensional at the point");
            if (HopfEnabled)
                ScanDeterminant(SpecialPointKind.Hopf, from, next, h, PointAt, BialternateMatrix, border, specials, "");
        }

        /// <summary>Compares the sign of det M at the two ends of a step and, on a change, locates the zero of the scaled determinant.</summary>
        internal void ScanDeterminant(SpecialPointKind kind, double[] from, double[] next, double h, Func<double, double[]?> pointAt, Func<double[], double[,]?> matrix,
            double[] border, List<SpecialPoint> specials, string description)
        {
            if (matrix(from) is not { } start || matrix(next) is not { } end) return;
            var a = LogDeterminant(start);
            var b = LogDeterminant(end);
            if (a.Sign == 0 || b.Sign == 0 || a.Sign == b.Sign) return;
            var scale = a.Log;
            double Test(double[] p)
            {
                if (matrix(p) is not { } m) return double.NaN;
                var d = LogDeterminant(m);
                return d.Sign * Math.Exp(Math.Clamp(d.Log - scale, -700, 700));
            }
            var point = Locate(kind, pointAt, Test, h, next, border, description);
            specials.Add(kind == SpecialPointKind.Hopf ? ClassifyPair(point) : point);
        }

        private SpecialPoint Locate(SpecialPointKind kind, Func<double, double[]?> pointAt, Func<double[], double> test, double h, double[] fallback, double[] border, string description)
        {
            double G(double s) => pointAt(s) is { } p ? test(p) : double.NaN;
            var root = RootFinders.Brent(G, 0, h, new NumericalTolerance(1e-12 * Math.Max(1, h), 0), new NumericalBudget(100, 200));
            var located = root.Status is NumericalStatus.Converged or NumericalStatus.Stagnated && pointAt(root.Value) is not null;
            var y = located ? pointAt(root.Value)! : fallback;
            var tangent = kind == SpecialPointKind.BranchPoint ? border : Tangent(y, border) ?? border;
            var how = located
                ? $"located by Brent on the arclength to {root.ErrorEstimate:G3} ({root.Iterations} iterations)"
                : $"bracketed in a step of length {h:G6} but not located ({root.Status}: {root.Diagnostic})";
            return new(kind, [.. y[.._n]], y[_n], [.. tangent], located, Norm(problem.Residual(y)), AmpStatus.Numerical,
                (description.Length > 0 ? description + "; " : "") + how);
        }

        private SpecialPoint ClassifyPair(SpecialPoint point)
        {
            var y = (double[])[.. point.State, point.Parameter];
            if (StateMatrix(y) is not { } fx || SmallestEigenvalueSum(fx) is not { } pair)
                return point with { Detail = "det(2F_x⊙I) changes sign, but the eigenvalues could not be computed to tell a Hopf point from a neutral saddle; " + point.Detail };
            var text = $"eigenvalue pair {Format(pair.First)}, {Format(pair.Second)}";
            return pair.OmegaSquared > 0
                ? point with { Detail = $"det(2F_x⊙I) changes sign with an imaginary pair, ω = {Math.Sqrt(pair.OmegaSquared):G10} ({text}); " + point.Detail }
                : point with { Kind = SpecialPointKind.NeutralSaddle, Detail = $"det(2F_x⊙I) changes sign but the pair is real ({text}): a neutral saddle, not a Hopf point; " + point.Detail };
        }

        private double[]? RawTangent(double[] y, double[] border)
        {
            var dh = problem.Jacobian(y);
            if (dh is null) return null;
            var rhs = new double[_n + 1];
            rhs[_n] = 1;
            return Solve(Bordered(dh, border), rhs);
        }

        private static string Format(Complex z) => $"{z.Real:G6}{(z.Imaginary >= 0 ? "+" : "−")}{Math.Abs(z.Imaginary):G6}i";
    }

    private static double[,] Bordered(double[,] dh, double[] border)
    {
        var n = dh.GetLength(0);
        var m = new double[n + 1, n + 1];
        for (var r = 0; r < n; r++) for (var c = 0; c <= n; c++) m[r, c] = dh[r, c];
        for (var c = 0; c <= n; c++) m[n, c] = border[c];
        return m;
    }

    private static double[,] NaNMatrix(int rows, int columns)
    {
        var m = new double[rows, columns];
        for (var r = 0; r < rows; r++) for (var c = 0; c < columns; c++) m[r, c] = double.NaN;
        return m;
    }
}
