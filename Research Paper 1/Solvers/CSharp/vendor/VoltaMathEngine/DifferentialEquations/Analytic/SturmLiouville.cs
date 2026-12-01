using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>An eigenvalue written exactly as PiSquaredCoefficient * pi^2 + Shift with rational parts.</summary>
internal sealed record SturmLiouvilleExactValue(Rational PiSquaredCoefficient, Rational Shift)
{
    internal double ToDouble() => SturmLiouvilleNumerics.ToDouble(PiSquaredCoefficient) * Math.PI * Math.PI + SturmLiouvilleNumerics.ToDouble(Shift);
}

/// <summary>An eigenfunction sampled on a uniform grid with value and slope, evaluated between nodes by cubic Hermite interpolation. Normalized in L2 with weight w.</summary>
internal sealed class SturmLiouvilleEigenfunction
{
    internal SturmLiouvilleEigenfunction(double[] x, double[] y, double[] slope)
    {
        X = x; Y = y; Slope = slope;
    }

    internal double[] X { get; }
    internal double[] Y { get; }
    internal double[] Slope { get; }

    internal double Evaluate(double x)
    {
        var lo = 0;
        var hi = X.Length - 1;
        if (x <= X[0]) return Y[0];
        if (x >= X[hi]) return Y[hi];
        while (hi - lo > 1)
        {
            var mid = (lo + hi) / 2;
            if (X[mid] <= x) lo = mid; else hi = mid;
        }
        var h = X[hi] - X[lo];
        var t = (x - X[lo]) / h;
        var t2 = t * t;
        var t3 = t2 * t;
        return (2 * t3 - 3 * t2 + 1) * Y[lo] + (t3 - 2 * t2 + t) * h * Slope[lo] + (-2 * t3 + 3 * t2) * Y[hi] + (t3 - t2) * h * Slope[hi];
    }
}

/// <summary>
/// The outcome of counting interior zeros of an eigenfunction at a trial eigenvalue by two independent means:
/// the winding of the Prufer angle and the sign changes of the integrated eigenfunction.
/// This is index certification by zero count; it is not an <see cref="AmpStatus"/>.
/// </summary>
internal sealed record SturmLiouvilleIndexCertificate(bool Certified, int ExpectedZeros, int ZerosFromAngle, int ZerosFromSignChanges, double EndAngleDefect, string? Reason);

/// <summary>Both route values, their error estimates and the tolerance they were judged against, recorded whether or not they agree.</summary>
internal sealed record SturmLiouvilleRouteComparison(
    double ShootingValue, double ShootingError, double CollocationValue, double CollocationError, double Tolerance, bool Agrees, int CollocationSize);

internal sealed record SturmLiouvilleEigenpair(
    int Index, double Value, AmpStatus Status, SturmLiouvilleExactValue? Exact, double ErrorEstimate, int Multiplicity,
    SturmLiouvilleIndexCertificate Certificate, SturmLiouvilleEigenfunction Function, SturmLiouvilleRouteComparison Comparison, double NormalizationDefect,
    SturmLiouvilleSingularEnds? SingularEnds = null);

internal enum SturmLiouvilleDisposition { Solved, Refused, Blocked }

internal sealed record SturmLiouvilleResult(
    SturmLiouvilleDisposition Disposition, SturmLiouvilleEigenpair? Pair, SturmLiouvilleRefusal Refusal, string Reason, SturmLiouvilleRouteComparison? Comparison)
{
    internal static SturmLiouvilleResult Solved(SturmLiouvilleEigenpair pair) => new(SturmLiouvilleDisposition.Solved, pair, SturmLiouvilleRefusal.None, "", pair.Comparison);
    internal static SturmLiouvilleResult Refused(SturmLiouvilleRefusal refusal, string reason) => new(SturmLiouvilleDisposition.Refused, null, refusal, reason, null);
    internal static SturmLiouvilleResult Blocked(string reason, SturmLiouvilleRouteComparison? comparison) => new(SturmLiouvilleDisposition.Blocked, null, SturmLiouvilleRefusal.None, reason, comparison);
}

/// <summary>One distinct periodic eigenvalue with its multiplicity (1 or 2).</summary>
internal sealed record SturmLiouvillePeriodicEigenvalue(
    int Index, double Value, int Multiplicity, AmpStatus Status, SturmLiouvilleExactValue? Exact, double ErrorEstimate, double FloquetDefect, double MonodromyDefect);

internal sealed record SturmLiouvillePeriodicResult(
    SturmLiouvilleDisposition Disposition, IReadOnlyList<SturmLiouvillePeriodicEigenvalue> Eigenvalues, SturmLiouvilleRefusal Refusal, string Reason)
{
    internal static SturmLiouvillePeriodicResult Refused(SturmLiouvilleRefusal refusal, string reason) => new(SturmLiouvilleDisposition.Refused, [], refusal, reason);
    internal static SturmLiouvillePeriodicResult Blocked(string reason) => new(SturmLiouvilleDisposition.Blocked, [], SturmLiouvilleRefusal.None, reason);
}

/// <summary>Index-certified eigenpairs of regular Sturm-Liouville problems -(p y')' + q y = lambda w y.</summary>
internal static class SturmLiouvilleSolver
{
    private const double RelativeTolerance = 1e-13;
    private const double AbsoluteTolerance = 1e-14;
    private const double AngleTolerance = 1e-6;

    /// <summary>The Prufer angle at an endpoint, in [0, pi), mapped to (0, pi] on the right. y = r sin(theta) and p y' = r cos(theta).</summary>
    internal static double BoundaryAngle(SturmLiouvilleBoundary condition, bool right)
    {
        var s = condition.Alpha2;
        var c = -condition.Alpha1;
        if (s < Rational.Zero || (s == Rational.Zero && c < Rational.Zero)) { s = -s; c = -c; }
        var angle = Math.Atan2(SturmLiouvilleNumerics.ToDouble(s), SturmLiouvilleNumerics.ToDouble(c));
        if (right && angle == 0) angle = Math.PI;
        return angle;
    }

    /// <summary>The reduced angle at b for the eigenvalue condition theta(b; lambda) = beta + (n - 1) pi.</summary>
    internal static double TargetAngle(SturmLiouvilleProblem problem, int n) => BoundaryAngle(problem.RightCondition, true) + (n - 1) * Math.PI;

    /// <summary>Requesting limit-point or limit-circle classification is outside the engine; the refusal is structured.</summary>
    internal static SturmLiouvilleResult RequestLimitClassification(SturmLiouvilleProblem problem)
        => SturmLiouvilleResult.Refused(SturmLiouvilleRefusal.LimitClassificationOutOfScope, "Limit-point and limit-circle classification is outside this engine.");

    /// <summary>The closed-form eigenvalue for constant coefficients with Dirichlet or Neumann ends, or null when none applies.</summary>
    internal static SturmLiouvilleExactValue? ExactClosedForm(SturmLiouvilleProblem problem, int n)
    {
        if (problem.Periodic || problem.Left is null || problem.Right is null || n < 1) return null;
        if (!SturmLiouvilleNumerics.TryConstant(problem.P, out var p0) || !SturmLiouvilleNumerics.TryConstant(problem.Q, out var q0) || !SturmLiouvilleNumerics.TryConstant(problem.W, out var w0)) return null;
        if (p0 <= Rational.Zero || w0 <= Rational.Zero) return null;
        var left = problem.LeftCondition;
        var right = problem.RightCondition;
        if (!(left.IsDirichlet || left.IsNeumann) || !(right.IsDirichlet || right.IsNeumann)) return null;
        var m = left.IsDirichlet == right.IsDirichlet
            ? (left.IsDirichlet ? new Rational(n, 1) : new Rational(n - 1, 1))
            : new Rational(2 * n - 1, 2);
        var length = problem.Right.Value - problem.Left.Value;
        return new(p0 * m * m / (length * length * w0), q0 / w0);
    }

    /// <summary>The Weyl integral of sqrt(w/p) over the interval, by composite Gauss-Legendre quadrature.</summary>
    internal static double WeylIntegral(SturmLiouvilleProblem problem)
    {
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        return GaussLegendre(x => Math.Sqrt(w(x) / p(x)), problem.A, problem.B, 64);
    }

    /// <summary>The leading asymptotic eigenvalue (n pi / integral of sqrt(w/p))^2. An estimate of large-index behavior, not an eigenvalue.</summary>
    internal static double AsymptoticEigenvalue(SturmLiouvilleProblem problem, int n)
    {
        var s = WeylIntegral(problem);
        return Math.Pow(n * Math.PI / s, 2);
    }

    internal static double GaussLegendre(Func<double, double> f, double a, double b, int panels)
    {
        // 5-point rule on each panel
        double[] nodes = [0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640];
        double[] weights = [0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891, 0.2369268850561891];
        var h = (b - a) / panels;
        var total = 0.0;
        for (var i = 0; i < panels; i++)
        {
            var mid = a + (i + 0.5) * h;
            for (var k = 0; k < 5; k++) total += weights[k] * f(mid + 0.5 * h * nodes[k]);
        }
        return total * 0.5 * h;
    }

    private sealed record Analysis(
        double EndAngle, double Error, SturmLiouvilleEigenfunction Function, double NormalizationDefect, int ZerosFromAngle, int ZerosFromSigns, bool AngleConsistent, bool Converged);

    /// <summary>Integrates the angle, the eigenfunction and its weighted norm together at one trial eigenvalue and records zero counts.</summary>
    private static Analysis Analyze(SturmLiouvilleProblem problem, double lambda, int gridIntervals)
    {
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var alpha = BoundaryAngle(problem.LeftCondition, false);
        var beta = BoundaryAngle(problem.RightCondition, true);
        var leftDirichlet = problem.LeftCondition.Alpha2 == Rational.Zero;
        var rightDirichlet = problem.RightCondition.Alpha2 == Rational.Zero;
        double[] Rhs(double x, double[] s)
        {
            var theta = s[0];
            var px = p(x);
            var drive = lambda * w(x) - q(x);
            var sn = Math.Sin(theta);
            var cs = Math.Cos(theta);
            return [cs * cs / px + drive * sn * sn, s[2] / px, -drive * s[1], w(x) * s[1] * s[1]];
        }

        var a = problem.A;
        var b = problem.B;
        var state = new[] { alpha, Math.Sin(alpha), Math.Cos(alpha), 0.0 };
        var xs = new double[gridIntervals + 1];
        var ys = new double[gridIntervals + 1];
        var slopes = new double[gridIntervals + 1];
        xs[0] = a; ys[0] = state[1]; slopes[0] = state[2] / p(a);
        var signs = new List<double>();
        if (!leftDirichlet) signs.Add(state[1]);
        var crossings = 0;
        var anomaly = false;
        var lastTheta = alpha;
        var error = 0.0;
        var converged = true;
        var norm = new double[gridIntervals + 1];
        for (var i = 0; i < gridIntervals; i++)
        {
            var x0 = i == 0 ? a : xs[i];
            var x1 = i == gridIntervals - 1 ? b : a + (b - a) * (i + 1) / gridIntervals;
            var step = SturmLiouvilleIntegrator.Integrate(Rhs, x0, state, x1, RelativeTolerance, AbsoluteTolerance, (_, s) =>
            {
                signs.Add(s[1]);
                var before = Math.Floor(lastTheta / Math.PI);
                var after = Math.Floor(s[0] / Math.PI);
                if (after > before) crossings += (int)(after - before);
                else if (after < before) anomaly = true;
                lastTheta = s[0];
            });
            converged &= step.Converged;
            error += step.ErrorEstimate;
            state = step.State;
            xs[i + 1] = x1; ys[i + 1] = state[1]; slopes[i + 1] = state[2] / p(x1); norm[i + 1] = state[3];
        }
        // a Dirichlet end value is forced to zero, so its final sample carries no sign information
        if (rightDirichlet && signs.Count > 0) signs.RemoveAt(signs.Count - 1);

        var endAngle = state[0];
        var k = Math.Round((endAngle - beta) / Math.PI);
        var angleDefect = Math.Abs(endAngle - beta - k * Math.PI);
        var interior = crossings;
        var nearest = Math.Round(endAngle / Math.PI);
        if (nearest >= 1 && Math.Abs(endAngle - nearest * Math.PI) < AngleTolerance) interior = (int)nearest - 1;

        var signChanges = 0;
        var previous = 0.0;
        foreach (var v in signs)
        {
            if (v == 0) continue;
            if (previous != 0 && Math.Sign(v) != Math.Sign(previous)) signChanges++;
            previous = v;
        }

        // fix the sign (positive just right of a: y(a) > 0, or y'(a) > 0 under a Dirichlet left end) and normalize in L2 with weight w
        var scale = 1.0 / Math.Sqrt(state[3]);
        var sign = 1.0;
        if (!leftDirichlet) sign = ys[0] >= 0 ? 1.0 : -1.0;
        else sign = slopes[0] >= 0 ? 1.0 : -1.0;
        for (var i = 0; i <= gridIntervals; i++) { ys[i] *= sign * scale; slopes[i] *= sign * scale; }
        var function = new SturmLiouvilleEigenfunction(xs, ys, slopes);
        var integrand = new double[gridIntervals + 1];
        for (var i = 0; i <= gridIntervals; i++) integrand[i] = w(xs[i]) * ys[i] * ys[i];
        var simpson = SimpsonOnGrid(integrand, (b - a) / gridIntervals);
        return new(endAngle, error, function, Math.Abs(simpson - 1), interior, signChanges, !anomaly && angleDefect < AngleTolerance, converged);
    }

    private static double SimpsonOnGrid(double[] values, double h)
    {
        var intervals = values.Length - 1;
        if (intervals % 2 != 0) { var trap = 0.0; for (var i = 0; i < intervals; i++) trap += 0.5 * h * (values[i] + values[i + 1]); return trap; }
        var sum = values[0] + values[intervals];
        for (var i = 1; i < intervals; i++) sum += values[i] * (i % 2 == 1 ? 4 : 2);
        return sum * h / 3;
    }

    private static int GridFor(int n) => Math.Min(20000, 2 * ((100 * n + 400) / 2));

    /// <summary>Certifies that a trial eigenvalue is the n-th by counting interior zeros of its eigenfunction two independent ways.</summary>
    internal static SturmLiouvilleIndexCertificate CertifyIndex(SturmLiouvilleProblem problem, double lambda, int n)
        => Certificate(problem, Analyze(problem, lambda, GridFor(Math.Max(1, n))), n);

    private static SturmLiouvilleIndexCertificate Certificate(SturmLiouvilleProblem problem, Analysis analysis, int n)
    {
        var expected = n - 1;
        string? reason = null;
        if (!analysis.Converged) reason = "The integration did not converge.";
        else if (!analysis.AngleConsistent) reason = "The trial value does not satisfy the right boundary condition: the integrated angle is not congruent to the boundary angle.";
        else if (analysis.ZerosFromAngle != expected) reason = $"The angle winding gives {analysis.ZerosFromAngle} interior zeros, not {expected}.";
        else if (analysis.ZerosFromSigns != expected) reason = $"The eigenfunction has {analysis.ZerosFromSigns} sign changes, not {expected}.";
        return new(reason is null, expected, analysis.ZerosFromAngle, analysis.ZerosFromSigns, Math.Abs(analysis.EndAngle - TargetAngle(problem, n)), reason);
    }

    /// <summary>Solves for the eigenvalue with 1-based index n, cross-checking against the collocation route.</summary>
    internal static SturmLiouvilleResult SolveIndex(SturmLiouvilleProblem problem, int n, ISturmLiouvilleSecondRoute? secondRoute = null)
    {
        var regularity = SturmLiouvilleRegularity.Verify(problem);
        if (regularity.Refusal == SturmLiouvilleRefusal.SingularEndpoint && !problem.Periodic && n >= 1)
        {
            // An end where p has a simple zero is solved with the bounded solution; any other singular end keeps its refusal, with the reason it is not handled.
            var ends = SturmLiouvilleSingularEnds.Classify(problem);
            if (ends.Handled) return SturmLiouvilleSingularSolver.SolveIndex(problem, ends, n);
            return SturmLiouvilleResult.Refused(regularity.Refusal, ends.Reason.Length > 0 ? ends.Reason : regularity.Reason);
        }
        if (!regularity.IsRegular) return SturmLiouvilleResult.Refused(regularity.Refusal, regularity.Reason);
        if (problem.Periodic) return SturmLiouvilleResult.Refused(SturmLiouvilleRefusal.InvalidBoundaryCondition, "A periodic problem is solved with SolvePeriodic.");
        if (n < 1) return SturmLiouvilleResult.Refused(SturmLiouvilleRefusal.InvalidIndex, "Eigenvalue indices are 1-based.");
        secondRoute ??= new SturmLiouvilleCollocationRoute();

        var shooting = ShootEigenvalue(problem, n, out var shootingError, out var shootFailure);
        if (shooting is null) return SturmLiouvilleResult.Blocked(shootFailure!, null);
        var lambda = shooting.Value;

        var second = secondRoute.LowestEigenvalues(problem, n);
        if (second.Failure is not null || second.Values.Length < n)
            return SturmLiouvilleResult.Blocked("The independent route failed: " + (second.Failure ?? "too few eigenvalues"), null);
        var collocation = second.Values[n - 1];
        var collocationError = second.ErrorEstimates[n - 1];

        var exact = ExactClosedForm(problem, n);
        var reference = exact?.ToDouble() ?? lambda;
        var tolerance = 3 * (shootingError + collocationError) + 1e-9 * (1 + Math.Abs(reference));
        var agrees = Math.Abs(lambda - collocation) <= tolerance;
        if (exact is not null) agrees &= Math.Abs(lambda - reference) <= 10 * shootingError + 1e-10 * (1 + Math.Abs(reference));
        var comparison = new SturmLiouvilleRouteComparison(lambda, shootingError, collocation, collocationError, tolerance, agrees, second.Size);
        if (!agrees) return SturmLiouvilleResult.Blocked("The shooting route and the independent route disagree beyond their combined error estimates.", comparison);

        var analysis = Analyze(problem, lambda, GridFor(n));
        var certificate = Certificate(problem, analysis, n);
        if (!certificate.Certified) return SturmLiouvilleResult.Blocked("Index certification failed: " + certificate.Reason, comparison);

        var status = exact is not null ? AmpStatus.Exact : AmpStatus.Numerical;
        var value = exact is not null ? reference : lambda;
        var error = exact is not null ? 2.3e-16 * Math.Abs(reference) : shootingError;
        return SturmLiouvilleResult.Solved(new(n, value, status, exact, error, 1, certificate, analysis.Function, comparison, analysis.NormalizationDefect));
    }

    /// <summary>The lowest <paramref name="count"/> eigenpairs; the first blocked or refused index ends the list and is returned as the last element.</summary>
    internal static IReadOnlyList<SturmLiouvilleResult> SolveFirst(SturmLiouvilleProblem problem, int count, ISturmLiouvilleSecondRoute? secondRoute = null)
    {
        var results = new List<SturmLiouvilleResult>();
        for (var n = 1; n <= count; n++)
        {
            var r = SolveIndex(problem, n, secondRoute);
            results.Add(r);
            if (r.Disposition != SturmLiouvilleDisposition.Solved) break;
        }
        return results;
    }

    /// <summary>Shoots the angle equation for the unique lambda with theta(b; lambda) = beta + (n - 1) pi, bracketing by index and refining with Brent's method.</summary>
    private static double? ShootEigenvalue(SturmLiouvilleProblem problem, int n, out double error, out string? failure)
    {
        error = 0;
        failure = null;
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var alpha = BoundaryAngle(problem.LeftCondition, false);
        var target = TargetAngle(problem, n);
        var a = problem.A;
        var b = problem.B;
        var worstError = 0.0;
        var failed = false;
        double Angle(double lambda)
        {
            var run = SturmLiouvilleIntegrator.Integrate((x, s) =>
            {
                var sn = Math.Sin(s[0]);
                var cs = Math.Cos(s[0]);
                return [cs * cs / p(x) + (lambda * w(x) - q(x)) * sn * sn];
            }, a, [alpha], b, RelativeTolerance, AbsoluteTolerance);
            if (!run.Converged) failed = true;
            worstError = Math.Max(worstError, run.ErrorEstimate);
            return run.State[0];
        }
        double F(double lambda) => Angle(lambda) - target;

        var asymptotic = AsymptoticEigenvalue(problem, n);
        var hi = Math.Max(1.0, 2 * asymptotic);
        var fhi = F(hi);
        for (var i = 0; fhi < 0 && i < 60; i++) { hi *= 2; fhi = F(hi); }
        var lo = -1.0;
        var flo = F(lo);
        for (var i = 0; flo >= 0 && i < 60; i++) { lo *= 2; flo = F(lo); }
        if (failed || fhi < 0 || flo >= 0) { failure = "The eigenvalue could not be bracketed by index."; return null; }

        worstError = 0;
        var (root, _, converged) = SturmLiouvilleRootFinder.Brent(F, lo, hi, flo, fhi, 1e-13 * (1 + Math.Abs(hi)));
        if (!converged || failed) { failure = "The root search did not converge."; return null; }
        var delta = 1e-6 * (1 + Math.Abs(root));
        var slope = (F(root + delta) - F(root - delta)) / (2 * delta);
        if (!(slope > 0)) { failure = "The angle is not increasing in the eigenvalue at the root."; return null; }
        worstError = 0;
        _ = F(root);
        error = worstError / slope + 2e-13 * (1 + Math.Abs(root));
        return root;
    }

    // ---- periodic ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>The monodromy matrix [[y1(b), y2(b)], [p y1'(b), p y2'(b)]] of the fundamental pair started at (1, 0) and (0, 1).</summary>
    internal static double[,] Monodromy(SturmLiouvilleProblem problem, double lambda)
    {
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var run = SturmLiouvilleIntegrator.Integrate((x, s) =>
        {
            var px = p(x);
            var drive = lambda * w(x) - q(x);
            return [s[1] / px, -drive * s[0], s[3] / px, -drive * s[2]];
        }, problem.A, [1, 0, 0, 1], problem.B, RelativeTolerance, AbsoluteTolerance);
        var s0 = run.State;
        return new[,] { { s0[0], s0[2] }, { s0[1], s0[3] } };
    }

    /// <summary>Periodic boundary conditions y(a) = y(b) and p y'(a) = p y'(b); eigenvalues may be double and the multiplicity is reported.</summary>
    internal static SturmLiouvillePeriodicResult SolvePeriodic(SturmLiouvilleProblem problem, int count, ISturmLiouvilleSecondRoute? secondRoute = null)
    {
        var regularity = SturmLiouvilleRegularity.Verify(problem);
        if (!regularity.IsRegular) return SturmLiouvillePeriodicResult.Refused(regularity.Refusal, regularity.Reason);
        if (!problem.Periodic) return SturmLiouvillePeriodicResult.Refused(SturmLiouvilleRefusal.InvalidBoundaryCondition, "The problem does not carry periodic conditions.");
        if (count < 1) return SturmLiouvillePeriodicResult.Refused(SturmLiouvilleRefusal.InvalidIndex, "Eigenvalue indices are 1-based.");
        secondRoute ??= new SturmLiouvilleCollocationRoute();

        var raw = secondRoute.LowestEigenvalues(problem, 2 * count + 2);
        if (raw.Failure is not null) return SturmLiouvillePeriodicResult.Blocked("The independent route failed: " + raw.Failure);

        var constant = PeriodicClosedForm(problem, count);
        var list = new List<SturmLiouvillePeriodicEigenvalue>();
        var i = 0;
        var index = 1;
        while (index <= count && i < raw.Values.Length)
        {
            var value = raw.Values[i];
            var err = raw.ErrorEstimates[i];
            var clusterTolerance = 3 * err + 1e-7 * (1 + Math.Abs(value));
            var members = 1;
            if (i + 1 < raw.Values.Length && Math.Abs(raw.Values[i + 1] - value) <= clusterTolerance) members = 2;
            if (i + 2 < raw.Values.Length && members == 2 && Math.Abs(raw.Values[i + 2] - value) <= clusterTolerance)
                return SturmLiouvillePeriodicResult.Blocked("Three eigenvalues coincide within tolerance; a periodic problem has multiplicity at most two.");
            var candidate = members == 2 ? 0.5 * (value + raw.Values[i + 1]) : value;
            var m = Monodromy(problem, candidate);
            var identityDefect = Math.Max(Math.Max(Math.Abs(m[0, 0] - 1), Math.Abs(m[1, 1] - 1)), Math.Max(Math.Abs(m[0, 1]), Math.Abs(m[1, 0])));
            var monodromyScale = 1 + Math.Max(Math.Max(Math.Abs(m[0, 0]), Math.Abs(m[1, 1])), Math.Max(Math.Abs(m[0, 1]), Math.Abs(m[1, 0])));
            var isIdentity = identityDefect <= 1e-5 * monodromyScale;
            double finalValue;
            double floquetDefect;
            if (members == 2)
            {
                if (!isIdentity) return SturmLiouvillePeriodicResult.Blocked("A close eigenvalue pair was found but the monodromy matrix is not the identity there, so the multiplicity is ambiguous.");
                finalValue = candidate;
                floquetDefect = Math.Abs(m[0, 0] + m[1, 1] - 2);
            }
            else
            {
                var window = Math.Max(10 * err, 1e-6 * (1 + Math.Abs(value)));
                double G(double l) { var mm = Monodromy(problem, l); return mm[0, 0] + mm[1, 1] - 2; }
                var glo = G(value - window);
                var ghi = G(value + window);
                if (glo * ghi > 0) return SturmLiouvillePeriodicResult.Blocked("The Floquet discriminant has no root near a collocation eigenvalue, so the periodic eigenvalue is not confirmed.");
                var (root, _, converged) = SturmLiouvilleRootFinder.Brent(G, value - window, value + window, glo, ghi, 1e-13 * (1 + Math.Abs(value)));
                if (!converged) return SturmLiouvillePeriodicResult.Blocked("The Floquet root search did not converge.");
                if (Math.Abs(root - value) > 3 * err + 1e-8 * (1 + Math.Abs(value)))
                    return SturmLiouvillePeriodicResult.Blocked("The collocation eigenvalue and the Floquet root disagree beyond the error estimates.");
                if (isIdentity) return SturmLiouvillePeriodicResult.Blocked("A single collocation eigenvalue sits where the monodromy is the identity; the multiplicity is ambiguous.");
                finalValue = root;
                floquetDefect = Math.Abs(G(root));
            }
            var multiplicity = members;
            if (constant is not null && index <= constant.Count)
            {
                var (closed, closedMultiplicity) = constant[index - 1];
                var closedValue = closed.ToDouble();
                if (closedMultiplicity != multiplicity || Math.Abs(closedValue - finalValue) > 3 * err + 1e-8 * (1 + Math.Abs(finalValue)))
                    return SturmLiouvillePeriodicResult.Blocked("The numerical routes disagree with the closed form.");
                list.Add(new(index, closedValue, multiplicity, AmpStatus.Exact, closed, 2.3e-16 * Math.Abs(closedValue), floquetDefect, members == 2 ? identityDefect : double.NaN));
            }
            else list.Add(new(index, finalValue, multiplicity, AmpStatus.Numerical, null, members == 2 ? err : err + 1e-12, floquetDefect, members == 2 ? identityDefect : double.NaN));
            i += members;
            index++;
        }
        if (list.Count < count) return SturmLiouvillePeriodicResult.Blocked("Too few eigenvalues were produced.");
        return new(SturmLiouvilleDisposition.Solved, list, SturmLiouvilleRefusal.None, "");
    }

    private static List<(SturmLiouvilleExactValue Value, int Multiplicity)>? PeriodicClosedForm(SturmLiouvilleProblem problem, int count)
    {
        if (!SturmLiouvilleNumerics.TryConstant(problem.P, out var p0) || !SturmLiouvilleNumerics.TryConstant(problem.Q, out var q0) || !SturmLiouvilleNumerics.TryConstant(problem.W, out var w0)) return null;
        var length = problem.Right!.Value - problem.Left!.Value;
        var list = new List<(SturmLiouvilleExactValue, int)>();
        for (var k = 0; k < count; k++)
        {
            var m = new Rational(2 * k, 1);
            list.Add((new SturmLiouvilleExactValue(p0 * m * m / (length * length * w0), q0 / w0), k == 0 ? 1 : 2));
        }
        return list;
    }

    /// <summary>The Gram matrix of weighted inner products of the eigenfunctions, by composite Gauss-Legendre quadrature of the interpolants.</summary>
    internal static double[,] GramMatrix(SturmLiouvilleProblem problem, IReadOnlyList<SturmLiouvilleEigenpair> pairs)
    {
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var g = new double[pairs.Count, pairs.Count];
        for (var i = 0; i < pairs.Count; i++)
            for (var j = i; j < pairs.Count; j++)
            {
                var fi = pairs[i].Function;
                var fj = pairs[j].Function;
                g[i, j] = g[j, i] = GaussLegendre(x => w(x) * fi.Evaluate(x) * fj.Evaluate(x), problem.A, problem.B, 600);
            }
        return g;
    }
}
