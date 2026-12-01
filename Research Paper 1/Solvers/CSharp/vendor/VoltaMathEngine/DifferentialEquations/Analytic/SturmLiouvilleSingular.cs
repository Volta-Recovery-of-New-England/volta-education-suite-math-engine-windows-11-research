using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// Which ends of a Sturm-Liouville problem are singular in the one way this engine handles: p has a simple zero at the end while q and w stay finite
/// there. Such an end is a regular singular point with both Frobenius exponents 0, so one solution is analytic and every other grows like log|x − end|.
/// Both are square-integrable (limit-circle), and the eigenvalue problem takes the bounded solution: the Friedrichs condition, under which p y′ → 0.
/// The classification is exact, in rational arithmetic.
/// </summary>
internal sealed record SturmLiouvilleSingularEnds(bool Left, bool Right, SturmLiouvilleRefusal Refusal, string Reason)
{
    internal bool Handled => Refusal == SturmLiouvilleRefusal.None && (Left || Right);

    internal static SturmLiouvilleSingularEnds Classify(SturmLiouvilleProblem problem)
    {
        if (problem.Periodic || problem.Left is null || problem.Right is null) return Refuse(SturmLiouvilleRefusal.SingularEndpoint, "");
        var a = problem.Left.Value;
        var b = problem.Right.Value;
        var middle = (a + b) / new Rational(2, 1);
        foreach (var (name, f, positive) in new[] { ("p", problem.P, true), ("w", problem.W, true), ("q", problem.Q, false) })
        {
            if (SturmLiouvilleRealRoots.CountInterior(f.Den, a, b) > 0)
                return Refuse(SturmLiouvilleRefusal.PoleInInterval, $"{name} has a pole inside the interval, so the problem is not regular.");
            foreach (var end in new[] { a, b })
                if (f.Den.Evaluate(end) == Rational.Zero)
                    return Refuse(SturmLiouvilleRefusal.SingularEndpoint,
                        $"{name} has a pole at x = {end}. That end is singular in a way this engine does not handle: only an end where p has a simple zero and q and w stay finite is solved.");
            if (!positive) continue;
            if (f.IsZero || SturmLiouvilleRealRoots.CountInterior(f.Num, a, b) > 0)
                return Refuse(SturmLiouvilleRefusal.NotPositive, $"{name} vanishes inside the interval, so the problem is not regular.");
            f.TryEvaluate(middle, out var inside);
            if (inside < Rational.Zero) return Refuse(SturmLiouvilleRefusal.NotPositive, $"{name} is negative on the interval, so the problem is not regular.");
        }
        var left = problem.P.Num.Evaluate(a) == Rational.Zero;
        var right = problem.P.Num.Evaluate(b) == Rational.Zero;
        var slope = problem.P.Num.Derivative();
        foreach (var (end, singular) in new[] { (a, left), (b, right) })
            if (singular && slope.Evaluate(end) == Rational.Zero)
                return Refuse(SturmLiouvilleRefusal.SingularEndpoint,
                    $"p vanishes to second order or higher at x = {end}. Only an end where p has a simple zero is solved; at a higher-order zero the Frobenius exponents are not 0, 0 and the end can be limit-point.");
        return new(left, right, SturmLiouvilleRefusal.None, "");
    }

    private static SturmLiouvilleSingularEnds Refuse(SturmLiouvilleRefusal refusal, string reason) => new(false, false, refusal, reason);
}

/// <summary>
/// Eigenvalues of a Sturm-Liouville problem with one or two singular ends of the kind <see cref="SturmLiouvilleSingularEnds"/> accepts. Near a singular end the bounded solution is its Frobenius power series y = Σ cₖ (x − end)ᵏ with c₀ = 1; the Prüfer angle is started from it a short
/// distance in. The angles from the two ends are integrated to the midpoint, where the n-th eigenvalue satisfies θ_left − θ_right = (n − 1)π. Chebyshev
/// collocation with the equation imposed at the singular end nodes is the independent cross-check, and the eigenfunction's sign changes certify the index.
/// </summary>
internal static class SturmLiouvilleSingularSolver
{
    private const double RelativeTolerance = 1e-13;
    private const double AbsoluteTolerance = 1e-14;
    private const int SeriesTerms = 40;

    internal static SturmLiouvilleResult SolveIndex(SturmLiouvilleProblem problem, SturmLiouvilleSingularEnds ends, int n)
    {
        var a = problem.A;
        var b = problem.B;
        var middle = 0.5 * (a + b);
        var leftSeries = ends.Left ? new FrobeniusStart(problem, problem.Left!.Value, b - a) : null;
        var rightSeries = ends.Right ? new FrobeniusStart(problem, problem.Right!.Value, b - a) : null;
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var worstError = 0.0;
        var failed = false;

        (double X, double Angle) Start(bool fromLeft, double lambda)
        {
            var series = fromLeft ? leftSeries : rightSeries;
            if (series is null) return (fromLeft ? a : b, SturmLiouvilleSolver.BoundaryAngle(fromLeft ? problem.LeftCondition : problem.RightCondition, !fromLeft));
            var (offset, y, flux, ok) = series.Evaluate(lambda, fromLeft ? 1 : -1);
            if (!ok) failed = true;
            var angle = Math.Atan2(y, flux);
            if (angle < 0) angle += Math.PI;
            if (!fromLeft && angle == 0) angle = Math.PI;
            return (fromLeft ? a + offset : b - offset, angle);
        }

        double Angle(bool fromLeft, double lambda)
        {
            var (x0, theta0) = Start(fromLeft, lambda);
            var run = SturmLiouvilleIntegrator.Integrate((x, s) =>
            {
                var sn = Math.Sin(s[0]);
                var cs = Math.Cos(s[0]);
                return [cs * cs / p(x) + (lambda * w(x) - q(x)) * sn * sn];
            }, x0, [theta0], middle, RelativeTolerance, AbsoluteTolerance);
            if (!run.Converged) failed = true;
            worstError = Math.Max(worstError, run.ErrorEstimate);
            return run.State[0];
        }

        double F(double lambda) => Angle(true, lambda) - Angle(false, lambda) - (n - 1) * Math.PI;

        var hi = 1.0;
        var fhi = F(hi);
        for (var i = 0; fhi < 0 && i < 80 && !failed; i++) { hi *= 2; fhi = F(hi); }
        var lo = -1.0;
        var flo = F(lo);
        for (var i = 0; flo >= 0 && i < 80 && !failed; i++) { lo *= 2; flo = F(lo); }
        if (failed || fhi < 0 || flo >= 0) return SturmLiouvilleResult.Blocked("The eigenvalue could not be bracketed by index.", null);
        var (root, _, converged) = SturmLiouvilleRootFinder.Brent(F, lo, hi, flo, fhi, 1e-13 * (1 + Math.Abs(hi)));
        if (!converged || failed) return SturmLiouvilleResult.Blocked("The root search did not converge.", null);
        var delta = 1e-6 * (1 + Math.Abs(root));
        var slope = (F(root + delta) - F(root - delta)) / (2 * delta);
        if (!(slope > 0)) return SturmLiouvilleResult.Blocked("The angle is not increasing in the eigenvalue at the root.", null);
        worstError = 0;
        _ = F(root);
        var shootingError = worstError / slope + 2e-13 * (1 + Math.Abs(root));

        var second = new SturmLiouvilleCollocationRoute(ends.Left, ends.Right).LowestEigenvalues(problem, n);
        if (second.Failure is not null || second.Values.Length < n)
            return SturmLiouvilleResult.Blocked("The independent route failed: " + (second.Failure ?? "too few eigenvalues"), null);
        var collocation = second.Values[n - 1];
        var collocationError = second.ErrorEstimates[n - 1];
        var tolerance = 3 * (shootingError + collocationError) + 1e-9 * (1 + Math.Abs(root));
        var agrees = Math.Abs(root - collocation) <= tolerance;
        var comparison = new SturmLiouvilleRouteComparison(root, shootingError, collocation, collocationError, tolerance, agrees, second.Size);
        if (!agrees) return SturmLiouvilleResult.Blocked("The shooting route and the independent route disagree beyond their combined error estimates.", comparison);

        var (function, signChanges, normDefect, ok) = Eigenfunction(problem, root, middle, Start, p, q, w);
        var expected = n - 1;
        var certificate = new SturmLiouvilleIndexCertificate(ok && signChanges == expected, expected, expected, signChanges, 0,
            !ok ? "The eigenfunction integration did not converge." : signChanges == expected ? null : $"The eigenfunction has {signChanges} sign changes, not {expected}.");
        if (!certificate.Certified) return SturmLiouvilleResult.Blocked("Index certification failed: " + certificate.Reason, comparison);
        return SturmLiouvilleResult.Solved(new(n, root, AmpStatus.Numerical, null, shootingError, 1, certificate, function, comparison, normDefect, ends));
    }

    /// <summary>
    /// The eigenfunction from both ends, scaled to agree at the midpoint, normalized in L2 with weight w, and its interior sign changes. The pieces near
    /// a singular end come from the series, whose leading coefficient is 1, so they have no zero there.
    /// </summary>
    private static (SturmLiouvilleEigenfunction Function, int SignChanges, double NormDefect, bool Ok) Eigenfunction(
        SturmLiouvilleProblem problem, double lambda, double middle, Func<bool, double, (double X, double Angle)> start,
        Func<double, double> p, Func<double, double> q, Func<double, double> w)
    {
        var ok = true;
        var pieces = new List<(double X, double Y, double Flux)>[2];
        for (var side = 0; side < 2; side++)
        {
            var (x0, theta0) = start(side == 0, lambda);
            var samples = new List<(double, double, double)> { (x0, Math.Sin(theta0), Math.Cos(theta0)) };
            var run = SturmLiouvilleIntegrator.Integrate((x, s) => [s[1] / p(x), -(lambda * w(x) - q(x)) * s[0]],
                x0, [Math.Sin(theta0), Math.Cos(theta0)], middle, RelativeTolerance, AbsoluteTolerance, (x, s) => samples.Add((x, s[0], s[1])));
            ok &= run.Converged;
            pieces[side] = samples;
        }
        var leftEnd = pieces[0][^1];
        var rightEnd = pieces[1][^1];
        // The two pieces are multiples of one eigenfunction; match them where the larger of y and p y′ is better conditioned.
        var ratio = Math.Abs(leftEnd.Y) >= Math.Abs(leftEnd.Flux) ? leftEnd.Y / rightEnd.Y : leftEnd.Flux / rightEnd.Flux;
        if (!double.IsFinite(ratio)) ok = false;
        var all = pieces[0].Concat(pieces[1].Take(pieces[1].Count - 1).Reverse().Select(s => (s.X, Y: s.Y * ratio, Flux: s.Flux * ratio))).ToList();
        var signChanges = 0;
        var previous = 0.0;
        foreach (var s in all)
        {
            if (s.Y == 0) continue;
            if (previous != 0 && Math.Sign(s.Y) != Math.Sign(previous)) signChanges++;
            previous = s.Y;
        }
        var norm = 0.0;
        for (var i = 1; i < all.Count; i++) norm += 0.5 * (all[i].X - all[i - 1].X) * (w(all[i].X) * all[i].Y * all[i].Y + w(all[i - 1].X) * all[i - 1].Y * all[i - 1].Y);
        var scale = norm > 0 ? 1 / Math.Sqrt(norm) : 1;
        if (all[0].Y < 0) scale = -scale;
        var xs = all.Select(s => s.X).ToArray();
        var ys = all.Select(s => s.Y * scale).ToArray();
        var slopes = all.Select(s => s.Flux * scale / Math.Max(p(s.X), 1e-300)).ToArray();
        return (new SturmLiouvilleEigenfunction(xs, ys, slopes), signChanges, 0, ok);
    }

    /// <summary>
    /// The bounded solution near a singular end as its Frobenius series. With t = x − end, p = Σ Pₖ tᵏ (P₀ = 0, P₁ ≠ 0) and r = λw − q = Σ Rₖ tᵏ, matching
    /// powers of t in (p y′)′ + r y = 0 gives (m + 1)² P₁ c_{m+1} = −(m + 1) Σ_{j=2}^{m+1} Pⱼ (m + 2 − j) c_{m+2−j} − Σ_{i=0}^{m} R_{m−i} cᵢ.
    /// </summary>
    private sealed class FrobeniusStart
    {
        private readonly double[] _p;
        private readonly double[] _q;
        private readonly double[] _w;
        private readonly double _length;

        internal FrobeniusStart(SturmLiouvilleProblem problem, Rational end, double length)
        {
            _p = Taylor(problem.P, end);
            _q = Taylor(problem.Q, end);
            _w = Taylor(problem.W, end);
            _length = length;
        }

        /// <summary>The offset into the interval where the angle starts, with y and p y′ there; direction is +1 into the interval from the left end, −1 from the right.</summary>
        internal (double Offset, double Y, double Flux, bool Ok) Evaluate(double lambda, int direction)
        {
            var c = new double[SeriesTerms + 1];
            c[0] = 1;
            for (var m = 0; m < SeriesTerms; m++)
            {
                var sum = 0.0;
                for (var j = 2; j <= m + 1; j++) sum += (m + 1) * _p[j] * (m + 2 - j) * c[m + 2 - j];
                for (var i = 0; i <= m; i++) sum += (lambda * _w[m - i] - _q[m - i]) * c[i];
                c[m + 1] = -sum / ((m + 1) * (double)(m + 1) * _p[1]);
            }
            // Halve the offset until the last terms of the series are negligible, so the truncated series is accurate where the angle starts.
            var offset = 0.02 * _length;
            for (var attempt = 0; attempt < 60; attempt++, offset *= 0.5)
            {
                var t = direction * offset;
                double y = 0, dy = 0, power = 1, tail = 0;
                for (var k = 0; k <= SeriesTerms; k++)
                {
                    y += c[k] * power;
                    if (k > 0) dy += k * c[k] * power / t;
                    if (k >= SeriesTerms - 3) tail += Math.Abs(c[k] * power);
                    power *= t;
                }
                if (!double.IsFinite(y) || !double.IsFinite(dy)) continue;
                if (tail > 1e-17 * Math.Max(1, Math.Abs(y))) continue;
                var pt = 0.0;
                power = 1;
                for (var k = 0; k <= SeriesTerms; k++) { pt += _p[k] * power; power *= t; }
                return (offset, y, pt * dy, true);
            }
            return (offset, 1, 0, false);
        }

        /// <summary>The first terms of the Taylor series of f about the end: the exact Taylor shift of numerator and denominator, then series division.</summary>
        private static double[] Taylor(RFunc f, Rational end)
        {
            var num = Shift(f.Num, end);
            var den = Shift(f.Den, end);
            var result = new double[SeriesTerms + 2];
            for (var k = 0; k < result.Length; k++)
            {
                var s = k < num.Length ? num[k] : 0.0;
                for (var j = 1; j <= k && j < den.Length; j++) s -= den[j] * result[k - j];
                result[k] = s / den[0];
            }
            return result;
        }

        private static double[] Shift(RPoly poly, Rational end)
        {
            var c = Enumerable.Range(0, poly.Degree + 1).Select(i => poly[i]).ToArray();
            var n = c.Length - 1;
            for (var i = 0; i < n; i++)
                for (var j = n - 1; j >= i; j--) c[j] += end * c[j + 1];
            return c.Select(SturmLiouvilleNumerics.ToDouble).ToArray();
        }
    }
}
