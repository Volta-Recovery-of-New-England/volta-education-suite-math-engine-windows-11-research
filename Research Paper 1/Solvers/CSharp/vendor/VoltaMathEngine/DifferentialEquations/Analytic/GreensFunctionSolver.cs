using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// Builds Green's functions G for L[u] = f on [a, b] with separated conditions. The operator convention is required.
/// With sigma = +1 for L = (p u')' + q u and sigma = -1 for L = -(p u')' + q u, G = sigma u1(min) u2(max) / C where u1 solves
/// (p u')' + sigma q u = 0 with the left condition, u2 solves it with the right condition and C = p (u1 u2' - u1' u2) is constant.
/// </summary>
internal static class GreensFunctionSolver
{
    private const double ResonantRelative = 1e-9;
    private const double AmbiguousRelative = 1e-6;
    private const double InterpolationAllowance = 1e-12;

    internal static GreensResult Build(GreensProblem problem)
    {
        if (problem.Convention is not { } convention)
            return GreensResult.Refused(GreensRefusal.ConventionMissing, "The operator convention is required: L = (p u')' + q u and L = -(p u')' + q u give Green's functions that differ by a sign.");
        var sigma = convention == GreensConvention.PlusFlux ? 1 : -1;
        var regularity = SturmLiouvilleRegularity.Verify(new SturmLiouvilleProblem(problem.P, problem.Q, RFunc.One, problem.Left, problem.Right, problem.LeftCondition, problem.RightCondition, false));
        if (!regularity.IsRegular)
        {
            var refusal = regularity.Refusal switch
            {
                SturmLiouvilleRefusal.InvalidInterval => GreensRefusal.InvalidInterval,
                SturmLiouvilleRefusal.InvalidBoundaryCondition => GreensRefusal.InvalidBoundaryCondition,
                _ => GreensRefusal.NotRegular,
            };
            return GreensResult.Refused(refusal, regularity.Reason);
        }
        var system = GreensExact.DetectSystem(problem, sigma);
        return system is null ? BuildNumerical(problem, convention, sigma) : BuildFromSystem(problem, convention, sigma, system);
    }

    // ---- from a closed-form or exact fundamental system ----------------------------------------------------------------------------------

    private static GreensResult BuildFromSystem(GreensProblem problem, GreensConvention convention, int sigma, GreensSystem system)
    {
        var f1 = system.First;
        var f2 = system.Second;
        GreensSolution u1;
        GreensSolution u2;
        double c;
        Rational? exactC = null;
        bool resonant;
        if (system.IsExact)
        {
            if (!GreensExact.TryBoundaryValue(f1, problem.LeftCondition, problem.Left, out var a1) || !GreensExact.TryBoundaryValue(f2, problem.LeftCondition, problem.Left, out var a2)
                || !GreensExact.TryBoundaryValue(f1, problem.RightCondition, problem.Right, out var b1) || !GreensExact.TryBoundaryValue(f2, problem.RightCondition, problem.Right, out var b2))
                return GreensResult.Blocked("An exact solution could not be evaluated at an endpoint.");
            u1 = GreensExact.CombineExact(f1, f2, a2, -a1, problem.P);
            u2 = GreensExact.CombineExact(f1, f2, b2, -b1, problem.P);
            var wronskian = u1.ExactValue!.Value * u2.ExactFlux!.Value - u1.ExactFlux!.Value * u2.ExactValue!.Value;
            if (!wronskian.Derivative().IsZero)
                return GreensResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The exact Wronskian constant is not constant, so the supplied system does not solve the equation.");
            if (!wronskian.TryEvaluate(problem.Left, out var value))
                return GreensResult.Blocked("The exact Wronskian constant could not be evaluated.");
            exactC = value;
            c = SturmLiouvilleNumerics.ToDouble(value);
            resonant = value == Rational.Zero;
        }
        else
        {
            var a1 = GreensExact.BoundaryValue(f1, problem.LeftCondition, problem.A);
            var a2 = GreensExact.BoundaryValue(f2, problem.LeftCondition, problem.A);
            var b1 = GreensExact.BoundaryValue(f1, problem.RightCondition, problem.B);
            var b2 = GreensExact.BoundaryValue(f2, problem.RightCondition, problem.B);
            u1 = GreensExact.CombineNumeric(f1, f2, a2, -a1);
            u2 = GreensExact.CombineNumeric(f1, f2, b2, -b1);
            var decision = ClassifyConstant(u1, u2, problem.A, problem.B, out c, out var scale);
            if (decision is { } early) return early;
            resonant = Math.Abs(c) <= ResonantRelative * scale;
        }

        if (!resonant)
        {
            var kernel = new GreensRegularKernel(u1, u2, c, exactC, sigma);
            return Finish(problem, convention, kernel, system.IsExact ? AmpStatus.Exact : AmpStatus.Numerical, system.Kind, system.IsExact ? 0 : 1e-14, c, exactC, u1, u2, null);
        }

        // resonant: u1 and u2 are proportional and satisfy both conditions. Take the null solution u1 and the better-conditioned independent solution.
        var phi = u1;
        GreensSolution v;
        double cc;
        Rational? exactCc = null;
        var better = Math.Abs(Wronskian(phi, f1, problem.A)) >= Math.Abs(Wronskian(phi, f2, problem.A)) ? f1 : f2;
        v = better;
        cc = Wronskian(phi, v, problem.A);
        if (system.IsExact && phi.ExactValue is { } pv && v.ExactValue is { } vv && GreensExact.TryPolynomial(pv, out var phiPoly) && GreensExact.TryPolynomial(vv, out var vPoly))
        {
            var flux = phi.ExactValue!.Value * v.ExactFlux!.Value - phi.ExactFlux!.Value * v.ExactValue!.Value;
            if (!flux.TryEvaluate(problem.Left, out var exactValue) || exactValue == Rational.Zero)
                return GreensResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The null solution and the independent solution are dependent.");
            exactCc = exactValue;
            cc = SturmLiouvilleNumerics.ToDouble(exactValue);
            var data = GreensModifiedKernel.BuildPolynomialData(phiPoly, vPoly, exactValue, problem.Left, problem.Right);
            if (data.N == Rational.Zero) return GreensResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The null solution is identically zero.");
            var exactKernel = GreensModifiedKernel.FromPolynomials(phi, v, data, sigma);
            return Finish(problem, convention, exactKernel, AmpStatus.Exact, system.Kind, 0, cc, exactCc, phi, v, phi);
        }
        if (cc == 0) return GreensResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The null solution and the independent solution are dependent.");
        var numeric = GreensModifiedKernel.FromSolutions(phi, v, cc, sigma, problem.A, problem.B, out var error, out var converged);
        if (!converged) return GreensResult.Blocked("The cumulative integrals of the modified construction did not converge.");
        return Finish(problem, convention, numeric, AmpStatus.Numerical, system.Kind, error + InterpolationAllowance, cc, null, phi, v, phi);
    }

    private static double Wronskian(GreensSolution a, GreensSolution b, double x) => a.Value(x) * b.Flux(x) - a.Flux(x) * b.Value(x);

    /// <summary>Evaluates C = u1 F2 - F1 u2 at three points; refuses when it is not constant, and returns the scale used for the resonance test.</summary>
    private static GreensResult? ClassifyConstant(GreensSolution u1, GreensSolution u2, double a, double b, out double c, out double scale)
    {
        double[] points = [a, 0.5 * (a + b), b];
        var values = points.Select(x => u1.Value(x) * u2.Flux(x) - u1.Flux(x) * u2.Value(x)).ToArray();
        scale = points.Max(x => (Math.Abs(u1.Value(x)) + Math.Abs(u1.Flux(x))) * (Math.Abs(u2.Value(x)) + Math.Abs(u2.Flux(x))));
        c = values[0];
        if (scale == 0) return GreensResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "A fundamental solution vanishes identically.");
        var defect = values.Max(v => Math.Abs(v - values[0]));
        if (defect > AmbiguousRelative * scale)
            return GreensResult.Blocked($"The Wronskian constant varies by {defect:G3} across the interval, so the solutions are not reliable.");
        if (Math.Abs(c) > ResonantRelative * scale && Math.Abs(c) <= AmbiguousRelative * scale)
            return GreensResult.Refused(GreensRefusal.ResonanceAmbiguous, "The Wronskian constant is too small to call regular and too large to call resonant.");
        return null;
    }

    // ---- by adaptive integration -----------------------------------------------------------------------------------------------------------

    private static GreensResult BuildNumerical(GreensProblem problem, GreensConvention convention, int sigma)
    {
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        double[] Rhs(double x, double[] y) => [y[1] / p(x), -sigma * q(x) * y[0]];
        var a = problem.A;
        var b = problem.B;
        var al1 = SturmLiouvilleNumerics.ToDouble(problem.LeftCondition.Alpha1);
        var al2 = SturmLiouvilleNumerics.ToDouble(problem.LeftCondition.Alpha2);
        var be1 = SturmLiouvilleNumerics.ToDouble(problem.RightCondition.Alpha1);
        var be2 = SturmLiouvilleNumerics.ToDouble(problem.RightCondition.Alpha2);
        // (u, flux) = (alpha2, -alpha1) satisfies alpha1 u + alpha2 flux = 0
        var t1 = GreensTrajectory.Integrate(Rhs, a, [al2, -al1], b);
        var t2 = GreensTrajectory.Integrate(Rhs, b, [be2, -be1], a);
        if (!t1.Converged || !t2.Converged) return GreensResult.Blocked("The adaptive integration of the fundamental solutions did not converge.");
        var u1 = new GreensSolution(x => t1.Evaluate(0, x), x => t1.Evaluate(1, x), null, null);
        var u2 = new GreensSolution(x => t2.Evaluate(0, x), x => t2.Evaluate(1, x), null, null);
        var decision = ClassifyConstant(u1, u2, a, b, out var c, out var scale);
        if (decision is { } early) return early;
        var error = t1.ErrorEstimate + t2.ErrorEstimate + InterpolationAllowance;
        var resonant = Math.Abs(c) <= ResonantRelative * scale;
        if (!resonant)
            return Finish(problem, convention, new GreensRegularKernel(u1, u2, c, null, sigma), AmpStatus.Numerical, "AdaptiveIntegration", error, c, null, u1, u2, null);

        // (u, flux) = (alpha1, alpha2) has alpha1 u + alpha2 flux = alpha1^2 + alpha2^2 > 0, so it is independent of the null solution, with constant c = alpha1^2 + alpha2^2
        var tv = GreensTrajectory.Integrate(Rhs, a, [al1, al2], b);
        if (!tv.Converged) return GreensResult.Blocked("The independent solution did not converge.");
        var v = new GreensSolution(x => tv.Evaluate(0, x), x => tv.Evaluate(1, x), null, null);
        var cv = al1 * al1 + al2 * al2;
        var modified = GreensModifiedKernel.FromSolutions(u1, v, cv, sigma, a, b, out var cumulativeError, out var converged);
        if (!converged) return GreensResult.Blocked("The cumulative integrals of the modified construction did not converge.");
        return Finish(problem, convention, modified, AmpStatus.Numerical, "AdaptiveIntegration", error + tv.ErrorEstimate + cumulativeError, cv, null, u1, v, u1);
    }

    // ---- assembly and verification ---------------------------------------------------------------------------------------------------------

    private static GreensResult Finish(
        GreensProblem problem, GreensConvention convention, GreensKernel kernel, AmpStatus status, string kind, double error, double c, Rational? exactC,
        GreensSolution left, GreensSolution right, GreensSolution? nullSolution)
    {
        var resonant = nullSolution is not null;
        var function = new GreensFunction(problem, convention, kernel, status, kind, error, c, exactC, left, right)
        {
            Resonant = resonant,
            NullSolution = nullSolution,
            NormalizationLabel = resonant ? "Orthogonal to the null solution: the integral of G(x, s) phi(x) over x is zero for every s." : null,
            FredholmCondition = resonant ? "L[u] = f with the given conditions is solvable if and only if the integral of f(x) phi(x) over [a, b] is zero, where phi is the null solution." : null,
        };
        var exact = status == AmpStatus.Exact ? VerifyExact(function) : null;
        var report = exact ?? VerifyNumeric(function);
        function.Identities = report;
        if (!report.AllPassed)
        {
            var failed = string.Join(", ", report.Checks.Where(ch => !ch.Passed).Select(ch => ch.Name));
            return GreensResult.Blocked("The Green's function failed its verification identities: " + failed + ".", function);
        }
        return GreensResult.Built(function);
    }

    private static double[] Samples(GreensProblem problem)
    {
        var a = problem.A;
        var b = problem.B;
        return [a + 0.2 * (b - a), a + 0.5 * (b - a), a + 0.8 * (b - a)];
    }

    /// <summary>Verifies the identities in rational arithmetic at rational sample points: every comparison is an exact equality.</summary>
    internal static GreensIdentityReport? VerifyExact(GreensFunction g)
    {
        var problem = g.Problem;
        var sigma = new Rational(g.Sigma, 1);
        var span = problem.Right - problem.Left;
        var passed = new Dictionary<string, bool>
        {
            ["Continuity"] = true, ["Jump"] = true, ["Equation"] = true, ["LeftCondition"] = true, ["RightCondition"] = true,
        };
        var orthogonality = true;
        var checkedOrthogonality = false;
        for (var k = 1; k <= 5; k++)
        {
            var s = problem.Left + span * new Rational(k, 6);
            var branches = g.Kernel.ExactBranches(s);
            if (branches is null) return null;
            var left = branches.Left;
            var right = branches.Right;
            var fluxLeft = problem.P * left.Derivative();
            var fluxRight = problem.P * right.Derivative();
            if (!left.TryEvaluate(s, out var gl) || !right.TryEvaluate(s, out var gr) || !fluxLeft.TryEvaluate(s, out var fl) || !fluxRight.TryEvaluate(s, out var fr))
                return null;
            passed["Continuity"] &= gl == gr;
            passed["Jump"] &= fr - fl == sigma;
            foreach (var (branch, flux) in new[] { (left, fluxLeft), (right, fluxRight) })
            {
                var equation = flux.Derivative() + RFunc.FromRational(sigma) * problem.Q * branch - RFunc.FromRational(sigma) * branches.OffDiagonal;
                passed["Equation"] &= equation.IsZero;
            }
            if (!left.TryEvaluate(problem.Left, out var gA) || !fluxLeft.TryEvaluate(problem.Left, out var fA)
                || !right.TryEvaluate(problem.Right, out var gB) || !fluxRight.TryEvaluate(problem.Right, out var fB))
                return null;
            passed["LeftCondition"] &= problem.LeftCondition.Alpha1 * gA + problem.LeftCondition.Alpha2 * fA == Rational.Zero;
            passed["RightCondition"] &= problem.RightCondition.Alpha1 * gB + problem.RightCondition.Alpha2 * fB == Rational.Zero;
            if (g.Kernel.ExactOrthogonality(s) is { } ortho) { checkedOrthogonality = true; orthogonality &= ortho; }
        }
        var checks = passed.Select(kv => new GreensIdentityCheck(kv.Key, kv.Value, true, kv.Value ? 0 : 1, 0)).ToList();
        if (checkedOrthogonality) checks.Add(new("Orthogonality", orthogonality, true, orthogonality ? 0 : 1, 0));
        return new(checks);
    }

    /// <summary>Verifies the identities in floating point at three sample points, with the tolerance recorded on each check.</summary>
    internal static GreensIdentityReport VerifyNumeric(GreensFunction g)
    {
        var problem = g.Problem;
        var kernel = g.Kernel;
        var sigma = g.Sigma;
        var a = problem.A;
        var b = problem.B;
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var l1 = SturmLiouvilleNumerics.ToDouble(problem.LeftCondition.Alpha1);
        var l2 = SturmLiouvilleNumerics.ToDouble(problem.LeftCondition.Alpha2);
        var r1 = SturmLiouvilleNumerics.ToDouble(problem.RightCondition.Alpha1);
        var r2 = SturmLiouvilleNumerics.ToDouble(problem.RightCondition.Alpha2);
        var samples = Samples(problem);
        var magnitude = 1.0;
        foreach (var s in samples)
            foreach (var x in new[] { a, 0.5 * (a + s), s, 0.5 * (s + b), b })
                magnitude = Math.Max(magnitude, Math.Abs(kernel.Value(x, s, x >= s)));
        var tolerance = Math.Max(1e-7, 1e3 * g.ErrorEstimate) * magnitude;

        double continuity = 0, jump = 0, equation = 0, leftBc = 0, rightBc = 0, orthogonality = 0;
        var h = 0.01 * (b - a);
        foreach (var s in samples)
        {
            continuity = Math.Max(continuity, Math.Abs(kernel.Value(s, s, true) - kernel.Value(s, s, false)));
            jump = Math.Max(jump, Math.Abs(kernel.Flux(s, s, true) - kernel.Flux(s, s, false) - sigma));
            foreach (var right in new[] { false, true })
            {
                var x = right ? 0.5 * (s + b) : 0.5 * (a + s);
                double F(double t) => kernel.Flux(t, s, right);
                var derivative = (-F(x + 2 * h) + 8 * F(x + h) - 8 * F(x - h) + F(x - 2 * h)) / (12 * h);
                var residual = derivative + sigma * q(x) * kernel.Value(x, s, right) - sigma * kernel.OffDiagonal(x, s);
                equation = Math.Max(equation, Math.Abs(residual));
            }
            leftBc = Math.Max(leftBc, Math.Abs(l1 * kernel.Value(a, s, false) + l2 * kernel.Flux(a, s, false)));
            rightBc = Math.Max(rightBc, Math.Abs(r1 * kernel.Value(b, s, true) + r2 * kernel.Flux(b, s, true)));
            if (g.NullSolution is { } phi)
            {
                var below = SturmLiouvilleSolver.GaussLegendre(x => kernel.Value(x, s, false) * phi.Value(x), a, s, 200);
                var above = SturmLiouvilleSolver.GaussLegendre(x => kernel.Value(x, s, true) * phi.Value(x), s, b, 200);
                orthogonality = Math.Max(orthogonality, Math.Abs(below + above));
            }
        }
        var checks = new List<GreensIdentityCheck>
        {
            new("Continuity", continuity <= tolerance, false, continuity, tolerance),
            new("Jump", jump <= tolerance, false, jump, tolerance),
            new("Equation", equation <= 100 * tolerance, false, equation, 100 * tolerance),
            new("LeftCondition", leftBc <= tolerance, false, leftBc, tolerance),
            new("RightCondition", rightBc <= tolerance, false, rightBc, tolerance),
        };
        if (g.NullSolution is not null) checks.Add(new("Orthogonality", orthogonality <= tolerance, false, orthogonality, tolerance));
        return new(checks);
    }
}
