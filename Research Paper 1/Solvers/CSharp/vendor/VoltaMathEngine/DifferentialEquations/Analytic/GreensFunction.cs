using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// Which second-order operator a Green's function inverts. The two conventions differ by an overall sign of the Green's function, so the
/// convention is stored in every result and a formula from one convention is never accepted for the other.
/// </summary>
internal enum GreensConvention
{
    /// <summary>L[u] = (p u')' + q u</summary>
    PlusFlux,
    /// <summary>L[u] = -(p u')' + q u</summary>
    MinusFlux,
}

internal enum GreensRefusal
{
    None,
    ConventionMissing,
    InvalidInterval,
    InvalidBoundaryCondition,
    NotRegular,
    /// <summary>A supplied or derived fundamental system is linearly dependent, or does not solve the equation.</summary>
    DegenerateFundamentalSystem,
    /// <summary>The problem is resonant and the requested construction does not cover resonance.</summary>
    Resonant,
    /// <summary>The numerical resonance test is neither clearly resonant nor clearly regular.</summary>
    ResonanceAmbiguous,
    /// <summary>The forcing is not orthogonal to the null solutions, so the equation has no solution.</summary>
    IncompatibleForcing,
    NumericalFailure,
    UnsupportedOrder,
    InvalidOperator,
}

internal enum GreensDisposition { Built, Refused, Blocked }

/// <summary>A solution of the homogeneous equation as value and flux (p u'), in floating point and, when available, as an exact rational function.</summary>
internal sealed record GreensSolution(Func<double, double> Value, Func<double, double> Flux, RFunc? ExactValue, RFunc? ExactFlux);

/// <summary>One of the identities a Green's function must satisfy, with the residual it was judged by. Exact checks have a residual of zero or fail.</summary>
internal sealed record GreensIdentityCheck(string Name, bool Passed, bool Exact, double Residual, double Tolerance);

internal sealed record GreensIdentityReport(IReadOnlyList<GreensIdentityCheck> Checks)
{
    internal bool AllPassed => Checks.All(c => c.Passed);
    internal GreensIdentityCheck? Find(string name) => Checks.FirstOrDefault(c => c.Name == name);
}

/// <summary>Whether a forcing is orthogonal to the null solution of a resonant problem (the Fredholm condition), with the integral that decided it.</summary>
internal sealed record GreensSolvability(bool Compatible, double Integral, double Tolerance, bool Exact, string Reason);

/// <summary>The problem L[u] = f on [a, b] with separated conditions alpha1 u + alpha2 p u' = 0 and a required operator convention.</summary>
internal sealed record GreensProblem(
    RFunc P, RFunc Q, Rational Left, Rational Right, SturmLiouvilleBoundary LeftCondition, SturmLiouvilleBoundary RightCondition, GreensConvention? Convention)
{
    internal double A => SturmLiouvilleNumerics.ToDouble(Left);
    internal double B => SturmLiouvilleNumerics.ToDouble(Right);
}

internal sealed record GreensResult(GreensDisposition Disposition, GreensFunction? Function, GreensRefusal Refusal, string Reason)
{
    internal static GreensResult Built(GreensFunction function) => new(GreensDisposition.Built, function, GreensRefusal.None, "");
    internal static GreensResult Refused(GreensRefusal refusal, string reason) => new(GreensDisposition.Refused, null, refusal, reason);
    internal static GreensResult Blocked(string reason, GreensFunction? function = null) => new(GreensDisposition.Blocked, function, GreensRefusal.None, reason);
}

/// <summary>Exact branches of G(., s) for a rational s, and the exact value of L_x G away from the diagonal, all as rational functions of x.</summary>
internal sealed record GreensExactBranches(RFunc Left, RFunc Right, RFunc OffDiagonal);

/// <summary>The two branches of a Green's function (x below s, and x at or above s), their fluxes, and the exact forms when the kernel has them.</summary>
internal abstract class GreensKernel
{
    internal abstract double Value(double x, double s, bool right);
    internal abstract double Flux(double x, double s, bool right);
    /// <summary>The value of L_x G away from the diagonal: zero for an ordinary Green's function, minus the product of null solutions over their norm for a modified one.</summary>
    internal abstract double OffDiagonal(double x, double s);
    internal virtual GreensExactBranches? ExactBranches(Rational s) => null;
    /// <summary>Exact check that the integral of G(x, s) against the null solution vanishes, when the kernel can decide it exactly.</summary>
    internal virtual bool? ExactOrthogonality(Rational s) => null;
}

/// <summary>A Green's function for L[u] = f together with its stored convention, exactness status, tolerance metadata and verified identities.</summary>
internal sealed class GreensFunction
{
    internal GreensFunction(
        GreensProblem problem, GreensConvention convention, GreensKernel kernel, AmpStatus status, string systemKind, double errorEstimate,
        double wronskianConstant, Rational? exactWronskianConstant, GreensSolution leftSolution, GreensSolution rightSolution)
    {
        Problem = problem;
        Convention = convention;
        Kernel = kernel;
        Status = status;
        SystemKind = systemKind;
        ErrorEstimate = errorEstimate;
        WronskianConstant = wronskianConstant;
        ExactWronskianConstant = exactWronskianConstant;
        LeftSolution = leftSolution;
        RightSolution = rightSolution;
        Identities = new GreensIdentityReport([]);
    }

    internal GreensProblem Problem { get; }
    internal GreensConvention Convention { get; }
    internal int Sigma => Convention == GreensConvention.PlusFlux ? 1 : -1;
    internal GreensKernel Kernel { get; }
    /// <summary>Exact when every ingredient is a rational function and the identities were verified in rational arithmetic; otherwise Numerical.</summary>
    internal AmpStatus Status { get; }
    /// <summary>How the fundamental system was obtained: a rational-function system, an evaluated closed form, or adaptive integration.</summary>
    internal string SystemKind { get; }
    /// <summary>A heuristic accuracy indicator for numerical kernels (accumulated integrator error plus interpolation allowance); zero when exact.</summary>
    internal double ErrorEstimate { get; }
    /// <summary>C = p (u1 u2' - u1' u2), the constant in the denominator of the construction (for a modified function, the Wronskian constant of the null and independent solutions).</summary>
    internal double WronskianConstant { get; }
    internal Rational? ExactWronskianConstant { get; }
    internal GreensSolution LeftSolution { get; }
    internal GreensSolution RightSolution { get; }
    internal GreensIdentityReport Identities { get; set; }

    internal bool Resonant { get; init; }
    /// <summary>For a modified Green's function: the normalization that fixes the otherwise free multiple of the null solution.</summary>
    internal string? NormalizationLabel { get; init; }
    internal GreensSolution? NullSolution { get; init; }
    internal string? FredholmCondition { get; init; }

    internal double Evaluate(double x, double s) => Kernel.Value(x, s, x >= s);

    internal bool TryEvaluateExact(Rational x, Rational s, out Rational value)
    {
        value = Rational.Zero;
        var branches = Kernel.ExactBranches(s);
        if (branches is null) return false;
        return (x < s ? branches.Left : branches.Right).TryEvaluate(x, out value);
    }

    /// <summary>The integral of f against the null solution, which must vanish for the resonant equation to have a solution.</summary>
    internal GreensSolvability CheckSolvability(Func<double, double> forcing)
    {
        if (!Resonant || NullSolution is null)
            return new(true, 0, 0, true, "The problem is not resonant, so every forcing is admissible.");
        var phi = NullSolution.Value;
        var integral = SturmLiouvilleSolver.GaussLegendre(x => forcing(x) * phi(x), Problem.A, Problem.B, 400);
        var magnitude = SturmLiouvilleSolver.GaussLegendre(x => Math.Abs(forcing(x) * phi(x)), Problem.A, Problem.B, 400);
        var tolerance = 1e-9 * (1 + magnitude) + 10 * ErrorEstimate * (1 + magnitude);
        var compatible = Math.Abs(integral) <= tolerance;
        return new(compatible, integral, tolerance, false,
            compatible ? "The forcing is orthogonal to the null solution within tolerance." : "The integral of the forcing against the null solution is nonzero, so the equation has no solution.");
    }

    /// <summary>The same test with a polynomial forcing and a polynomial null solution, decided exactly in rational arithmetic.</summary>
    internal GreensSolvability CheckSolvabilityExact(RPoly forcing)
    {
        if (!Resonant || NullSolution is null)
            return new(true, 0, 0, true, "The problem is not resonant, so every forcing is admissible.");
        if (NullSolution.ExactValue is not { } exact || !GreensExact.TryPolynomial(exact, out var phi))
            return CheckSolvability(x => SturmLiouvilleNumerics.Evaluator(forcing)(x));
        var anti = forcing.Mul(phi).Antiderivative();
        var integral = anti.Evaluate(Problem.Right) - anti.Evaluate(Problem.Left);
        var compatible = integral == Rational.Zero;
        return new(compatible, SturmLiouvilleNumerics.ToDouble(integral), 0, true,
            compatible ? "The forcing is exactly orthogonal to the null solution." : "The integral of the forcing against the null solution is exactly nonzero, so the equation has no solution.");
    }

    /// <summary>u(x) = integral of G(x, s) f(s) ds. A resonant problem is refused when the forcing violates the Fredholm condition.</summary>
    internal bool TryApply(Func<double, double> forcing, double x, out double value, out GreensSolvability solvability)
    {
        solvability = CheckSolvability(forcing);
        value = double.NaN;
        if (!solvability.Compatible) return false;
        var a = Problem.A;
        var b = Problem.B;
        var below = SturmLiouvilleSolver.GaussLegendre(s => Kernel.Value(x, s, true) * forcing(s), a, x, 300);
        var above = SturmLiouvilleSolver.GaussLegendre(s => Kernel.Value(x, s, false) * forcing(s), x, b, 300);
        value = below + above;
        return true;
    }

    /// <summary>
    /// The exact solution of L[u] = f for a polynomial f as a polynomial in x, available when the left and right solutions are polynomials and
    /// the problem is not resonant. The integrals are carried out in rational arithmetic.
    /// </summary>
    internal bool TryApplyExactPolynomial(RPoly forcing, out RPoly solution)
    {
        solution = RPoly.Zero;
        if (Resonant || ExactWronskianConstant is not { } c) return false;
        if (LeftSolution.ExactValue is not { } e1 || RightSolution.ExactValue is not { } e2) return false;
        if (!GreensExact.TryPolynomial(e1, out var u1) || !GreensExact.TryPolynomial(e2, out var u2)) return false;
        var anti1 = u1.Mul(forcing).Antiderivative();
        var anti2 = u2.Mul(forcing).Antiderivative();
        var lower = anti1.Sub(RPoly.Const(anti1.Evaluate(Problem.Left)));
        var upper = RPoly.Const(anti2.Evaluate(Problem.Right)).Sub(anti2);
        var sum = u2.Mul(lower).Add(u1.Mul(upper));
        solution = sum.Scale(new Rational(Sigma, 1) / c);
        return true;
    }
}
