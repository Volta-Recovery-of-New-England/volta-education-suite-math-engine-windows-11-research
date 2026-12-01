using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Why a Sturm-Liouville request was refused. Singular and not-regular are different failures and are never merged.</summary>
internal enum SturmLiouvilleRefusal
{
    None,
    InvalidInterval,
    InfiniteInterval,
    InvalidBoundaryCondition,
    /// <summary>A coefficient has a pole, or p or w vanishes, at an endpoint: a singular problem, unsupported.</summary>
    SingularEndpoint,
    /// <summary>A coefficient has a pole inside the interval.</summary>
    PoleInInterval,
    /// <summary>p or w is zero somewhere inside the interval or negative on it.</summary>
    NotPositive,
    PeriodicLeadingCoefficientMismatch,
    LimitClassificationOutOfScope,
    InvalidIndex,
}

/// <summary>A separated boundary condition alpha1 * y + alpha2 * p * y' = 0 at one endpoint (the flux p*y' is used, not y').</summary>
internal sealed record SturmLiouvilleBoundary(Rational Alpha1, Rational Alpha2)
{
    internal bool IsValid => !(Alpha1 == Rational.Zero && Alpha2 == Rational.Zero);
    internal bool IsDirichlet => Alpha2 == Rational.Zero && Alpha1 != Rational.Zero;
    internal bool IsNeumann => Alpha1 == Rational.Zero && Alpha2 != Rational.Zero;
    internal static SturmLiouvilleBoundary Dirichlet => new(Rational.One, Rational.Zero);
    internal static SturmLiouvilleBoundary Neumann => new(Rational.Zero, Rational.One);
}

/// <summary>
/// The problem -(p y')' + q y = lambda w y on [a, b] with exact rational-function coefficients.
/// A null endpoint stands for an infinite end, which is representable only so that it can be refused.
/// </summary>
internal sealed record SturmLiouvilleProblem(
    RFunc P, RFunc Q, RFunc W, Rational? Left, Rational? Right,
    SturmLiouvilleBoundary LeftCondition, SturmLiouvilleBoundary RightCondition, bool Periodic)
{
    internal static SturmLiouvilleProblem Separated(RFunc p, RFunc q, RFunc w, Rational? a, Rational? b, SturmLiouvilleBoundary left, SturmLiouvilleBoundary right)
        => new(p, q, w, a, b, left, right, false);

    internal static SturmLiouvilleProblem PeriodicProblem(RFunc p, RFunc q, RFunc w, Rational? a, Rational? b)
        => new(p, q, w, a, b, SturmLiouvilleBoundary.Dirichlet, SturmLiouvilleBoundary.Dirichlet, true);

    internal double A => SturmLiouvilleNumerics.ToDouble(Left!.Value);
    internal double B => SturmLiouvilleNumerics.ToDouble(Right!.Value);
}

/// <summary>A verified-regular problem, or the reason it is not. Positivity and continuity are decided exactly, never sampled.</summary>
internal sealed record SturmLiouvilleRegularity(SturmLiouvilleRefusal Refusal, string Reason)
{
    internal bool IsRegular => Refusal == SturmLiouvilleRefusal.None;

    internal static SturmLiouvilleRegularity Verify(SturmLiouvilleProblem problem)
    {
        if (problem.Left is null || problem.Right is null)
            return new(SturmLiouvilleRefusal.InfiniteInterval, "An infinite interval is a singular problem and is unsupported.");
        var a = problem.Left.Value;
        var b = problem.Right.Value;
        if (a >= b) return new(SturmLiouvilleRefusal.InvalidInterval, "The interval must satisfy a < b.");
        if (!problem.Periodic && (!problem.LeftCondition.IsValid || !problem.RightCondition.IsValid))
            return new(SturmLiouvilleRefusal.InvalidBoundaryCondition, "A boundary condition must have a nonzero coefficient pair.");

        foreach (var (name, f, mustBePositive) in new[] { ("p", problem.P, true), ("w", problem.W, true), ("q", problem.Q, false) })
        {
            if (SturmLiouvilleRealRoots.CountInterior(f.Den, a, b) > 0)
                return new(SturmLiouvilleRefusal.PoleInInterval, $"{name} has a pole inside the interval, so the problem is not regular.");
            if (f.Den.Evaluate(a) == Rational.Zero || f.Den.Evaluate(b) == Rational.Zero)
                return new(SturmLiouvilleRefusal.SingularEndpoint, $"{name} has a pole at an endpoint: singular problem, unsupported.");
            if (!mustBePositive) continue;
            if (f.IsZero)
                return new(SturmLiouvilleRefusal.NotPositive, $"{name} is identically zero, so it is not positive on the interval.");
            if (SturmLiouvilleRealRoots.CountInterior(f.Num, a, b) > 0)
                return new(SturmLiouvilleRefusal.NotPositive, $"{name} vanishes inside the interval, so the problem is not regular.");
            if (f.Num.Evaluate(a) == Rational.Zero || f.Num.Evaluate(b) == Rational.Zero)
                return new(SturmLiouvilleRefusal.SingularEndpoint, $"{name} vanishes at an endpoint: singular problem, unsupported.");
            f.TryEvaluate(a, out var atA);
            if (atA < Rational.Zero)
                return new(SturmLiouvilleRefusal.NotPositive, $"{name} is negative on the interval, so the problem is not regular.");
        }

        if (problem.Periodic)
        {
            problem.P.TryEvaluate(a, out var pa);
            problem.P.TryEvaluate(b, out var pb);
            if (pa != pb) return new(SturmLiouvilleRefusal.PeriodicLeadingCoefficientMismatch, "Periodic conditions require p(a) = p(b).");
        }
        return new(SturmLiouvilleRefusal.None, "Regular: p > 0 and w > 0 on [a, b] with p, q, w free of poles, verified exactly.");
    }
}
