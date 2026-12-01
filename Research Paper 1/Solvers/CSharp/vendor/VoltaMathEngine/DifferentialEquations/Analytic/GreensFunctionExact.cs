using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>A fundamental system of the homogeneous equation: two independent solutions, and whether they are exact rational functions.</summary>
internal sealed record GreensSystem(GreensSolution First, GreensSolution Second, string Kind, bool IsExact);

/// <summary>Exact and closed-form fundamental systems of (p u')' + sigma q u = 0, and exact boundary-functional evaluation.</summary>
internal static class GreensExact
{
    private const int MaxMonomialExponent = 8;

    internal static bool TryPolynomial(RFunc f, out RPoly polynomial)
    {
        polynomial = RPoly.Zero;
        if (f.Den.IsZero || !f.Den.IsConstant) return false;
        polynomial = f.Num.Scale(Rational.One / f.Den[0]);
        return true;
    }

    internal static GreensSolution FromExact(RFunc value, RFunc p)
    {
        var flux = p * value.Derivative();
        return new(SturmLiouvilleNumerics.Evaluator(value), SturmLiouvilleNumerics.Evaluator(flux), value, flux);
    }

    /// <summary>alpha1 u(at) + alpha2 p u'(at) for an exact solution, in rational arithmetic.</summary>
    internal static bool TryBoundaryValue(GreensSolution solution, SturmLiouvilleBoundary condition, Rational at, out Rational value)
    {
        value = Rational.Zero;
        if (solution.ExactValue is not { } v || solution.ExactFlux is not { } f) return false;
        if (!v.TryEvaluate(at, out var u) || !f.TryEvaluate(at, out var flux)) return false;
        value = condition.Alpha1 * u + condition.Alpha2 * flux;
        return true;
    }

    internal static double BoundaryValue(GreensSolution solution, SturmLiouvilleBoundary condition, double at)
        => SturmLiouvilleNumerics.ToDouble(condition.Alpha1) * solution.Value(at) + SturmLiouvilleNumerics.ToDouble(condition.Alpha2) * solution.Flux(at);

    /// <summary>c1 first + c2 second for exact solutions.</summary>
    internal static GreensSolution CombineExact(GreensSolution first, GreensSolution second, Rational c1, Rational c2, RFunc p)
        => FromExact(RFunc.FromRational(c1) * first.ExactValue!.Value + RFunc.FromRational(c2) * second.ExactValue!.Value, p);

    internal static GreensSolution CombineNumeric(GreensSolution first, GreensSolution second, double c1, double c2)
        => new(x => c1 * first.Value(x) + c2 * second.Value(x), x => c1 * first.Flux(x) + c2 * second.Flux(x), null, null);

    /// <summary>The homogeneous equation as a rational-function identity: (p u')' + sigma q u, which is zero exactly when u solves it.</summary>
    internal static bool SolvesExactly(RFunc p, RFunc q, int sigma, RFunc u)
    {
        var flux = p * u.Derivative();
        var residual = flux.Derivative() + RFunc.FromRational(new Rational(sigma, 1)) * q * u;
        return residual.IsZero;
    }

    /// <summary>
    /// A fundamental system by structure: two independent monomials x^e that solve the equation as an exact rational-function identity
    /// (covering polynomial and Euler-type operators, among them the Bessel operator with integer order), otherwise the closed forms of the
    /// constant-coefficient equation, otherwise nothing.
    /// </summary>
    internal static GreensSystem? DetectSystem(GreensProblem problem, int sigma)
    {
        var p = problem.P;
        var q = problem.Q;
        var zeroOutside = problem.Left > Rational.Zero || problem.Right < Rational.Zero;
        var found = new List<GreensSolution>();
        for (var e = 0; e <= MaxMonomialExponent && found.Count < 2; e++)
            TryMonomial(e);
        for (var e = 1; e <= MaxMonomialExponent && found.Count < 2 && zeroOutside; e++)
            TryMonomial(-e);
        if (found.Count == 2) return new(found[0], found[1], "RationalFunctions", true);

        if (SturmLiouvilleNumerics.TryConstant(p, out var p0) && SturmLiouvilleNumerics.TryConstant(q, out var q0) && q0 != Rational.Zero)
        {
            var mu = SturmLiouvilleNumerics.ToDouble(new Rational(sigma, 1) * q0 / p0);
            var pd = SturmLiouvilleNumerics.ToDouble(p0);
            var a = problem.A;
            if (mu > 0)
            {
                var w = Math.Sqrt(mu);
                return new(
                    new(x => Math.Cos(w * (x - a)), x => -pd * w * Math.Sin(w * (x - a)), null, null),
                    new(x => Math.Sin(w * (x - a)), x => pd * w * Math.Cos(w * (x - a)), null, null),
                    "Trigonometric", false);
            }
            var k = Math.Sqrt(-mu);
            return new(
                new(x => Math.Cosh(k * (x - a)), x => pd * k * Math.Sinh(k * (x - a)), null, null),
                new(x => Math.Sinh(k * (x - a)), x => pd * k * Math.Cosh(k * (x - a)), null, null),
                "Hyperbolic", false);
        }
        return null;

        void TryMonomial(int e)
        {
            var u = e >= 0 ? RFunc.FromPoly(RPoly.X.Pow(e)) : new RFunc(RPoly.One, RPoly.X.Pow(-e));
            if (SolvesExactly(p, q, sigma, u)) found.Add(FromExact(u, p));
        }
    }
}
