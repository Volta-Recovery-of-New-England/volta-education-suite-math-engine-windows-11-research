using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// A solution trajectory recorded at every accepted step of the adaptive integrator and evaluated between steps by cubic Hermite interpolation
/// of every component, using the exact derivative of the system at the step ends.
/// </summary>
internal sealed class GreensTrajectory
{
    private readonly double[] _x;
    private readonly double[][] _y;
    private readonly double[][] _dy;

    private GreensTrajectory(double[] x, double[][] y, double[][] dy, double error, bool converged)
    {
        _x = x; _y = y; _dy = dy; ErrorEstimate = error; Converged = converged;
    }

    internal double ErrorEstimate { get; }
    internal bool Converged { get; }
    internal int Steps => _x.Length - 1;
    /// <summary>The state at the larger end of the recorded interval.</summary>
    internal double[] End => _y[^1];

    internal static GreensTrajectory Integrate(Func<double, double[], double[]> f, double x0, double[] y0, double x1, double relativeTolerance = 1e-12, double absoluteTolerance = 1e-14)
    {
        var xs = new List<double> { x0 };
        var ys = new List<double[]> { (double[])y0.Clone() };
        var run = SturmLiouvilleIntegrator.Integrate(f, x0, y0, x1, relativeTolerance, absoluteTolerance, (x, y) => { xs.Add(x); ys.Add((double[])y.Clone()); });
        var dys = new List<double[]>();
        for (var i = 0; i < xs.Count; i++) dys.Add(f(xs[i], ys[i]));
        if (x1 < x0) { xs.Reverse(); ys.Reverse(); dys.Reverse(); }
        return new([.. xs], [.. ys], [.. dys], run.ErrorEstimate, run.Converged);
    }

    internal double Evaluate(int component, double x)
    {
        var last = _x.Length - 1;
        if (last == 0 || x <= _x[0]) return _y[0][component];
        if (x >= _x[last]) return _y[last][component];
        var lo = 0;
        var hi = last;
        while (hi - lo > 1)
        {
            var mid = (lo + hi) / 2;
            if (_x[mid] <= x) lo = mid; else hi = mid;
        }
        var h = _x[hi] - _x[lo];
        var t = (x - _x[lo]) / h;
        var t2 = t * t;
        var t3 = t2 * t;
        return (2 * t3 - 3 * t2 + 1) * _y[lo][component] + (t3 - 2 * t2 + t) * h * _dy[lo][component]
             + (-2 * t3 + 3 * t2) * _y[hi][component] + (t3 - t2) * h * _dy[hi][component];
    }
}

/// <summary>G = sigma u1(min) u2(max) / C, with u1 satisfying the left condition, u2 the right one and C = p (u1 u2' - u1' u2).</summary>
internal sealed class GreensRegularKernel(GreensSolution u1, GreensSolution u2, double c, Rational? exactC, int sigma) : GreensKernel
{
    internal override double Value(double x, double s, bool right)
        => right ? sigma * u1.Value(s) * u2.Value(x) / c : sigma * u1.Value(x) * u2.Value(s) / c;

    internal override double Flux(double x, double s, bool right)
        => right ? sigma * u1.Value(s) * u2.Flux(x) / c : sigma * u1.Flux(x) * u2.Value(s) / c;

    internal override double OffDiagonal(double x, double s) => 0;

    internal override GreensExactBranches? ExactBranches(Rational s)
    {
        if (exactC is not { } cc || u1.ExactValue is not { } e1 || u2.ExactValue is not { } e2) return null;
        if (!e1.TryEvaluate(s, out var u1s) || !e2.TryEvaluate(s, out var u2s)) return null;
        var scale = new Rational(sigma, 1) / cc;
        var left = RFunc.FromRational(scale * u2s) * e1;
        var right = RFunc.FromRational(scale * u1s) * e2;
        return new(left, right, RFunc.Zero);
    }
}

/// <summary>The exact ingredients of a modified Green's function whose null and independent solutions are polynomials.</summary>
internal sealed record GreensPolynomialData(RPoly Phi, RPoly V, RPoly I1, RPoly I2, RPoly Capital, RPoly Offset, Rational C, Rational N, Rational J, Rational Left, Rational Right);

/// <summary>
/// The modified Green's function of a resonant problem. With null solution phi (norm N), an independent solution v and c = p (phi v' - phi' v),
/// G = sigma H and H(x, s) = [x > s] K(x, s) - phi(s) Phi(x) / N + A(s) phi(x), where K is the initial-value kernel, Phi solves the
/// equation with right-hand side phi and zero initial data, and A(s) is fixed by the orthogonality of G(., s) to phi.
/// </summary>
internal sealed class GreensModifiedKernel : GreensKernel
{
    private readonly GreensSolution _phi;
    private readonly GreensSolution _v;
    private readonly double _c;
    private readonly int _sigma;
    private readonly Func<double, double> _i1;
    private readonly Func<double, double> _i2;
    private readonly double _n;
    private readonly double _j;
    private readonly double _i2End;
    private readonly GreensPolynomialData? _exact;

    internal GreensModifiedKernel(GreensSolution phi, GreensSolution v, double c, int sigma, Func<double, double> i1, Func<double, double> i2, double n, double j, double i2End, GreensPolynomialData? exact)
    {
        _phi = phi; _v = v; _c = c; _sigma = sigma; _i1 = i1; _i2 = i2; _n = n; _j = j; _i2End = i2End; _exact = exact;
    }

    internal double Norm => _n;

    private double CapitalValue(double x) => (_v.Value(x) * _i1(x) - _phi.Value(x) * _i2(x)) / _c;
    private double CapitalFlux(double x) => (_v.Flux(x) * _i1(x) - _phi.Flux(x) * _i2(x)) / _c;

    private double Offset(double s)
    {
        var inner = (_phi.Value(s) * (_i2End - _i2(s)) - _v.Value(s) * (_n - _i1(s))) / _c - _phi.Value(s) * _j / _n;
        return -inner / _n;
    }

    internal override double Value(double x, double s, bool right)
    {
        var h = -_phi.Value(s) / _n * CapitalValue(x) + Offset(s) * _phi.Value(x);
        if (right) h += (_phi.Value(s) * _v.Value(x) - _v.Value(s) * _phi.Value(x)) / _c;
        return _sigma * h;
    }

    internal override double Flux(double x, double s, bool right)
    {
        var h = -_phi.Value(s) / _n * CapitalFlux(x) + Offset(s) * _phi.Flux(x);
        if (right) h += (_phi.Value(s) * _v.Flux(x) - _v.Value(s) * _phi.Flux(x)) / _c;
        return _sigma * h;
    }

    internal override double OffDiagonal(double x, double s) => -_phi.Value(x) * _phi.Value(s) / _n;

    private (RPoly Left, RPoly Right)? PolynomialBranches(Rational s)
    {
        if (_exact is not { } e) return null;
        var phiS = e.Phi.Evaluate(s);
        var vS = e.V.Evaluate(s);
        var offset = e.Offset.Evaluate(s);
        var sigma = new Rational(_sigma, 1);
        var left = e.Capital.Scale(-sigma * phiS / e.N).Add(e.Phi.Scale(sigma * offset));
        var right = left.Add(e.V.Scale(sigma * phiS / e.C)).Sub(e.Phi.Scale(sigma * vS / e.C));
        return (left, right);
    }

    internal override GreensExactBranches? ExactBranches(Rational s)
    {
        if (PolynomialBranches(s) is not { } branches || _exact is not { } e) return null;
        var expected = RFunc.FromPoly(e.Phi.Scale(-e.Phi.Evaluate(s) / e.N));
        return new(RFunc.FromPoly(branches.Left), RFunc.FromPoly(branches.Right), expected);
    }

    internal override bool? ExactOrthogonality(Rational s)
    {
        if (PolynomialBranches(s) is not { } branches || _exact is not { } e) return null;
        var lower = branches.Left.Mul(e.Phi).Antiderivative();
        var upper = branches.Right.Mul(e.Phi).Antiderivative();
        var total = lower.Evaluate(s) - lower.Evaluate(e.Left) + upper.Evaluate(e.Right) - upper.Evaluate(s);
        return total == Rational.Zero;
    }

    /// <summary>The exact ingredients for polynomial null and independent solutions, with every integral computed in rational arithmetic.</summary>
    internal static GreensPolynomialData BuildPolynomialData(RPoly phi, RPoly v, Rational c, Rational a, Rational b)
    {
        var anti1 = phi.Mul(phi).Antiderivative();
        var i1 = anti1.Sub(RPoly.Const(anti1.Evaluate(a)));
        var anti2 = v.Mul(phi).Antiderivative();
        var i2 = anti2.Sub(RPoly.Const(anti2.Evaluate(a)));
        var n = i1.Evaluate(b);
        var capital = v.Mul(i1).Sub(phi.Mul(i2)).Scale(Rational.One / c);
        var antiJ = capital.Mul(phi).Antiderivative();
        var j = antiJ.Evaluate(b) - antiJ.Evaluate(a);
        var i2End = i2.Evaluate(b);
        var inner = phi.Mul(RPoly.Const(i2End).Sub(i2)).Sub(v.Mul(RPoly.Const(n).Sub(i1))).Scale(Rational.One / c).Sub(phi.Scale(j / n));
        var offset = inner.Scale(-Rational.One / n);
        return new(phi, v, i1, i2, capital, offset, c, n, j, a, b);
    }

    /// <summary>The ingredients for solutions known only numerically: the cumulative integrals are carried by the adaptive integrator.</summary>
    internal static GreensModifiedKernel FromSolutions(GreensSolution phi, GreensSolution v, double c, int sigma, double a, double b, out double error, out bool converged)
    {
        var trajectory = GreensTrajectory.Integrate((x, y) =>
        {
            var p = phi.Value(x);
            var q = v.Value(x);
            return [p * p, q * p, (q * p * y[0] - p * p * y[1]) / c];
        }, a, [0, 0, 0], b);
        error = trajectory.ErrorEstimate;
        converged = trajectory.Converged;
        var end = trajectory.End;
        return new(phi, v, c, sigma, x => trajectory.Evaluate(0, x), x => trajectory.Evaluate(1, x), end[0], end[2], end[1], null);
    }

    internal static GreensModifiedKernel FromPolynomials(GreensSolution phi, GreensSolution v, GreensPolynomialData data, int sigma)
    {
        var i1 = SturmLiouvilleNumerics.Evaluator(data.I1);
        var i2 = SturmLiouvilleNumerics.Evaluator(data.I2);
        return new(phi, v, SturmLiouvilleNumerics.ToDouble(data.C), sigma, i1, i2, SturmLiouvilleNumerics.ToDouble(data.N), SturmLiouvilleNumerics.ToDouble(data.J), i2(SturmLiouvilleNumerics.ToDouble(data.Right)), data);
    }
}
