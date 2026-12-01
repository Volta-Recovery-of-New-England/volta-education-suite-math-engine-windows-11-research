using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// All branches of the Lambert W function, the solutions of w e^w = z (Corless, Gonnet, Hare, Jeffrey and Knuth, 1996).
/// W₀ is the principal branch with its cut on (−∞, −1/e]; every other branch W_k has its cut on (−∞, 0]. The branches meet at the
/// branch point z = −1/e, where W = −1, and W₋₁ is real on [−1/e, 0).
/// A point on a cut needs a side (above is the limit from Im z → 0+, below from Im z → 0−), except that W₋₁ on [−1/e, 0) is the real
/// value. The identities W₀(x + i0) = W₁(x − i0) and W₀(x − i0) = W₋₁(x + i0) hold for x &lt; −1/e, and W_(−k)(z) = conj W_k(conj z).
/// Evaluation: near the branch point the series in p = √(2(ez + 1)) (the coefficients come from the recurrence of CGHJK eq. 4.23),
/// elsewhere Halley iteration on w e^w − z, or on w + ln w − ln z when |w| is large, from a starting value for the requested branch.
/// A result is accepted only when it lies in the region of the plane that belongs to the requested branch.
/// A branch with |k| above <see cref="FarBranch"/> is found from W_k(z) + ln W_k(z) = ln z + 2πik (which holds with the principal logarithm for
/// |k| ≥ 2): writing W = iτ + v with τ = arg z + 2πk leaves v + ln(iτ + v) = ln|z|, solved by Halley iteration from the asymptotic start
/// L₁ − L₂ + L₂/L₁ + L₂(L₂ − 2)/(2L₁²) (CGHJK eq. 4.19–4.20). Only τ is large, so the real part of W keeps full relative accuracy at any k in a long.
/// </summary>
public static class LambertWFunction
{
    private const double EHigh = 2.718281828459045;

    private const double ELow = 1.4456468917292502e-16;

    private const long FarBranch = 1000;

    private const int SeriesTerms = 42;

    private static readonly double[] BranchPointCoefficients = BuildBranchPointCoefficients();

    private const string Convention = "Convention: W_k(z) solves w e^w = z; branch k as in Corless, Gonnet, Hare, Jeffrey and Knuth; W_0 has its cut on (-infinity, -1/e], every other branch on (-infinity, 0]; W_-1 is real on [-1/e, 0); on a cut the value is the limit from the stated side.";

    /// <summary>W_k(z). A point on a cut needs <paramref name="side"/>; W₋₁ on [−1/e, 0) is the real value without one.</summary>
    public static NamedValue W(Complex z, long k = 0, CutSide side = CutSide.None)
    {
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero)
        {
            if (k == 0) return NamedValue.Ok(0, ApproximationStatus.Exact, Convention, "W_0(0) = 0.");
            return NamedValue.Refuse("pole", $"W_{k}(0) is -infinity.");
        }
        if (k > FarBranch || k < -FarBranch) return FarBranchValue(z, k, side);
        return NearBranch(z, (int)k, side);
    }

    private static NamedValue NearBranch(Complex z, int k, CutSide side)
    {
        // The work is done for k >= 0; a negative index conjugates the argument and flips the side.
        if (k < 0)
        {
            var realMinusOneCase = k == -1 && z.Imaginary == 0 && z.Real < 0 && EzPlusOneReal(z.Real) >= 0 && side == CutSide.None;
            var effective = realMinusOneCase ? CutSide.Above : side;
            var mirrored = Core(new Complex(z.Real, 0.0 - z.Imaginary), -k, Flip(effective), k);
            return Conjugate(mirrored, k, z, effective);
        }
        var result = Core(z, k, side, k);
        return result.IsRefusal ? result : result.With(WithSideNote(z, k, side));
    }

    private static string WithSideNote(Complex z, long k, CutSide side) =>
        z.Imaginary == 0 && side != CutSide.None ? $"Side: limit from {(side == CutSide.Above ? "above (Im z -> 0+)" : "below (Im z -> 0-)")}." : $"Branch: k = {k}.";

    private static NamedValue Conjugate(NamedValue value, int k, Complex z, CutSide side)
    {
        if (value.IsRefusal) return RewriteRefusal(value, k, z);
        var mirrored = value with { Value = new Complex(value.Value.Real, 0.0 - value.Value.Imaginary) };
        return mirrored.With(WithSideNote(z, k, side));
    }

    private static NamedValue RewriteRefusal(NamedValue value, int k, Complex z) =>
        value.Refusal!.StartsWith("ambiguous", StringComparison.Ordinal)
            ? NamedValue.Refuse("ambiguous:branch-cut-side", $"W_{k}({z.Real:R}) lies on a branch cut; give the side, above (+0i) or below (-0i).")
            : value;

    private static CutSide Flip(CutSide side) => side switch { CutSide.Above => CutSide.Below, CutSide.Below => CutSide.Above, _ => CutSide.None };

    /// <summary>The real part of e z + 1 for real z, accurate near −1/e.</summary>
    private static double EzPlusOneReal(double x) => Math.FusedMultiplyAdd(EHigh, x, 1) + ELow * x;

    private static Complex EzPlusOne(Complex z) => new(EzPlusOneReal(z.Real), EHigh * z.Imaginary + ELow * z.Imaginary);

    private static NamedValue Core(Complex z, int k, CutSide side, int reportedBranch)
    {
        var t = EzPlusOne(z);
        var onCut = z.Imaginary == 0 && (k == 0 ? t.Real < 0 : z.Real < 0);
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"W_{reportedBranch}({z.Real:R}) lies on a branch cut; give the side, above (+0i) or below (-0i).");
        var sign = z.Imaginary != 0 ? Math.Sign(z.Imaginary) : onCut ? (side == CutSide.Above ? 1 : -1) : 0;

        // W_1 just below the real segment [-1/e, 0) is the real branch W_-1.
        if (k == 1 && z.Imaginary == 0 && z.Real < 0 && t.Real >= 0 && side == CutSide.Below)
            return RealMinusOne(z.Real, t.Real);

        var useBranchPoint = k == 0 || (k == 1 && sign < 0);
        if (useBranchPoint && Complex.Abs(t) < 0.125)
        {
            var p = SidedSqrt(2 * t, sign);
            var w = BranchPointSeries(k == 0 ? p : -p);
            return Finish(w, "series in p = sqrt(2(ez + 1)) about the branch point");
        }

        foreach (var (guess, label) in Guesses(z, k, sign, onCut, t))
        {
            if (!TryPolish(guess, z, sign, onCut, k, out var w)) continue;
            if (!InRegion(w, k, sign, onCut)) continue;
            return Finish(w, label);
        }
        return NamedValue.Refuse("resource-limited", "The iteration did not settle in the region of the requested branch.");
    }

    /// <summary>W_k(z) for |k| above <see cref="FarBranch"/>, with W = iτ + v, τ = arg z + 2πk and v + ln(iτ + v) = ln|z|.</summary>
    private static NamedValue FarBranchValue(Complex z, long k, CutSide side)
    {
        var onCut = z.Imaginary == 0 && z.Real < 0;
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"W_{k}({z.Real:R}) lies on a branch cut; give the side, above (+0i) or below (-0i).");
        var lnAbs = onCut ? Math.Log(-z.Real) : LogModulus(z);
        var theta = onCut ? (side == CutSide.Above ? Math.PI : -Math.PI) : Math.Atan2(z.Imaginary, z.Real);
        var tau = TwoPiTimes(k) + theta;
        var l1 = new Complex(lnAbs, tau);
        var l2 = Complex.Log(l1);
        var v = new Complex(lnAbs, 0) - l2 + l2 / l1 + l2 * (l2 - 2) / (2 * l1 * l1);
        for (var i = 0; i < 40; i++)
        {
            var w = new Complex(v.Real, tau + v.Imaginary);
            var f = v + Complex.Log(w) - lnAbs;
            var d1 = 1 + 1 / w;
            var d2 = -1 / (w * w);
            var step = f / (d1 - f * d2 / (2 * d1));
            v -= step;
            if (Complex.Abs(step) <= 1e-17 * Complex.Abs(v)) break;
        }
        var result = Finish(new Complex(v.Real, tau + v.Imaginary), "Halley iteration on W + ln W = ln z + 2 pi i k from the asymptotic expansion in L1 = ln z + 2 pi i k and L2 = ln L1");
        return result.IsRefusal ? result : result.With(WithSideNote(z, k, side));
    }

    /// <summary>2πk rounded once: k = q 2³² + r with both parts exact in a double, each product kept with its exact error, and the sum by TwoSum.</summary>
    private static double TwoPiTimes(long k)
    {
        var q = (double)(k >> 32) * 4294967296.0;
        var r = (double)(k & 0xFFFFFFFFL);
        var p1 = TwoPiHigh * q;
        var e1 = Math.FusedMultiplyAdd(TwoPiHigh, q, -p1);
        var p2 = TwoPiHigh * r;
        var e2 = Math.FusedMultiplyAdd(TwoPiHigh, r, -p2);
        var sum = p1 + p2;
        var b = sum - p1;
        var error = (p1 - (sum - b)) + (p2 - b);
        return sum + (error + e1 + e2 + TwoPiLow * (q + r));
    }

    private const double TwoPiHigh = 6.283185307179586;

    private const double TwoPiLow = 2.4492935982947064e-16;

    private static NamedValue Finish(Complex w, string method)
    {
        if (!double.IsFinite(w.Real) || !double.IsFinite(w.Imaginary)) return NamedValue.Refuse("resource-limited", "The result is outside the double range.");
        return NamedValue.Ok(w, ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: " + method + ".");
    }

    private static Complex SidedSqrt(Complex value, int sign)
    {
        if (value.Imaginary == 0 && value.Real < 0) return new Complex(0, (sign < 0 ? -1 : 1) * Math.Sqrt(-value.Real));
        return Complex.Sqrt(value);
    }

    private static Complex BranchPointSeries(Complex p)
    {
        var sum = Complex.Zero;
        for (var i = BranchPointCoefficients.Length - 1; i >= 0; i--) sum = sum * p + BranchPointCoefficients[i];
        return sum;
    }

    private static double[] BuildBranchPointCoefficients()
    {
        var mu = new double[SeriesTerms];
        var alpha = new double[SeriesTerms];
        mu[0] = -1;
        mu[1] = 1;
        alpha[0] = 2;
        alpha[1] = -1;
        for (var k = 2; k < SeriesTerms; k++)
        {
            var a = 0.0;
            for (var j = 2; j <= k - 1; j++) a += mu[j] * mu[k + 1 - j];
            alpha[k] = a;
            mu[k] = (k - 1.0) / (k + 1.0) * (mu[k - 2] / 2 + alpha[k - 2] / 4) - alpha[k] / 2 - mu[k - 1] / (k + 1.0);
        }
        return mu;
    }

    private static NamedValue RealMinusOne(double x, double t)
    {
        double w;
        if (x < -0.25) w = -1 - Math.Sqrt(2 * t);
        else
        {
            var l1 = Math.Log(-x);
            w = l1 - Math.Log(-l1);
        }
        for (var i = 0; i < 100; i++)
        {
            var e = Math.Exp(w);
            var f = w * e - x;
            var step = f / (e * (w + 1) - (w + 2) * f / (2 * w + 2));
            w -= step;
            if (Math.Abs(step) <= 2e-16 * Math.Abs(w)) break;
        }
        if (t < 0.0156) // |p| < 0.125: the series is sharper than the iteration near -1
            w = BranchPointSeries(-Math.Sqrt(2 * t)).Real;
        return Finish(new Complex(w, 0), "real iteration for the lower real branch");
    }

    private static IEnumerable<(Complex Guess, string Label)> Guesses(Complex z, int k, int sign, bool onCut, Complex t)
    {
        var ln = SidedLog(z, sign, onCut) + new Complex(0, 2 * Math.PI * k);
        if (k == 0)
        {
            if (Complex.Abs(z) < 0.1)
                yield return (z * (1 + z * (-1 + z * (1.5 + z * (-8.0 / 3 + z * 125.0 / 24)))), "Halley iteration from the Maclaurin series");
            var l1 = Log(1 + z);
            yield return (l1 * (1 - Complex.Log(1 + l1) / (2 + l1)), "Halley iteration from a logarithmic start");
            if (Complex.Abs(ln) > 1e-3) yield return (ln - Complex.Log(ln), "Halley iteration from ln z - ln ln z");
            if (Complex.Abs(t) < 0.6) yield return (BranchPointSeries(SidedSqrt(2 * t, sign)), "Halley iteration from the branch point series");
        }
        else
        {
            var lnln = Complex.Log(ln);
            yield return (ln - lnln, "Halley iteration from ln_k z - ln ln_k z");
            yield return (ln - lnln - new Complex(0, 2 * Math.PI), "Halley iteration from a shifted start");
            yield return (ln - lnln + new Complex(0, 2 * Math.PI), "Halley iteration from a shifted start");
            if (k == 1 && sign < 0 && Complex.Abs(t) < 0.6) yield return (BranchPointSeries(-SidedSqrt(2 * t, sign)), "Halley iteration from the branch point series");
        }
    }

    private static Complex SidedLog(Complex z, int sign, bool onCut) =>
        onCut ? new Complex(Math.Log(-z.Real), sign < 0 ? -Math.PI : Math.PI) : Log(z);

    // |z| overflows when both parts are near the largest double; these form ln|z| without it.
    private static double LogModulus(Complex z) => ComplexLog.LogModulus(z);

    private static Complex Log(Complex z) => ComplexLog.Log(z);

    private static bool TryPolish(Complex guess, Complex z, int sign, bool onCut, int k, out Complex w)
    {
        w = guess;
        if (!double.IsFinite(w.Real) || !double.IsFinite(w.Imaginary)) return false;
        var lnAbs = onCut ? Math.Log(-z.Real) : LogModulus(z);
        var theta = onCut ? (sign < 0 ? -Math.PI : Math.PI) : z.Phase;
        var previous = double.PositiveInfinity;
        for (var i = 0; i < 80; i++)
        {
            Complex step;
            if (Complex.Abs(w) > 3)
            {
                var argument = ArgumentOf(w);
                var m = Math.Round((w.Imaginary + argument - theta) / (2 * Math.PI));
                var target = new Complex(lnAbs, theta + 2 * Math.PI * m);
                var f = w + new Complex(Math.Log(Complex.Abs(w)), argument) - target;
                var d1 = 1 + 1 / w;
                var d2 = -1 / (w * w);
                step = f / (d1 - f * d2 / (2 * d1));
            }
            else
            {
                var e = Complex.Exp(w);
                var f = w * e - z;
                var den = e * (w + 1) - (w + 2) * f / (2 * w + 2);
                if (den == Complex.Zero) return false;
                step = f / den;
            }
            w -= step;
            if (!double.IsFinite(w.Real) || !double.IsFinite(w.Imaginary)) return false;
            var size = Complex.Abs(step);
            var limit = Complex.Abs(w);
            // Done when the step is at rounding level, or when it has stopped shrinking once it is already tiny.
            if (size <= 2e-16 * limit || (size < 1e-9 * limit && size >= previous)) return true;
            previous = size;
        }
        return false;
    }

    private static double ArgumentOf(Complex w) => Math.Atan2(w.Imaginary, w.Real);

    /// <summary>Whether w lies in the part of the plane that W_k maps onto, with a slack for points on a boundary curve.</summary>
    private static bool InRegion(Complex w, int k, int sign, bool onCut)
    {
        const double slack = 1e-9;
        var xi = w.Real;
        var eta = w.Imaginary;
        var pi = Math.PI;
        if (onCut)
        {
            if (k == 0) return sign > 0 ? eta >= -slack && eta <= pi + slack && Math.Abs(eta) > 0 : eta <= slack && eta >= -pi - slack && Math.Abs(eta) > 0;
            return sign > 0
                ? eta >= 2 * k * pi - slack && eta <= (2 * k + 1) * pi + slack
                : eta >= (2 * k - 2) * pi - slack && eta <= (2 * k - 1) * pi + slack && !(k == 1 && Math.Abs(eta) < 1e-300);
        }
        // q = Im(w e^w) / e^xi; the boundary curves of the regions are q = 0.
        var q = xi * Math.Sin(eta) + eta * Math.Cos(eta);
        var scale = 1 + Math.Abs(xi) + Math.Abs(eta);
        var sine = Math.Sin(eta);
        var rightOfCurve = Math.Abs(eta) < 1e-300 ? xi >= -1 - slack : q * Math.Sign(sine) >= -slack * scale;
        var leftOfCurve = Math.Abs(eta) < 1e-300 ? xi <= -1 + slack : q * Math.Sign(sine) <= slack * scale;
        if (k == 0) return Math.Abs(eta) < pi + slack && rightOfCurve;
        var lo = (2 * k - 2) * pi;
        if (eta <= lo - slack || eta > (2 * k + 1) * pi + slack) return false;
        if (eta < (2 * k - 1) * pi - slack) return leftOfCurve;
        if (eta <= 2 * k * pi + slack) return true;
        return rightOfCurve;
    }
}
