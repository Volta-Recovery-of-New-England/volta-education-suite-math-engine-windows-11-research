using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>The value of a pairing with the weakest label of the pieces that made it and the largest error estimate reported by a quadrature piece.</summary>
internal sealed record PairingResult(Complex Value, ApproximationStatus Status, double ErrorEstimate);

/// <summary>
/// The pairing ⟨T, φ⟩ of a distribution of the class with a Gaussian-type test function. Point masses and their derivatives are evaluated directly
/// (⟨δ^(m)_a, φ⟩ = (−1)^m φ^(m)(a)); a regular distribution is an integral; sign and H are half-line integrals; a finite part is
/// ⟨Pf(1/x^k), φ⟩ = ⟨PV(1/x), φ^(k−1)⟩ / (k−1)!, and ⟨PV(1/(x−a)), ψ⟩ = ∫₀^∞ (ψ(a+u) − ψ(a−u))/u du, a smooth integrand. Everything is floating point.
/// </summary>
internal static class DistributionPairing
{
    internal static PairingResult Pair(Distribution distribution, SchwartzFunction test)
    {
        var (lo, hi) = Window(distribution, test);
        var total = Complex.Zero;
        var status = ApproximationStatus.Numerical;
        var error = 0.0;
        foreach (var t in distribution.Terms)
        {
            var coefficient = Math.Pow(Math.PI, t.PiPower) * Complex.Exp(ComplexPolynomial.ToComplex(t.Phase));
            var k = t.Kernel;
            var center = ComplexPolynomial.ToDouble(k.Center);
            if (k.Kind == KernelKind.Delta)
            {
                var derivative = test.Derivative(k.Order).Evaluate(center);
                var sign = k.Order % 2 == 0 ? 1.0 : -1.0;
                total += coefficient * ComplexPolynomial.ToComplex(t.Poly[0]) * sign * derivative;
                continue;
            }
            var g = Multiply(test, t.Poly, t.Exp);
            Complex Integral(Func<double, Complex> f, double a, double b, bool smoothAtEnds = false)
            {
                if (a >= b) return Complex.Zero;
                // The finite-part integrand is a difference quotient that cancels near 0, so it is integrated by a rule that never samples the end point.
                var re = smoothAtEnds ? QuadratureRules.Adaptive(x => f(x).Real, a, b, null, 1e-11, 1e-14, 4000) : QuadratureRules.TanhSinh(x => f(x).Real, a, b, 1e-12, 12);
                var im = smoothAtEnds ? QuadratureRules.Adaptive(x => f(x).Imaginary, a, b, null, 1e-11, 1e-14, 4000) : QuadratureRules.TanhSinh(x => f(x).Imaginary, a, b, 1e-12, 12);
                status = ApproximationStatuses.Weakest(status, re.Status, im.Status);
                error = Math.Max(error, Math.Max(re.ErrorEstimate, im.ErrorEstimate));
                return new Complex(re.Value, im.Value);
            }
            var value = Complex.Zero;
            switch (k.Kind)
            {
                case KernelKind.One:
                    value = Integral(g.Evaluate, lo, hi);
                    break;
                case KernelKind.Heaviside:
                    value = Integral(g.Evaluate, Math.Max(center, lo), hi);
                    break;
                case KernelKind.Sign:
                    value = Integral(g.Evaluate, Math.Max(center, lo), hi) - Integral(g.Evaluate, lo, Math.Min(center, hi));
                    break;
                case KernelKind.Abs or KernelKind.AbsSign:
                {
                    var lambda = ComplexPolynomial.ToDouble(k.Exponent);
                    var signed = k.Kind == KernelKind.AbsSign;
                    value = Integral(x => g.Evaluate(x) * Math.Pow(x - center, lambda), Math.Max(center, lo), hi)
                        + Integral(x => g.Evaluate(x) * Math.Pow(center - x, lambda), lo, Math.Min(center, hi)) * (signed ? -1 : 1);
                    break;
                }
                case KernelKind.FinitePart:
                {
                    var psi = g.Derivative(k.Order - 1);
                    var reach = Math.Max(Math.Abs(hi - center), Math.Abs(lo - center));
                    var principal = Integral(u => (psi.Evaluate(center + u) - psi.Evaluate(center - u)) / u, 0, reach, true);
                    var factorial = 1.0;
                    for (var i = 2; i < k.Order; i++) factorial *= i;
                    value = principal / factorial;
                    break;
                }
            }
            total += coefficient * value;
        }
        return new(total, status, error);
    }

    private static SchwartzFunction Multiply(SchwartzFunction f, ComplexPolynomial polynomial, ComplexRational exponent)
        => new(f.Terms.Select(g => g with { P = g.P.Mul(polynomial), Lin = g.Lin + exponent }));

    /// <summary>An interval outside which every Gaussian factor of the test function is below e^-80 relative to its peak, widened to contain every kernel center.</summary>
    private static (double Lo, double Hi) Window(Distribution distribution, SchwartzFunction test)
    {
        double lo = -1, hi = 1;
        foreach (var g in test.Terms)
        {
            var a = -ComplexPolynomial.ToDouble(g.Quad.Re);
            var shift = Math.Abs(ComplexPolynomial.ToDouble(g.Lin.Re)) / (2 * a) + 1;
            var width = Math.Sqrt((80 + 10 * g.P.Degree) / a);
            lo = Math.Min(lo, -shift - width);
            hi = Math.Max(hi, shift + width);
        }
        foreach (var t in distribution.Terms)
        {
            var c = ComplexPolynomial.ToDouble(t.Kernel.Center);
            var extra = t.Exp.Re == Rational.Zero ? 0 : Math.Abs(ComplexPolynomial.ToDouble(t.Exp.Re)) / 2 + 1;
            lo = Math.Min(lo, c - 1 - extra);
            hi = Math.Max(hi, c + 1 + extra);
        }
        return (lo, hi);
    }
}
