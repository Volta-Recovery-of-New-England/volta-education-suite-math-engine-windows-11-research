using System.Numerics;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The Gabor transform with the normalized Gaussian window g(t) = 2^(1/4) e^(−πt²), ‖g‖₂ = 1: V_g f(x₀, ξ₀) = ∫ f(t) g(t − x₀) e^(−2πiξ₀t) dt. The
/// value is computed by composite Gauss–Legendre quadrature over the smooth pieces of f (split at the breakpoints the shared analyzer finds), the
/// window truncated at x₀ ± <see cref="Reach"/> where g is below 1e-87; for a Gaussian f it is also written in closed form and the two are compared.
/// </summary>
internal static class GaborTransform
{
    /// <summary>The half-width of the window beyond which g(t − x₀) &lt; 2^(1/4)·e^(−64π) ≈ 1e-87 and the integrand is dropped.</summary>
    internal const double Reach = 8;

    internal const int NodesPerPanel = 16;

    internal const int MaximumDoublings = 9;

    /// <summary>The accuracy asked of the quadrature, relative to the integral of the modulus of the integrand.</summary>
    internal const double Tolerance = 1e-12;

    private static readonly (double[] Nodes, double[] Weights) Rule = LegendreRule(NodesPerPanel);

    internal static double Window(double t) => Math.Pow(2, 0.25) * Math.Exp(-Math.PI * t * t);

    internal sealed record Quadrature(Complex Value, double Modulus, int Panels, int Pieces, bool Converged, double LastChange, bool SplitComplete, string? SplitNote);

    /// <summary>The quadrature value of V_g f(x₀, ξ₀).</summary>
    internal static Quadrature Integrate(ExpressionNode f, string x, double x0, double xi0)
    {
        var pieces = new List<(double Lo, double Hi, Func<Complex, Complex> Body)>();
        var complete = true;
        string? splitNote = null;
        try
        {
            var split = PiecewiseIntegrals.Split(f, x, null, null);
            complete = split.Complete;
            foreach (var piece in split.Pieces)
                pieces.Add((piece.Lo, piece.Hi, LaplaceInversion.Compile(piece.Body, x) ?? throw new SpectralException(SpectralCodes.InvalidArgument, "f could not be evaluated as a function of " + x + ".")));
        }
        catch (FunctionSpaceRefusal refusal)
        {
            pieces.Clear();
            complete = false;
            splitNote = $"The breakpoints of f could not be searched ({refusal.Message}), so f was integrated as one smooth piece.";
            pieces.Add((double.NegativeInfinity, double.PositiveInfinity, LaplaceInversion.Compile(f, x) ?? throw new SpectralException(SpectralCodes.InvalidArgument, "f could not be evaluated as a function of " + x + ".")));
        }
        var total = Complex.Zero;
        var modulus = 0.0;
        var panels = 0;
        var used = 0;
        var converged = true;
        var worst = 0.0;
        foreach (var (lo, hi, body) in pieces)
        {
            var (a, b) = (Math.Max(lo, x0 - Reach), Math.Min(hi, x0 + Reach));
            if (!(a < b)) continue;
            used++;
            Complex Integrand(double t, out double size)
            {
                var value = body(new Complex(t, 0));
                if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary))
                    throw new SpectralException(SpectralCodes.NonFiniteValue, $"f is not finite at {x} = {SpectralFormat.G6(t)}.");
                var weight = Window(t - x0);
                size = value.Magnitude * weight;
                return value * weight * Complex.Exp(new Complex(0, -2 * Math.PI * xi0 * t));
            }
            var count = Math.Max(4, (int)Math.Ceiling((b - a) * (1 + 2 * Math.Abs(xi0))));
            var (previous, previousSize) = Composite(Integrand, a, b, count);
            var done = false;
            Complex current = previous;
            var currentSize = previousSize;
            var change = double.PositiveInfinity;
            for (var doubling = 0; doubling < MaximumDoublings && !done; doubling++)
            {
                count *= 2;
                (current, currentSize) = Composite(Integrand, a, b, count);
                change = (current - previous).Magnitude;
                done = change <= Tolerance * Math.Max(currentSize, double.Epsilon);
                (previous, previousSize) = (current, currentSize);
            }
            converged &= done;
            worst = Math.Max(worst, change);
            panels = Math.Max(panels, count);
            total += current;
            modulus += currentSize;
        }
        return new Quadrature(total, modulus, panels, used, converged, worst, complete, splitNote);
    }

    private static (Complex Value, double Size) Composite(FuncWithSize integrand, double a, double b, int panels)
    {
        var width = (b - a) / panels;
        var sum = Complex.Zero;
        var size = 0.0;
        for (var p = 0; p < panels; p++)
        {
            var mid = a + (p + 0.5) * width;
            for (var k = 0; k < Rule.Nodes.Length; k++)
            {
                var value = integrand(mid + 0.5 * width * Rule.Nodes[k], out var magnitude);
                sum += Rule.Weights[k] * value;
                size += Rule.Weights[k] * magnitude;
            }
        }
        return (0.5 * width * sum, 0.5 * width * size);
    }

    private delegate Complex FuncWithSize(double t, out double size);

    /// <summary>
    /// The closed form for f = C e^(αt² + βt + δ): V_g f = C·2^(1/4)·√(π/A)·exp(B²/(4A) + D) with A = π − α, B = β + 2πx₀ − 2πiξ₀ and D = δ − πx₀², valid
    /// whenever Re A &gt; 0 (always so when f decays, Re α &lt; 0). The coefficients are read from E(t) at t = 0, 1 and −1, which determines a quadratic; E″
    /// being a constant is established symbolically before this is called.
    /// </summary>
    internal static Complex? ClosedForm(GaussianForm form, string x, double x0, double xi0)
    {
        var exponent = LaplaceInversion.Compile(form.Exponent, x);
        if (exponent is null || form.ConstantValue(x) is not { } c) return null;
        var (e0, e1, em) = (exponent(Complex.Zero), exponent(Complex.One), exponent(-Complex.One));
        var alpha = (e1 + em) / 2 - e0;
        var beta = (e1 - em) / 2;
        var a = Math.PI - alpha;
        if (!(a.Real > 0)) return null;
        var b = beta + 2 * Math.PI * x0 - new Complex(0, 2 * Math.PI * xi0);
        var d = e0 - Math.PI * x0 * x0;
        var value = c * Math.Pow(2, 0.25) * Complex.Sqrt(Math.PI / a) * Complex.Exp(b * b / (4 * a) + d);
        return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) ? value : null;
    }

    private static (double[] Nodes, double[] Weights) LegendreRule(int n)
    {
        var nodes = new double[n];
        var weights = new double[n];
        for (var i = 0; i < n; i++)
        {
            var z = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
            double derivative = 1;
            for (var iteration = 0; iteration < 100; iteration++)
            {
                double p0 = 1, p1 = z;
                for (var k = 2; k <= n; k++) (p0, p1) = (p1, ((2 * k - 1) * z * p1 - (k - 1) * p0) / k);
                derivative = n * (z * p1 - p0) / (z * z - 1);
                var step = p1 / derivative;
                z -= step;
                if (Math.Abs(step) < 1e-16) break;
            }
            nodes[i] = z;
            weights[i] = 2 / ((1 - z * z) * derivative * derivative);
        }
        return (nodes, weights);
    }
}
