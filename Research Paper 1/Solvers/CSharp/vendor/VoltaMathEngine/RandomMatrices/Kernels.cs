using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The correlation kernels of the determinantal point processes in this area: the finite-N Hermite kernel of the Gaussian unitary ensemble, the sine kernel
/// of the bulk and the Airy kernel of the edge, and the kernel Ai(x + y + s) whose Fredholm determinant on (0, ∞) is the GOE Tracy–Widom distribution.
/// </summary>
internal static class Kernels
{
    /// <summary>The largest N the Hermite kernel accepts.</summary>
    internal const int MaximumHermiteN = 2000;

    /// <summary>
    /// The orthonormal Hermite functions φ₀ … φ_{N−1} for the weight e^{−x²/2}: φ_k = He_k(x) e^{−x²/4}/√(√(2π) k!). They come from the three-term recurrence
    /// φ_{k+1} = (x φ_k − √k φ_{k−1})/√(k + 1), which needs no factorials and is stable in the oscillatory region.
    /// </summary>
    internal static double[] HermiteFunctions(int count, double x)
    {
        var phi = new double[count + 1];
        phi[0] = Math.Exp(-x * x / 4) / Math.Pow(2 * Math.PI, 0.25);
        if (count >= 1) phi[1] = x * phi[0];
        for (var k = 1; k < count; k++) phi[k + 1] = (x * phi[k] - Math.Sqrt(k) * phi[k - 1]) / Math.Sqrt(k + 1);
        return phi;
    }

    /// <summary>K_N(x, y) = Σ_{k&lt;N} φ_k(x)φ_k(y), the GUE correlation kernel for the weight e^{−x²/2}.</summary>
    internal static double Hermite(int n, double x, double y)
    {
        var px = HermiteFunctions(n, x);
        var py = x == y ? px : HermiteFunctions(n, y);
        var sum = 0.0;
        for (var k = 0; k < n; k++) sum += px[k] * py[k];
        return sum;
    }

    /// <summary>The sine kernel sin(π(x − y))/(π(x − y)), equal to 1 on the diagonal.</summary>
    internal static double Sine(double x, double y)
    {
        var d = Math.PI * (x - y);
        if (Math.Abs(d) < 1e-4) return 1 - d * d / 6 + d * d * d * d / 120;
        return Math.Sin(d) / d;
    }

    /// <summary>The Airy kernel (Ai(x)Ai′(y) − Ai′(x)Ai(y))/(x − y), with Ai′(x)² − x Ai(x)² on the diagonal.</summary>
    internal static double Airy(double x, double y)
    {
        var (ax, apx, _, _) = RealSpecialFunctions.Airy(x);
        if (x == y) return apx * apx - x * ax * ax;
        var (ay, apy, _, _) = RealSpecialFunctions.Airy(y);
        return (ax * apy - apx * ay) / (x - y);
    }

    /// <summary>Ai(x + y + s), the kernel on (0, ∞) whose Fredholm determinant is F₁(s) (Ferrari and Spohn).</summary>
    internal static double AiryShifted(double x, double y, double s) => RealSpecialFunctions.AiryAi(x + y + s);
}
