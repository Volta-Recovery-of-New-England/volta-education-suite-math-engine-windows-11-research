using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>The radial kernels offered, each written in terms of r = ‖x − xⱼ‖ and the shape parameter ε.</summary>
internal enum RadialKernel
{
    /// <summary>φ(r) = exp(−(εr)²); positive definite for distinct nodes in any dimension.</summary>
    Gaussian,
    /// <summary>φ(r) = 1/√(1 + (εr)²); positive definite for distinct nodes in any dimension.</summary>
    InverseMultiquadric,
    /// <summary>φ(r) = √(1 + (εr)²); its matrix is nonsingular for distinct nodes (Micchelli) but indefinite.</summary>
    Multiquadric,
}

/// <summary>
/// An RBF interpolant: the nodes, the coefficients, the 2-norm condition number of the interpolation matrix, the closest pair of nodes (1-based) with
/// their distance, and the largest distance between nodes.
/// </summary>
internal sealed record RadialInterpolant(double[][] Nodes, double[] Coefficients, RadialKernel Kernel, double Shape, double Condition, (int First, int Second, double Distance) Closest, double Diameter)
{
    /// <summary>
    /// cᵀΦc, the squared norm of s in the native space of a positive definite kernel (Gaussian, inverse multiquadric); null for the multiquadric, whose
    /// Φ is indefinite, so that cᵀΦc is not a norm.
    /// </summary>
    public double? NativeNormSquared()
    {
        if (Kernel == RadialKernel.Multiquadric) return null;
        double sum = 0;
        for (var i = 0; i < Nodes.Length; i++)
            for (var j = 0; j < Nodes.Length; j++)
                sum += Coefficients[i] * Coefficients[j] * RadialBasis.Phi(Kernel, Shape, RadialBasis.Distance(Nodes[i], Nodes[j]));
        return sum;
    }

    /// <summary>True when the closest two nodes are nearer than 10⁻³ of the largest distance between nodes.</summary>
    public bool NearDuplicate => Nodes.Length > 1 && Closest.Distance < RadialBasis.NearDuplicateRatio * Diameter;

    public double Evaluate(IReadOnlyList<double> point)
    {
        double sum = 0;
        for (var j = 0; j < Nodes.Length; j++) sum += Coefficients[j] * RadialBasis.Phi(Kernel, Shape, RadialBasis.Distance(point, Nodes[j]));
        return sum;
    }
}

/// <summary>
/// Radial basis function interpolation s(x) = Σ cⱼ φ(‖x − xⱼ‖) with s(xᵢ) = fᵢ. The interpolation matrix Φᵢⱼ = φ(‖xᵢ − xⱼ‖) becomes severely
/// ill-conditioned as ε shrinks (the flat limit). Once the smallest eigenvalue magnitude of Φ is at most n·ε_mach times the largest, it is no larger
/// than the rounding error of the eigensolver, so neither it, the condition number nor the coefficients carry any correct digits; that case is
/// refused rather than returned. Φ is symmetric, so cond(Φ) is the ratio of its largest to smallest eigenvalue magnitude.
/// </summary>
internal static class RadialBasis
{
    /// <summary>The most nodes accepted by the dense solve.</summary>
    internal const int MaximumNodes = 256;

    private const double MachineEpsilon = 2.220446049250313e-16;

    /// <summary>Two nodes closer than this fraction of the largest distance between nodes are reported as near-duplicates.</summary>
    internal const double NearDuplicateRatio = 1e-3;

    /// <summary>1/(n·ε_mach): at or above it the smallest eigenvalue of Φ is within the rounding error of the eigensolver.</summary>
    internal static double ConditionLimit(int nodes) => 1 / (nodes * MachineEpsilon);

    internal static double Phi(RadialKernel kernel, double shape, double r)
    {
        var s = shape * r;
        return kernel switch
        {
            RadialKernel.Gaussian => Math.Exp(-s * s),
            RadialKernel.InverseMultiquadric => 1 / Math.Sqrt(1 + s * s),
            _ => Math.Sqrt(1 + s * s),
        };
    }

    internal static double Distance(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        double sum = 0;
        for (var i = 0; i < a.Count; i++) { var d = a[i] - b[i]; sum += d * d; }
        return Math.Sqrt(sum);
    }

    internal static RadialInterpolant Interpolate(double[][] nodes, IReadOnlyList<double> values, RadialKernel kernel, double shape)
    {
        if (nodes.Length == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "At least one node is needed.");
        if (nodes.Length > MaximumNodes) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"At most {MaximumNodes} nodes are accepted.");
        if (values.Count != nodes.Length) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"There are {nodes.Length} nodes but {values.Count} values.");
        var dimension = nodes[0].Length;
        if (dimension == 0 || nodes.Any(p => p.Length != dimension)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Every node must have the same nonzero number of coordinates.");
        if (nodes.Any(p => p.Any(c => !double.IsFinite(c))) || values.Any(v => !double.IsFinite(v)))
            throw new StructuredRefusal(StructuredCodes.InvalidDomain, "Every node coordinate and value must be a finite number.");
        if (!double.IsFinite(shape) || shape < 0) throw new StructuredRefusal(StructuredCodes.InvalidParameters, "The shape parameter ε must be a finite number ≥ 0.");
        if (shape == 0)
            throw new StructuredRefusal(StructuredCodes.FlatLimit,
                "At ε = 0 every kernel is constant and the interpolation matrix is singular; the flat limit exists, but computing it needs a stable basis such as RBF-QR or contour-Padé, which is not implemented.");
        var n = nodes.Length;
        var closest = (First: 0, Second: 0, Distance: double.PositiveInfinity);
        double diameter = 0;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                var distance = Distance(nodes[i], nodes[j]);
                if (distance == 0)
                    throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"Nodes {i + 1} and {j + 1} coincide, so the interpolation matrix has two equal rows and is singular.");
                if (distance < closest.Distance) closest = (i + 1, j + 1, distance);
                diameter = Math.Max(diameter, distance);
            }
        var nearDuplicate = n > 1 && closest.Distance < NearDuplicateRatio * diameter;
        var data = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                data[i * n + j] = Phi(kernel, shape, Distance(nodes[i], nodes[j]));
        var phi = new DenseMatrix(n, n, data);
        // Φ is symmetric, so its singular values are the magnitudes of its eigenvalues; the Jacobi eigensolver keeps the small ones instead of
        // truncating them, so the condition number is reported as computed even when it is huge
        var eig = DenseSpectral.SymmetricEigenSystem(phi);
        if (!eig.IsOk) throw new StructuredRefusal(StructuredCodes.InvalidDomain, eig.Diagnostic ?? "The symmetric eigensolver failed.");
        var lambda = eig.Value!.Values;
        var magnitudes = lambda.Select(Math.Abs).ToArray();
        var condition = magnitudes.Min() > 0 ? magnitudes.Max() / magnitudes.Min() : double.PositiveInfinity;
        if (!(condition < ConditionLimit(n)))
            throw new StructuredRefusal(StructuredCodes.IllConditioned,
                $"cond(Φ) is at least 1/(n·ε_mach) ≈ {ConditionLimit(n):G3} for these {n} nodes: the smallest eigenvalue of Φ is within the rounding error of the solve, so the coefficients would carry no correct digits in double precision. "
                + (nearDuplicate
                    ? $"Nodes {closest.First} and {closest.Second} are only {closest.Distance:G3} apart, {closest.Distance / diameter:G3} of the spread of the nodes: near-duplicate nodes make two rows of Φ nearly equal, so Φ is nearly singular whatever ε is. Merge or remove one of them."
                    : "Increase ε, use fewer nodes, or use a stable basis for small ε."));
        var coefficients = new double[n];
        var vectors = eig.Value.Vectors;
        for (var k = 0; k < n; k++)
        {
            double beta = 0;
            for (var i = 0; i < n; i++) beta += vectors[i, k] * values[i];
            var c = beta / lambda[k];
            for (var i = 0; i < n; i++) coefficients[i] += c * vectors[i, k];
        }
        return new(nodes.Select(static p => p.ToArray()).ToArray(), coefficients, kernel, shape, condition, closest, diameter);
    }

    /// <summary>The polynomial interpolant of degree n − 1 through n distinct points, by the barycentric formula with weights 1/Πₖ≠ⱼ(xⱼ − xₖ).</summary>
    internal static Func<double, double> PolynomialInterpolant(IReadOnlyList<double> nodes, IReadOnlyList<double> values)
    {
        var n = nodes.Count;
        var weights = new double[n];
        for (var j = 0; j < n; j++)
        {
            // the weights are scaled by a common factor to keep them in range; the formula is invariant under that scaling
            double w = 1;
            for (var k = 0; k < n; k++) if (k != j) w *= (nodes[j] - nodes[k]) * 4 / Spread(nodes);
            weights[j] = 1 / w;
        }
        return x =>
        {
            double numerator = 0, denominator = 0;
            for (var j = 0; j < n; j++)
            {
                var d = x - nodes[j];
                if (d == 0) return values[j];
                var w = weights[j] / d;
                numerator += w * values[j];
                denominator += w;
            }
            return numerator / denominator;
        };
    }

    private static double Spread(IReadOnlyList<double> nodes) => Math.Max(nodes.Max() - nodes.Min(), double.Epsilon);

    /// <summary>The polynomial interpolant of degree n − 1 at the Chebyshev extreme points cos(πk/(n − 1)) mapped to [a, b], by the barycentric formula.</summary>
    internal static Func<double, double> ChebyshevInterpolant(Func<double, double> f, double a, double b, int n)
    {
        if (n < 2) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "At least two nodes are needed.");
        var nodes = Enumerable.Range(0, n).Select(k => (a + b) / 2 + (b - a) / 2 * Math.Cos(Math.PI * k / (n - 1))).ToArray();
        var values = nodes.Select(f).ToArray();
        var weights = Enumerable.Range(0, n).Select(k => (k % 2 == 0 ? 1.0 : -1.0) * (k == 0 || k == n - 1 ? 0.5 : 1.0)).ToArray();
        return x =>
        {
            double numerator = 0, denominator = 0;
            for (var k = 0; k < n; k++)
            {
                var d = x - nodes[k];
                if (d == 0) return values[k];
                var w = weights[k] / d;
                numerator += w * values[k];
                denominator += w;
            }
            return numerator / denominator;
        };
    }

    internal static RadialKernel? KernelNamed(string? name) => name switch
    {
        "gaussian" or "ga" => RadialKernel.Gaussian,
        "imq" or "inversemultiquadric" => RadialKernel.InverseMultiquadric,
        "mq" or "multiquadric" => RadialKernel.Multiquadric,
        _ => null,
    };

    internal static string Describe(RadialKernel kernel) => kernel switch
    {
        RadialKernel.Gaussian => "Gaussian φ(r) = exp(−(εr)²)",
        RadialKernel.InverseMultiquadric => "inverse multiquadric φ(r) = 1/√(1 + (εr)²)",
        _ => "multiquadric φ(r) = √(1 + (εr)²)",
    };
}
