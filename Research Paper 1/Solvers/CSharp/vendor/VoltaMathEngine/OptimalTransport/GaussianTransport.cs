using VoltaMathEngine.Numerics;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.OptimalTransport;

/// <summary>The Bures–Wasserstein distance between two Gaussian measures and, when the source covariance is nonsingular, the optimal linear map.</summary>
internal sealed record GaussianDistance(
    double Squared,
    double MeanPart,
    double CovariancePart,
    DenseMatrix? Map,
    double SymmetryResidual,
    double PushForwardResidual,
    double MapCostResidual,
    double SmallestMapEigenvalue,
    bool SourceSingular);

/// <summary>A Gaussian measure N(m, S).</summary>
internal sealed record Gaussian(double[] Mean, DenseMatrix Covariance)
{
    internal int Dimension => Mean.Length;
}

/// <summary>The Gaussian barycenter found by fixed point iteration.</summary>
internal sealed record GaussianBarycenter(Gaussian Value, int Iterations, double Residual, bool Converged, double Objective, double WorstPerturbation, bool AllSingular);

/// <summary>
/// Optimal transport between Gaussian measures in closed form. Square roots of positive semidefinite matrices come from a symmetric
/// eigendecomposition with eigenvalues above −10⁻¹²·λmax clipped to 0; a more negative eigenvalue means the matrix is not positive semidefinite.
/// </summary>
internal static class GaussianTransport
{
    internal const double MapTolerance = 1e-9;
    internal const int MaximumIterations = 500;
    internal const double FixedPointTolerance = 1e-12;

    internal static DenseMatrix Symmetrize(DenseMatrix a) => 0.5 * (a + a.Transpose());

    internal static SymmetricEigen Eigen(DenseMatrix a, string what)
    {
        var eigen = DenseSpectral.SymmetricEigenSystem(Symmetrize(a));
        if (!eigen.IsOk) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The eigendecomposition of the {what} failed: {eigen.Diagnostic}");
        return eigen.Value!;
    }

    /// <summary>Checks that a covariance is symmetric and positive semidefinite, and returns its eigendecomposition with clipped eigenvalues.</summary>
    internal static SymmetricEigen CheckCovariance(DenseMatrix s, string what)
    {
        if (!s.IsSquare) throw new TransportRefusal(OptimalTransportCodes.GaussianDimensionMismatch, $"The {what} is not square.");
        var scale = Math.Max(1, s.FrobeniusNorm());
        for (var i = 0; i < s.Rows; i++)
            for (var j = i + 1; j < s.Columns; j++)
                if (Math.Abs(s[i, j] - s[j, i]) > 1e-12 * scale) throw new TransportRefusal(OptimalTransportCodes.NotPsd, $"The {what} is not symmetric.");
        var eigen = Eigen(s, what);
        var largest = Math.Max(0, eigen.Values.Max());
        var smallest = eigen.Values.Min();
        if (smallest < -1e-12 * Math.Max(largest, 1e-300) && smallest < 0)
            throw new TransportRefusal(OptimalTransportCodes.NotPsd, $"The {what} has the eigenvalue {smallest:G6} < 0, so it is not positive semidefinite.");
        return new SymmetricEigen([.. eigen.Values.Select(v => Math.Max(v, 0))], eigen.Vectors);
    }

    internal static DenseMatrix Apply(SymmetricEigen eigen, Func<double, double> function)
    {
        var d = DenseMatrix.Diagonal([.. eigen.Values.Select(function)]);
        return eigen.Vectors * d * eigen.Vectors.Transpose();
    }

    internal static DenseMatrix PsdSqrt(DenseMatrix a, string what) => Apply(CheckCovariance(a, what), Math.Sqrt);

    internal static bool IsSingular(SymmetricEigen eigen) => eigen.Values.Min() <= 1e-12 * Math.Max(eigen.Values.Max(), 1e-300);

    internal static void CheckPair(Gaussian first, Gaussian second)
    {
        if (first.Covariance.Rows != first.Dimension || second.Covariance.Rows != second.Dimension || first.Dimension != second.Dimension)
            throw new TransportRefusal(OptimalTransportCodes.GaussianDimensionMismatch, $"The means have dimensions {first.Dimension} and {second.Dimension} and the covariances are {first.Covariance.Rows}×{first.Covariance.Columns} and {second.Covariance.Rows}×{second.Covariance.Columns}; all must agree.");
    }

    /// <summary>
    /// W₂² = ‖m₀ − m₁‖² + tr(S₀ + S₁ − 2(S₀^½ S₁ S₀^½)^½). When S₀ is nonsingular the map is A = S₀^−½ (S₀^½ S₁ S₀^½)^½ S₀^−½, checked by its
    /// symmetry, by A S₀ A = S₁ and by its transport cost against the closed form.
    /// </summary>
    internal static GaussianDistance Distance(Gaussian source, Gaussian target)
    {
        CheckPair(source, target);
        var e0 = CheckCovariance(source.Covariance, "first covariance");
        CheckCovariance(target.Covariance, "second covariance");
        var s0 = Symmetrize(source.Covariance);
        var s1 = Symmetrize(target.Covariance);
        var root0 = Apply(e0, Math.Sqrt);
        var middle = root0 * s1 * root0;
        var middleRoot = PsdSqrt(middle, "matrix S₀^½ S₁ S₀^½");
        var meanPart = source.Mean.Zip(target.Mean, (x, y) => (x - y) * (x - y)).Sum();
        var covariancePart = Math.Max(0, s0.Trace() + s1.Trace() - 2 * middleRoot.Trace());
        var squared = meanPart + covariancePart;
        if (IsSingular(e0))
            return new GaussianDistance(squared, meanPart, covariancePart, null, double.NaN, double.NaN, double.NaN, double.NaN, true);

        var inverseRoot = Apply(e0, v => 1 / Math.Sqrt(v));
        var raw = inverseRoot * middleRoot * inverseRoot;
        var map = Symmetrize(raw);
        var (symmetry, pushResidual, costResidual) = MapResiduals(source, target, raw, squared);
        var smallest = Eigen(map, "map").Values.Min();
        return new GaussianDistance(squared, meanPart, covariancePart, map, symmetry, pushResidual, costResidual, smallest, false);
    }

    /// <summary>
    /// The checks on a candidate map x ↦ m₁ + A(x − m₀), with A the symmetric part of <paramref name="raw"/>: the relative asymmetry of
    /// <paramref name="raw"/>, the relative error in A S₀ A = S₁, and the relative difference between the cost of the map and W₂².
    /// </summary>
    internal static (double Symmetry, double PushForward, double Cost) MapResiduals(Gaussian source, Gaussian target, DenseMatrix raw, double squared)
    {
        var s0 = Symmetrize(source.Covariance);
        var s1 = Symmetrize(target.Covariance);
        var map = Symmetrize(raw);
        var symmetry = (raw - raw.Transpose()).FrobeniusNorm() / Math.Max(1, map.FrobeniusNorm());
        var pushResidual = (map * s0 * map - s1).FrobeniusNorm() / Math.Max(1, s1.FrobeniusNorm());
        var meanPart = source.Mean.Zip(target.Mean, (x, y) => (x - y) * (x - y)).Sum();
        var shift = map - DenseMatrix.Identity(source.Dimension);
        var mapCost = meanPart + (shift * s0 * shift.Transpose()).Trace();
        return (symmetry, pushResidual, Math.Abs(mapCost - squared) / Math.Max(1, squared));
    }

    /// <summary>Whether all three map residuals are within <see cref="MapTolerance"/>.</summary>
    internal static bool MapChecksPass(double symmetry, double pushForward, double cost)
        => symmetry <= MapTolerance && pushForward <= MapTolerance && cost <= MapTolerance;

    /// <summary>The point at time t on the geodesic: N((1−t)m₀ + t m₁, ((1−t)I + tA) S₀ ((1−t)I + tA)).</summary>
    internal static Gaussian Interpolate(Gaussian source, Gaussian target, DenseMatrix map, double t)
    {
        var mean = source.Mean.Zip(target.Mean, (x, y) => (1 - t) * x + t * y).ToArray();
        var step = (1 - t) * DenseMatrix.Identity(source.Dimension) + t * map;
        return new Gaussian(mean, Symmetrize(step * Symmetrize(source.Covariance) * step));
    }

    /// <summary>
    /// The barycenter of Gaussians with weights λ. Its mean is Σ λ_s m_s; its covariance is the fixed point of Ψ(Σ) = Σ λ_s (Σ^½ Σ_s Σ^½)^½,
    /// found by the iteration Σ ← Σ^−½ Ψ(Σ)² Σ^−½ (Álvarez-Esteban, del Barrio, Cuesta-Albertos and Matrán) from Σ λ_s Σ_s. It stops when
    /// ‖Ψ(Σ) − Σ‖_F ≤ 10⁻¹²·max(1, ‖Σ‖_F) or after 500 iterations. Local optimality is then tested by symmetric perturbations of Σ.
    /// </summary>
    internal static GaussianBarycenter Barycenter(IReadOnlyList<double> lambda, IReadOnlyList<Gaussian> inputs)
    {
        var d = inputs[0].Dimension;
        for (var s = 1; s < inputs.Count; s++) CheckPair(inputs[0], inputs[s]);
        foreach (var g in inputs) CheckPair(g, g);
        var eigens = inputs.Select((g, s) => CheckCovariance(g.Covariance, $"covariance {s + 1}")).ToArray();
        var allSingular = eigens.All(IsSingular);
        var mean = new double[d];
        for (var s = 0; s < inputs.Count; s++) for (var k = 0; k < d; k++) mean[k] += lambda[s] * inputs[s].Mean[k];
        var sigma = DenseMatrix.Zero(d, d);
        for (var s = 0; s < inputs.Count; s++) sigma += lambda[s] * Symmetrize(inputs[s].Covariance);

        var residual = double.PositiveInfinity;
        var iterations = 0;
        var converged = false;
        for (; iterations < MaximumIterations; iterations++)
        {
            var e = CheckCovariance(sigma, "barycenter iterate");
            if (IsSingular(e)) break;
            var psi = Psi(sigma, inputs, lambda);
            residual = (psi - sigma).FrobeniusNorm();
            if (residual <= FixedPointTolerance * Math.Max(1, sigma.FrobeniusNorm())) { converged = true; break; }
            var inverseRoot = Apply(e, v => 1 / Math.Sqrt(v));
            sigma = Symmetrize(inverseRoot * psi * psi * inverseRoot);
        }
        var value = new Gaussian(mean, sigma);
        var objective = Objective(value, inputs, lambda);
        var worst = 0.0;
        var step = 1e-4 * Math.Max(1, sigma.FrobeniusNorm());
        for (var i = 0; i < d; i++)
            for (var j = i; j < d; j++)
                foreach (var sign in new[] { -1.0, 1.0 })
                {
                    var data = new double[d * d];
                    data[i * d + j] += sign * step;
                    if (i != j) data[j * d + i] += sign * step;
                    var perturbed = sigma + new DenseMatrix(d, d, data);
                    if (Eigen(perturbed, "perturbed barycenter").Values.Min() < 0) continue;
                    worst = Math.Min(worst, Objective(new Gaussian(mean, perturbed), inputs, lambda) - objective);
                }
        return new GaussianBarycenter(value, iterations, residual, converged, objective, worst, allSingular);
    }

    private static DenseMatrix Psi(DenseMatrix sigma, IReadOnlyList<Gaussian> inputs, IReadOnlyList<double> lambda)
    {
        var root = PsdSqrt(sigma, "barycenter iterate");
        var sum = DenseMatrix.Zero(sigma.Rows, sigma.Rows);
        for (var s = 0; s < inputs.Count; s++) sum += lambda[s] * PsdSqrt(root * Symmetrize(inputs[s].Covariance) * root, "matrix Σ^½ Σₛ Σ^½");
        return Symmetrize(sum);
    }

    internal static double Objective(Gaussian candidate, IReadOnlyList<Gaussian> inputs, IReadOnlyList<double> lambda)
        => inputs.Select((g, s) => lambda[s] * Distance(candidate, g).Squared).Sum();
}
