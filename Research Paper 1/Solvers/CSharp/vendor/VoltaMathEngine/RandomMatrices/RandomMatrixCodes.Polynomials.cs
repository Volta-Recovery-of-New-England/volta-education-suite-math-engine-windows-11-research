namespace VoltaMathEngine.RandomMatrices;

public static partial class RandomMatrixCodes
{
    // ---- equilibrium measures (additional)

    /// <summary>The potential does not grow at infinity (a negative leading coefficient), so the energy is unbounded below and no equilibrium measure exists.</summary>
    public const string NotConfining = "potential:not-confining";

    /// <summary>Only even potentials of degree 2 or 4 are supported.</summary>
    public const string PotentialDegree = "unsupported:potential-degree";

    /// <summary>The logarithmic potential is not constant on the support to 10⁻¹⁰, or exceeds the constant outside it.</summary>
    public const string EulerLagrangeFailed = "check:euler-lagrange-failed";

    /// <summary>The computed measure does not have total mass 1 to 10⁻¹².</summary>
    public const string MassFailed = "check:mass-failed";

    /// <summary>A two-cut measure was asked for, but the potential's equilibrium measure has one cut.</summary>
    public const string OneCut = "regime:one-cut";

    /// <summary>Newton's method for the discrete Coulomb gas did not reach a stationary point.</summary>
    public const string GasUnconverged = "gas:unconverged";

    // ---- orthogonal polynomial asymptotics (additional)

    /// <summary>Two independent computations of the same Fourier coefficients disagree beyond the stated tolerance.</summary>
    public const string CoefficientFailed = "check:coefficient-failed";

    /// <summary>The Riemann–Hilbert solution does not approach the normalization Y z^(−nσ₃) → I at the rate 1/|z|.</summary>
    public const string NormalizationFailed = "check:normalization-failed";

    /// <summary>The Toeplitz determinant by elimination disagrees with the exact product formula beyond the stated tolerance.</summary>
    public const string DeterminantFailed = "check:toeplitz-determinant-failed";
}
