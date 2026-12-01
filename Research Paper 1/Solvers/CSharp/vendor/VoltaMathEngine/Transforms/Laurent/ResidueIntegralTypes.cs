using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>The contour methods for real definite integrals.</summary>
public enum ResidueIntegralMethod
{
    /// <summary>∫₀^{2π} R(cos θ, sin θ) dθ by z = e^{iθ} and the residues inside the unit circle.</summary>
    TrigonometricRational,
    /// <summary>∫ P/Q over the real line, closed in the upper half-plane, with half residues at simple real poles for a principal value.</summary>
    RealLineRational,
    /// <summary>∫ R(x) e^{iax} over the real line, closed in the half-plane that Jordan's lemma allows.</summary>
    FourierType,
    /// <summary>∫₀^∞ x^(α−1) R(x) dx by a keyhole contour.</summary>
    KeyholePower,
    /// <summary>∫₀^∞ R(x) log x dx by a keyhole contour.</summary>
    KeyholeLogarithm
}

/// <summary>A pole that a contour method used, with the residue of the function that was integrated around the contour.</summary>
public sealed record ResiduePole(Complex Location, int Order, Complex Residue, string Role);

/// <summary>The value of the original integral as read by a quadrature rule, with that rule's own error figure.</summary>
public sealed record QuadratureCheck(Complex Observed, double ErrorEstimate, string Rule);

/// <summary>
/// What a cross-check needs: the integrand as a function of the real variable (the rational factor R(x) alone for the Fourier, power and logarithm methods,
/// the whole integrand for the others), the frequency a for the Fourier method, the exponent α for the power method, and the simple real poles with their
/// residues of R for the principal-value cases.
/// </summary>
public sealed record ResidueIntegralProblem(ResidueIntegralMethod Method, Func<double, Complex> Integrand, double Frequency, double Alpha, IReadOnlyList<(double Position, double Residue)> RealPoles);

/// <summary>An independent numerical evaluation of the integral, or null when it cannot be made.</summary>
public delegate QuadratureCheck? ResidueIntegralChecker(ResidueIntegralProblem problem);

/// <summary>
/// The outcome of a residue-method integral. <see cref="Refusal"/> starts with a machine code when the method does not apply or the quadrature cross-check
/// disagreed; otherwise <see cref="Value"/> is the integral, labelled by <see cref="Status"/>.
/// </summary>
public sealed record ResidueIntegralResult
{
    public ResidueIntegralMethod Method { get; init; }
    /// <summary>"integral", "principal-value" or "improper-convergent".</summary>
    public string Kind { get; init; } = "integral";
    public Complex Value { get; init; }
    /// <summary>The exact value as a multiple of π, when every step was exact and the value is real.</summary>
    internal Rational? ExactPiMultiple { get; init; }
    /// <summary>The exact value when it is not a rational multiple of π, such as π√2/2.</summary>
    internal VoltaMathEngine.Expressions.ExpressionNode? ExactForm { get; init; }
    public ApproximationStatus Status { get; init; } = ApproximationStatus.Numerical;
    public string? Refusal { get; init; }
    public IReadOnlyList<ResiduePole> Poles { get; init; } = [];
    /// <summary>The contour: "unit circle", "upper half-plane", "lower half-plane" or "keyhole".</summary>
    public string Closure { get; init; } = "";
    /// <summary>The lemmas whose hypotheses were checked before the method was applied.</summary>
    public IReadOnlyList<string> Lemmas { get; init; } = [];
    /// <summary>A second value that the same contour yields: ∫₀^∞ R(x) dx next to ∫₀^∞ R(x) log x dx. Null for the other methods.</summary>
    public Complex? Companion { get; init; }
    public QuadratureCheck? Check { get; init; }
    /// <summary>The distance between the residue value and the quadrature value.</summary>
    public double? CheckDifference { get; init; }
    public IReadOnlyList<string> Notes { get; init; } = [];
    public bool IsRefused => Refusal is not null;

    internal static ResidueIntegralResult Refused(ResidueIntegralMethod method, string text) => new() { Method = method, Refusal = text, Status = ApproximationStatus.Unverified };
}
