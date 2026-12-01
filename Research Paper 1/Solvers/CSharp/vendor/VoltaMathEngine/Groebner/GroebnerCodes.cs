namespace VoltaMathEngine.Groebner;

/// <summary>
/// Stable status and refusal codes for the Gröbner-basis calls. A refusal is written as the code, a colon and a sentence, so a program can match the
/// code and a person can read the reason. Statuses that are part of an answer (a verdict, a skipped-pair note) are written the same way in the notes.
/// </summary>
public static class GroebnerCodes
{
    // ---- arguments

    public const string InvalidArgument = "invalid:argument";
    // Polynomials are read by the shared exact reader, which refuses with these codes.
    public const string InexactCoefficient = VoltaMathEngine.PolynomialOptimization.PolynomialOptimizationCodes.InexactCoefficient;
    public const string NonPolynomial = VoltaMathEngine.PolynomialOptimization.PolynomialOptimizationCodes.NonPolynomial;
    public const string SizeCap = "unsupported:size-cap";

    // ---- monomial orders

    public const string NonWellOrder = "unsupported:non-well-order";
    public const string NonTotalOrder = "unsupported:non-total-order";
    public const string LocalOrder = "unsupported:local-order";
    public const string ZeroPolynomial = "zero-polynomial";

    // ---- coefficients

    public const string NonFieldCoefficients = "unsupported:non-field-coefficients";
    public const string ZeroInput = "zero-input";

    // ---- bases

    public const string NotAGroebnerBasis = "not-a-groebner-basis";
    public const string InputNotGroebner = "input-not-groebner";
    public const string DifferentOrders = "invalid:different-orders";

    // ---- elimination and resultants

    public const string ExtensionUnchecked = "extension-unchecked";
    public const string ExtraneousFactorPossible = "extraneous-factor-possible";
    public const string NoExtraneousFactor = "no-extraneous-factor";

    // ---- dimension and solving

    public const string Empty = "empty";
    public const string EnumerationCapped = "enumeration-capped";
    public const string PositiveDimension = "unsupported:positive-dimension";
    public const string NotTriangular = "not-triangular";
    public const string DegenerateFiber = "degenerate-fiber";
    public const string MultiplicityTotalMismatch = "multiplicity-total-mismatch";

    // ---- residual verification

    public const string Certified = "certified";
    public const string Numerical = "numerical";
    public const string ResidualTooLarge = "residual-too-large";
    public const string CountMismatch = "count-mismatch";
    public const string IllConditioned = "ill-conditioned";

    // ---- missing providers

    public const string MissingMultiprecision = "provider-missing:multiprecision";
    public const string MissingComplexIsolation = "provider-missing:certified-complex-isolation";

    // ---- resource caps

    public const string LimitedPairs = "resource-limited:pairs";
    public const string LimitedSize = "resource-limited:size";
    public const string LimitedDegree = "resource-limited:degree";
    public const string LimitedTime = "resource-limited:time";
    public const string LimitedSteps = "resource-limited:steps";
}

/// <summary>A refusal with a stable code, caught by the calculator calls and written as the code, a colon and the sentence.</summary>
public sealed class GroebnerRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}
