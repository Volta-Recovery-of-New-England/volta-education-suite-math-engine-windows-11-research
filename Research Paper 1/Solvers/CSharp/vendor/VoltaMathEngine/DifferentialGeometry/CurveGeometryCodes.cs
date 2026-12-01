namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// The codes that curve geometry calls refuse or qualify a result with. A refusal is written as the code, a colon and a sentence; a qualifying code
/// appears the same way at the start of a note.
/// </summary>
public static class CurveGeometryCodes
{
    /// <summary>A malformed request: a missing argument, a curve that is not a vector of two or three components, or a parameter that is not a symbol.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>r′ = 0 at the point, so the curve has no tangent direction there and nothing that depends on it is defined.</summary>
    public const string NonRegular = "unsupported:non-regular";

    /// <summary>κ = 0 at the point (or everywhere): the principal normal, the binormal, the torsion, the osculating circle and the evolute are undefined there.</summary>
    public const string ZeroCurvature = "unsupported:zero-curvature";

    /// <summary>No exact derivative of a component is available, or the derivative grew past the size the engine differentiates interactively.</summary>
    public const string NoExactDerivative = "unsupported:no-exact-derivative";

    /// <summary>The classical evolute is the locus of centres of curvature of a plane curve; for a space curve it is not computed.</summary>
    public const string SpaceEvolute = "unsupported:space-evolute";

    /// <summary>The family is not polynomial (or polynomial in cos c and sin c) in the parameter and the condition ∂F/∂c = 0 cannot be solved for it.</summary>
    public const string EnvelopeNotEliminated = "unsupported:envelope-elimination";

    /// <summary>The elimination ran past the size or time limit of the Gröbner basis computation.</summary>
    public const string ResourceLimited = "resource-limited";

    /// <summary>A component of the eliminant is the locus of singular points of the members, not a curve the members touch.</summary>
    public const string DiscriminantExtra = "discriminant-extra";

    /// <summary>Tangency of the members to a component of the eliminant was not checked at any point, so it is not confirmed to be an envelope.</summary>
    public const string TangencyUntested = "conditional:tangency-untested";

    /// <summary>A point of the window lies on no member of the family's envelope, or the envelope is a single point.</summary>
    public const string DegenerateEnvelope = "degenerate-envelope";

    /// <summary>A check of the result failed or could not be made, so the result must not be relied on.</summary>
    public const string Unverified = "unverified";
}

internal sealed class CurveGeometryRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
