namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// The codes that surface curvature calls refuse or qualify a result with. A refusal is written as the code, a colon and a sentence; a qualifying
/// code appears the same way at the start of a note.
/// </summary>
public static class SurfaceGeometryCodes
{
    /// <summary>A malformed request: the wrong number of arguments, a surface that is not vector(x, y, z) or a scalar, or a value that is not a number.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A parameter argument is not a plain symbol, or the two parameters are the same symbol.</summary>
    public const string InvalidParameter = "invalid:parameter";

    /// <summary>The surface depends on symbols other than its two parameters.</summary>
    public const string ExtraSymbols = "unsupported:extra-symbols";

    /// <summary>No exact derivative of a component is available, so the forms cannot be computed exactly.</summary>
    public const string NoExactDerivative = "unsupported:no-exact-derivative";

    /// <summary>EG − F² = 0 at the point: r_u and r_v are parallel or one vanishes, so there is no unit normal and no second fundamental form.</summary>
    public const string NonRegular = "unsupported:non-regular";

    /// <summary>H² = K at the point: every direction is principal, so no principal direction is returned.</summary>
    public const string Umbilic = "unsupported:umbilic";

    /// <summary>The overlay kind is not one of K, H, k1 or k2.</summary>
    public const string UnknownKind = "invalid:overlay-kind";

    /// <summary>The curvature loci were located in floating point with the stated tolerances; no error bound is claimed.</summary>
    public const string Numerical = "numerical";

    /// <summary>Part of a locus could not be settled: a minimum of √(H² − K) that did not converge to an umbilic, or cells where K is 0 at every corner.</summary>
    public const string Unresolved = "unresolved";

    /// <summary>An isolated umbilic whose type cannot be decided because the Jacobian of the umbilic equations is singular there.</summary>
    public const string DegenerateUmbilic = "degenerate-umbilic";

    /// <summary>The umbilics form a curve or region, or the whole surface, so no isolated umbilic is reported there.</summary>
    public const string NonIsolatedUmbilic = "non-isolated-umbilic";
}

/// <summary>A refusal raised inside a surface curvature call; the operation reports it as "code: message".</summary>
internal sealed class SurfaceGeometryRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
