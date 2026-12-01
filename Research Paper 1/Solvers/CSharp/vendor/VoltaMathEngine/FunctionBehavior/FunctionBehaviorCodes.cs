namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// The codes the function-behavior calls answer or refuse with. A status code leads the notes of an answer ("status: exact"); a refusal is written
/// as the code, a colon and a sentence.
/// </summary>
public static class FunctionBehaviorCodes
{
    // ---- refusals

    /// <summary>A malformed request: a variable that is not a name, an interval whose ends are not constants or are out of order, a bad mode word.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>The singular points of the function could not be listed as isolated points (for example a removable set with an accumulation point).</summary>
    public const string NonIsolatedSingularities = "unsupported:non-isolated-singularities";

    /// <summary>More than one symbolic parameter appears, so the classification would need a decomposition of a plane or higher-dimensional set.</summary>
    public const string MultiParameter = "unsupported:multi-parameter";

    /// <summary>The input is outside what this implementation decides: a form the derivative, root or limit providers cannot handle.</summary>
    public const string Unsupported = "unsupported:form";

    /// <summary>The function is not one-to-one on the interval, so no inverse function exists there.</summary>
    public const string NotInjective = "unsupported:not-injective";

    /// <summary>A size, depth or refinement limit of this implementation stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";

    // ---- statuses

    /// <summary>Every point and sign was decided in exact arithmetic.</summary>
    public const string Exact = "exact";

    /// <summary>The signs were proven with outward-rounded interval enclosures on pieces whose ends are exact and whose break-point list is complete.</summary>
    public const string Certified = "certified";

    /// <summary>The roots of the derivative could not all be found, so pieces may hide further critical points.</summary>
    public const string IncompleteCriticalSet = "conditional:incomplete-critical-set";

    /// <summary>The answer holds under the condition stated in the notes, which was not confirmed.</summary>
    public const string Conditional = "conditional";

    /// <summary>A value was computed in floating point without an error bound.</summary>
    public const string Numerical = "numerical";

    /// <summary>The enclosure contains both signs, so no sign could be decided.</summary>
    public const string Unverified = "unverified";
}

/// <summary>A refusal with a function-behavior code, caught by the call guard and turned into a failed result.</summary>
internal sealed class FunctionBehaviorRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
