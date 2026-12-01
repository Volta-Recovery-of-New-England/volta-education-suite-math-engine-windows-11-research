namespace VoltaMathEngine.Graphing.Analysis;

/// <summary>The codes that open every refusal and caution of the graph-analysis calls, so a program can match them and a person can read them.</summary>
internal static class GraphAnalysisCodes
{
    /// <summary>An argument has the wrong form: a variable that is not a name, a point that is not a number, a count out of range.</summary>
    public const string InvalidArgument = "invalid:argument";
    /// <summary>The input is outside what the call handles, such as a non-polynomial curve where a polynomial is needed.</summary>
    public const string Unsupported = "unsupported";
    /// <summary>A size or iteration limit stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";
    /// <summary>The question could not be decided by the exact tools available, so no answer is given.</summary>
    public const string Undecided = "undecided";
    /// <summary>Two curves share a component, so they meet in infinitely many points and have no finite intersection count.</summary>
    public const string CommonComponent = "common-component";
    /// <summary>The curve has a repeated factor, so every point of that factor is singular and the singular set is not finite.</summary>
    public const string NonReduced = "non-reduced-curve";
    /// <summary>A singular point whose branches need a Puiseux expansion to be separated; no Puiseux provider is registered.</summary>
    public const string PuiseuxMissing = "provider-missing:puiseux-expansion";
    /// <summary>The radius of convergence of a power series belongs to the sequences-and-series provider, which is not registered.</summary>
    public const string RadiusOfConvergenceMissing = "provider-missing:series-radius-of-convergence";
    /// <summary>Stratifying a region into cells, deciding emptiness or counting components needs cylindrical algebraic decomposition, which is not registered.</summary>
    public const string CellDecompositionMissing = "provider-missing:cylindrical-algebraic-decomposition";
    /// <summary>A singular point with irrational coordinates: its tangent cone would have to be classified over an algebraic extension, which this call does not do.</summary>
    public const string IrrationalPoint = "unsupported:irrational-point";
    /// <summary>The iteration did not settle to a fixed point or a cycle within the given number of steps.</summary>
    public const string NoLimit = "no-limit-found";
    /// <summary>An improper integral that does not converge.</summary>
    public const string Divergent = "divergent";
    /// <summary>A weak-solution check whose test functions neither confirm nor rule out the identity.</summary>
    public const string WeakCheckInconclusive = "weak-check-inconclusive";
    /// <summary>A result returned with a stated but unconfirmed condition.</summary>
    public const string Conditional = "conditional";

    /// <summary>The measured order of an approximation error differs from the order the theory predicts by more than the fit can explain.</summary>
    public const string OrderMismatch = "order-mismatch";
}

/// <summary>Stops a graph-analysis call with one of the codes in <see cref="GraphAnalysisCodes"/>.</summary>
internal sealed class GraphAnalysisRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
