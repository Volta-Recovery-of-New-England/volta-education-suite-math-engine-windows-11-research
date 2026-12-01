namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// The codes that the cross-dimensional geometry calls refuse or qualify a result with. A refusal is written as the code, a colon and a sentence;
/// a qualifying code appears the same way at the start of a note.
/// </summary>
public static class CrossDimensionalCodes
{
    /// <summary>A malformed request: the wrong number of arguments, a list of the wrong length, or a value that is not a number.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A variable argument is not a list of distinct plain symbols.</summary>
    public const string InvalidVariables = "invalid:variables";

    /// <summary>The input must be a polynomial with rational coefficients for the exact algebraic method this call uses.</summary>
    public const string NonPolynomial = "unsupported:non-polynomial";

    /// <summary>No exact derivative of an input is available.</summary>
    public const string NoExactDerivative = "unsupported:no-exact-derivative";

    /// <summary>The Gröbner computation reached its caps; nothing is claimed about the system.</summary>
    public const string DegreeLimit = "degree-limit";

    /// <summary>The solution set is positive-dimensional where isolated points were expected; it is described, not listed.</summary>
    public const string Unresolved = "unresolved";

    /// <summary>Sampled values cannot be trusted: an essential singularity, a sampled basin, or a phase that wraps faster than the grid.</summary>
    public const string UnreliableSampling = "unreliable:sampling";

    /// <summary>The phase of the function turns by more than a quarter turn between neighbouring grid points somewhere in the window.</summary>
    public const string PhaseAliasing = "phase-aliasing";

    /// <summary>A triangle mesh cannot show this part of the set, such as a one-dimensional piece of a surface or a real point with no surface around it.</summary>
    public const string MeshUnreliable = "mesh-unreliable";

    /// <summary>Under the projection the set loses a dimension: a cylinder viewed along its rulings becomes a curve, not a region with an outline.</summary>
    public const string DimensionDrop = "dimension-drop";

    /// <summary>The direction is not generic for this set: the critical set of the height is a curve, or the direction is zero.</summary>
    public const string DegenerateDirection = "degenerate-direction";

    /// <summary>The linearization at an equilibrium has an eigenvalue with zero real part, so it does not decide the local picture.</summary>
    public const string NonHyperbolic = "non-hyperbolic-equilibrium";

    /// <summary>A discontinuity that violates the Lax entropy condition; it is not the physical solution.</summary>
    public const string EntropyViolation = "entropy-violation";

    /// <summary>The flux changes convexity between the states, so the single-wave Riemann solution here does not apply.</summary>
    public const string NonConvexFlux = "unsupported:non-convex-flux";

    /// <summary>A hypothesis of the theorem fails or is not established, so the theorem is not cited.</summary>
    public const string NotApplicable = "not-applicable";

    /// <summary>Two independent methods disagree; neither answer is claimed.</summary>
    public const string Inconsistent = "inconsistent";

    /// <summary>The count is a lower bound: some cells could not be resolved, so components may be missing.</summary>
    public const string LowerBound = "lower-bound";

    /// <summary>The Helmholtz–Hodge decomposition needs an elliptic boundary-value solver, which is not registered.</summary>
    public const string MissingHodge = "provider-missing:hodge-decomposition";

    /// <summary>Solving a partial differential equation needs a PDE solver, which is not registered.</summary>
    public const string MissingPdeSolver = "provider-missing:pde-solver";

    /// <summary>Certified topology of a surface needs a three-dimensional interval subdivision provider, which is not registered.</summary>
    public const string MissingSurfaceTopology = "provider-missing:certified-surface-topology";
}

/// <summary>A refusal raised inside a cross-dimensional geometry call; the operation reports it as "code: message".</summary>
internal sealed class CrossDimensionalRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
