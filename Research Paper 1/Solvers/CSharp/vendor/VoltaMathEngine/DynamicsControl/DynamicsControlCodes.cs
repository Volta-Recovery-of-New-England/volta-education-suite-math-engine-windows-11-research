namespace VoltaMathEngine.DynamicsControl;

/// <summary>
/// The codes that delay equations, differential-algebraic equations, symplectic integrators, optimal control, dynamic programming and Lie symmetry
/// refuse or qualify a result with. A refusal is written as the code, a colon and a sentence, so a program can match the code and a person can read the
/// reason. Numerical evidence is never reported as a proof.
/// </summary>
public static class DynamicsControlCodes
{
    /// <summary>A malformed request: a bad step, horizon, count, variable or matrix shape.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A computation stopped at a stated resource cap before it finished.</summary>
    public const string ResourceLimited = "resource-limited";

    /// <summary>An iteration (Newton, shooting, value iteration) did not meet its tolerance within its budget.</summary>
    public const string DidNotConverge = "did-not-converge";

    /// <summary>A result whose search or horizon goes beyond what was checked, so it is reported without a claim of completeness.</summary>
    public const string Unverified = "unverified";

    // ---- delay differential equations

    /// <summary>A state-dependent, neutral, distributed or multiple-delay equation, outside the single constant retarded delay that is supported.</summary>
    public const string UnsupportedDelayClass = "unsupported:delay-class";

    /// <summary>The rightmost characteristic root has a real part that is zero within working precision, so stability is not decided.</summary>
    public const string Marginal = "marginal";

    /// <summary>The method of steps found no closed-form piece: it integrates right sides linear in y with a constant coefficient and an elementary forcing.</summary>
    public const string UnsupportedClosedForm = "unsupported:closed-form";

    /// <summary>The history does not join the solution continuously at t = 0, so the derivative jumps at the breaking points.</summary>
    public const string DiscontinuousHistory = "discontinuous-history";

    // ---- differential-algebraic equations

    /// <summary>A Hessenberg system of index 3 or more, or a general implicit system above index 1.</summary>
    public const string UnsupportedHighIndex = "unsupported:high-index";

    /// <summary>The initial values do not satisfy the constraints, and the consistent values could not be found from them.</summary>
    public const string InconsistentInitialValues = "inconsistent-initial-values";

    /// <summary>A Jacobian that the method must invert is singular at the point reached.</summary>
    public const string SingularJacobian = "singular:jacobian";

    /// <summary>The algebraic variables of an index-2 system converge one order lower than the differential ones.</summary>
    public const string OrderReduction = "order-reduction";

    // ---- symplectic integrators

    /// <summary>A splitting method was asked for a Hamiltonian that is not a sum T(p) + V(q).</summary>
    public const string NotSeparable = "invalid:not-separable";

    /// <summary>The modified Hamiltonian of backward error analysis is not computed.</summary>
    public const string UnsupportedModifiedHamiltonian = "unsupported:modified-hamiltonian";

    /// <summary>The step is large against the fastest linear frequency, or near a resonance, so the energy error is not small.</summary>
    public const string LargeStep = "warning:large-step";

    // ---- optimal control

    /// <summary>The Pontryagin conditions are necessary, not sufficient, so an extremal is a candidate and not a proven optimum.</summary>
    public const string NecessaryCondition = "necessary-condition";

    /// <summary>The switching function vanishes on an interval, so the minimum principle does not fix the control there.</summary>
    public const string UnsupportedSingularArc = "unsupported:singular-arc";

    /// <summary>An extremal with the cost multiplier zero, where the conditions do not involve the cost at all.</summary>
    public const string AbnormalExtremal = "abnormal-extremal";

    /// <summary>A path constraint on the state, which needs multipliers that are measures.</summary>
    public const string UnsupportedStateConstraints = "unsupported:state-constraints";

    /// <summary>An unstable mode of A that no control can reach (a failed Popov–Belevitch–Hautus test).</summary>
    public const string NotStabilizable = "not-stabilizable";

    /// <summary>An unstable mode of A that the cost does not see.</summary>
    public const string NotDetectable = "not-detectable";

    /// <summary>The control weight R is not symmetric positive definite.</summary>
    public const string SingularControlWeight = "singular:control-weight";

    // ---- dynamic programming

    /// <summary>The candidate value function leaves a nonzero residual in the Hamilton–Jacobi–Bellman equation.</summary>
    public const string NotVerified = "not-verified";

    /// <summary>The verification holds only under a stated condition, such as V being smooth or the minimizer being attained.</summary>
    public const string Conditional = "conditional";

    /// <summary>A non-smooth value function, which needs viscosity solutions.</summary>
    public const string UnsupportedViscosity = "unsupported:viscosity";

    /// <summary>A grid method was asked for more than one state dimension.</summary>
    public const string UnsupportedDimension = "unsupported:dimension";

    // ---- Lie symmetry

    /// <summary>The ansatz holds no symmetry beyond the zero field. Symmetries outside the ansatz are not ruled out.</summary>
    public const string NoneInAnsatz = "none-in-ansatz";

    /// <summary>An equation of order other than one.</summary>
    public const string UnsupportedOrder = "unsupported:order";

    /// <summary>The vector field is zero, so it generates no transformation.</summary>
    public const string SingularVectorField = "singular:vector-field";

    /// <summary>No canonical coordinates were found in closed form for this generator.</summary>
    public const string UnsupportedCanonicalCoordinates = "unsupported:canonical-coordinates";
}
