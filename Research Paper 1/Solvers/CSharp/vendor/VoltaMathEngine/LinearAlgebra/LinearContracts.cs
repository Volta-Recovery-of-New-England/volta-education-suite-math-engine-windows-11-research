using System.Collections.Immutable;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>Whether a linear algebra answer is exact, a numerical estimate, or was not produced.</summary>
public enum LinearExactness { Exact, Numerical, NotProduced }

public enum LinearStatus
{
    Ok,
    Singular,
    DimensionMismatch,
    NotSquare,
    NotPositiveDefinite,
    InvalidArgument,
    Unsupported,
    ResourceLimit,
    NoConvergence,
    Inconsistent
}

/// <summary>
/// The tolerance a numerical decision used. Rank, nullity, definiteness and singularity decisions record this so a rounded display value of zero never
/// becomes the mathematical decision. A threshold is <c>Absolute + Relative * scale</c>.
/// </summary>
public sealed record LinearTolerance(double Absolute, double Relative)
{
    public static LinearTolerance Standard { get; } = new(1e-13, 1e-12);

    /// <summary>
    /// The verdict "singular" for a solve: a pivot no larger than rounding error in the matrix scale (a few units in the last place per row) cannot be told from zero.
    /// A pivot above that is a nonsingular matrix that may be ill-conditioned, and a solve of it is answered with its residual and a conditioning note rather than refused.
    /// </summary>
    public static LinearTolerance PrecisionFloor { get; } = new(0, 4.4e-16);

    public double Threshold(double scale) => Absolute + Relative * Math.Abs(scale);

    public override string ToString() => $"abs={Absolute:G3},rel={Relative:G3}";
}

/// <summary>The bounds a numerical dense routine runs under.</summary>
public sealed record LinearResourceProfile(int MaximumDimension, int MaximumIterations, long MaximumTensorElements)
{
    public static LinearResourceProfile Standard { get; } = new(256, 10_000, 4_000_000);
}

/// <summary>The common answer shape: a value (when produced), the method, the exactness and any quality or failure information.</summary>
public sealed record LinearOutcome<T>(
    LinearStatus Status,
    T? Value,
    string Method,
    LinearExactness Exactness,
    double Residual = 0,
    string? Diagnostic = null,
    LinearTolerance? Tolerance = null)
{
    public bool IsOk => Status == LinearStatus.Ok;

    public static LinearOutcome<T> Ok(T value, string method, LinearExactness exactness, double residual = 0, LinearTolerance? tolerance = null)
        => new(LinearStatus.Ok, value, method, exactness, residual, null, tolerance);

    public static LinearOutcome<T> Fail(LinearStatus status, string method, string diagnostic)
        => new(status, default, method, LinearExactness.NotProduced, double.NaN, diagnostic);
}

/// <summary>One recorded row operation. Factors are exact so the step can be replayed, inverted and explained.</summary>
public enum RowOperationKind { Swap, Scale, AddMultiple }

public sealed record RowOperation(RowOperationKind Kind, int Target, int Source, VoltaMathEngine.Numerics.Rational Factor)
{
    public override string ToString() => Kind switch
    {
        RowOperationKind.Swap => $"R{Target + 1} <-> R{Source + 1}",
        RowOperationKind.Scale => $"R{Target + 1} <- ({Factor}) R{Target + 1}",
        _ => $"R{Target + 1} <- R{Target + 1} + ({Factor}) R{Source + 1}"
    };

    public RowOperation Inverse() => Kind switch
    {
        RowOperationKind.Swap => this,
        RowOperationKind.Scale => this with { Factor = VoltaMathEngine.Numerics.Rational.One / Factor },
        _ => this with { Factor = -Factor }
    };
}

/// <summary>A solution set of a linear system Ax = b.</summary>
public enum SolutionKind { Unique, Parameterized, Inconsistent }

/// <summary>The solution structure: a particular solution plus null space basis vectors, or a contradiction row.</summary>
public sealed record LinearSolution(
    SolutionKind Kind,
    ImmutableArray<VoltaMathEngine.Numerics.Rational> Particular,
    ImmutableArray<ImmutableArray<VoltaMathEngine.Numerics.Rational>> FreeBasis,
    ImmutableArray<int> PivotColumns,
    ImmutableArray<int> FreeColumns,
    ImmutableArray<RowOperation> Operations,
    int? ContradictionRow);
