using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// A complex value from one of the named special functions, with its status label and the notes that state its convention (normalization, branch, parameter).
/// A refused request has no value; <see cref="Refusal"/> then holds the reason, and it starts with a machine code such as <c>pole</c> or <c>ambiguous:branch-cut-side</c>.
/// </summary>
public sealed record NamedValue(Complex Value, ApproximationStatus Status, IReadOnlyList<string> Notes, string? Refusal = null)
{
    public bool IsRefusal => Refusal is not null;

    public double Real => Value.Real;

    public static NamedValue Ok(Complex value, ApproximationStatus status, params string[] notes) => new(value, status, notes);

    public static NamedValue Refuse(string code, string message) => new(new Complex(double.NaN, double.NaN), ApproximationStatus.Unverified, [], code + ": " + message);

    public NamedValue With(params string[] more) => this with { Notes = [.. Notes, .. more] };

    /// <summary>The weakest status of this value and the given one.</summary>
    public NamedValue Weaken(ApproximationStatus status) => this with { Status = ApproximationStatuses.Weakest(Status, status) };
}

/// <summary>Which side of a branch cut an input on the cut is taken from: the limit from Im z &gt; 0 or from Im z &lt; 0.</summary>
public enum CutSide
{
    None,
    Above,
    Below,
}
