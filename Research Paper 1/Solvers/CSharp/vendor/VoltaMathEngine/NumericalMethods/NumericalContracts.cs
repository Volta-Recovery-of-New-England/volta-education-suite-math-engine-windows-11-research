using System.Collections.Immutable;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Why a numerical method stopped. Only <see cref="Converged"/> means the requested tolerance was reached.</summary>
public enum NumericalStatus
{
    Converged,
    MaxIterations,
    EvaluationLimit,
    NonFinite,
    InvalidArgument,
    NoBracket,
    Diverged,
    Stagnated,
    Singular,
    Unsupported,
    Infeasible,
    Unbounded,
    /// <summary>The iterates repeat a previous iterate exactly, so the iteration has entered a cycle and will not converge.</summary>
    Cycle
}

/// <summary>How far the reported error figure can be trusted.</summary>
public enum NumericalErrorKind
{
    /// <summary>No error figure is claimed.</summary>
    None,
    /// <summary>Derived from the iteration itself (step size, difference of refinements). Not a guarantee.</summary>
    Estimate,
    /// <summary>A proven bound, such as the width of a bisection bracket.</summary>
    Bound,
    /// <summary>The arithmetic was exact.</summary>
    Exact
}

/// <summary>
/// Absolute and relative tolerance used together as <c>Absolute + Relative * |scale|</c>. There is no hidden epsilon: every method takes one of these
/// and reports the one it used.
/// </summary>
public readonly record struct NumericalTolerance(double Absolute, double Relative)
{
    public static NumericalTolerance Standard { get; } = new(1e-10, 1e-10);
    /// <summary>Close to the limit of double precision; used by the calculator operations so the shown digits are trustworthy.</summary>
    public static NumericalTolerance Tight { get; } = new(1e-14, 1e-14);

    public bool IsValid => double.IsFinite(Absolute) && double.IsFinite(Relative) && Absolute >= 0 && Relative >= 0 && (Absolute > 0 || Relative > 0);

    public double Threshold(double scale) => Absolute + Relative * Math.Abs(scale);

    public bool Met(double error, double scale) => error <= Threshold(scale);
}

/// <summary>Hard limits on a run. A method that reaches one stops with the matching status instead of continuing.</summary>
public readonly record struct NumericalBudget(int MaximumIterations, int MaximumEvaluations)
{
    public static NumericalBudget Standard { get; } = new(200, 200_000);

    public bool IsValid => MaximumIterations > 0 && MaximumEvaluations > 0;
}

public sealed record IterationRecord(int Iteration, double Value, double Error, double Residual);

/// <summary>The result of one numerical run: the status, the value, how it was reached and how far it can be trusted.</summary>
public sealed record NumericalOutcome<T>(
    NumericalStatus Status,
    T? Value,
    string Method,
    int Iterations,
    int Evaluations,
    double ErrorEstimate,
    NumericalErrorKind ErrorKind,
    double Residual,
    ImmutableArray<IterationRecord> History,
    NumericalTolerance Tolerance,
    string? Diagnostic = null)
{
    public bool Converged => Status == NumericalStatus.Converged;

    public static NumericalOutcome<T> Refused(NumericalStatus status, string method, string diagnostic, NumericalTolerance tolerance = default)
        => new(status, default, method, 0, 0, double.NaN, NumericalErrorKind.None, double.NaN, [], tolerance, diagnostic);
}

internal sealed class BudgetExceededException : Exception;

internal sealed class NonFiniteValueException(double at) : Exception
{
    public double At { get; } = at;
}

/// <summary>Counts evaluations, enforces the evaluation limit and refuses non-finite values.</summary>
internal sealed class Probe(Func<double, double> function, int limit)
{
    public int Count { get; private set; }

    public double Eval(double x)
    {
        if (++Count > limit) throw new BudgetExceededException();
        var y = function(x);
        if (!double.IsFinite(y)) throw new NonFiniteValueException(x);
        return y;
    }
}

internal static class Outcomes
{
    public static NumericalOutcome<double> Result(NumericalStatus status, double value, string method, int iterations, int evaluations, double error, NumericalErrorKind kind, double residual, List<IterationRecord> history, NumericalTolerance tolerance, string? diagnostic = null)
        => new(status, value, method, iterations, evaluations, error, kind, residual, [.. history], tolerance, diagnostic);

    public static NumericalOutcome<double> Stopped(Exception exception, string method, Probe probe, List<IterationRecord> history, NumericalTolerance tolerance, double last)
        => exception switch
        {
            BudgetExceededException => Result(NumericalStatus.EvaluationLimit, last, method, history.Count, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The evaluation limit was reached before the tolerance was met."),
            NonFiniteValueException nonFinite => Result(NumericalStatus.NonFinite, last, method, history.Count, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, $"The function was not finite at {nonFinite.At:G17}."),
            _ => throw exception
        };

    public static string? Validate(NumericalTolerance tolerance, NumericalBudget budget)
        => !tolerance.IsValid ? "The tolerance must be finite, non-negative and not zero in both parts."
        : !budget.IsValid ? "The budget must allow at least one iteration and one evaluation."
        : null;
}
