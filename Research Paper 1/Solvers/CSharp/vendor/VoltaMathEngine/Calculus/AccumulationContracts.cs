using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>A function defined by accumulating an integrand from a fixed lower limit: A(x) = integral from a to x of f(t) dt.</summary>
public sealed record AccumulationRequest(ExpressionNode Integrand, string IntegrationVariable, ExpressionNode Lower, string Variable, CalculusInterval Domain)
{
    public static AccumulationRequest Create(ExpressionNode integrand, string integrationVariable, ExpressionNode lower, string variable, CalculusInterval domain)
    {
        ArgumentNullException.ThrowIfNull(integrand);
        ArgumentNullException.ThrowIfNull(lower);
        ArgumentNullException.ThrowIfNull(domain);
        ArgumentException.ThrowIfNullOrWhiteSpace(integrationVariable);
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        if (integrationVariable == variable) throw new ArgumentException("The variable of integration must differ from the variable of the accumulation function.");
        if (Ex.Mentions(lower, integrationVariable) || Ex.Mentions(lower, variable)) throw new ArgumentException("The fixed lower limit must be a constant.");
        if (!domain.IsBounded) throw new ArgumentException("The accumulation domain must be bounded so continuity can be established over a closed range.");
        return new(integrand, integrationVariable, lower, variable, domain);
    }
}

/// <summary>
/// An accumulation function with its closed form when one exists, its derivative, and the first part of the fundamental theorem recorded with each hypothesis.
/// The theorem is cited only when every hypothesis is verified; the derivative is nevertheless checked directly against the integrand.
/// </summary>
public sealed record AccumulationResult(
    CalculusStatus Status,
    AccumulationRequest Request,
    ExpressionNode? ClosedForm,
    ExpressionNode? Derivative,
    bool DerivativeMatchesIntegrand,
    IntervalContinuityResult Continuity,
    AntiderivativeResult? Antiderivative,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && ClosedForm is not null;
    public bool TheoremCited => Theorems.Any(static t => t.IsApplicable);

    /// <summary>The accumulation as an unevaluated object when no closed form was found.</summary>
    public ExpressionNode ToExpression()
        => ClosedForm ?? new BoundExpression("integral", Request.IntegrationVariable, Request.Integrand, Request.Lower, Ex.Sym(Request.Variable));
}

/// <summary>d/dx of the integral from g(x) to h(x) of f(t) dt, by the chain rule applied to the accumulation: f(h) h' - f(g) g'.</summary>
public sealed record VariableLimitDerivative(
    CalculusStatus Status,
    ExpressionNode Integrand,
    string IntegrationVariable,
    string Variable,
    ExpressionNode? LowerLimit,
    ExpressionNode? UpperLimit,
    ExpressionNode? Derivative,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    bool CheckedAgainstClosedForm,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Derivative is not null;
    public bool TheoremCited => Theorems.Any(static t => t.IsApplicable);
}

/// <summary>A point inside the range at which the integrand equals its average. Located numerically and checked; never claimed to be the only such point.</summary>
public sealed record MeanValuePoint(double At, double IntegrandValue, double Residual);

public sealed record AverageValueResult(
    CalculusStatus Status,
    ExpressionNode Integrand,
    string Variable,
    ExpressionNode Lower,
    ExpressionNode Upper,
    ExpressionNode? Average,
    double? AverageApproximation,
    ImmutableArray<MeanValuePoint> MeanValuePoints,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Average is not null;
    public bool TheoremCited => Theorems.Any(static t => t.IsApplicable);
}

/// <summary>Net change of a quantity from its rate, and the total magnitude of change when the rate changes sign.</summary>
public sealed record NetChangeResult(
    CalculusStatus Status,
    ExpressionNode Rate,
    string Variable,
    ExpressionNode Lower,
    ExpressionNode Upper,
    ExpressionNode? Net,
    double? NetApproximation,
    double? TotalMagnitude,
    ImmutableArray<double> SignChanges,
    bool SignChangesComplete,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Net is not null;
}

public enum AccumulationRowBasis { ClosedForm, Numerical, Unavailable }

public sealed record AccumulationRow(double At, ExpressionNode? Exact, double? Value, double? Error, AccumulationRowBasis Basis, string Note);

public sealed record AccumulationTable(AccumulationRequest Request, ImmutableArray<AccumulationRow> Rows, bool AllAvailable);

/// <summary>A worked explanation of one fundamental-theorem statement. The theorem is named only when it applies.</summary>
public sealed record FundamentalTheoremExplanation(string Part, bool TheoremNamed, string? TheoremName, ImmutableArray<string> Lines, ImmutableArray<TheoremPrerequisite> Prerequisites);
