using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>How an antiderivative was checked. A symbolic identity is proof; a numerical spot check is secondary evidence and is labelled as such.</summary>
public enum AntiderivativeVerificationMethod { None, SymbolicIdentity, NumericalSpotCheck }

/// <summary>The outcome of differentiating a returned antiderivative and comparing it with the integrand. Unverified results are never reported as exact.</summary>
public sealed record AntiderivativeVerification(bool Verified, AntiderivativeVerificationMethod Method, DerivativeVerification? Numerical, string? Reason)
{
    public static AntiderivativeVerification NotAttempted(string reason) => new(false, AntiderivativeVerificationMethod.None, null, reason);
}

/// <summary>The +C of an indefinite integral. On a domain with more than one connected piece the constant may differ on each piece.</summary>
public sealed record IntegrationConstant(string Name, bool PerConnectedComponent)
{
    public static IntegrationConstant Default(bool perComponent) => new("C", perComponent);
}

/// <summary>
/// An indefinite integral result: an antiderivative expression with its constant family, the conditions it is valid under, the strategies that were
/// tried and the one that produced it, and the outcome of differentiating it back to the integrand. Failure to find an antiderivative is
/// <see cref="CalculusStatus.Unevaluated"/>, which is not a claim that none exists in elementary terms.
/// </summary>
public sealed record AntiderivativeResult(
    CalculusStatus Status,
    ExpressionNode Integrand,
    string Variable,
    ExpressionNode Antiderivative,
    IntegrationConstant Constant,
    ImmutableArray<DomainCondition> Conditions,
    ImmutableArray<CalculusRuleStep> Steps,
    ImmutableArray<string> AttemptedStrategies,
    string? SelectedStrategy,
    AntiderivativeVerification Verification,
    ImmutableArray<ExpressionNode> Residuals,
    string? Diagnostic = null)
{
    /// <summary>True when the whole integrand was integrated and the result was verified by differentiation.</summary>
    public bool IsExact => Status == CalculusStatus.Exact && Verification.Verified;

    /// <summary>The antiderivative plus the constant of integration.</summary>
    public ExpressionNode WithConstant => Status == CalculusStatus.Exact ? Ex.Add(Antiderivative, Ex.Sym(Constant.Name)) : Antiderivative;
}

/// <summary>Optional controls for the integrator. Explicit choices are tried before the automatic ones and are recorded as such.</summary>
public sealed record IntegrationOptions
{
    /// <summary>The most strategy invocations one request may spend. Reaching it ends the search as unevaluated.</summary>
    public int MaximumInvocations { get; init; } = 4000;

    /// <summary>The deepest nesting of recursive strategies.</summary>
    public int MaximumDepth { get; init; } = 6;

    /// <summary>An explicit substitution u(x) to try first.</summary>
    public ExpressionNode? Substitution { get; init; }

    /// <summary>An explicit integration-by-parts split to try first: the factor to differentiate and the factor to integrate.</summary>
    public (ExpressionNode U, ExpressionNode Dv)? Parts { get; init; }

    /// <summary>When false, strategies are tried but results are not differentiated back; used only by tests of the verifier itself.</summary>
    public bool VerifyResult { get; init; } = true;
}
