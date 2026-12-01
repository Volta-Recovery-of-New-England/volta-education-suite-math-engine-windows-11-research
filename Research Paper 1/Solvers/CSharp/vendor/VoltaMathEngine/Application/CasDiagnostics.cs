namespace VoltaMathEngine.Application;

public enum CasDiagnosticCode
{
    UnsupportedOperation,
    InvalidArgumentDomain,
    AmbiguousBranch,
    UnmetAssumption,
    ResourceExhaustion,
    NonConvergence,
    InvariantFailure,
    DomainContradiction,
    TransformationNotEquivalent,
    IncompleteSearch,
    SingularJacobian,
    NoBracket,
    MultipleRootSuspected
}

public static class CasDiagnostics
{
    public static VoltaError Create(CasDiagnosticCode code, string correlationId, string? technicalReference = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(correlationId);
        var (safeMessage, recoverable, severity, recovery) = code switch
        {
            CasDiagnosticCode.UnsupportedOperation => ("This mathematical operation is not supported.", false, ErrorSeverity.Information, RecoveryAction.None),
            CasDiagnosticCode.InvalidArgumentDomain => ("The input is outside the requested mathematical domain.", false, ErrorSeverity.Warning, RecoveryAction.None),
            CasDiagnosticCode.AmbiguousBranch => ("The result depends on a branch choice that was not determined.", false, ErrorSeverity.Warning, RecoveryAction.None),
            CasDiagnosticCode.UnmetAssumption => ("The result requires an assumption that has not been established.", false, ErrorSeverity.Information, RecoveryAction.None),
            CasDiagnosticCode.ResourceExhaustion => ("The mathematical operation reached its configured effort limit.", true, ErrorSeverity.Warning, RecoveryAction.Retry),
            CasDiagnosticCode.NonConvergence => ("The mathematical operation did not converge.", true, ErrorSeverity.Warning, RecoveryAction.Retry),
            CasDiagnosticCode.InvariantFailure => ("The mathematical result failed an internal consistency check.", false, ErrorSeverity.Error, RecoveryAction.None),
            CasDiagnosticCode.DomainContradiction => ("The conditions on this problem rule out every value.", false, ErrorSeverity.Information, RecoveryAction.None),
            CasDiagnosticCode.TransformationNotEquivalent => ("A step only implied the next equation, so each answer was checked against the original.", false, ErrorSeverity.Information, RecoveryAction.None),
            CasDiagnosticCode.IncompleteSearch => ("Only part of the possible values was searched, so other solutions may exist.", true, ErrorSeverity.Warning, RecoveryAction.Retry),
            CasDiagnosticCode.SingularJacobian => ("The system has no unique local solution at this point.", false, ErrorSeverity.Warning, RecoveryAction.None),
            CasDiagnosticCode.NoBracket => ("No interval was found where the sign changes.", false, ErrorSeverity.Information, RecoveryAction.None),
            CasDiagnosticCode.MultipleRootSuspected => ("A repeated root may be present, so this root is less certain than it looks.", false, ErrorSeverity.Warning, RecoveryAction.None),
            _ => throw new ArgumentOutOfRangeException(nameof(code))
        };
        return new(VoltaErrorCategory.Math, StableCode(code), safeMessage, correlationId, recoverable, severity, recovery, technicalReference);
    }

    public static string StableCode(CasDiagnosticCode code) => code switch
    {
        CasDiagnosticCode.UnsupportedOperation => "cas.unsupported-operation",
        CasDiagnosticCode.InvalidArgumentDomain => "cas.invalid-argument-domain",
        CasDiagnosticCode.AmbiguousBranch => "cas.ambiguous-branch",
        CasDiagnosticCode.UnmetAssumption => "cas.unmet-assumption",
        CasDiagnosticCode.ResourceExhaustion => "cas.resource-exhaustion",
        CasDiagnosticCode.NonConvergence => "cas.non-convergence",
        CasDiagnosticCode.InvariantFailure => "cas.invariant-failure",
        CasDiagnosticCode.DomainContradiction => "cas.domain-contradiction",
        CasDiagnosticCode.TransformationNotEquivalent => "cas.transformation-not-equivalent",
        CasDiagnosticCode.IncompleteSearch => "cas.incomplete-search",
        CasDiagnosticCode.SingularJacobian => "cas.singular-jacobian",
        CasDiagnosticCode.NoBracket => "cas.no-bracket",
        CasDiagnosticCode.MultipleRootSuspected => "cas.multiple-root-suspected",
        _ => throw new ArgumentOutOfRangeException(nameof(code))
    };
}
