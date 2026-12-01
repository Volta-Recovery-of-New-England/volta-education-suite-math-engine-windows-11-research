namespace VoltaMathEngine.Numerics;

public enum NumericFailureKind { Parse, DivisionByZero, Domain, Undefined, Overflow, Unsupported, InvalidInput }
public sealed record EvaluationResult(NumericValue? Value, NumericFailureKind? FailureKind, string? Diagnostic, PrecisionSettings Precision, EvaluationContext? Context = null, bool? TruthValue = null)
{
    public bool IsSuccess => Value is not null && FailureKind is null;
    public static EvaluationResult Success(NumericValue value, PrecisionSettings precision, EvaluationContext? context = null, bool? truthValue = null) => new(value, null, null, precision, context, truthValue);
    public static EvaluationResult Failure(NumericFailureKind kind, string diagnostic, PrecisionSettings precision, EvaluationContext? context = null) => new(null, kind, diagnostic, precision, context);
}
