using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public enum MathPresentationMode { Linear, MathPrint }
public enum MathPresentationEditStatus { Applied, InvalidSource, Conflict }
public sealed record MathPresentationSnapshot(ExpressionNode Expression, string LinearSource, MathPresentationMode Mode, long SourceRevision);
public sealed record MathPresentationEditResult(MathPresentationEditStatus Status, MathPresentationSnapshot Snapshot, string? Diagnostic = null);

/// <summary>Maintains one canonical expression while exposing linear and structured presentation views.</summary>
public sealed class MathPresentationSession
{
    private readonly MathExpressionParser _parser;
    private readonly CanonicalExpressionLayoutEngine _layout;
    private ExpressionNode _expression;
    private string _source;
    private long _sourceRevision;

    public MathPresentationSession(string source, MathPresentationMode mode = MathPresentationMode.Linear,
        MathExpressionParser? parser = null, CanonicalExpressionLayoutEngine? layout = null)
    {
        _parser = parser ?? new();
        _layout = layout ?? new();
        if (!Enum.IsDefined(mode)) throw new ArgumentOutOfRangeException(nameof(mode));
        var parsed = _parser.Parse(source ?? throw new ArgumentNullException(nameof(source)));
        if (!parsed.IsSuccess || parsed.Expression is null) throw new ArgumentException("Initial math source must parse successfully.", nameof(source));
        _expression = parsed.Expression;
        _source = ExpressionSourceSerializer.Serialize(_expression);
        Mode = mode;
    }

    public MathPresentationMode Mode { get; private set; }
    public MathPresentationSnapshot Snapshot() => new(_expression, _source, Mode, _sourceRevision);
    public void SetMode(MathPresentationMode mode) => Mode = Enum.IsDefined(mode) ? mode : throw new ArgumentOutOfRangeException(nameof(mode));
    public ExpressionLayoutResult RenderMathPrint(ExpressionLayoutOptions? options = null) => _layout.Layout(_expression, options, _source);

    public MathPresentationEditResult EditLinear(string source, long expectedSourceRevision)
    {
        if (expectedSourceRevision != _sourceRevision) return new(MathPresentationEditStatus.Conflict, Snapshot(), "stale-source-revision");
        var parsed = _parser.Parse(source ?? throw new ArgumentNullException(nameof(source)));
        if (!parsed.IsSuccess || parsed.Expression is null) return new(MathPresentationEditStatus.InvalidSource, Snapshot(), parsed.Diagnostic);
        _expression = parsed.Expression;
        _source = ExpressionSourceSerializer.Serialize(_expression);
        _sourceRevision++;
        Mode = MathPresentationMode.Linear;
        return new(MathPresentationEditStatus.Applied, Snapshot());
    }

    public MathPresentationEditResult EditStructured(ExpressionNode expression, long expectedSourceRevision)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expectedSourceRevision != _sourceRevision) return new(MathPresentationEditStatus.Conflict, Snapshot(), "stale-source-revision");
        var nextSource = ExpressionSourceSerializer.Serialize(expression);
        var parsed = _parser.Parse(nextSource);
        if (!parsed.IsSuccess || parsed.Expression is null || parsed.Expression.CanonicalForm != expression.CanonicalForm)
            return new(MathPresentationEditStatus.InvalidSource, Snapshot(), parsed.Diagnostic ?? "structured-expression-round-trip-failed");
        _expression = expression;
        _source = nextSource;
        _sourceRevision++;
        Mode = MathPresentationMode.MathPrint;
        return new(MathPresentationEditStatus.Applied, Snapshot());
    }
}

/// <summary>Per-instance presentation preference. It does not modify expression or shared user settings.</summary>
public sealed class MathPrintPreference(bool enabled = true)
{
    public bool IsEnabled { get; private set; } = enabled;
    public void Set(bool enabled) => IsEnabled = enabled;
    public MathPresentationMode ResolveMode() => IsEnabled ? MathPresentationMode.MathPrint : MathPresentationMode.Linear;
}
