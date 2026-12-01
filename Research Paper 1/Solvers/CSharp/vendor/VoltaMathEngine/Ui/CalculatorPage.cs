using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Formulas;

namespace VoltaMathEngine.Ui;

public enum CalculatorHistoryReuseKind { Input, Result }

public sealed record CalculatorHistoryEntry(
    string Source,
    ApplicationEvaluation Evaluation,
    MathRendererResult? Rendering,
    long Sequence = 0,
    DateTimeOffset Timestamp = default,
    EvaluationContext? Context = null,
    string? ParsedCanonicalForm = null,
    string? Diagnostic = null,
    string? Provenance = null)
{
    public bool IsSuccessful => Evaluation.Evaluation?.IsSuccess == true
        || (Evaluation.Symbolic?.IsSuccess == true && Evaluation.Assignment?.IsAssignment != true && Evaluation.FunctionDefinition?.IsDefinition != true);
    public bool IsFailed => !IsSuccessful;

    /// <summary>The stable address of this entry's result, so other surfaces can point at it without relying on list position.</summary>
    public VoltaMathEngine.Substrate.CompositeResultReference ResultReference
        => new(CalculatorPage.ResultReferenceTypeId, Sequence.ToString(System.Globalization.CultureInfo.InvariantCulture), [CalculatorPage.ResultComponent]);
}

public sealed record CalculatorPageState(
    string CurrentEntry,
    ApplicationEvaluation? LastEvaluation,
    MathRendererResult? LastRendering,
    IReadOnlyList<CalculatorHistoryEntry> History,
    string? ContextSummary,
    string? FormulaReferenceId = null)
{
    public bool CanSubmit => !string.IsNullOrWhiteSpace(CurrentEntry);
    public bool IsUsable => true;
}

/// <summary>
/// Composes the existing application, input, navigation, command, and rendering contracts
/// into calculator-specific presentation state. It does not own mathematical infrastructure.
/// </summary>
public sealed class CalculatorPage : IDisposable
{
    public const string RouteId = "calculator";
    public const string ResultReferenceTypeId = "calculator.history";
    public const string ResultComponent = "result";

    /// <summary>Resolves a result reference against this page's history; a cleared or trimmed entry is a typed refusal.</summary>
    public VoltaMathEngine.Substrate.SubstrateDiagnostic ResolveResultReference(VoltaMathEngine.Substrate.CompositeResultReference reference)
    {
        ArgumentNullException.ThrowIfNull(reference);
        if (reference.TypeId != ResultReferenceTypeId)
            return new(VoltaMathEngine.Substrate.SubstrateRefusalKind.UnknownIdentifier, reference.TypeId, "This page does not own results of this type.");
        if (!_history.Any(entry => entry.ResultReference.ResultId == reference.ResultId))
            return new(VoltaMathEngine.Substrate.SubstrateRefusalKind.UnknownIdentifier, reference.ResultId, "The referenced result is no longer in the history.");
        return reference.ComponentPath.Count == 1 && reference.ComponentPath[0] == ResultComponent
            ? VoltaMathEngine.Substrate.SubstrateDiagnostic.None
            : new(VoltaMathEngine.Substrate.SubstrateRefusalKind.UnknownIdentifier, reference.Key, "The referenced component is not part of the result.");
    }

    private readonly ICalculatorExecutionAdapter _executionAdapter;
    private readonly IMathRenderer? _renderer;
    private readonly MathInputController _input;
    private readonly List<CalculatorHistoryEntry> _history = [];
    private readonly CalculatorOperationCoordinator _operations;
    private long _nextHistorySequence;
    private bool _disposed;

    public CalculatorPage(IMathApplicationService applicationService, IMathRenderer? renderer = null, MathInputController? input = null, SymbolTable? symbols = null)
        : this(new CalculatorExecutionAdapter(applicationService), renderer, input, symbols)
    {
    }

    public CalculatorPage(ICalculatorExecutionAdapter executionAdapter, IMathRenderer? renderer = null, MathInputController? input = null, SymbolTable? symbols = null)
    {
        _executionAdapter = executionAdapter ?? throw new ArgumentNullException(nameof(executionAdapter));
        _renderer = renderer;
        _input = input ?? new MathInputController();
        Symbols = symbols ?? new SymbolTable();
        _operations = new CalculatorOperationCoordinator(_executionAdapter);
        State = new(string.Empty, null, null, [], null);
    }

    public MathInputController Input => _input;
    public SymbolTable Symbols { get; }
    public MathTemplateInsertionService Templates { get; } = new();
    public EvaluationContext EvaluationContext { get; private set; } = new();
    public CalculatorPageState State { get; private set; }
    public void SetEvaluationContext(EvaluationContext context) => EvaluationContext = (context ?? throw new ArgumentNullException(nameof(context))).Validate();

    public void Register(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router);
        ArgumentNullException.ThrowIfNull(navigation);
        navigation.SetRouteAvailability(RouteId, NavigationAvailability.Available);
        router.Register(new RouteDefinition(RouteId, _ => this));
    }

    public RouteResult Open(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router);
        ArgumentNullException.ThrowIfNull(navigation);
        var result = router.Navigate(RouteId);
        if (result.IsSuccess) navigation.Open(RouteId);
        return result;
    }

    public void SetEntry(string entry, int caret = -1)
    {
        _input.SetText(entry ?? string.Empty, caret);
        State = State with { CurrentEntry = _input.Text, FormulaReferenceId = null };
    }

    public void InsertFormulaReference(FormulaLibraryEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        SetEntry(entry.CanonicalSource);
        State = State with { FormulaReferenceId = entry.Id };
    }

    /// <summary>The entry as the last submit actually evaluated it when a single letter before a bracket was read as a product, otherwise null.</summary>
    public string? ProductSource { get; private set; }

    public ApplicationEvaluation Submit(double availableWidth = 640, double scale = 1)
    {
        var source = _input.Text;
        var evaluation = _executionAdapter.Execute(source, EvaluationContext, Symbols, CreateHistoryReferenceScope());
        // "x(-5)" parses as a call of a function named x. When no such function exists, a single-letter name before a bracket is a product.
        if (evaluation.Parse.IsSuccess && evaluation.Evaluation is { IsSuccess: false, Diagnostic: { } diagnostic } && diagnostic.StartsWith("Function '", StringComparison.Ordinal) && diagnostic.Contains(" is not supported", StringComparison.Ordinal)
            && System.Text.RegularExpressions.Regex.Replace(source, @"(?<![A-Za-z0-9_'])([A-Za-z])(\s*)\(", "$1*(") is var product && product != source
            && _executionAdapter.Execute(product, EvaluationContext, Symbols, CreateHistoryReferenceScope()) is var product2 && product2.Parse.IsSuccess && (product2.Evaluation?.IsSuccess == true || product2.Symbolic is { IsSuccess: true }))
        { evaluation = product2; ProductSource = product; }
        else ProductSource = null;
        MathRendererResult? rendering = null;
        if (evaluation.Parse.IsSuccess && evaluation.Parse.Expression is not null && _renderer is not null)
        {
            rendering = _renderer.Render(new(evaluation.Parse.Expression, evaluation.Evaluation, null, availableWidth, scale));
        }

        _history.Add(CreateHistoryEntry(source, evaluation, rendering));
        TrimHistory();
        State = State with
        {
            CurrentEntry = source,
            LastEvaluation = evaluation,
            LastRendering = rendering,
            History = _history.ToArray(),
            ContextSummary = FormatContextSummary(evaluation)
        };
        return evaluation;
    }

    public async Task<CalculatorOperationResult> SubmitAsync(double availableWidth = 640, double scale = 1, CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var source = _input.Text;
        var operation = await _operations.SubmitAsync(source, EvaluationContext, Symbols, CreateHistoryReferenceScope(), cancellationToken).ConfigureAwait(false);
        if (!operation.Applied || operation.Evaluation is null) return operation;

        var evaluation = operation.Evaluation;
        MathRendererResult? rendering = null;
        if (evaluation.Parse.IsSuccess && evaluation.Parse.Expression is not null && _renderer is not null)
            rendering = _renderer.Render(new(evaluation.Parse.Expression, evaluation.Evaluation, null, availableWidth, scale));
        _history.Add(CreateHistoryEntry(source, evaluation, rendering));
        TrimHistory();
        State = State with { LastEvaluation = evaluation, LastRendering = rendering, History = _history.ToArray(), ContextSummary = FormatContextSummary(evaluation) };
        return operation with { Evaluation = evaluation };
    }

    private string FormatContextSummary(ApplicationEvaluation evaluation)
    {
        var resultContext = evaluation.Evaluation?.Context ?? EvaluationContext;
        var display = resultContext.DisplayPrecision is null ? string.Empty : $"; display {resultContext.DisplayPrecision}";
        var angle = resultContext.AngleUnit == AngleUnit.Radians ? string.Empty : $"; angle {resultContext.AngleUnit}";
        var domain = resultContext.DomainPreference == EvaluationDomainPreference.Inferred ? string.Empty : $"; domain {resultContext.DomainPreference}";
        var branch = resultContext.BranchConvention == ComplexBranchConvention.Principal ? string.Empty : $"; branch {resultContext.BranchConvention}";
        return $"{resultContext.Intent}; precision {resultContext.RequestedPrecision}{display}{angle}{domain}{branch}";
    }

    private CalculatorHistoryEntry CreateHistoryEntry(string source, ApplicationEvaluation evaluation, MathRendererResult? rendering)
    {
        var sequence = ++_nextHistorySequence;
        var diagnostic = evaluation.Parse.Diagnostic
            ?? evaluation.Evaluation?.Diagnostic
            ?? evaluation.Symbolic?.Diagnostic
            ?? evaluation.Assignment?.Diagnostic
            ?? evaluation.FunctionDefinition?.Diagnostic;
        return new CalculatorHistoryEntry(
            source,
            evaluation,
            rendering,
            sequence,
            DateTimeOffset.UtcNow,
            evaluation.Evaluation?.Context ?? EvaluationContext,
            evaluation.Parse.Expression?.CanonicalForm,
            diagnostic,
            $"calculator-submission:{sequence}");
    }

    private SymbolBindingScope CreateHistoryReferenceScope()
    {
        var bindings = new List<KeyValuePair<string, VoltaMathEngine.Expressions.ExpressionNode>>();
        var successful = _history.Where(entry => entry.IsSuccessful).ToArray();
        foreach (var entry in successful)
        {
            var expression = entry.Evaluation.Evaluation?.Value is { } value
                ? new VoltaMathEngine.Expressions.NumericValueExpression(value)
                : entry.Evaluation.Symbolic?.Expression;
            if (expression is null) continue;
            bindings.Add(new($"Ans{entry.Sequence}", expression));
            if (entry == successful[^1]) bindings.Add(new("Ans", expression));
        }
        return bindings.Count == 0 ? SymbolBindingScope.Empty : SymbolBindingScope.Empty.CreateChild(bindings);
    }

    public bool ReuseHistory(long sequence, CalculatorHistoryReuseKind kind)
    {
        var entry = _history.FirstOrDefault(candidate => candidate.Sequence == sequence);
        if (entry is null) return false;
        var source = kind switch
        {
            CalculatorHistoryReuseKind.Input => entry.Source,
            CalculatorHistoryReuseKind.Result => SourceForResult(entry),
            _ => throw new ArgumentOutOfRangeException(nameof(kind))
        };
        if (source is null) return false;
        SetEntry(source);
        return true;
    }

    private static string? SourceForResult(CalculatorHistoryEntry entry)
    {
        var resultExpression = entry.Evaluation.Evaluation?.Value is { } value
            ? new VoltaMathEngine.Expressions.NumericValueExpression(value)
            : entry.Evaluation.Symbolic?.Expression;
        if (resultExpression is null) return null;
        try { return VoltaMathEngine.Expressions.ExpressionSourceSerializer.Serialize(resultExpression); }
        catch (NotSupportedException) { return entry.Source; }
    }

    /// <summary>The most entries kept in the history; the oldest are dropped first. Unbounded by default.</summary>
    public int MaximumHistoryEntries
    {
        get;
        set
        {
            ArgumentOutOfRangeException.ThrowIfNegative(value);
            field = value;
            TrimHistory();
            State = State with { History = _history.ToArray() };
        }
    } = int.MaxValue;

    private void TrimHistory()
    {
        var excess = _history.Count - MaximumHistoryEntries;
        if (excess > 0) _history.RemoveRange(0, excess);
    }

    public void Cancel() => _operations.Cancel();

    public void ClearHistory()
    {
        _history.Clear();
        State = State with { LastEvaluation = null, LastRendering = null, History = [], ContextSummary = null };
    }

    public void ResetSession()
    {
        _operations.Reset();
        Symbols.Clear();
        _history.Clear();
        _nextHistorySequence = 0;
        _input.SetText(string.Empty);
        State = new(string.Empty, null, null, [], null);
    }

    public void Dispose()
    {
        if (_disposed) return;
        _disposed = true;
        _operations.Dispose();
    }
}
