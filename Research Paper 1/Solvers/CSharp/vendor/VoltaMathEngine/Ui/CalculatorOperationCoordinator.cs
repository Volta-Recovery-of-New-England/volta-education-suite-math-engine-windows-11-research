using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Ui;

public sealed record CalculatorOperationResult(
    long RequestId,
    bool Applied,
    bool IsStale,
    bool IsCanceled,
    ApplicationEvaluation? Evaluation);

/// <summary>
/// Owns calculator-specific sequencing while delegating execution and cancellation to the shared adapter.
/// </summary>
public sealed class CalculatorOperationCoordinator : IDisposable
{
    private readonly ICalculatorExecutionAdapter _adapter;
    private readonly object _gate = new();
    private CancellationTokenSource? _activeCancellation;
    private long _nextRequestId;
    private long _activeRequestId;
    private bool _disposed;

    public CalculatorOperationCoordinator(ICalculatorExecutionAdapter adapter) => _adapter = adapter ?? throw new ArgumentNullException(nameof(adapter));
    public bool IsBusy { get; private set; }

    public async Task<CalculatorOperationResult> SubmitAsync(string source, PrecisionSettings? precision = null, CancellationToken cancellationToken = default)
    {
        var context = precision is null ? null : new EvaluationContext(EvaluationIntent.Exact, precision.Digits, 0);
        return await SubmitCoreAsync(source, context, cancellationToken).ConfigureAwait(false);
    }

    public Task<CalculatorOperationResult> SubmitAsync(string source, EvaluationContext context, CancellationToken cancellationToken = default) =>
        SubmitCoreAsync(source, context ?? throw new ArgumentNullException(nameof(context)), cancellationToken);

    public Task<CalculatorOperationResult> SubmitAsync(string source, EvaluationContext context, SymbolTable symbols, CancellationToken cancellationToken = default) =>
        SubmitCoreAsync(source, context ?? throw new ArgumentNullException(nameof(context)), symbols ?? throw new ArgumentNullException(nameof(symbols)), cancellationToken);

    public Task<CalculatorOperationResult> SubmitAsync(string source, EvaluationContext context, SymbolTable symbols, SymbolBindingScope? bindings, CancellationToken cancellationToken = default) =>
        SubmitCoreAsync(source, context ?? throw new ArgumentNullException(nameof(context)), symbols ?? throw new ArgumentNullException(nameof(symbols)), bindings, cancellationToken);

    private Task<CalculatorOperationResult> SubmitCoreAsync(string source, EvaluationContext? context, CancellationToken cancellationToken) =>
        SubmitCoreAsync(source, context, null, null, cancellationToken);

    private async Task<CalculatorOperationResult> SubmitCoreAsync(string source, EvaluationContext? context, SymbolTable? symbols, CancellationToken cancellationToken)
        => await SubmitCoreAsync(source, context, symbols, null, cancellationToken).ConfigureAwait(false);

    private async Task<CalculatorOperationResult> SubmitCoreAsync(string source, EvaluationContext? context, SymbolTable? symbols, SymbolBindingScope? bindings, CancellationToken cancellationToken)
    {
        ArgumentNullException.ThrowIfNull(source);
        CancellationTokenSource requestCancellation;
        long requestId;
        lock (_gate)
        {
            ObjectDisposedException.ThrowIf(_disposed, this);
            _activeCancellation?.Cancel();
            _activeCancellation?.Dispose();
            requestCancellation = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            _activeCancellation = requestCancellation;
            requestId = ++_nextRequestId;
            _activeRequestId = requestId;
            IsBusy = true;
        }

        try
        {
            var evaluation = context is null
                ? await _adapter.ExecuteAsync(source, cancellationToken: requestCancellation.Token).ConfigureAwait(false)
                : symbols is null
                    ? await _adapter.ExecuteAsync(source, context, requestCancellation.Token).ConfigureAwait(false)
                    : bindings is null
                        ? await _adapter.ExecuteAsync(source, context, symbols, requestCancellation.Token).ConfigureAwait(false)
                        : await _adapter.ExecuteAsync(source, context, symbols, bindings, requestCancellation.Token).ConfigureAwait(false);
            lock (_gate)
            {
                var stale = requestId != _activeRequestId;
                if (stale) return new(requestId, false, true, false, null);
                IsBusy = false;
                return new(requestId, true, false, false, evaluation);
            }
        }
        catch (OperationCanceledException) when (requestCancellation.IsCancellationRequested)
        {
            lock (_gate)
            {
                var stale = requestId != _activeRequestId;
                if (!stale) IsBusy = false;
                return new(requestId, false, stale, true, null);
            }
        }
        finally
        {
            lock (_gate)
            {
                if (ReferenceEquals(_activeCancellation, requestCancellation)) _activeCancellation = null;
                if (requestId == _activeRequestId) IsBusy = false;
            }
            requestCancellation.Dispose();
        }
    }

    /// <summary>Runs a named symbolic operation on the input synchronously; it does not take part in request sequencing.</summary>
    public SymbolicResult Invoke(string operation, string source, SymbolicContext? context = null) => _adapter.Invoke(operation, source, context);

    /// <summary>Reports whether the operation can run on the input, without running it.</summary>
    public VoltaMathEngine.Substrate.CapabilityIntrospection Introspect(string operation, string? source = null) => _adapter.Introspect(operation, source);

    public void Cancel()
    {
        lock (_gate) _activeCancellation?.Cancel();
    }

    public void Reset()
    {
        lock (_gate)
        {
            _activeCancellation?.Cancel();
            _activeCancellation?.Dispose();
            _activeCancellation = null;
            _activeRequestId = ++_nextRequestId;
            IsBusy = false;
        }
    }

    public void Dispose()
    {
        lock (_gate)
        {
            if (_disposed) return;
            _disposed = true;
            _activeCancellation?.Cancel();
            _activeCancellation?.Dispose();
            _activeCancellation = null;
            IsBusy = false;
        }
    }
}
