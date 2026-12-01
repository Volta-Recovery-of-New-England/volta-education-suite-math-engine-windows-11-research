using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record MathInputParserResult(bool IsCurrent, MathInputSnapshot Snapshot)
{
    public ParseResult ParseResult => Snapshot.ParseResult;
    public ExpressionNode? Expression => ParseResult.Expression;
}

public sealed class MathInputParserIntegration : IDisposable
{
    private readonly MathInputController _input;
    private readonly Func<string, CancellationToken, Task<ParseResult>> _parse;
    private CancellationTokenSource? _active;
    private bool _disposed;

    public MathInputParserIntegration(MathInputController input, Func<string, CancellationToken, Task<ParseResult>>? parse = null)
    {
        _input = input ?? throw new ArgumentNullException(nameof(input));
        _parse = parse ?? ((text, _) => Task.FromResult(new MathExpressionParser().Parse(text)));
    }

    public MathInputSnapshot? Current { get; private set; }
    public ExpressionNode? CurrentExpression => Current?.ParseResult.Expression;

    public async Task<MathInputParserResult> ParseLatestAsync(CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var requested = _input.Snapshot();
        using var operation = new CancellationTokenSource();
        var previous = Interlocked.Exchange(ref _active, operation);
        previous?.Cancel();
        using var linked = CancellationTokenSource.CreateLinkedTokenSource(operation.Token, cancellationToken);
        try
        {
            var parse = await _parse(requested.Text, linked.Token).ConfigureAwait(false);
            var isCurrent = requested.Revision == _input.Snapshot().Revision && !operation.IsCancellationRequested;
            if (!isCurrent) return new(false, requested);
            var current = requested with { ParseResult = parse };
            Current = current;
            return new(true, current);
        }
        catch (OperationCanceledException) when (operation.IsCancellationRequested)
        {
            return new(false, requested);
        }
        finally
        {
            Interlocked.CompareExchange(ref _active, null, operation);
        }
    }

    public void Dispose()
    {
        if (_disposed) return;
        _disposed = true;
        Interlocked.Exchange(ref _active, null)?.Cancel();
    }
}
