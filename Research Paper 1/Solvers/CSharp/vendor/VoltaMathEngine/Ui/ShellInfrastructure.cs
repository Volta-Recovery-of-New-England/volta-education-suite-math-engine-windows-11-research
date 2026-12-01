namespace VoltaMathEngine.Ui;

public enum RouteState { Available, Restricted, Unavailable }
public sealed record RouteDefinition
{
    public RouteDefinition(string id, Func<object?, object> resolve, Func<bool>? canResolve = null)
    {
        Id = id?.Trim() ?? throw new ArgumentNullException(nameof(id));
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("Route identity is required.", nameof(id));
        Resolve = resolve ?? throw new ArgumentNullException(nameof(resolve)); CanResolve = canResolve;
    }
    public string Id { get; }
    public Func<object?, object> Resolve { get; }
    public Func<bool>? CanResolve { get; }
}

public sealed record RouteResult(bool IsSuccess, object? View, string? Reason)
{
    public static RouteResult Success(object view) => new(true, view, null);
    public static RouteResult Failure(string reason) => new(false, null, reason);
}

public sealed class ViewRouter
{
    private readonly Dictionary<string, RouteDefinition> _routes = new(StringComparer.Ordinal);
    private readonly HashSet<IDisposable> _ownedViews = [];
    public string? CurrentRoute { get; private set; }
    public void Register(RouteDefinition route) { ArgumentNullException.ThrowIfNull(route); if (!_routes.TryAdd(route.Id, route)) throw new InvalidOperationException("The route is already registered."); }
    public RouteResult Navigate(string routeId, object? parameter = null)
    {
        if (!_routes.TryGetValue(routeId, out var route)) return RouteResult.Failure("route.unknown");
        if (route.CanResolve is not null && !route.CanResolve()) return RouteResult.Failure("route.unavailable");
        object view;
        try { view = route.Resolve(parameter); } catch (Exception) { return RouteResult.Failure("route.failed"); }
        if (view is IDisposable disposable) _ownedViews.Add(disposable);
        CurrentRoute = route.Id;
        return RouteResult.Success(view);
    }
    public void DisposeViews() { foreach (var view in _ownedViews) view.Dispose(); _ownedViews.Clear(); CurrentRoute = null; }
}

public enum OverlayKind { Dialog, Sheet, Popover, Progress, Error }
public sealed record OverlayRequest(string Id, OverlayKind Kind, bool IsBlocking, object? Content = null);
public sealed record OverlayResult(string Id, bool Confirmed, object? Value = null);
public sealed class OverlayHost
{
    private readonly List<(OverlayRequest Request, TaskCompletionSource<OverlayResult> Completion)> _stack = [];
    public IReadOnlyList<OverlayRequest> Active => _stack.Select(item => item.Request).ToArray();
    public async Task<OverlayResult> ShowAsync(OverlayRequest request, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (string.IsNullOrWhiteSpace(request.Id)) throw new ArgumentException("Overlay identity is required.", nameof(request));
        var completion = new TaskCompletionSource<OverlayResult>(TaskCreationOptions.RunContinuationsAsynchronously);
        _stack.Add((request, completion));
        using var registration = cancellationToken.Register(() => Complete(completion, confirmed: false));
        return await completion.Task.ConfigureAwait(false);
    }
    public bool Complete(string id, bool confirmed, object? value = null)
    {
        var index = _stack.FindLastIndex(item => StringComparer.Ordinal.Equals(item.Request.Id, id));
        if (index < 0) return false;
        var item = _stack[index]; _stack.RemoveAt(index); item.Completion.TrySetResult(new(id, confirmed, value)); return true;
    }
    private bool Complete(TaskCompletionSource<OverlayResult> completion, bool confirmed, object? value = null)
    {
        var index = _stack.FindLastIndex(item => ReferenceEquals(item.Completion, completion));
        if (index < 0) return false;
        var item = _stack[index]; _stack.RemoveAt(index); item.Completion.TrySetResult(new(item.Request.Id, confirmed, value)); return true;
    }
    public bool Escape() => _stack.Count > 0 && Complete(_stack[^1].Request.Id, false);
}

public sealed record UiCommandDescriptor(string Id, string Label, string? Icon, string? Shortcut, Func<bool> CanExecute, Func<CancellationToken, Task<PipelineCommandResult>> Execute);
public sealed record PipelineCommandResult(bool IsSuccess, string? Message = null);
public sealed class UiCommandSurface
{
    private readonly Dictionary<string, UiCommandDescriptor> _commands = new(StringComparer.Ordinal);
    public void Register(UiCommandDescriptor command) { ArgumentNullException.ThrowIfNull(command); if (!_commands.TryAdd(command.Id, command)) throw new InvalidOperationException("The UI command is already registered."); }
    public IReadOnlyList<UiCommandDescriptor> Commands => _commands.Values.OrderBy(c => c.Id, StringComparer.Ordinal).ToArray();
    public bool CanExecute(string id) => _commands.TryGetValue(id, out var command) && command.CanExecute();
    public async Task<PipelineCommandResult> ExecuteAsync(string id, CancellationToken cancellationToken = default)
    {
        if (!_commands.TryGetValue(id, out var command)) return new(false, "command.unknown");
        if (!command.CanExecute()) return new(false, "command.unavailable");
        try { return await command.Execute(cancellationToken).ConfigureAwait(false); }
        catch (OperationCanceledException) { return new(false, "command.canceled"); }
        catch (Exception) { return new(false, "command.failed"); }
    }
}
