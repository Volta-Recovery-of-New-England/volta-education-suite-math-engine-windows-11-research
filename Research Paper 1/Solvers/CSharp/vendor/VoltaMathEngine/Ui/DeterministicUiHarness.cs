namespace VoltaMathEngine.Ui;

public sealed record UiControlSnapshot(string AutomationId, bool IsVisible, bool IsEnabled, string? Value);

public sealed class DeterministicUiHarness : IDisposable
{
    private readonly Dictionary<string, UiControlSnapshot> _controls = new(StringComparer.Ordinal);
    private bool _disposed;
    public bool IsRunning => !_disposed;
    public IReadOnlyList<UiControlSnapshot> Controls => _controls.Values.OrderBy(control => control.AutomationId, StringComparer.Ordinal).ToArray();
    public void RegisterControl(UiControlSnapshot control)
    {
        ThrowIfDisposed();
        if (control is null || string.IsNullOrWhiteSpace(control.AutomationId)) throw new ArgumentException("A UI control requires an automation ID.", nameof(control));
        if (!_controls.TryAdd(control.AutomationId, control)) throw new InvalidOperationException($"UI control '{control.AutomationId}' is already registered.");
    }
    public UiControlSnapshot Find(string automationId)
    {
        ThrowIfDisposed();
        if (!_controls.TryGetValue(automationId, out var control)) throw new KeyNotFoundException($"UI control '{automationId}' was not found.");
        return control;
    }
    public void SetValue(string automationId, string value)
    {
        ThrowIfDisposed();
        var control = Find(automationId);
        if (!control.IsEnabled) throw new InvalidOperationException($"UI control '{automationId}' is disabled.");
        _controls[automationId] = control with { Value = value };
    }
    public void Invoke(string automationId, Action action)
    {
        ThrowIfDisposed();
        var control = Find(automationId);
        if (!control.IsVisible || !control.IsEnabled) throw new InvalidOperationException($"UI control '{automationId}' cannot be invoked.");
        action?.Invoke();
    }
    public void Reset()
    {
        ThrowIfDisposed();
        foreach (var control in _controls.Values.ToArray()) _controls[control.AutomationId] = control with { Value = null };
    }
    public void Dispose()
    {
        if (_disposed) return;
        _controls.Clear();
        _disposed = true;
    }
    private void ThrowIfDisposed()
    {
        if (_disposed) throw new ObjectDisposedException(nameof(DeterministicUiHarness));
    }
}
