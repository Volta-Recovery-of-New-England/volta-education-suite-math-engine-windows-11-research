namespace VoltaMathEngine.Ach;

public enum AchHostState { NoModel, Unloaded, Loaded }

/// <summary>
/// Owns the model's lifetime. The model loads on first use, unloads after it has been idle for the manifest's idle period, and a job started
/// against one revision of the user's work is dropped if the work changes before it finishes. With no model installed the host says so once.
/// </summary>
public sealed class AchRuntimeHost(Func<IAchModel?> loader, AchAiGate gate, AchThresholds thresholds, Func<DateTimeOffset>? clock = null) : IAchModel
{
    /// <summary>Status for a machine without a model.</summary>
    public const string NoModelStatus = "No local AI model is installed, so AI features are turned off. Everything else works as usual.";

    private readonly Func<DateTimeOffset> _clock = clock ?? (static () => DateTimeOffset.UtcNow);
    private readonly object _gate = new();
    private readonly SemaphoreSlim _loading = new(1, 1);
    private IAchModel? _model;
    private bool _probedNone;
    private DateTimeOffset _probedAt;
    private static readonly TimeSpan RetryNoModelAfter = TimeSpan.FromSeconds(5);
    private bool _statusIssued;
    private DateTimeOffset _lastUse;
    private string _revision = "";
    private CancellationTokenSource _jobs = new();

    public int LoadCount { get; private set; }
    public int UnloadCount { get; private set; }

    public AchHostState State { get { lock (_gate) return _model is not null ? AchHostState.Loaded : _probedNone ? AchHostState.NoModel : AchHostState.Unloaded; } }

    /// <summary>The no-model status, returned the first time it is asked for and null afterwards, so the interface does not repeat it.</summary>
    public string? TakeStatus()
    {
        lock (_gate)
        {
            if (!_probedNone || _statusIssued) return null;
            _statusIssued = true;
            return NoModelStatus;
        }
    }

    /// <summary>Marks the user's work as changed. Jobs started against the old revision are cancelled and their results discarded.</summary>
    public void SetRevision(string revision)
    {
        lock (_gate)
        {
            if (_revision == revision) return;
            _revision = revision;
            _jobs.Cancel();
            _jobs = new CancellationTokenSource();
        }
    }

    /// <summary>Unloads the model if it has been idle long enough. Called by a timer in the application; takes the clock so tests need no waiting.</summary>
    public bool Tick()
    {
        lock (_gate)
        {
            if (_model is null || (_clock() - _lastUse).TotalSeconds < thresholds.IdleUnloadSeconds) return false;
            _model = null;
            UnloadCount++;
            return true;
        }
    }

    /// <summary>
    /// Runs the loader off the calling thread. It probes the local model server and blocks while it does, so running it on the interface thread
    /// froze the application, and holding the lock across it would have stalled every other caller as well.
    /// </summary>
    private async Task<bool> EnsureLoadedAsync(CancellationToken cancellationToken)
    {
        lock (_gate) if (!NeedsLoad()) return _model is not null;
        try { await _loading.WaitAsync(cancellationToken).ConfigureAwait(false); }
        catch (OperationCanceledException) { return false; }
        try
        {
            lock (_gate) if (!NeedsLoad()) return _model is not null;
            var loaded = await Task.Run(loader, CancellationToken.None).ConfigureAwait(false);
            lock (_gate)
            {
                _model = loaded;
                _probedNone = loaded is null;
                _probedAt = _clock();
                if (loaded is not null) LoadCount++;
                return loaded is not null;
            }
        }
        finally { _loading.Release(); }
    }

    /// <summary>A failed probe is retried a few seconds later, so a model server that was still starting does not turn AI off for the whole session.</summary>
    private bool NeedsLoad() => _model is null && (!_probedNone || _clock() - _probedAt >= RetryNoModelAfter);

    /// <summary>Loads the model if needed and returns the provider's ID for it, or null when no model is available or it does not name itself.</summary>
    public async Task<string?> ResolveModelIdAsync(CancellationToken cancellationToken)
    {
        if (!gate.CanProduceAiOutput || !await EnsureLoadedAsync(cancellationToken).ConfigureAwait(false)) return null;
        lock (_gate) return (_model as ProviderAchModel)?.ModelId;
    }

    public async Task<string?> CompleteAsync(string prompt, int maxTokens, CancellationToken cancellationToken)
    {
        if (!gate.CanProduceAiOutput) return null;
        // The revision is read before the load, so work that changes while the model is loading still discards this job.
        string revision;
        CancellationToken jobToken;
        var gateToken = gate.Token;
        lock (_gate)
        {
            revision = _revision;
            jobToken = _jobs.Token;
        }
        if (!await EnsureLoadedAsync(cancellationToken).ConfigureAwait(false)) return null;
        IAchModel? model;
        lock (_gate)
        {
            model = _model;
            if (model is null || _revision != revision) return null;
            _lastUse = _clock();
        }
        if (gateToken.IsCancellationRequested) return null;
        using var linked = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken, gateToken, jobToken);
        string? text;
        try { text = await model.CompleteAsync(prompt, maxTokens, linked.Token).ConfigureAwait(false); }
        catch (OperationCanceledException) { return null; }
        lock (_gate)
        {
            _lastUse = _clock();
            if (_revision != revision || linked.IsCancellationRequested) return null;
        }
        return text;
    }
}
