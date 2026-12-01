namespace VoltaMathEngine.Graphing;

public sealed class Graph3DSamplingCoordinator : IDisposable
{
    private readonly Dictionary<Graph3DMathematicalSamplingKey, object> _cache = [];
    private readonly Dictionary<Graph3DMathematicalSamplingKey, object> _resultCache = [];
    private readonly Dictionary<string, (long Generation, CancellationTokenSource Cancellation)> _active = new(StringComparer.Ordinal);
    private readonly Dictionary<string, long> _generations = new(StringComparer.Ordinal);
    private readonly object _gate = new();
    private bool _disposed;
    public bool TryGet<T>(Graph3DMathematicalSamplingKey key, out T? result) where T : class
    {
        lock (_gate) if (_cache.TryGetValue(key, out var cached) && cached is T typed) { result = typed; return true; }
        result = null; return false;
    }
    public void Store<T>(Graph3DMathematicalSamplingKey key, T result) where T : class { ArgumentNullException.ThrowIfNull(result); lock (_gate) _cache[key] = result; }

    // Explicit user-triggered cancellation (a "Cancel" button), as opposed to the
    // implicit supersession that already happens when a newer request for the same
    // object arrives. Returns true if there was an in-flight request to cancel.
    public bool CancelActive(string objectId)
    {
        lock (_gate)
        {
            if (!_active.TryGetValue(objectId, out var active)) return false;
            active.Cancellation.Cancel();
            return true;
        }
    }
    /// <summary>Cancels every in-flight request, whatever object it is for. Returns true if there was one.</summary>
    public bool CancelAll()
    {
        lock (_gate)
        {
            foreach (var active in _active.Values) active.Cancellation.Cancel();
            return _active.Count > 0;
        }
    }
    public async Task<Graph3DGenerationResult<T>> RequestAsync<T>(Graph3DMathematicalSamplingKey key, Func<CancellationToken, Graph3DGenerationResult<T>> work, CancellationToken cancellationToken = default) where T : class
    {
        ArgumentNullException.ThrowIfNull(work); if (string.IsNullOrWhiteSpace(key.ObjectId) || key.SourceRevision < 0) throw new ArgumentException("A 3D sampling request requires a stable object identity and revision.", nameof(key));
        lock (_gate) if (_resultCache.TryGetValue(key, out var cachedResult) && cachedResult is Graph3DGenerationResult<T> complete) return complete with { IsCurrent = true };
        if (TryGet<T>(key, out var cached) && cached is not null) return new(cached, [], key.SourceRevision, true);
        CancellationTokenSource source; long generation;
        lock (_gate)
        {
            ThrowIfDisposed(); if (_active.TryGetValue(key.ObjectId, out var previous)) previous.Cancellation.Cancel(); generation = _generations.GetValueOrDefault(key.ObjectId) + 1; _generations[key.ObjectId] = generation; source = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken); _active[key.ObjectId] = (generation, source);
        }
        try
        {
            var result = await Task.Run(() => work(source.Token), source.Token).ConfigureAwait(false);
            lock (_gate)
            {
                if (!_active.TryGetValue(key.ObjectId, out var active) || active.Generation != generation) return new(null, [new(GraphDiagnosticKind.StaleResult, "graph3d.stale-result", "A newer 3D sampling request superseded this result.")], key.SourceRevision, false, result.Evidence, result.DomainIntersection);
                if (result.Geometry is not null) _cache[key] = result.Geometry; _resultCache[key] = result;
                RemoveEarlierRevisions(key);
            }
            return new(result.Geometry, result.Diagnostics, key.SourceRevision, true, result.Evidence, result.DomainIntersection);
        }
        catch (OperationCanceledException) when (source.IsCancellationRequested)
        {
            return new(null, [new(GraphDiagnosticKind.StaleResult, "graph3d.canceled", "The 3D sampling request was canceled or superseded.")], key.SourceRevision, false);
        }
        catch (Exception error) when (error is ArgumentException or InvalidOperationException)
        {
            return new(null, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.object-local-failure", error.Message)], key.SourceRevision, true);
        }
        catch (Exception error) when (error is not OperationCanceledException)
        {
            return new(null, [new(GraphDiagnosticKind.EvaluationFailure, "graph3d.object-local-failure", error.Message)], key.SourceRevision, true);
        }
        finally
        {
            lock (_gate) if (_active.TryGetValue(key.ObjectId, out var active) && active.Generation == generation) _active.Remove(key.ObjectId);
            source.Dispose();
        }
    }
    /// <summary>
    /// Drops an object's results from revisions before the one just committed. A revision only moves forward, so nothing asks
    /// for those keys again, and each one holds a whole mesh. Other domains and detail profiles of the same revision stay.
    /// </summary>
    private void RemoveEarlierRevisions(Graph3DMathematicalSamplingKey committed)
    {
        foreach (var key in _cache.Keys.Where(key => key.ObjectId == committed.ObjectId && key.SourceRevision < committed.SourceRevision).ToArray()) _cache.Remove(key);
        foreach (var key in _resultCache.Keys.Where(key => key.ObjectId == committed.ObjectId && key.SourceRevision < committed.SourceRevision).ToArray()) _resultCache.Remove(key);
    }
    public void InvalidateObject(string objectId, long? minimumRevision = null)
    {
        lock (_gate)
        {
            _generations[objectId] = _generations.GetValueOrDefault(objectId) + 1;
            if (_active.TryGetValue(objectId, out var active)) { active.Cancellation.Cancel(); _active.Remove(objectId); }
            foreach (var key in _cache.Keys.Where(key => key.ObjectId == objectId && (minimumRevision is null || key.SourceRevision < minimumRevision)).ToArray()) _cache.Remove(key);
            foreach (var key in _resultCache.Keys.Where(key => key.ObjectId == objectId && (minimumRevision is null || key.SourceRevision < minimumRevision)).ToArray()) _resultCache.Remove(key);
        }
    }
    public void Clear() { lock (_gate) { foreach (var active in _active.Values) { active.Cancellation.Cancel(); active.Cancellation.Dispose(); } _active.Clear(); _cache.Clear(); _resultCache.Clear(); } }
    public void Dispose() { lock (_gate) { if (_disposed) return; _disposed = true; foreach (var active in _active.Values) { active.Cancellation.Cancel(); active.Cancellation.Dispose(); } _active.Clear(); _cache.Clear(); _resultCache.Clear(); } }
    private void ThrowIfDisposed() { if (_disposed) throw new ObjectDisposedException(nameof(Graph3DSamplingCoordinator)); }
}
