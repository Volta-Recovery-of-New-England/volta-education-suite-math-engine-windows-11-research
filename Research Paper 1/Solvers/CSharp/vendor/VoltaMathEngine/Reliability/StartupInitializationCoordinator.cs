namespace VoltaMathEngine.Reliability;

public enum InitializationState { Ready, Degraded, Failed }
public sealed record InitializationResult(InitializationState State, IReadOnlyList<string> Initialized, IReadOnlyList<string> Degraded, string? FailedStage);
public interface IInitializationStage
{
    string Id { get; }
    bool Optional { get; }
    Task InitializeAsync(CancellationToken cancellationToken);
    Task RollbackAsync(CancellationToken cancellationToken);
}

public sealed class StartupInitializationCoordinator
{
    public async Task<InitializationResult> RunAsync(IEnumerable<IInitializationStage> stages, CancellationToken cancellationToken = default)
    {
        var initialized = new List<IInitializationStage>();
        var degraded = new List<string>();
        foreach (var stage in stages ?? throw new ArgumentNullException(nameof(stages)))
        {
            try { await stage.InitializeAsync(cancellationToken); initialized.Add(stage); }
            catch
            {
                if (stage.Optional) { degraded.Add(stage.Id); continue; }
                foreach (var completed in initialized.AsEnumerable().Reverse()) { try { await completed.RollbackAsync(CancellationToken.None); } catch { } }
                return new(InitializationState.Failed, [], degraded, stage.Id);
            }
        }
        return new(degraded.Count == 0 ? InitializationState.Ready : InitializationState.Degraded, initialized.Select(stage => stage.Id).ToArray(), degraded, null);
    }
}
