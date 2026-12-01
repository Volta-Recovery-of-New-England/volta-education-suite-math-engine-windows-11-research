using System.Text.Json;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Application;

public sealed class NoteEmbedLifecycle
{
    public NoteReference Freeze(NoteReference reference, string snapshot, DateTimeOffset capturedAt, NoteSnapshotMetadata? metadata = null)
    {
        reference.Validate();
        if (reference.State != NoteReferenceState.Linked) throw new InvalidOperationException("Only a linked reference can be explicitly converted to a frozen snapshot.");
        if (string.IsNullOrWhiteSpace(snapshot)) throw new ArgumentException("A frozen reference requires snapshot content.", nameof(snapshot));
        metadata ??= new NoteSnapshotMetadata("provider-snapshot", "unspecified", "unspecified", "unspecified", "unspecified", reference.SourceRevision);
        return reference with { State = NoteReferenceState.FrozenSnapshot, Snapshot = snapshot, CapturedAt = capturedAt, SnapshotMetadata = metadata.Validate() };
    }
    public NoteReference Break(NoteReference reference)
    {
        reference.Validate();
        if (reference.State == NoteReferenceState.FrozenSnapshot) throw new InvalidOperationException("A frozen snapshot cannot be silently converted to a broken reference.");
        return reference with { State = NoteReferenceState.BrokenReference };
    }
}

public sealed class NoteLiveCalculationGate
{
    public void Accept(string blockId, long expectedRevision, long currentRevision, IReadOnlyDictionary<string, string> expectedDependencies, IReadOnlyDictionary<string, string> currentDependencies)
    {
        if (string.IsNullOrWhiteSpace(blockId) || expectedRevision < 1 || currentRevision < 1) throw new ArgumentException("Calculation identity and revisions are required.");
        ArgumentNullException.ThrowIfNull(expectedDependencies); ArgumentNullException.ThrowIfNull(currentDependencies);
        if (expectedRevision != currentRevision) throw new InvalidOperationException("A background calculation result is stale and cannot update the note.");
        foreach (var item in expectedDependencies)
            if (!currentDependencies.TryGetValue(item.Key, out var current) || !current.Equals(item.Value, StringComparison.Ordinal)) throw new InvalidOperationException("A background calculation result is stale and cannot update the note.");
    }
}

public sealed class NotesCalculationService(IMathApplicationService applicationService)
{
    private readonly IMathApplicationService _applicationService = applicationService ?? throw new ArgumentNullException(nameof(applicationService));
    public NoteCalculationState Evaluate(string blockId, string canonicalInput, EvaluationContext context, NoteCalculationMode mode = NoteCalculationMode.Historical, IReadOnlyDictionary<string, string>? dependencies = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId); ArgumentException.ThrowIfNullOrWhiteSpace(canonicalInput); ArgumentNullException.ThrowIfNull(context);
        var evaluation = _applicationService.Evaluate(canonicalInput, context);
        var result = JsonSerializer.Serialize(evaluation);
        var state = new NoteCalculationState(blockId, canonicalInput, JsonSerializer.Serialize(context), result, "math-application-service", mode, dependencies ?? new Dictionary<string, string>(), CanonicalResult: evaluation.Evaluation?.Value?.ToString(), Diagnostic: evaluation.Parse.Diagnostic ?? evaluation.Evaluation?.Diagnostic);
        return state.Validate();
    }
    public NoteCalculationAttempt TryEvaluate(string blockId, string canonicalInput, EvaluationContext context, NoteCalculationMode mode = NoteCalculationMode.Historical, IReadOnlyDictionary<string, string>? dependencies = null, CancellationToken cancellationToken = default)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId);
        try
        {
            cancellationToken.ThrowIfCancellationRequested();
            var calculation = Evaluate(blockId, canonicalInput, context, mode, dependencies);
            cancellationToken.ThrowIfCancellationRequested();
            var outcome = string.IsNullOrWhiteSpace(calculation.Diagnostic) ? NoteCalculationOutcome.Completed : NoteCalculationOutcome.Failed;
            return new NoteCalculationAttempt(blockId, outcome, outcome == NoteCalculationOutcome.Completed ? calculation : null, calculation.Diagnostic).Validate();
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
            return new NoteCalculationAttempt(blockId, NoteCalculationOutcome.Cancelled, Diagnostic: "calculation-cancelled-before-publication").Validate();
        }
        catch (Exception exception)
        {
            return new NoteCalculationAttempt(blockId, NoteCalculationOutcome.Failed, Diagnostic: exception.Message).Validate();
        }
    }
    public string CanonicalResult(NoteCalculationState calculation)
    {
        ArgumentNullException.ThrowIfNull(calculation); calculation.Validate();
        return !string.IsNullOrWhiteSpace(calculation.CanonicalResult) ? calculation.CanonicalResult : throw new InvalidOperationException("The calculation has no canonical reusable value.");
    }
    public NoteCalculationState Reevaluate(NoteCalculationState previous, EvaluationContext context)
    {
        previous.Validate();
        var next = Evaluate(previous.BlockId, previous.CanonicalInput, context, previous.Mode, previous.DependencyRevisions);
        return next with { EvaluationRevision = checked(previous.EvaluationRevision + 1) };
    }
}

public interface INoteEmbedProvider
{
    string ProviderId { get; }
    bool CanResolve(string sourceObjectId);
    NoteEmbedState Resolve(NoteEmbedState requested);
}

public sealed class DelegateNoteEmbedProvider(string providerId, Func<string, bool> canResolve, Func<NoteEmbedState, NoteEmbedState> resolve) : INoteEmbedProvider
{
    public string ProviderId { get; } = string.IsNullOrWhiteSpace(providerId) ? throw new ArgumentException("Provider identity is required.", nameof(providerId)) : providerId;
    private readonly Func<string, bool> _canResolve = canResolve ?? throw new ArgumentNullException(nameof(canResolve));
    private readonly Func<NoteEmbedState, NoteEmbedState> _resolve = resolve ?? throw new ArgumentNullException(nameof(resolve));
    public bool CanResolve(string sourceObjectId) => !string.IsNullOrWhiteSpace(sourceObjectId) && _canResolve(sourceObjectId);
    public NoteEmbedState Resolve(NoteEmbedState requested) { ArgumentNullException.ThrowIfNull(requested); return _resolve(requested); }
}

public sealed class NoteEmbedResolver(IEnumerable<INoteEmbedProvider> providers)
{
    private readonly IReadOnlyList<INoteEmbedProvider> _providers = (providers ?? throw new ArgumentNullException(nameof(providers))).ToArray();
    public NoteEmbedState Resolve(NoteEmbedState requested)
    {
        requested.Validate();
        if (requested.Reference.State == NoteReferenceState.FrozenSnapshot) return requested;
        foreach (var provider in _providers)
            if (provider.CanResolve(requested.Reference.SourceObjectId)) return provider.Resolve(requested).Validate();
        return requested with { Reference = requested.Reference with { State = NoteReferenceState.ProviderUnavailable } };
    }
}
