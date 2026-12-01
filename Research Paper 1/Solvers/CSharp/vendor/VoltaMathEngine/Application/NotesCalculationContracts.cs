namespace VoltaMathEngine.Application;

public enum NoteCalculationMode { Historical, LiveLinked }
public enum NoteCalculationOutcome { Completed, Failed, Cancelled }

public sealed record NoteCalculationAttempt(string BlockId, NoteCalculationOutcome Outcome, NoteCalculationState? Calculation = null, string? Diagnostic = null)
{
    public NoteCalculationAttempt Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || !Enum.IsDefined(Outcome)) throw new ArgumentException("Calculation attempts require stable block identity and supported outcome.");
        if (Outcome == NoteCalculationOutcome.Completed && Calculation is null) throw new ArgumentException("Completed calculation attempts require a calculation state.");
        if (Outcome != NoteCalculationOutcome.Completed && Calculation is not null) throw new ArgumentException("Unpublished calculation attempts cannot carry a calculation state.");
        if (Outcome != NoteCalculationOutcome.Completed && string.IsNullOrWhiteSpace(Diagnostic)) throw new ArgumentException("Unpublished calculation attempts require a diagnostic.");
        Calculation?.Validate();
        return this;
    }
}

public sealed record NoteCalculationState(
    string BlockId,
    string CanonicalInput,
    string EvaluationContext,
    string ResultEnvelope,
    string Provenance,
    NoteCalculationMode Mode = NoteCalculationMode.Historical,
    IReadOnlyDictionary<string, string>? DependencyRevisions = null,
    long EvaluationRevision = 1,
    string? CanonicalResult = null,
    string? Diagnostic = null)
{
    public NoteCalculationState Validate()
    {
        if (string.IsNullOrWhiteSpace(BlockId) || string.IsNullOrWhiteSpace(CanonicalInput) || string.IsNullOrWhiteSpace(EvaluationContext) || string.IsNullOrWhiteSpace(ResultEnvelope) || string.IsNullOrWhiteSpace(Provenance) || !Enum.IsDefined(Mode) || EvaluationRevision < 1) throw new ArgumentException("Calculation blocks require canonical input, context, result, provenance, supported mode, and revision.");
        if (DependencyRevisions is null) throw new ArgumentException("Calculation dependencies require stable identities and revisions.");
        foreach (var item in DependencyRevisions)
            if (string.IsNullOrWhiteSpace(item.Key) || string.IsNullOrWhiteSpace(item.Value)) throw new ArgumentException("Calculation dependencies require stable identities and revisions.");
        if (Mode == NoteCalculationMode.LiveLinked && DependencyRevisions.Count == 0) throw new ArgumentException("Live-linked calculations require at least one dependency.");
        return this;
    }
}
