namespace VoltaMathEngine.Application;

public sealed class NotesProgressionGate
{
    private static readonly NoteVerificationEvidenceKind[] RequiredEvidence =
    [
        NoteVerificationEvidenceKind.SemanticPreservation,
        NoteVerificationEvidenceKind.RoundTrip,
        NoteVerificationEvidenceKind.ReferenceIntegrity,
        NoteVerificationEvidenceKind.Recovery,
        NoteVerificationEvidenceKind.CrossPage,
        NoteVerificationEvidenceKind.UserInterface
    ];

    /// <summary>
    /// Builds the complete progression manifest, including any failing observations, without gating on the outcome.
    /// Callers that need a pass/fail decision use <see cref="Verify"/> or the manifest's own
    /// <see cref="NotesVerificationManifest.Passed"/> and <see cref="NotesVerificationManifest.Failures"/>.
    /// </summary>
    public NotesVerificationManifest Evaluate(NotesAcceptanceResult acceptance, NotesFeatureMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(acceptance); ArgumentNullException.ThrowIfNull(matrix);
        acceptance.Validate(); matrix.Validate();
        var observationArray = new NoteVerificationObservation[acceptance.Observations.Count + matrix.BlockProfiles.Count];
        var observationIndex = 0;
        foreach (var observation in acceptance.Observations) observationArray[observationIndex++] = observation;
        foreach (var profile in matrix.BlockProfiles)
            observationArray[observationIndex++] = new NoteVerificationObservation($"profile:{profile.Kind}", $"support:{profile.Kind}", "block kind has explicit semantic support profile", profile.PreservesCanonicalContent && profile.HasRoundTripCoverage);
        var evidenceKinds = new HashSet<NoteVerificationEvidenceKind>(RequiredEvidence.Length);
        foreach (var observation in observationArray) evidenceKinds.Add(observation.EvidenceKind);
        foreach (var required in RequiredEvidence)
            if (!evidenceKinds.Contains(required)) throw new InvalidOperationException("Notes progression requires semantic, round-trip, reference, recovery, cross-page, and user-interface evidence.");
        return new NotesVerificationManifest("notes-progression", observationArray).Validate();
    }

    public NotesVerificationManifest Verify(NotesAcceptanceResult acceptance, NotesFeatureMatrix matrix) => Evaluate(acceptance, matrix).RequirePassing();
}
