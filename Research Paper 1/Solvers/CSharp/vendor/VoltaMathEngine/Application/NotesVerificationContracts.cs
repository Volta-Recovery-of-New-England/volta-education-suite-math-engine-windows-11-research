using System.Text.Json;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Application;

public sealed record NoteVerificationObservation(string WorkflowId, string EvidenceId, string SemanticInvariant, bool Passed, NoteVerificationEvidenceKind EvidenceKind = NoteVerificationEvidenceKind.SemanticPreservation)
{
    public NoteVerificationObservation Validate() => string.IsNullOrWhiteSpace(WorkflowId) || string.IsNullOrWhiteSpace(EvidenceId) || string.IsNullOrWhiteSpace(SemanticInvariant) || !Enum.IsDefined(EvidenceKind) ? throw new ArgumentException("Notes verification observations require workflow, evidence, invariant identity, and supported evidence kind.") : this;
}

public sealed record NotesVerificationManifest(string ManifestId, IReadOnlyList<NoteVerificationObservation> Observations)
{
    [JsonIgnore]
    public IReadOnlyList<NoteVerificationObservation> Failures
    {
        get
        {
            if (Observations is null) return Array.Empty<NoteVerificationObservation>();
            List<NoteVerificationObservation>? failures = null;
            foreach (var observation in Observations)
                if (observation is { Passed: false }) (failures ??= new List<NoteVerificationObservation>()).Add(observation);
            return failures is null ? Array.Empty<NoteVerificationObservation>() : failures.ToArray();
        }
    }

    [JsonIgnore]
    public bool Passed
    {
        get
        {
            if (Observations is not { Count: > 0 }) return false;
            foreach (var observation in Observations)
                if (observation is not { Passed: true }) return false;
            return true;
        }
    }

    /// <summary>
    /// Checks that the manifest is structurally sound. A manifest that records failing observations is
    /// well-formed evidence, not an invalid manifest; use <see cref="RequirePassing"/> to gate on the result.
    /// </summary>
    public NotesVerificationManifest Validate()
    {
        if (string.IsNullOrWhiteSpace(ManifestId) || Observations is null || Observations.Count == 0) throw new ArgumentException("Notes verification manifests require observations.");
        var evidenceIds = new HashSet<string>(Observations.Count, StringComparer.Ordinal);
        foreach (var observation in Observations)
            if (observation is null || !evidenceIds.Add(observation.EvidenceId)) throw new ArgumentException("Notes verification evidence identities must be unique.");
        foreach (var observation in Observations) observation.Validate();
        return this;
    }

    /// <summary>
    /// Validates the manifest and refuses to advance when any observation failed, naming every failing invariant.
    /// </summary>
    public NotesVerificationManifest RequirePassing()
    {
        Validate();
        List<string>? failures = null;
        foreach (var observation in Observations)
            if (!observation.Passed) (failures ??= new List<string>()).Add($"{observation.WorkflowId}/{observation.EvidenceId} ({observation.SemanticInvariant})");
        if (failures is { Count: > 0 }) throw new InvalidOperationException($"Notes verification manifest '{ManifestId}' did not pass: {string.Join(", ", failures)}.");
        return this;
    }
}

public static class NotesVerificationManifestCodec
{
    private static readonly JsonSerializerOptions Options = new(JsonSerializerDefaults.General);
    public static string Serialize(NotesVerificationManifest manifest)
    {
        ArgumentNullException.ThrowIfNull(manifest);
        manifest.Validate();
        return JsonSerializer.Serialize(manifest, Options) + Environment.NewLine;
    }
    public static NotesVerificationManifest Deserialize(string json)
    {
        if (string.IsNullOrWhiteSpace(json)) throw new ArgumentException("Notes verification manifest content is required.", nameof(json));
        var manifest = JsonSerializer.Deserialize<NotesVerificationManifest>(json, Options) ?? throw new ArgumentException("Notes verification manifest content is invalid.", nameof(json));
        return manifest.Validate();
    }
}

public sealed record NotesAcceptanceResult(bool Passed, IReadOnlyList<NoteVerificationObservation> Observations)
{
    public NotesAcceptanceResult Validate()
    {
        if (Observations is null || Observations.Count == 0) throw new ArgumentException("Notes acceptance requires observations.");
        var allPassed = true;
        foreach (var observation in Observations)
        {
            if (observation is null) throw new ArgumentException("Notes acceptance requires observations.");
            observation.Validate();
            allPassed &= observation.Passed;
        }
        if (Passed != allPassed) throw new ArgumentException("Notes acceptance summary does not match its observations.");
        return this;
    }
}
