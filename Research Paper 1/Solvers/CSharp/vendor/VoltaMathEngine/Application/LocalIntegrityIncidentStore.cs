using System.Text.Json;

namespace VoltaMathEngine.Application;

public sealed record LocalIntegrityIncident(string IncidentId, string SessionId, string PolicyId, DateTimeOffset CreatedAt, IReadOnlyList<RestrictionIntegrityEvent> Events, IntegrityEventDisposition Disposition = IntegrityEventDisposition.Open)
{
    public LocalIntegrityIncident Validate()
    {
        if (string.IsNullOrWhiteSpace(IncidentId) || string.IsNullOrWhiteSpace(SessionId) || string.IsNullOrWhiteSpace(PolicyId) || Events is null || Events.Count is 0 or > 32 || Events.Any(eventRecord => eventRecord is null))
            throw new ArgumentException("Integrity incident identity or event count is invalid.");
        foreach (var eventRecord in Events) eventRecord.Validate();
        return this;
    }
}

public sealed record LocalIntegrityIncidentLoadResult(IReadOnlyList<LocalIntegrityIncident> Incidents, bool IsCorrupt, string? Diagnostic);

public sealed class LocalIntegrityIncidentStore(string directory, int maximumIncidents = 64)
{
    private readonly string _path = Path.Combine(directory ?? throw new ArgumentNullException(nameof(directory)), "integrity-incidents.json");
    private readonly object _gate = new();

    public LocalIntegrityIncidentLoadResult Load()
    {
        lock (_gate)
        {
            if (!File.Exists(_path)) return new([], false, null);
            try
            {
                var incidents = JsonSerializer.Deserialize<List<LocalIntegrityIncident>>(File.ReadAllText(_path)) ?? [];
                foreach (var incident in incidents)
                {
                    if (incident is null)
                        throw new ArgumentException("Integrity incident record is null.");
                    incident.Validate();
                }
                return new(incidents, false, null);
            }
            catch (Exception error) when (error is JsonException or ArgumentException or IOException)
            {
                return new([], true, "integrity incident storage is corrupt");
            }
        }
    }

    public bool Append(RestrictionIntegrityEvent eventRecord)
    {
        eventRecord.Validate();
        lock (_gate)
        {
            var loaded = Load();
            if (loaded.IsCorrupt) return false;
            var incidents = loaded.Incidents.ToList();
            var index = incidents.FindIndex(incident => incident.SessionId == eventRecord.SessionId && incident.PolicyId == eventRecord.PolicyId);
            if (index >= 0)
            {
                var current = incidents[index];
                incidents[index] = current with { Events = current.Events.Append(eventRecord).TakeLast(32).ToArray() };
            }
            else incidents.Add(new(CreateIncidentId(eventRecord.SessionId, eventRecord.PolicyId), eventRecord.SessionId, eventRecord.PolicyId, eventRecord.Timestamp, [eventRecord]));
            incidents = incidents.TakeLast(Math.Max(1, maximumIncidents)).ToList();
            try
            {
                Directory.CreateDirectory(Path.GetDirectoryName(_path)!);
                File.WriteAllText(_path, JsonSerializer.Serialize(incidents));
                return true;
            }
            catch (IOException) { return false; }
            catch (UnauthorizedAccessException) { return false; }
        }
    }

    private static string CreateIncidentId(string sessionId, string policyId) => $"{sessionId.Length}:{sessionId}{policyId.Length}:{policyId}";
}
