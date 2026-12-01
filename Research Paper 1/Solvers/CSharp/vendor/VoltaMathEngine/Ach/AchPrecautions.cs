using System.Text;
using System.Text.Json;

namespace VoltaMathEngine.Ach;

/// <summary>
/// The switch in front of every model call. AI is off by default, turning it off cancels whatever is running at once, and no model output is
/// produced in a session until the disclaimer for that session has been acknowledged.
/// </summary>
public sealed class AchAiGate
{
    /// <summary>Shown before the first model output of each session.</summary>
    public const string SessionDisclaimer = "AI explanations are written by a language model. They can be wrong, and they are not part of the verified answer. Every answer still comes from the exact engine.";

    private readonly object _gate = new();
    private CancellationTokenSource _running = new();

    public bool Enabled { get; private set; }
    public bool DisclaimerAcknowledged { get; private set; }
    public bool CanProduceAiOutput => Enabled && DisclaimerAcknowledged;

    public void SetEnabled(bool enabled)
    {
        lock (_gate)
        {
            Enabled = enabled;
            if (!enabled) CancelRunning();
        }
    }

    /// <summary>A new session starts without an acknowledgment, whatever the previous session did.</summary>
    public void BeginSession()
    {
        lock (_gate)
        {
            DisclaimerAcknowledged = false;
            CancelRunning();
        }
    }

    public void AcknowledgeDisclaimer() { lock (_gate) DisclaimerAcknowledged = true; }

    /// <summary>A token that is cancelled the moment AI is switched off, so work already started stops rather than finishing in the background.</summary>
    public CancellationToken Token { get { lock (_gate) return _running.Token; } }

    private void CancelRunning()
    {
        _running.Cancel();
        _running = new CancellationTokenSource();
    }
}

/// <summary>Which model produced an output: enough to reproduce or retire it. Serialises to JSON and back unchanged.</summary>
public sealed record AchModelProvenance(string ProviderId, string ModelId, string Tier, string License, string CatalogVersion, string CapabilityRevision, DateTimeOffset At)
{
    public string ToJson() => JsonSerializer.Serialize(this);
    public static AchModelProvenance? FromJson(string json) => JsonSerializer.Deserialize<AchModelProvenance>(json);
}

public sealed record AchReport(string Id, DateTimeOffset At, string Kind, string Excerpt, AchModelProvenance? Provenance);

/// <summary>A local list of outputs the user flagged. It is kept on the machine and is never sent anywhere.</summary>
public sealed class AchReportStore(string path)
{
    public void Add(AchReport report)
    {
        Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(path))!);
        File.AppendAllText(path, JsonSerializer.Serialize(report) + Environment.NewLine, Encoding.UTF8);
    }

    public IReadOnlyList<AchReport> ReadAll()
        => File.Exists(path) ? [.. File.ReadAllLines(path, Encoding.UTF8).Where(static l => l.Length > 0).Select(static l => JsonSerializer.Deserialize<AchReport>(l)).OfType<AchReport>()] : [];
}
