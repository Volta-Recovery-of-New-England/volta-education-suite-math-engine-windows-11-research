using System.Globalization;
using System.Text;
using System.Text.Json;
using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Ach;

/// <summary>The model as the ACH layer sees it. One call returns text or null; the router decides what the text may do.</summary>
public interface IAchModel
{
    Task<string?> CompleteAsync(string prompt, int maxTokens, CancellationToken cancellationToken);
}

/// <summary>Adapts a registered provider to <see cref="IAchModel"/>. Every call is counted so tests can prove when no model was used.</summary>
public sealed class ProviderAchModel(IModelProvider provider, string modelId) : IAchModel
{
    public int Calls { get; private set; }
    public string ModelId => modelId;

    public async Task<string?> CompleteAsync(string prompt, int maxTokens, CancellationToken cancellationToken)
    {
        Calls++;
        var result = await provider.InferAsync(new InferenceRequest(modelId, [prompt], 0, maxTokens), cancellationToken).ConfigureAwait(false);
        return result.IsSuccess ? result.Value!.Text : null;
    }
}

public interface IAchNavigator
{
    void Navigate(AchRedirect redirect);
}

public enum AchBlockerKind { None, LaterGroup, NotPlanned, Unsupported }

public sealed record AchCandidate(string CapabilityId, double Confidence);

/// <summary>
/// A typed result the application acts on. A redirect is only produced for listed, executable capabilities. A line disclosing that a model chose
/// the target is present exactly when a model chose it.
/// </summary>
public sealed record AchRedirect(string? CapabilityId, string? Destination, bool ModelOriginated, string? DisclosureLine, IReadOnlyList<AchCandidate> Candidates, AchBlockerKind Blocker, string? BlockerDetail, bool NeedsChoice)
{
    public bool IsNavigable => CapabilityId is not null && Blocker == AchBlockerKind.None && !NeedsChoice;
}

public sealed record AchMisrouteEntry(DateTimeOffset At, string Utterance, string? ChosenId, string? CorrectedId);

/// <summary>An opt-in local record of routes the user overrode. Nothing is written unless it has been enabled, and it never leaves the machine.</summary>
public sealed class AchMisrouteLog(string path)
{
    public bool Enabled { get; set; }

    public bool Record(AchMisrouteEntry entry)
    {
        if (!Enabled) return false;
        Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(path))!);
        File.AppendAllText(path, JsonSerializer.Serialize(entry) + Environment.NewLine, Encoding.UTF8);
        return true;
    }
}

/// <summary>Resolves an utterance to a capability: deterministic matching first, a model only when matching cannot decide, and never a model-invented target.</summary>
public sealed partial class AchRouter(AchCapabilityCatalog catalog, AchThresholds thresholds, IAchModel? model = null)
{
    /// <summary>Shown when a model rather than matching chose the destination.</summary>
    public const string ModelRedirectDisclosure = "A language model picked this destination from your request. Pick a different one if it is not what you meant.";

    public int ModelCalls { get; private set; }

    public async Task<AchRedirect> RouteAsync(string utterance, CancellationToken cancellationToken = default)
    {
        var intent = AchIntent.From(utterance);
        var scored = Score(intent.Utterance);
        var best = scored.FirstOrDefault();
        var second = scored.Skip(1).FirstOrDefault();
        if (best is not null && best.Confidence >= thresholds.ConfidenceFloor && (second is null || best.Confidence - second.Confidence >= thresholds.PlausibilityMargin) && intent.Ambiguities.Count == 0)
            return Build(best.CapabilityId, [best], modelOriginated: false);

        if (model is not null && intent.Utterance.Length > 0)
        {
            ModelCalls++;
            var reply = await model.CompleteAsync(BuildPrompt(intent.Utterance), thresholds.RoutingMaxTokens, cancellationToken).ConfigureAwait(false);
            var proposed = ParseModelReply(reply);
            if (proposed.Count > 0)
            {
                var top = proposed[0];
                var close = proposed.Where(p => top.Confidence - p.Confidence < thresholds.PlausibilityMargin).Take(thresholds.MaxCandidates).ToList();
                if (top.Confidence >= thresholds.ConfidenceFloor && close.Count == 1) return Build(top.CapabilityId, [top], modelOriginated: true);
                return Choice([.. proposed.Take(thresholds.MaxCandidates)], modelOriginated: true);
            }
        }
        var fallback = scored.Take(thresholds.MaxCandidates).ToList();
        return fallback.Count == 0 ? new(null, null, false, null, [], AchBlockerKind.None, null, false) : Choice(fallback, modelOriginated: false);
    }

    /// <summary>The user picked something other than the proposed route. The override is final and is recorded only if logging was enabled.</summary>
    public AchRedirect Override(string capabilityId, string utterance, AchRedirect previous, AchMisrouteLog? log = null)
    {
        log?.Record(new(DateTimeOffset.UtcNow, utterance, previous.CapabilityId, capabilityId));
        return Build(capabilityId, [new(capabilityId, 1.0)], modelOriginated: false);
    }

    /// <summary>When a computation failed, the failure kind decides whether the answer is a redirect or a blocker.</summary>
    public AchRedirect ClassifyFailure(string failureKind, string? providerGroup = null) => failureKind switch
    {
        "provider-missing" => new(null, null, false, null, [], AchBlockerKind.LaterGroup, providerGroup ?? "a later group", false),
        "not-planned" => new(null, null, false, null, [], AchBlockerKind.NotPlanned, "not planned for this major update", false),
        _ => new(null, null, false, null, [], AchBlockerKind.Unsupported, failureKind, false)
    };

    private AchRedirect Build(string id, IReadOnlyList<AchCandidate> candidates, bool modelOriginated)
    {
        var feasibility = catalog.Preflight(id, out var detail);
        var capability = catalog.Find(id);
        if (capability is null) return new(null, null, modelOriginated, null, [], AchBlockerKind.Unsupported, "unlisted", false);
        var blocker = feasibility switch
        {
            AchFeasibility.ProviderGated => AchBlockerKind.LaterGroup,
            AchFeasibility.Unsupported => capability.PlannedForMajorUpdate ? AchBlockerKind.Unsupported : AchBlockerKind.NotPlanned,
            _ => AchBlockerKind.None
        };
        if (blocker != AchBlockerKind.None) return new(null, null, modelOriginated, null, candidates, blocker, detail, false);
        return new(capability.Id, capability.Destination, modelOriginated, modelOriginated ? ModelRedirectDisclosure : null, candidates, AchBlockerKind.None, detail, false);
    }

    private static AchRedirect Choice(IReadOnlyList<AchCandidate> candidates, bool modelOriginated)
        => new(null, null, modelOriginated, modelOriginated ? ModelRedirectDisclosure : null, candidates, AchBlockerKind.None, null, true);

    private List<AchCandidate> Score(string utterance)
    {
        var words = Tokens(utterance);
        var results = new List<AchCandidate>();
        foreach (var capability in catalog.Capabilities)
        {
            var hits = capability.Keywords.Count(keyword => keyword.Contains(' ') ? utterance.Contains(keyword, StringComparison.OrdinalIgnoreCase) : words.Contains(keyword.ToLowerInvariant()));
            if (hits == 0) continue;
            results.Add(new(capability.Id, Math.Min(0.98, 0.55 + 0.2 * hits)));
        }
        return [.. results.OrderByDescending(static r => r.Confidence).ThenBy(static r => r.CapabilityId, StringComparer.Ordinal)];
    }

    private static HashSet<string> Tokens(string text) => [.. text.ToLowerInvariant().Split([' ', ',', '.', '?', '!', ';', ':', '(', ')'], StringSplitOptions.RemoveEmptyEntries)];

    private string BuildPrompt(string utterance)
        => "Choose which of these capabilities the request needs. Reply only with lines of the form id=<capability id>;confidence=<0 to 1>, best first, at most "
           + thresholds.MaxCandidates.ToString(CultureInfo.InvariantCulture) + " lines. Use only the listed IDs.\n" + catalog.ProjectForModel() + "\nRequest: " + utterance;

    /// <summary>Keeps only lines that name a listed capability with a number in range. Anything else the model says is discarded.</summary>
    [System.Text.RegularExpressions.GeneratedRegex(@"[A-Za-z0-9_-]+")]
    private static partial System.Text.RegularExpressions.Regex IdentifierToken();

    internal List<AchCandidate> ParseModelReply(string? reply)
    {
        var found = new List<AchCandidate>();
        if (string.IsNullOrWhiteSpace(reply)) return found;
        foreach (var line in reply.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries))
        {
            // Models drift from the exact form ("graph2d:Plot a 2D graph;confidence=0.8"), so the first listed ID before a confidence value is taken.
            // An ID that is not listed, or a value outside 0 to 1, still discards the line.
            var marker = line.IndexOf("confidence=", StringComparison.OrdinalIgnoreCase);
            if (marker < 0) continue;
            var id = IdentifierToken().Matches(line[..marker]).Select(static m => m.Value).FirstOrDefault(catalog.Lists);
            if (id is null || found.Any(f => f.CapabilityId.Equals(id, StringComparison.OrdinalIgnoreCase))) continue;
            if (!double.TryParse(line[(marker + 11)..].Trim().TrimEnd('.', ',', ';', '`', '*', ')'), NumberStyles.Float, CultureInfo.InvariantCulture, out var confidence) || confidence is < 0 or > 1) continue;
            found.Add(new(catalog.Find(id)!.Id, confidence));
        }
        return [.. found.OrderByDescending(static f => f.Confidence)];
    }
}
