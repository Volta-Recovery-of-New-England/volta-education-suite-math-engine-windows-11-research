using System.Security.Cryptography;
using System.Text;

namespace VoltaMathEngine.Ach;

public enum AchGuarantee { Exact, Numeric, Approximate, Explanatory }

public enum AchFeasibility { Available, AvailableWithConditions, ProviderGated, Unsupported }

/// <summary>One thing the engine can be asked to do, as the router is allowed to know it. The router may only name entries listed here.</summary>
public sealed record AchCapability(string Id, string Title, AchSupport Support, AchGuarantee Guarantee, IReadOnlyList<string> Keywords, string Destination, string? ProviderGroup = null, string? Condition = null, bool PlannedForMajorUpdate = true);

/// <summary>
/// The router's view of the manifest. Rebuilt from the same registrations, so a capability that is added, gated or removed changes the
/// revision and the next catalog cannot describe the old state.
/// </summary>
public sealed class AchCapabilityCatalog
{
    private readonly Dictionary<string, AchCapability> _byId;

    public AchCapabilityCatalog(IEnumerable<AchCapability> capabilities)
    {
        _byId = new(StringComparer.OrdinalIgnoreCase);
        foreach (var capability in capabilities)
        {
            if (string.IsNullOrWhiteSpace(capability.Id) || capability.Keywords.Count == 0) throw new ArgumentException("A capability needs an ID and keywords.");
            if (!_byId.TryAdd(capability.Id, capability)) throw new ArgumentException($"Capability '{capability.Id}' is listed twice.");
        }
        Revision = ComputeRevision(_byId.Values);
    }

    public string Revision { get; }
    public IReadOnlyCollection<AchCapability> Capabilities => _byId.Values;
    public AchCapability? Find(string id) => _byId.TryGetValue(id ?? "", out var found) ? found : null;
    public bool Lists(string id) => _byId.ContainsKey(id ?? "");

    private static string ComputeRevision(IEnumerable<AchCapability> capabilities)
    {
        var text = string.Join("\n", capabilities.OrderBy(static c => c.Id, StringComparer.Ordinal)
            .Select(static c => string.Join("|", c.Id, c.Support, c.Guarantee, c.ProviderGroup, c.Condition, c.PlannedForMajorUpdate, string.Join(",", c.Keywords.Order(StringComparer.Ordinal)))));
        return Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(text)))[..16];
    }

    /// <summary>The compact text a model sees: ID and title only, never keywords or internals.</summary>
    public string ProjectForModel() => string.Join("\n", _byId.Values.OrderBy(static c => c.Id, StringComparer.Ordinal).Select(static c => c.Id + ": " + c.Title));

    public AchFeasibility Preflight(string id, out string? detail)
    {
        detail = null;
        if (Find(id) is not { } capability) return AchFeasibility.Unsupported;
        switch (capability.Support)
        {
            case AchSupport.Unsupported:
                detail = capability.PlannedForMajorUpdate ? "unsupported" : "not planned for this major update";
                return AchFeasibility.Unsupported;
            case AchSupport.ProviderGated:
                detail = capability.ProviderGroup;
                return AchFeasibility.ProviderGated;
            default:
                detail = capability.Condition;
                return string.IsNullOrWhiteSpace(capability.Condition) ? AchFeasibility.Available : AchFeasibility.AvailableWithConditions;
        }
    }

    /// <summary>Picks among capabilities that can serve a request by the guarantee the request needs, not by a model's preference.</summary>
    public AchCapability? SelectByGuarantee(IEnumerable<string> candidateIds, AchGuarantee required)
    {
        var rank = new[] { AchGuarantee.Exact, AchGuarantee.Numeric, AchGuarantee.Approximate, AchGuarantee.Explanatory };
        return candidateIds.Select(Find).OfType<AchCapability>()
            .Where(c => c.Support == AchSupport.Executable && Array.IndexOf(rank, c.Guarantee) <= Array.IndexOf(rank, required))
            .OrderBy(c => Array.IndexOf(rank, c.Guarantee)).ThenBy(static c => c.Id, StringComparer.Ordinal).FirstOrDefault();
    }
}

public enum AchIntentKind { Compute, Explain, Navigate, Unknown }

/// <summary>
/// What the user appears to want. The policy slot is reserved and always empty in this scope: no policy is applied here, but the field exists so a
/// later policy layer can fill it without changing the object.
/// </summary>
public sealed record AchIntent(string Utterance, AchIntentKind Kind, IReadOnlyList<string> Ambiguities, IReadOnlyDictionary<string, string> Policy)
{
    public static AchIntent From(string utterance)
    {
        var text = (utterance ?? "").Trim();
        var lower = text.ToLowerInvariant();
        var kind = lower.Length == 0 ? AchIntentKind.Unknown
            : lower.StartsWith("why") || lower.StartsWith("explain") || lower.Contains("how do") || lower.Contains("how does") ? AchIntentKind.Explain
            : lower.StartsWith("open") || lower.StartsWith("go to") || lower.StartsWith("show me") ? AchIntentKind.Navigate
            : AchIntentKind.Compute;
        var ambiguities = new List<string>();
        if (lower.Length > 0 && lower.Split(' ', StringSplitOptions.RemoveEmptyEntries).Length < 2) ambiguities.Add("too-short");
        if (lower.Contains(" it ") || lower.EndsWith(" it") || lower.StartsWith("it ")) ambiguities.Add("unresolved-reference");
        if (lower.Contains(" or ")) ambiguities.Add("alternative-requests");
        return new(text, kind, ambiguities, new Dictionary<string, string>());
    }
}
