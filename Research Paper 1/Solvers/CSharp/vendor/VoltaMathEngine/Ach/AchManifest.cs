using System.Text.Json;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Ach;

public enum AchSupport { Executable, ProviderGated, Unsupported }

/// <summary>A registered ACH feature with the evidence that backs it. Evidence names a test class or corpus, never a claim.</summary>
public sealed record AchFeature(string Id, string Title, AchSupport Support, string Evidence);

/// <summary>
/// Every threshold that wording such as "confident", "small" or "fast" resolves to. A feature that uses one of those words must read its
/// number from here.
/// </summary>
public sealed record AchThresholds(
    double ConfidenceFloor,
    double PlausibilityMargin,
    int MaxCandidates,
    int ContextBudgetTokens,
    int ExplanationMaxTokens,
    int RoutingMaxTokens,
    int IdleUnloadSeconds,
    double MutationCatchRate,
    int LowEndLatencyBudgetMs,
    long LowEndMemoryBudgetBytes)
{
    public static AchThresholds Default { get; } = new(
        ConfidenceFloor: 0.70,
        PlausibilityMargin: 0.15,
        MaxCandidates: 3,
        ContextBudgetTokens: 1536,
        ExplanationMaxTokens: 400,
        RoutingMaxTokens: 160,
        IdleUnloadSeconds: 300,
        MutationCatchRate: 1.0,
        LowEndLatencyBudgetMs: 120_000,
        LowEndMemoryBudgetBytes: 3L * 1024 * 1024 * 1024);

    public AchThresholds Validate()
    {
        if (ConfidenceFloor is <= 0 or > 1 || PlausibilityMargin is <= 0 or >= 1 || MaxCandidates is < 1 or > 3 || ContextBudgetTokens < 256 || ExplanationMaxTokens < 16
            || RoutingMaxTokens < 16 || IdleUnloadSeconds < 1 || MutationCatchRate is < 0 or > 1 || LowEndLatencyBudgetMs < 1 || LowEndMemoryBudgetBytes < 1)
            throw new ArgumentException("ACH thresholds must be positive numbers inside their documented ranges.");
        return this;
    }
}

/// <summary>One model tier. The model ID is the provider's ID, so swapping a tier is a manifest change.</summary>
public sealed record AchModelTier(string Tier, string ProviderModelId, string? FallbackModelId, double TotalParametersBillions, string License, string? ExceptionEvidence, long MemoryBytes, int ContextWindow);

public sealed record AchModelRegistration(bool Accepted, string Reason);

/// <summary>The model tier catalog and its parameter ceiling: 8B soft target, 10B hard limit, with measured evidence for anything between.</summary>
public sealed class AchModelCatalog
{
    public const double SoftCeilingBillions = 8;
    public const double HardCeilingBillions = 10;
    private static readonly HashSet<string> PermissiveLicenses = new(StringComparer.OrdinalIgnoreCase) { "Apache-2.0", "MIT" };
    private readonly Dictionary<string, AchModelTier> _tiers = new(StringComparer.OrdinalIgnoreCase);

    public IReadOnlyList<AchModelTier> Tiers => [.. _tiers.Values.OrderBy(static t => t.TotalParametersBillions)];

    public AchModelRegistration Register(AchModelTier tier)
    {
        ArgumentNullException.ThrowIfNull(tier);
        if (string.IsNullOrWhiteSpace(tier.Tier) || string.IsNullOrWhiteSpace(tier.ProviderModelId) || tier.TotalParametersBillions <= 0 || tier.MemoryBytes < 1 || tier.ContextWindow < 1)
            return new(false, "invalid-tier");
        if (tier.TotalParametersBillions > HardCeilingBillions) return new(false, "over-10b-total-parameters");
        if (tier.TotalParametersBillions > SoftCeilingBillions && string.IsNullOrWhiteSpace(tier.ExceptionEvidence)) return new(false, "between-8b-and-10b-needs-linked-exception-evidence");
        if (!PermissiveLicenses.Contains(tier.License)) return new(false, "license-not-apache-2.0-or-mit");
        _tiers[tier.Tier] = tier;
        return new(true, "registered");
    }

    public AchModelTier? Find(string tier) => _tiers.TryGetValue(tier, out var found) ? found : null;

    /// <summary>The initial catalog. Scores are vendor-reported and provisional until the ACH.V corpora have run on the tier.</summary>
    public static AchModelCatalog CreateDefault()
    {
        var catalog = new AchModelCatalog();
        catalog.Register(new("S", "openbmb/minicpm5-2b", "openbmb/minicpm5-1b", 2.52, "Apache-2.0", null, 3L * 1024 * 1024 * 1024, 131_072));
        catalog.Register(new("M", "k2-horizon-3.7b", "granite4.2:3b", 5.06, "Apache-2.0", null, 5L * 1024 * 1024 * 1024, 524_288));
        catalog.Register(new("L", "k2-horizon-7b", "granite4.2:8b", 7.9, "Apache-2.0", null, 9L * 1024 * 1024 * 1024, 524_288));
        return catalog;
    }
}

/// <summary>The machine-readable ACH manifest: stable feature IDs, thresholds and the model catalog.</summary>
public sealed record AchManifestDocument(string Version, IReadOnlyList<AchFeature> Features, AchThresholds Thresholds, IReadOnlyList<AchModelTier> Models)
{
    private static readonly JsonSerializerOptions Options = new() { WriteIndented = true, Converters = { new JsonStringEnumConverter(JsonNamingPolicy.CamelCase) }, PropertyNamingPolicy = JsonNamingPolicy.CamelCase };

    public string ToJson() => JsonSerializer.Serialize(this, Options);

    public static AchManifestDocument Create(IEnumerable<AchFeature> features, AchModelCatalog? catalog = null, AchThresholds? thresholds = null)
        => new("1", [.. features.OrderBy(static f => f.Id, StringComparer.Ordinal)], (thresholds ?? AchThresholds.Default).Validate(), (catalog ?? AchModelCatalog.CreateDefault()).Tiers);
}
