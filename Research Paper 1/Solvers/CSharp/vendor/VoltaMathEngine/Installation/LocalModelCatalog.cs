using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Installation;

public enum ModelProfileTier { Lightweight, Recommended, HigherCapability }
public sealed record LocalModelProfile(string Id, string ProviderId, string ProviderModelId, ModelProfileTier Tier, IReadOnlySet<string> Capabilities, int ContextWindow, long DiskBytes, long MemoryBytes, string Provenance, string CatalogVersion, bool Retired = false)
{
    public LocalModelProfile Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ProviderId) || string.IsNullOrWhiteSpace(ProviderModelId) || ContextWindow < 1 || DiskBytes < 1 || MemoryBytes < 1 || string.IsNullOrWhiteSpace(Provenance) || string.IsNullOrWhiteSpace(CatalogVersion)) throw new ArgumentException("Model catalog profile is invalid.");
        return this;
    }
}

public sealed class LocalModelCatalog
{
    private readonly Dictionary<string, LocalModelProfile> _profiles = new(StringComparer.OrdinalIgnoreCase);
    public void Add(LocalModelProfile profile)
    {
        profile.Validate();
        if (!_profiles.TryAdd(profile.Id, profile)) throw new InvalidOperationException($"Model profile '{profile.Id}' is already registered.");
    }
    public IReadOnlyList<LocalModelProfile> List(bool includeRetired = false) => _profiles.Values.Where(profile => includeRetired || !profile.Retired).OrderBy(profile => profile.Tier).ThenBy(profile => profile.Id, StringComparer.OrdinalIgnoreCase).ToArray();
    public LocalModelProfile Get(string id) => _profiles.TryGetValue(id, out var profile) ? profile : throw new KeyNotFoundException("Model profile is not registered.");
}

public enum ModelPreference { Lightweight, Recommended, HigherCapability }
public sealed record ModelRecommendation(LocalModelProfile? Profile, string Reason, bool IsSafe);

public sealed class HardwareAwareModelRecommender
{
    public ModelRecommendation Recommend(IEnumerable<LocalModelProfile> profiles, HardwareProfile hardware, ModelPreference preference = ModelPreference.Recommended)
    {
        var candidates = profiles.Where(profile => !profile.Retired && (hardware.AvailableDiskBytes is not long availableDiskBytes || profile.DiskBytes <= availableDiskBytes) && profile.MemoryBytes <= (long)hardware.AvailableMemoryBytes).ToArray();
        var selected = candidates.OrderBy(profile => Math.Abs((int)profile.Tier - (int)preference)).ThenBy(profile => profile.MemoryBytes).FirstOrDefault();
        if (selected is null) return new(null, "no-profile-fits-available-resources", false);
        if (!hardware.FactsComplete || hardware.AvailableDiskBytes is null) return new(selected, "hardware-suitability-unknown", false);
        return new(selected, $"selected-{selected.Tier.ToString().ToLowerInvariant()}-within-resources", true);
    }
}
