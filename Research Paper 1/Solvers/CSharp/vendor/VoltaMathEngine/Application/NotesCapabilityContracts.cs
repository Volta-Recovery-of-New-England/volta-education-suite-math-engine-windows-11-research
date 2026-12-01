using System.Collections.ObjectModel;

namespace VoltaMathEngine.Application;

public enum NoteCapabilityAvailability { Implemented, ProviderGated, Unsupported }
public sealed record NoteBlockSupportProfile(NoteBlockKind Kind, NoteCapabilityAvailability Availability, bool PreservesCanonicalContent, bool HasRoundTripCoverage)
{
    public NoteBlockSupportProfile Validate() => !Enum.IsDefined(Kind) || !Enum.IsDefined(Availability) || !PreservesCanonicalContent || !HasRoundTripCoverage ? throw new ArgumentException("Note support profiles require supported identities, canonical-content preservation, and round-trip coverage.") : this;
}

public sealed class NotesCapabilityCatalog
{
    private static readonly NotesCapabilityCatalog Default = CreateDefaultCore();
    public IReadOnlyList<NoteBlockSupportProfile> Profiles { get; }
    private readonly IReadOnlyDictionary<NoteBlockKind, NoteBlockSupportProfile> _profilesByKind;
    public NotesCapabilityCatalog(IEnumerable<NoteBlockSupportProfile> profiles)
        : this((profiles ?? throw new ArgumentNullException(nameof(profiles))).ToArray(), true)
    {
    }
    private NotesCapabilityCatalog(NoteBlockSupportProfile[] profileArray, bool _)
    {
        Profiles = new ReadOnlyCollection<NoteBlockSupportProfile>(profileArray);
        if (Profiles.Count == 0) throw new ArgumentException("Notes capability profiles must be non-empty and unique.");
        var profilesByKind = new Dictionary<NoteBlockKind, NoteBlockSupportProfile>(Profiles.Count);
        foreach (var profile in Profiles)
        {
            if (profile is null || !profilesByKind.TryAdd(profile.Kind, profile)) throw new ArgumentException("Notes capability profiles must be non-empty and unique.");
            profile.Validate();
        }
        _profilesByKind = profilesByKind;
    }
    public NoteBlockSupportProfile For(NoteBlockKind kind) => _profilesByKind.TryGetValue(kind, out var profile) ? profile : throw new KeyNotFoundException("The note block kind has no support profile.");
    public static NotesCapabilityCatalog CreateDefault() => Default;
    private static NotesCapabilityCatalog CreateDefaultCore()
    {
        var profiles = new NoteBlockSupportProfile[NotesContractKinds.AllBlockKinds.Length];
        for (var index = 0; index < profiles.Length; index++)
        {
            var kind = NotesContractKinds.AllBlockKinds[index];
            profiles[index] = new NoteBlockSupportProfile(kind, kind is NoteBlockKind.GraphReference or NoteBlockKind.GeometryReference or NoteBlockKind.StatisticsReference ? NoteCapabilityAvailability.ProviderGated : NoteCapabilityAvailability.Implemented, true, true);
        }
        return new NotesCapabilityCatalog(profiles, true);
    }
}

public sealed record NotesFeatureMatrix(IReadOnlyList<NoteBlockSupportProfile> BlockProfiles, IReadOnlyList<NoteResourceProfile> ResourceProfiles, IReadOnlyList<NoteExportProfile> ExportProfiles)
{
    public NotesFeatureMatrix Validate()
    {
        if (BlockProfiles is null || BlockProfiles.Count != NotesContractKinds.AllBlockKinds.Length) throw new ArgumentException("The notes support matrix must classify every block kind exactly once.");
        var blockKinds = new HashSet<NoteBlockKind>(BlockProfiles.Count);
        foreach (var profile in BlockProfiles)
        {
            if (profile is null || !blockKinds.Add(profile.Kind)) throw new ArgumentException("The notes support matrix must classify every block kind exactly once.");
            profile.Validate();
        }
        if (ResourceProfiles is null || ExportProfiles is null) throw new ArgumentException("The notes support matrix contains null profiles.");
        foreach (var profile in ResourceProfiles)
        {
            if (profile is null) throw new ArgumentException("The notes support matrix contains null profiles.");
            profile.Validate();
        }
        foreach (var profile in ExportProfiles)
        {
            if (profile is null) throw new ArgumentException("The notes support matrix contains null profiles.");
            profile.Validate();
        }
        return this;
    }
}
