// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using System.Text.Json;
using System.Text.Json.Serialization;

namespace Volta.CrossSuite.Client;

/// <summary>A known endpoint for a trusted peer, minus any trust material.</summary>
public sealed record TrustedVcsEndpoint(
    string Host,
    int Port,
    CrossSuiteTransportClass TransportClass,
    string? ServerCaCertificatesPemPath = null,
    string? TlsServerName = null);

/// <summary>
/// Everything persisted about a paired VCS peer. Deliberately excludes the
/// original VES pairing key (forgotten after pairing) and all private key
/// material (only a thumbprint / protected-blob reference is kept). A VCS IP
/// change updates <see cref="KnownEndpoints"/> without touching identity: the
/// <see cref="PinnedServerCertificateFingerprint"/> and
/// <see cref="CredentialReference"/> stay put and keep being enforced.
/// </summary>
public sealed record TrustedVcsPeer
{
    [JsonPropertyName("vcsDeviceId")]
    public string? VcsDeviceId { get; init; }

    [JsonPropertyName("credentialReference")]
    public required string CredentialReference { get; init; }

    [JsonPropertyName("pinnedServerCertificateFingerprint")]
    public string? PinnedServerCertificateFingerprint { get; init; }

    [JsonPropertyName("knownEndpoints")]
    public IReadOnlyList<TrustedVcsEndpoint> KnownEndpoints { get; init; } = Array.Empty<TrustedVcsEndpoint>();

    [JsonPropertyName("lastSuccessfulTransportClass")]
    public CrossSuiteTransportClass? LastSuccessfulTransportClass { get; init; }

    [JsonPropertyName("clientCertificateThumbprint")]
    public string? ClientCertificateThumbprint { get; init; }

    [JsonPropertyName("clientCertificateProtectedPfxPath")]
    public string? ClientCertificateProtectedPfxPath { get; init; }

    [JsonIgnore]
    public bool HasPin => !string.IsNullOrWhiteSpace(PinnedServerCertificateFingerprint);

    public CrossSuiteClientCertificateRef ClientCertificate() =>
        !string.IsNullOrWhiteSpace(ClientCertificateThumbprint)
            ? CrossSuiteClientCertificateRef.FromThumbprint(ClientCertificateThumbprint)
            : !string.IsNullOrWhiteSpace(ClientCertificateProtectedPfxPath)
                ? CrossSuiteClientCertificateRef.FromProtectedPfx(ClientCertificateProtectedPfxPath)
                : CrossSuiteClientCertificateRef.None;
}

/// <summary>Persistence seam for the trusted-peer record.</summary>
public interface ITrustedVcsPeerStore
{
    TrustedVcsPeer? Load();

    void Save(TrustedVcsPeer peer);

    void Delete();
}

/// <summary>In-memory store for tests.</summary>
public sealed class InMemoryTrustedVcsPeerStore : ITrustedVcsPeerStore
{
    private TrustedVcsPeer? _peer;

    public InMemoryTrustedVcsPeerStore(TrustedVcsPeer? seed = null) => _peer = seed;

    public TrustedVcsPeer? Load() => _peer;

    public void Save(TrustedVcsPeer peer) => _peer = peer ?? throw new ArgumentNullException(nameof(peer));

    public void Delete() => _peer = null;
}

/// <summary>
/// JSON file store. The file holds no secret: the pairing key is never written,
/// and only a certificate <em>thumbprint</em> (not the key) is recorded. Writes
/// go through the supplied atomic-write delegate so callers reuse their existing
/// crash-safe file primitive.
/// </summary>
public sealed class FileTrustedVcsPeerStore : ITrustedVcsPeerStore
{
    private static readonly JsonSerializerOptions Json = new()
    {
        WriteIndented = true,
        Converters = { new JsonStringEnumConverter() },
    };

    private readonly string _path;
    private readonly Action<string, string> _atomicWrite;

    /// <param name="atomicWrite">(path, contents) crash-safe writer, e.g. AtomicFileStore.Save.</param>
    public FileTrustedVcsPeerStore(string path, Action<string, string> atomicWrite)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
        _atomicWrite = atomicWrite ?? throw new ArgumentNullException(nameof(atomicWrite));
    }

    public TrustedVcsPeer? Load()
    {
        if (!File.Exists(_path))
            return null;
        try
        {
            return JsonSerializer.Deserialize<TrustedVcsPeer>(File.ReadAllText(_path), Json);
        }
        catch (JsonException)
        {
            return null;
        }
    }

    public void Save(TrustedVcsPeer peer)
    {
        ArgumentNullException.ThrowIfNull(peer);
        _atomicWrite(_path, JsonSerializer.Serialize(peer, Json));
    }

    public void Delete()
    {
        if (File.Exists(_path))
            File.Delete(_path);
    }
}
