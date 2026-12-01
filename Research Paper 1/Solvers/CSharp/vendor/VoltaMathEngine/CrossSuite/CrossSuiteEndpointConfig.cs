// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using System.Text.Json;
using System.Text.Json.Serialization;

namespace Volta.CrossSuite.Client;

/// <summary>Serializable shape of one configured candidate endpoint.</summary>
public sealed record CrossSuiteEndpointConfigEntry
{
    [JsonPropertyName("host")] public string Host { get; init; } = "127.0.0.1";
    [JsonPropertyName("port")] public int Port { get; init; }
    [JsonPropertyName("transportClass")] public CrossSuiteTransportClass TransportClass { get; init; }
    [JsonPropertyName("serverFingerprint")] public string? ServerFingerprint { get; init; }
    [JsonPropertyName("serverCaPemPath")] public string? ServerCaPemPath { get; init; }
    [JsonPropertyName("tlsServerName")] public string? TlsServerName { get; init; }
    [JsonPropertyName("clientCertThumbprint")] public string? ClientCertThumbprint { get; init; }
    [JsonPropertyName("clientCertProtectedPfxPath")] public string? ClientCertProtectedPfxPath { get; init; }
    [JsonPropertyName("priority")] public int Priority { get; init; }
}

/// <summary>Serializable shape of the whole client policy file.</summary>
public sealed record CrossSuiteEndpointConfig
{
    private static readonly JsonSerializerOptions Json = new()
    {
        PropertyNameCaseInsensitive = true,
        Converters = { new JsonStringEnumConverter() },
    };

    [JsonPropertyName("candidates")] public IReadOnlyList<CrossSuiteEndpointConfigEntry> Candidates { get; init; } = Array.Empty<CrossSuiteEndpointConfigEntry>();
    [JsonPropertyName("connectionTimeoutMs")] public int ConnectionTimeoutMs { get; init; } = 8000;
    [JsonPropertyName("overlayEnabled")] public bool OverlayEnabled { get; init; }
    [JsonPropertyName("allowLoopbackDevelopment")] public bool AllowLoopbackDevelopment { get; init; }

    public static CrossSuiteEndpointConfig? FromJsonFile(string path)
    {
        if (string.IsNullOrWhiteSpace(path) || !File.Exists(path))
            return null;
        try
        {
            return JsonSerializer.Deserialize<CrossSuiteEndpointConfig>(File.ReadAllText(path), Json);
        }
        catch (JsonException)
        {
            return null;
        }
    }

    public CrossSuiteConnectionPolicy ToPolicy(IEnumerable<string> requiredCapabilities, CrossSuiteProtocolExpectation? protocol = null)
    {
        var timeout = ConnectionTimeoutMs > 0 ? TimeSpan.FromMilliseconds(ConnectionTimeoutMs) : TimeSpan.FromSeconds(8);
        var endpoints = Candidates.Select(entry => new CrossSuiteEndpoint
        {
            Host = entry.Host,
            Port = entry.Port,
            TransportClass = entry.TransportClass,
            ExpectedServerCertificateFingerprint = Blank(entry.ServerFingerprint),
            ServerCaCertificatesPemPath = Blank(entry.ServerCaPemPath),
            TlsServerName = Blank(entry.TlsServerName),
            ClientCertificate = ResolveClientCert(entry.ClientCertThumbprint, entry.ClientCertProtectedPfxPath),
            Priority = entry.Priority,
        });
        return new CrossSuiteConnectionPolicy(endpoints, requiredCapabilities, timeout, AllowLoopbackDevelopment, OverlayEnabled, protocol);
    }

    /// <summary>
    /// Build a policy from environment variables, layering in a persisted trusted
    /// peer so reconnect works with no ambient configuration. Precedence:
    /// explicit env candidate &gt; persisted known endpoint. Loopback is always a
    /// candidate (back-compat with <c>VCS_CALCULATOR_ENDPOINT</c>).
    /// </summary>
    public static CrossSuiteConnectionPolicy FromEnvironment(
        Func<string, string?> getEnvironmentVariable,
        TrustedVcsPeer? peer,
        IEnumerable<string> requiredCapabilities,
        CrossSuiteProtocolExpectation? protocol = null)
    {
        ArgumentNullException.ThrowIfNull(getEnvironmentVariable);

        string? Env(string name) => Blank(getEnvironmentVariable(name));

        var fingerprint = Env("VCS_SERVER_FINGERPRINT") ?? peer?.PinnedServerCertificateFingerprint;
        var caPem = Env("VCS_SERVER_CA_PEM");
        var tlsName = Env("VCS_TLS_SERVER_NAME");
        var clientCert = ResolveClientCert(
            Env("VCS_CLIENT_CERT_THUMBPRINT") ?? peer?.ClientCertificateThumbprint,
            Env("VCS_CLIENT_CERT_PFX") ?? peer?.ClientCertificateProtectedPfxPath);

        var overlayEnabled = ParseBool(Env("VCS_OVERLAY_ENABLED"), defaultValue: peer?.KnownEndpoints.Any(e => e.TransportClass == CrossSuiteTransportClass.Overlay) ?? false);
        var allowLoopbackDev = ParseBool(Env("VCS_ALLOW_LOOPBACK_DEV"), defaultValue: false);
        var timeoutMs = ParseInt(Env("VCS_CONNECT_TIMEOUT_MS"), 8000);

        var candidates = new List<CrossSuiteEndpoint>();

        // An explicitly-defined-but-empty VCS_CALCULATOR_ENDPOINT suppresses the
        // loopback candidate entirely (used by the acceptance run).
        var loopbackRaw = getEnvironmentVariable("VCS_CALCULATOR_ENDPOINT");
        var loopback = loopbackRaw is null ? "127.0.0.1:7443" : Blank(loopbackRaw);
        AddParsed(candidates, loopback, CrossSuiteTransportClass.Loopback, fingerprint, caPem, tlsName, clientCert, 0);
        AddParsed(candidates, Env("VCS_PRIVATE_ENDPOINT"), CrossSuiteTransportClass.PrivateNetwork, fingerprint, caPem, tlsName, clientCert, 0);
        AddParsed(candidates, Env("VCS_OVERLAY_ENDPOINT"), CrossSuiteTransportClass.Overlay, fingerprint, caPem, tlsName, clientCert, 0);

        if (peer is not null)
        {
            var priority = 1;
            foreach (var known in peer.KnownEndpoints)
            {
                if (candidates.Any(c => c.TransportClass == known.TransportClass && string.Equals(c.Host, known.Host, StringComparison.OrdinalIgnoreCase) && c.Port == known.Port))
                    continue;
                candidates.Add(new CrossSuiteEndpoint
                {
                    Host = known.Host,
                    Port = known.Port,
                    TransportClass = known.TransportClass,
                    ExpectedServerCertificateFingerprint = fingerprint,
                    ServerCaCertificatesPemPath = known.ServerCaCertificatesPemPath ?? caPem,
                    TlsServerName = known.TlsServerName ?? tlsName,
                    ClientCertificate = clientCert,
                    Priority = priority++,
                });
            }
        }

        return new CrossSuiteConnectionPolicy(
            candidates, requiredCapabilities, TimeSpan.FromMilliseconds(timeoutMs), allowLoopbackDev, overlayEnabled, protocol);
    }

    private static void AddParsed(
        List<CrossSuiteEndpoint> into, string? hostPort, CrossSuiteTransportClass transportClass,
        string? fingerprint, string? caPem, string? tlsName, CrossSuiteClientCertificateRef clientCert, int priority)
    {
        if (!TryParseHostPort(hostPort, out var host, out var port))
            return;
        into.Add(new CrossSuiteEndpoint
        {
            Host = host,
            Port = port,
            TransportClass = transportClass,
            ExpectedServerCertificateFingerprint = fingerprint,
            ServerCaCertificatesPemPath = caPem,
            TlsServerName = tlsName,
            ClientCertificate = clientCert,
            Priority = priority,
        });
    }

    internal static bool TryParseHostPort(string? value, out string host, out int port)
    {
        host = string.Empty;
        port = 0;
        if (string.IsNullOrWhiteSpace(value))
            return false;
        var trimmed = value.Trim();
        var lastColon = trimmed.LastIndexOf(':');
        if (lastColon <= 0 || lastColon == trimmed.Length - 1)
            return false;
        var portText = trimmed[(lastColon + 1)..];
        if (!int.TryParse(portText, out port) || port is <= 0 or > 65535)
            return false;
        host = trimmed[..lastColon].Trim('[', ']', ' ');
        return host.Length > 0;
    }

    private static CrossSuiteClientCertificateRef ResolveClientCert(string? thumbprint, string? protectedPfxPath) =>
        !string.IsNullOrWhiteSpace(thumbprint)
            ? CrossSuiteClientCertificateRef.FromThumbprint(thumbprint)
            : !string.IsNullOrWhiteSpace(protectedPfxPath)
                ? CrossSuiteClientCertificateRef.FromProtectedPfx(protectedPfxPath)
                : CrossSuiteClientCertificateRef.None;

    private static string? Blank(string? value) => string.IsNullOrWhiteSpace(value) ? null : value.Trim();

    private static bool ParseBool(string? value, bool defaultValue) =>
        value switch
        {
            null => defaultValue,
            _ when value.Equals("1", StringComparison.OrdinalIgnoreCase) || value.Equals("true", StringComparison.OrdinalIgnoreCase) || value.Equals("yes", StringComparison.OrdinalIgnoreCase) => true,
            _ when value.Equals("0", StringComparison.OrdinalIgnoreCase) || value.Equals("false", StringComparison.OrdinalIgnoreCase) || value.Equals("no", StringComparison.OrdinalIgnoreCase) => false,
            _ => defaultValue,
        };

    private static int ParseInt(string? value, int defaultValue) =>
        int.TryParse(value, out var parsed) && parsed > 0 ? parsed : defaultValue;
}
