// VENDORED SHARED SOURCE - canonical copy lives in
//   volta-education-suite-math-engine-windows11-main/src/VoltaMathEngine/CrossSuite/
// Re-sync with scripts/sync-cross-suite-client.ps1. Keep this namespace and file
// set byte-identical across VES:ME and VES:ARE.

using System.Net;

namespace Volta.CrossSuite.Client;

/// <summary>
/// Transport trust class for a CrossSuite endpoint. Determines whether plaintext
/// is ever permissible and how aggressively the transport is distrusted.
/// </summary>
public enum CrossSuiteTransportClass
{
    /// <summary>Same Windows network namespace as VCS. Plaintext allowed only here, only for explicit dev.</summary>
    Loopback,

    /// <summary>Configured direct private VM / LAN endpoint (e.g. the Debian VM's private IP). mTLS mandatory.</summary>
    PrivateNetwork,

    /// <summary>Configured private VPN / overlay endpoint. Transport treated as untrusted. mTLS mandatory.</summary>
    Overlay,
}

/// <summary>
/// Reference to the Windows client certificate used for CrossSuite mutual TLS.
/// Never carries private key bytes: it is either a thumbprint into the current
/// user's personal certificate store, or a path to a DPAPI-protected PKCS#12 blob.
/// </summary>
public sealed record CrossSuiteClientCertificateRef
{
    private CrossSuiteClientCertificateRef(string? thumbprint, string? protectedPfxPath)
    {
        Thumbprint = thumbprint;
        ProtectedPfxPath = protectedPfxPath;
    }

    /// <summary>SHA-1 thumbprint (hex, no spaces) of a certificate in <c>CurrentUser\My</c>.</summary>
    public string? Thumbprint { get; }

    /// <summary>Path to a DPAPI-protected (<c>CurrentUser</c> scope) PKCS#12 blob holding the client cert + key.</summary>
    public string? ProtectedPfxPath { get; }

    /// <summary>True when no client certificate is configured at all.</summary>
    public bool IsAbsent => string.IsNullOrWhiteSpace(Thumbprint) && string.IsNullOrWhiteSpace(ProtectedPfxPath);

    public static CrossSuiteClientCertificateRef None { get; } = new(null, null);

    public static CrossSuiteClientCertificateRef FromThumbprint(string thumbprint)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(thumbprint);
        return new CrossSuiteClientCertificateRef(NormalizeThumbprint(thumbprint), null);
    }

    public static CrossSuiteClientCertificateRef FromProtectedPfx(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        return new CrossSuiteClientCertificateRef(null, path);
    }

    internal static string NormalizeThumbprint(string thumbprint)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(thumbprint);
        var normalized = new string(thumbprint.Where(Uri.IsHexDigit).ToArray()).ToUpperInvariant();
        if (normalized.Length != 40)
            throw new ArgumentException("certificate thumbprint must contain exactly 40 hexadecimal characters", nameof(thumbprint));
        return normalized;
    }
}

/// <summary>
/// A single candidate VCS CrossSuite endpoint together with the trust material
/// required to reach it. Immutable; ordering within a policy is by the fallback
/// rule (loopback -> private_network -> overlay), not by <see cref="Priority"/>
/// alone, which only breaks ties inside a class.
/// </summary>
public sealed record CrossSuiteEndpoint
{
    public required string Host { get; init; }

    public required int Port { get; init; }

    public required CrossSuiteTransportClass TransportClass { get; init; }

    /// <summary>
    /// SHA-256 fingerprint (hex, lower-case, no separators) of the VCS server leaf
    /// certificate, pinned after explicit pairing/trust. Required for every
    /// non-loopback endpoint. Null is permitted only for a loopback endpoint used
    /// with <see cref="CrossSuiteConnectionPolicy.AllowLoopbackDevelopment"/>.
    /// </summary>
    public string? ExpectedServerCertificateFingerprint { get; init; }

    /// <summary>Optional TLS server name override (SAN) presented to BoringSSL. Falls back to <see cref="Host"/>.</summary>
    public string? TlsServerName { get; init; }

    /// <summary>
    /// Path to a PEM bundle of the private CA root(s) that issued the VCS server
    /// certificate. Required for every mutual-TLS endpoint (a private CA is not in
    /// the platform trust store). Null only for loopback-development plaintext.
    /// </summary>
    public string? ServerCaCertificatesPemPath { get; init; }

    public CrossSuiteClientCertificateRef ClientCertificate { get; init; } = CrossSuiteClientCertificateRef.None;

    /// <summary>Tie-breaker within a transport class. Lower is tried first.</summary>
    public int Priority { get; init; }

    public string Authority => $"{Host}:{Port}";

    internal bool HasPinnedFingerprint => !string.IsNullOrWhiteSpace(ExpectedServerCertificateFingerprint);

    internal static bool IsLoopbackHost(string host)
    {
        if (string.IsNullOrWhiteSpace(host))
            return false;

        if (IPAddress.TryParse(host, out var address))
            return IPAddress.IsLoopback(address);

        if (!host.Equals("localhost", StringComparison.OrdinalIgnoreCase))
            return false;

        try
        {
            var addresses = Dns.GetHostAddresses(host);
            return addresses.Length > 0 && addresses.All(IPAddress.IsLoopback);
        }
        catch (System.Net.Sockets.SocketException)
        {
            return false;
        }
    }
}
