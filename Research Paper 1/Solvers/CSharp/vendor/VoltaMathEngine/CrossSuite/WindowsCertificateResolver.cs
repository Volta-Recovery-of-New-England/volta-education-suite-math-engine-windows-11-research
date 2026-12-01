// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using System.Runtime.Versioning;
using System.Security.Cryptography;
using System.Security.Cryptography.X509Certificates;

namespace Volta.CrossSuite.Client;

/// <summary>PEM cert + PKCS#8 key pair, ready for <see cref="Grpc.Core.KeyCertificatePair"/>.</summary>
public sealed record CrossSuiteClientKeyMaterial(string CertificatePem, string PrivateKeyPem);

/// <summary>
/// Resolves a <see cref="CrossSuiteClientCertificateRef"/> to concrete PEM key
/// material. A thumbprint is looked up in <c>CurrentUser\My</c>; a protected PFX
/// path is DPAPI-unwrapped. The private key never leaves this process as a file.
/// </summary>
public static class WindowsCertificateResolver
{
    public static CrossSuiteClientKeyMaterial Resolve(CrossSuiteClientCertificateRef reference)
    {
        ArgumentNullException.ThrowIfNull(reference);
        if (reference.IsAbsent)
            throw new InvalidOperationException("no client certificate reference is configured");

        using var certificate = Load(reference);
        if (!certificate.HasPrivateKey)
            throw new InvalidOperationException($"certificate {certificate.Thumbprint} has no associated private key");

        return new CrossSuiteClientKeyMaterial(ExportCertificatePem(certificate), ExportPrivateKeyPem(certificate));
    }

    private static X509Certificate2 Load(CrossSuiteClientCertificateRef reference)
    {
        if (!string.IsNullOrWhiteSpace(reference.ProtectedPfxPath))
        {
            if (!OperatingSystem.IsWindows())
                throw new PlatformNotSupportedException("DPAPI-protected client certificates require Windows");
            return LoadFromProtectedPfx(reference.ProtectedPfxPath!);
        }

        return LoadFromStore(reference.Thumbprint!);
    }

    [SupportedOSPlatform("windows")]
    private static X509Certificate2 LoadFromProtectedPfx(string path)
    {
        var wrapped = File.ReadAllBytes(path);
        var pfx = DpapiProtectedBlob.Unprotect(wrapped);
        try
        {
            return X509CertificateLoader.LoadPkcs12(pfx, password: null,
                X509KeyStorageFlags.EphemeralKeySet | X509KeyStorageFlags.Exportable);
        }
        finally
        {
            Array.Clear(pfx);
            Array.Clear(wrapped);
        }
    }

    private static X509Certificate2 LoadFromStore(string thumbprint)
    {
        var wanted = CrossSuiteClientCertificateRef.NormalizeThumbprint(thumbprint);
        using var store = new X509Store(StoreName.My, StoreLocation.CurrentUser);
        store.Open(OpenFlags.ReadOnly | OpenFlags.OpenExistingOnly);
        foreach (var candidate in store.Certificates)
        {
            if (string.Equals(candidate.Thumbprint, wanted, StringComparison.OrdinalIgnoreCase) && candidate.HasPrivateKey)
                return candidate;
            candidate.Dispose();
        }

        throw new InvalidOperationException($"no client certificate with thumbprint {wanted} and a private key was found in CurrentUser\\My");
    }

    private static string ExportCertificatePem(X509Certificate2 certificate) => certificate.ExportCertificatePem();

    private static string ExportPrivateKeyPem(X509Certificate2 certificate)
    {
        using (var rsa = certificate.GetRSAPrivateKey())
        {
            if (rsa is not null)
                return rsa.ExportPkcs8PrivateKeyPem();
        }

        using (var ecdsa = certificate.GetECDsaPrivateKey())
        {
            if (ecdsa is not null)
                return ecdsa.ExportPkcs8PrivateKeyPem();
        }

        throw new InvalidOperationException("client certificate private key is neither RSA nor ECDSA");
    }
}

/// <summary>SHA-256 fingerprint helpers over a PEM or DER certificate.</summary>
public static class CrossSuiteCertificateFingerprint
{
    /// <summary>Lower-case hex SHA-256 over the certificate DER, no separators.</summary>
    public static string FromDer(ReadOnlySpan<byte> der) => Convert.ToHexStringLower(SHA256.HashData(der));

    public static string FromPem(string pem)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(pem);
        using var certificate = X509Certificate2.CreateFromPem(pem);
        return FromDer(certificate.RawData);
    }

    public static string Normalize(string fingerprint)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(fingerprint);
        var normalized = new string(fingerprint.Where(c => c is not ':' and not '-' && !char.IsWhiteSpace(c)).ToArray()).ToLowerInvariant();
        if (normalized.Length != 64 || normalized.Any(c => !Uri.IsHexDigit(c)))
            throw new ArgumentException("certificate fingerprint must contain exactly 64 hexadecimal characters", nameof(fingerprint));
        return normalized;
    }

    public static bool Matches(string expected, string observed) =>
        string.Equals(Normalize(expected), Normalize(observed), StringComparison.Ordinal);
}
