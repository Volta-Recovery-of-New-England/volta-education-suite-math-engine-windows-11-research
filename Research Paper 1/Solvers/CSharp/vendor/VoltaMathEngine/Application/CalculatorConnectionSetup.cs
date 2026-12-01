using Volta.CrossSuite.Client;

namespace VoltaMathEngine.Application;

/// <summary>
/// Builds the persistence and policy inputs for <see cref="VcsCalculatorConnection"/>
/// and performs the one-time migration off the legacy <c>calculator-link.json</c>
/// (which stored only a credential reference) onto the trusted-peer record.
/// </summary>
public static class CalculatorConnectionSetup
{
    /// <summary>
    /// Compose the Math Engine's trusted-peer store under
    /// <c>&lt;localAppData&gt;/Volta/MathEngine/</c>, migrating the legacy
    /// <c>calculator-link.json</c> once if present.
    /// </summary>
    public static string GetStableDeviceId(string localAppDataRoot)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(localAppDataRoot);
        return CrossSuiteInstallationIdentity.LoadOrCreate(
            Path.Combine(localAppDataRoot, "Volta", "MathEngine", "installation-device-id.txt"),
            "ves-me");
    }

    public static ITrustedVcsPeerStore CreateMathEnginePeerStore(string localAppDataRoot)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(localAppDataRoot);
        var directory = Path.Combine(localAppDataRoot, "Volta", "MathEngine");
        return CreatePeerStore(
            Path.Combine(directory, "trusted-vcs-peer.json"),
            Path.Combine(directory, "calculator-link.json"));
    }

    /// <summary>Create the trusted-peer store, migrating a legacy link file once if present.</summary>
    public static ITrustedVcsPeerStore CreatePeerStore(string peerJsonPath, string? legacyLinkJsonPath = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(peerJsonPath);
        var store = new FileTrustedVcsPeerStore(peerJsonPath, (path, contents) => new AtomicFileStore().Save(path, contents));

        if (!string.IsNullOrWhiteSpace(legacyLinkJsonPath)
            && File.Exists(legacyLinkJsonPath)
            && !File.Exists(peerJsonPath))
        {
            var legacy = new FileCalculatorLinkStore(legacyLinkJsonPath).Load();
            if (legacy is { CredentialReference.Length: > 0 })
            {
                // Lift the opaque reference forward with no pin: the first secure
                // pairing/reconnect re-establishes the pinned server identity.
                store.Save(new TrustedVcsPeer
                {
                    VcsDeviceId = legacy.CalculatorId,
                    CredentialReference = legacy.CredentialReference,
                });
            }

            try
            {
                File.Delete(legacyLinkJsonPath);
            }
            catch (IOException)
            {
                // A locked legacy file is harmless: the new store now takes precedence.
            }
        }

        return store;
    }

    /// <summary>
    /// Policy factory: resolves the deterministic candidate list from environment
    /// variables layered over the persisted peer, requiring <c>calculator.solve</c>.
    /// </summary>
    public static Func<TrustedVcsPeer?, CrossSuiteConnectionPolicy> PolicyFactory(
        Func<string, string?>? getEnvironmentVariable = null)
    {
        var read = getEnvironmentVariable ?? Environment.GetEnvironmentVariable;
        return peer => CrossSuiteEndpointConfig.FromEnvironment(
            read,
            peer,
            new[] { VcsCalculatorConnection.CalculatorCapability },
            new CrossSuiteProtocolExpectation(1, 0));
    }
}
