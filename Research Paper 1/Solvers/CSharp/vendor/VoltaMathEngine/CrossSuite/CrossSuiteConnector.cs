// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

namespace Volta.CrossSuite.Client;

/// <summary>
/// Deterministic fallback connector. Walks the policy's ordered candidates
/// (loopback -> private_network -> overlay) and returns the first that fully
/// succeeds. If none does, fails closed with a structured error that enumerates
/// every candidate's reason. Never attempts plaintext off loopback; never
/// synthesises a public endpoint.
/// </summary>
public static class CrossSuiteConnector
{
    public static async Task<CrossSuiteConnectOutcome> ConnectWithFallbackAsync(
        CrossSuiteConnectionPolicy policy,
        ICrossSuiteConnector? connector = null,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(policy);
        connector ??= new GrpcCrossSuiteConnector();

        if (policy.OrderedCandidates.Count == 0)
        {
            return CrossSuiteConnectOutcome.Failed(
                CrossSuiteConnectionFailure.ConfigurationInvalid,
                "no CrossSuite endpoints are configured",
                Array.Empty<CrossSuiteCandidateFailure>());
        }

        var attempts = new List<CrossSuiteCandidateFailure>();
        foreach (var endpoint in policy.OrderedCandidates)
        {
            cancellationToken.ThrowIfCancellationRequested();

            var configFailure = ValidateCandidate(endpoint, policy);
            if (configFailure is not null)
            {
                attempts.Add(new CrossSuiteCandidateFailure(
                    endpoint.Authority, endpoint.TransportClass, CrossSuiteConnectionFailure.ConfigurationInvalid, configFailure));
                continue;
            }

            CrossSuiteDialResult result;
            try
            {
                result = await connector.DialAsync(endpoint, policy, cancellationToken).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                throw;
            }
#pragma warning disable CA1031 // A candidate connector must never abort the whole walk.
            catch (Exception)
            {
                attempts.Add(new CrossSuiteCandidateFailure(
                    endpoint.Authority, endpoint.TransportClass, CrossSuiteConnectionFailure.EndpointUnreachable, "CrossSuite candidate failed"));
                continue;
            }
#pragma warning restore CA1031

            if (result.Ok)
            {
                attempts.Add(new CrossSuiteCandidateFailure(
                    endpoint.Authority, endpoint.TransportClass, CrossSuiteConnectionFailure.None, "connected"));
                return CrossSuiteConnectOutcome.Success(result.Session!, attempts);
            }

            attempts.Add(new CrossSuiteCandidateFailure(
                endpoint.Authority, endpoint.TransportClass, result.Failure, result.Detail));
        }

        return CrossSuiteConnectOutcome.Failed(
            SummariseFailure(attempts),
            BuildExhaustedMessage(attempts),
            attempts);
    }

    // When a walk fails, surface the most actionable single reason (a pinned-cert
    // mismatch or an auth/protocol/config problem the operator must fix) rather
    // than a bare "exhausted". A walk that only saw generic reachability failures
    // (timeout / unreachable) reports AllEndpointsExhausted. Every candidate's
    // reason is always kept in Attempts.
    private static readonly CrossSuiteConnectionFailure[] FailurePriority =
    {
        CrossSuiteConnectionFailure.ServerFingerprintMismatch,
        CrossSuiteConnectionFailure.ClientCertificateUntrusted,
        CrossSuiteConnectionFailure.ProtocolIncompatible,
        CrossSuiteConnectionFailure.CapabilityUnavailable,
        CrossSuiteConnectionFailure.PairingRequired,
        CrossSuiteConnectionFailure.CredentialRejected,
        CrossSuiteConnectionFailure.ConfigurationInvalid,
        CrossSuiteConnectionFailure.TlsHandshakeFailed,
    };

    private static CrossSuiteConnectionFailure SummariseFailure(IReadOnlyList<CrossSuiteCandidateFailure> attempts)
    {
        var seen = attempts.Where(a => a.Failure != CrossSuiteConnectionFailure.None).Select(a => a.Failure).ToHashSet();
        foreach (var candidate in FailurePriority)
            if (seen.Contains(candidate))
                return candidate;
        return CrossSuiteConnectionFailure.AllEndpointsExhausted;
    }

    /// <summary>
    /// Enforces the security invariants that do not require a network round trip:
    /// no non-loopback endpoint without a pinned fingerprint and a client cert;
    /// no loopback plaintext unless explicitly allowed.
    /// </summary>
    public static string? ValidateCandidate(CrossSuiteEndpoint endpoint, CrossSuiteConnectionPolicy policy)
    {
        if (endpoint.TransportClass == CrossSuiteTransportClass.Loopback)
        {
            if (!CrossSuiteEndpoint.IsLoopbackHost(endpoint.Host))
                return "loopback endpoint must resolve to a loopback address";
            if (!endpoint.HasPinnedFingerprint && !policy.AllowLoopbackDevelopment)
                return "loopback plaintext requires AllowLoopbackDevelopment";
            if (endpoint.HasPinnedFingerprint)
            {
                try { _ = CrossSuiteCertificateFingerprint.Normalize(endpoint.ExpectedServerCertificateFingerprint!); }
                catch (ArgumentException) { return "server certificate fingerprint is invalid"; }
            }
            return null;
        }

        if (!endpoint.HasPinnedFingerprint)
            return $"{endpoint.TransportClass} endpoint requires a pinned server certificate fingerprint";
        try { _ = CrossSuiteCertificateFingerprint.Normalize(endpoint.ExpectedServerCertificateFingerprint!); }
        catch (ArgumentException) { return "server certificate fingerprint is invalid"; }
        if (endpoint.ClientCertificate.IsAbsent)
            return $"{endpoint.TransportClass} endpoint requires a client certificate for mutual TLS";
        if (string.IsNullOrWhiteSpace(endpoint.ServerCaCertificatesPemPath))
            return $"{endpoint.TransportClass} endpoint requires the issuing CA PEM bundle (ServerCaCertificatesPemPath)";
        return null;
    }

    private static string BuildExhaustedMessage(IEnumerable<CrossSuiteCandidateFailure> attempts)
    {
        var lines = attempts
            .Where(attempt => attempt.Failure != CrossSuiteConnectionFailure.None)
            .Select(attempt => $"{attempt.TransportClass} {attempt.Authority}: {attempt.Failure} ({attempt.Detail})");
        return "no authenticated CrossSuite endpoint succeeded; " + string.Join("; ", lines);
    }
}
