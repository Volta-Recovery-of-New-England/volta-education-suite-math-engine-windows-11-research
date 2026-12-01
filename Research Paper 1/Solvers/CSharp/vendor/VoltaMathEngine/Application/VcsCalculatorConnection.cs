using System.Text.Json;
using Google.Protobuf;
using Grpc.Core;
using Volta.CrossSuite.Client;
using Pb = Vcs.Protocol.V1;

namespace VoltaMathEngine.Application;

/// <summary>Lifecycle state of the connection to the VCS calculator host.</summary>
public enum CalculatorConnectionState
{
    NeedsKey,
    Connecting,
    Connected,
    Disconnected,
    Failed,
}

public sealed record CalculatorConnectResult(
    CalculatorConnectionState State,
    string? FailureCode = null,
    string? CredentialReference = null,
    CrossSuiteTransportClass? Tier = null);

public sealed record CalculatorSolveResult(bool Ok, string? Value, bool Exact, ulong Revision, string? FailureCode)
{
    public static CalculatorSolveResult Failure(string code) => new(false, null, false, 0, code);
}

/// <summary>
/// Transport seam over the generated <c>CrossSuite</c> client so the connection
/// logic can be exercised in-process without a live gRPC channel.
/// </summary>
public interface IVcsCrossSuiteChannel : IDisposable
{
    Pb.HelloResponse Hello(Pb.HelloRequest request);
    Pb.PairResponse Pair(Pb.PairRequest request);
    Pb.PairResponse Reconnect(Pb.ReconnectRequest request);
    Pb.InvokeResponse Invoke(Pb.InvokeRequest request);
}

/// <summary>Result of opening a validated CrossSuite session for the calculator flow.</summary>
public sealed record VcsOpenedSession(
    IVcsCrossSuiteChannel? Channel,
    CrossSuiteTransportClass Tier,
    string? ServerFingerprint,
    CrossSuiteConnectionFailure Failure,
    string? Detail,
    CrossSuiteEndpoint? Endpoint = null)
{
    public bool Ok => Channel is not null && Failure == CrossSuiteConnectionFailure.None;

    public static VcsOpenedSession Connected(IVcsCrossSuiteChannel channel, CrossSuiteTransportClass tier, string? fingerprint, CrossSuiteEndpoint? endpoint = null) =>
        new(channel, tier, fingerprint, CrossSuiteConnectionFailure.None, null, endpoint);

    public static VcsOpenedSession Rejected(CrossSuiteConnectionFailure failure, string? detail) =>
        new(null, default, null, failure, detail);
}

/// <summary>Opens a CrossSuite session under the deterministic fallback policy.</summary>
public interface IVcsSessionOpener
{
    Task<VcsOpenedSession> OpenAsync(CrossSuiteConnectionPolicy policy, CancellationToken cancellationToken);
}

/// <summary>
/// Production opener: runs <see cref="CrossSuiteConnector.ConnectWithFallbackAsync"/>
/// and adapts the resulting live channel to the <see cref="IVcsCrossSuiteChannel"/>
/// RPC seam. The negotiated <c>Hello</c> is cached, so the calculator flow's
/// Hello call is answered without an extra round trip.
/// </summary>
public sealed class CrossSuiteSessionOpener : IVcsSessionOpener
{
    private readonly ICrossSuiteConnector _connector;

    public CrossSuiteSessionOpener(ICrossSuiteConnector? connector = null, string deviceId = "volta-cross-suite-client")
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(deviceId);
        _connector = connector ?? new GrpcCrossSuiteConnector(deviceId, "volta-math-engine", "1.0");
    }

    public async Task<VcsOpenedSession> OpenAsync(CrossSuiteConnectionPolicy policy, CancellationToken cancellationToken)
    {
        var outcome = await CrossSuiteConnector.ConnectWithFallbackAsync(policy, _connector, cancellationToken).ConfigureAwait(false);
        if (!outcome.Connected || outcome.Session is null)
        {
            outcome.Dispose();
            return VcsOpenedSession.Rejected(outcome.Failure, outcome.FailureDetail);
        }

        return VcsOpenedSession.Connected(
            new LiveChannelAdapter(outcome.Session),
            outcome.TierUsed ?? outcome.Session.NegotiatedTransportClass,
            outcome.Session.ObservedServerFingerprint,
            outcome.Session.Endpoint);
    }

    private sealed class LiveChannelAdapter(CrossSuiteChannelSession session) : IVcsCrossSuiteChannel
    {
        private static CallOptions Deadline => new(deadline: DateTime.UtcNow.AddSeconds(10));

        public Pb.HelloResponse Hello(Pb.HelloRequest request) => session.Hello;
        public Pb.PairResponse Pair(Pb.PairRequest request) => session.Client.Pair(request, Deadline);
        public Pb.PairResponse Reconnect(Pb.ReconnectRequest request) => session.Client.Reconnect(request, Deadline);
        public Pb.InvokeResponse Invoke(Pb.InvokeRequest request) => session.Client.Invoke(request, Deadline);

        public void Dispose() => session.Dispose();
    }
}

/// <summary>
/// Drives the Math Engine's "Link Calculator" flow against the VCS CrossSuite
/// host under the shared connection policy: deterministic endpoint fallback with
/// mandatory mutual TLS off loopback, pinned server identity, VES-key pairing
/// that persists only the opaque credential reference, credential-based
/// reconnect, and <c>calculator.solve</c> invocation.
/// </summary>
public sealed class VcsCalculatorConnection
{
    public const string CalculatorCapability = "calculator.solve";
    public const string CalculatorOperation = "evaluate";
    private static readonly (uint Major, uint Minor) ProtocolVersion = (1, 0);

    private readonly IVcsSessionOpener _opener;
    private readonly ITrustedVcsPeerStore _peerStore;
    private readonly Func<TrustedVcsPeer?, CrossSuiteConnectionPolicy> _policyFactory;
    private readonly string _deviceId;

    private TrustedVcsPeer? _peer;
    private string? _sessionId;

    public VcsCalculatorConnection(
        IVcsSessionOpener opener,
        ITrustedVcsPeerStore peerStore,
        Func<TrustedVcsPeer?, CrossSuiteConnectionPolicy> policyFactory,
        string deviceId = "volta-math-engine")
    {
        _opener = opener ?? throw new ArgumentNullException(nameof(opener));
        _peerStore = peerStore ?? throw new ArgumentNullException(nameof(peerStore));
        _policyFactory = policyFactory ?? throw new ArgumentNullException(nameof(policyFactory));
        ArgumentException.ThrowIfNullOrWhiteSpace(deviceId);
        _deviceId = deviceId;
        _peer = peerStore.Load();
    }

    public CalculatorConnectionState State { get; private set; } = CalculatorConnectionState.NeedsKey;
    public string? LastFailureCode { get; private set; }
    public bool IsConnected => State == CalculatorConnectionState.Connected && _sessionId is not null;
    public bool IsLinked => _peer is not null;
    public CrossSuiteTransportClass? LastTier { get; private set; }

    private Pb.ProtocolVersion Version => new() { Major = ProtocolVersion.Major, Minor = ProtocolVersion.Minor };
    private Pb.DeviceIdentity Device => new() { DeviceId = _deviceId, Model = "volta-math-engine", SoftwareVersion = "1.0" };

    /// <summary>
    /// Reconnect from a stored credential reference when linked, otherwise pair
    /// with <paramref name="calculatorKey"/>. A null/blank key with no existing
    /// link yields <see cref="CalculatorConnectionState.NeedsKey"/>.
    /// </summary>
    public async Task<CalculatorConnectResult> ConnectAsync(
        string? calculatorKey,
        string calculatorId = "vcs-calculator",
        CancellationToken cancellationToken = default)
    {
        State = CalculatorConnectionState.Connecting;
        LastFailureCode = null;
        _sessionId = null;

        var haveLink = _peer is not null;
        if (!haveLink && string.IsNullOrWhiteSpace(calculatorKey))
        {
            State = CalculatorConnectionState.NeedsKey;
            return new CalculatorConnectResult(State);
        }

        VcsOpenedSession opened;
        try
        {
            opened = await _opener.OpenAsync(_policyFactory(_peer), cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
            return Fail(CrossSuiteCodes.Timeout);
        }

        if (!opened.Ok)
            return Fail(CrossSuiteCodes.FromConnectionFailure(opened.Failure), needsKey: NeedsKeyFor(opened.Failure, haveLink));

        using var channel = opened.Channel!;
        LastTier = opened.Tier;

        try
        {
            if (_peer is { } linked)
            {
                var reconnect = channel.Reconnect(new Pb.ReconnectRequest
                {
                    Device = Device,
                    CredentialReference = linked.CredentialReference,
                    ProtocolVersion = Version,
                });
                if (reconnect.Failure is null && reconnect.Session is not null)
                {
                    RememberSuccess(opened, linked.CredentialReference, linked.PinnedServerCertificateFingerprint);
                    return Established(reconnect.Session.SessionId, linked.CredentialReference, opened.Tier);
                }

                if (string.IsNullOrWhiteSpace(calculatorKey))
                    return Fail(reconnect.Failure?.Code ?? CrossSuiteCodes.CredentialRejected, needsKey: true);
            }

            if (string.IsNullOrWhiteSpace(calculatorKey))
            {
                State = CalculatorConnectionState.NeedsKey;
                return new CalculatorConnectResult(State);
            }

            var normalizedKey = CalculatorKeyContract.Normalize(calculatorKey);
            if (!CalculatorKeyContract.IsValid(normalizedKey))
                return Fail(CrossSuiteCodes.CredentialRejected, needsKey: true);

            var hello = channel.Hello(new Pb.HelloRequest
            {
                ProtocolVersion = Version,
                Device = Device,
                RequiredCapabilities = { CalculatorCapability },
            });
            if (!hello.Compatible)
                return Fail(hello.Failure?.Code ?? CrossSuiteCodes.ProtocolIncompatible);

            var pair = channel.Pair(new Pb.PairRequest
            {
                Device = Device,
                PairingKey = normalizedKey,
                ExplicitConsent = true,
                ProtocolVersion = Version,
            });
            if (pair.Failure is not null || pair.Session is null)
                return Fail(pair.Failure?.Code ?? CrossSuiteCodes.CredentialRejected,
                    needsKey: pair.Failure?.Code is CrossSuiteCodes.CredentialRejected or CrossSuiteCodes.ConsentRequired);

            RememberSuccess(opened, pair.CredentialReference, _peer?.PinnedServerCertificateFingerprint, calculatorId);
            return Established(pair.Session.SessionId, pair.CredentialReference, opened.Tier);
        }
        catch (RpcException exception)
        {
            return Fail($"VCS_UNAVAILABLE:{exception.StatusCode}");
        }
    }

    /// <summary>Invoke <c>calculator.solve</c>; opens a session under the same policy.</summary>
    public async Task<CalculatorSolveResult> SolveAsync(string expression, ulong revision = 0, Pb.PolicyContext? policyContext = null, CancellationToken cancellationToken = default)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(expression);
        if (_sessionId is null || _peer is null)
            return CalculatorSolveResult.Failure(CrossSuiteCodes.SessionInvalid);

        VcsOpenedSession opened;
        try
        {
            opened = await _opener.OpenAsync(_policyFactory(_peer), cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
            return CalculatorSolveResult.Failure(CrossSuiteCodes.Timeout);
        }

        if (!opened.Ok)
            return CalculatorSolveResult.Failure(CrossSuiteCodes.FromConnectionFailure(opened.Failure));

        using var channel = opened.Channel!;
        try
        {
            var payload = JsonSerializer.SerializeToUtf8Bytes(new { expression, revision });
            var response = channel.Invoke(new Pb.InvokeRequest
            {
                SessionId = _sessionId,
                CapabilityId = CalculatorCapability,
                Operation = CalculatorOperation,
                Payload = ByteString.CopyFrom(payload),
                PolicyContext = policyContext ?? new Pb.PolicyContext
                {
                    Version = 1,
                    DataClasses = { "calculator-expression" },
                    RemoteAiAllowed = false,
                    AssessmentMode = false,
                },
                RequestRevision = revision,
            });
            if (response.Failure is not null)
            {
                LastFailureCode = response.Failure.Code;
                if (response.Failure.Code is CrossSuiteCodes.SessionExpired or CrossSuiteCodes.SessionInvalid)
                {
                    State = CalculatorConnectionState.Failed;
                    _sessionId = null;
                }
                return CalculatorSolveResult.Failure(response.Failure.Code);
            }

            using var document = JsonDocument.Parse(response.Payload.ToByteArray());
            var root = document.RootElement;
            return new CalculatorSolveResult(
                true,
                root.GetProperty("value").GetString(),
                root.TryGetProperty("exact", out var exact) && exact.GetBoolean(),
                root.TryGetProperty("revision", out var rev) ? rev.GetUInt64() : revision,
                null);
        }
        catch (RpcException exception)
        {
            return CalculatorSolveResult.Failure($"VCS_UNAVAILABLE:{exception.StatusCode}");
        }
    }

    /// <summary>Drop the live session but keep the stored link for later reconnect.</summary>
    public bool Disconnect()
    {
        if (_sessionId is null) return false;
        _sessionId = null;
        State = CalculatorConnectionState.Disconnected;
        return true;
    }

    /// <summary>Drop the session and forget the persisted trusted peer.</summary>
    public bool Unlink()
    {
        _sessionId = null;
        State = CalculatorConnectionState.NeedsKey;
        LastFailureCode = null;
        var had = _peer is not null;
        _peer = null;
        _peerStore.Delete();
        return had;
    }

    private void RememberSuccess(
        VcsOpenedSession opened,
        string credentialReference,
        string? existingPin,
        string? calculatorId = null)
    {
        // Pin on the first secure connection; a later connection never rewrites it.
        var pin = string.IsNullOrWhiteSpace(existingPin)
            ? (opened.Tier == CrossSuiteTransportClass.Loopback ? null : opened.ServerFingerprint)
            : existingPin;

        _peer = new TrustedVcsPeer
        {
            VcsDeviceId = calculatorId ?? _peer?.VcsDeviceId,
            CredentialReference = credentialReference,
            PinnedServerCertificateFingerprint = pin,
            LastSuccessfulTransportClass = opened.Tier,
            KnownEndpoints = RememberEndpoint(opened),
            ClientCertificateThumbprint = _peer?.ClientCertificateThumbprint,
            ClientCertificateProtectedPfxPath = _peer?.ClientCertificateProtectedPfxPath,
        };
        _peerStore.Save(_peer);
    }

    private IReadOnlyList<TrustedVcsEndpoint> RememberEndpoint(VcsOpenedSession opened)
    {
        if (opened.Endpoint is not { } endpoint)
            return _peer?.KnownEndpoints ?? Array.Empty<TrustedVcsEndpoint>();

        var known = new TrustedVcsEndpoint(endpoint.Host, endpoint.Port, endpoint.TransportClass, endpoint.ServerCaCertificatesPemPath, endpoint.TlsServerName);
        return (_peer?.KnownEndpoints ?? Array.Empty<TrustedVcsEndpoint>())
            .Where(candidate => !(candidate.TransportClass == known.TransportClass
                && string.Equals(candidate.Host, known.Host, StringComparison.OrdinalIgnoreCase)
                && candidate.Port == known.Port))
            .Append(known)
            .ToArray();
    }

    private static bool NeedsKeyFor(CrossSuiteConnectionFailure failure, bool haveLink) =>
        !haveLink && failure is CrossSuiteConnectionFailure.PairingRequired or CrossSuiteConnectionFailure.CredentialRejected;

    private CalculatorConnectResult Established(string sessionId, string credentialReference, CrossSuiteTransportClass tier)
    {
        _sessionId = sessionId;
        State = CalculatorConnectionState.Connected;
        LastFailureCode = null;
        return new CalculatorConnectResult(State, null, credentialReference, tier);
    }

    private CalculatorConnectResult Fail(string code, bool needsKey = false)
    {
        LastFailureCode = code;
        State = needsKey ? CalculatorConnectionState.NeedsKey : CalculatorConnectionState.Failed;
        _sessionId = null;
        return new CalculatorConnectResult(State, code, null, LastTier);
    }
}

/// <summary>Well-known cross-suite failure codes (mirrors the VCS host) plus client-side transport codes.</summary>
public static class CrossSuiteCodes
{
    public const string ProtocolIncompatible = "VCS_PROTOCOL_INCOMPATIBLE";
    public const string CapabilityUnavailable = "VCS_CAPABILITY_UNAVAILABLE";
    public const string CapabilityUnknown = "VCS_CAPABILITY_UNKNOWN";
    public const string ConsentRequired = "VCS_CONSENT_REQUIRED";
    public const string CredentialRejected = "VCS_CREDENTIAL_REJECTED";
    public const string SessionInvalid = "VCS_SESSION_INVALID";
    public const string SessionExpired = "VCS_SESSION_EXPIRED";
    public const string CalcInvalidExpression = "VCS_CALC_INVALID_EXPRESSION";
    public const string CalcNonExact = "VCS_CALC_NONEXACT";

    // Client-side connection-policy outcomes (no host round trip required).
    public const string EndpointUnreachable = "VCS_ENDPOINT_UNREACHABLE";
    public const string Timeout = "VCS_CONNECT_TIMEOUT";
    public const string TlsHandshakeFailed = "VCS_TLS_HANDSHAKE_FAILED";
    public const string ClientCertificateUntrusted = "VCS_CLIENT_CERT_UNTRUSTED";
    public const string ServerFingerprintMismatch = "VCS_SERVER_FINGERPRINT_MISMATCH";
    public const string PairingRequired = "VCS_PAIRING_REQUIRED";
    public const string ConfigurationInvalid = "VCS_CONFIGURATION_INVALID";
    public const string EndpointsExhausted = "VCS_ENDPOINTS_EXHAUSTED";

    public static string FromConnectionFailure(CrossSuiteConnectionFailure failure) => failure switch
    {
        CrossSuiteConnectionFailure.EndpointUnreachable => EndpointUnreachable,
        CrossSuiteConnectionFailure.Timeout => Timeout,
        CrossSuiteConnectionFailure.TlsHandshakeFailed => TlsHandshakeFailed,
        CrossSuiteConnectionFailure.ClientCertificateUntrusted => ClientCertificateUntrusted,
        CrossSuiteConnectionFailure.ServerFingerprintMismatch => ServerFingerprintMismatch,
        CrossSuiteConnectionFailure.ProtocolIncompatible => ProtocolIncompatible,
        CrossSuiteConnectionFailure.CapabilityUnavailable => CapabilityUnavailable,
        CrossSuiteConnectionFailure.PairingRequired => PairingRequired,
        CrossSuiteConnectionFailure.CredentialRejected => CredentialRejected,
        CrossSuiteConnectionFailure.ConfigurationInvalid => ConfigurationInvalid,
        _ => EndpointsExhausted,
    };
}
