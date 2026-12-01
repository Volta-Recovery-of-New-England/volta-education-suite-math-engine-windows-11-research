// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

namespace Volta.CrossSuite.Client;

/// <summary>
/// Distinguishable client-side connection failure reasons. These are transport /
/// policy outcomes and are intentionally separate from the VCS structured
/// protobuf failure codes (which describe host-side rejections).
/// </summary>
public enum CrossSuiteConnectionFailure
{
    None = 0,
    EndpointUnreachable,
    Timeout,
    TlsHandshakeFailed,
    ClientCertificateUntrusted,
    ServerFingerprintMismatch,
    ProtocolIncompatible,
    CapabilityUnavailable,
    PairingRequired,
    CredentialRejected,
    ConfigurationInvalid,
    AllEndpointsExhausted,
}

/// <summary>One candidate's attempt result, recorded whether it succeeded or not.</summary>
public sealed record CrossSuiteCandidateFailure(
    string Authority,
    CrossSuiteTransportClass TransportClass,
    CrossSuiteConnectionFailure Failure,
    string Detail);

/// <summary>Raised when <see cref="CrossSuiteConnector.ConnectWithFallbackAsync"/> exhausts every candidate.</summary>
public sealed class CrossSuiteConnectionException : Exception
{
    public CrossSuiteConnectionException(CrossSuiteConnectionFailure failure, string message, IReadOnlyList<CrossSuiteCandidateFailure> attempts)
        : base(message)
    {
        Failure = failure;
        Attempts = attempts;
    }

    public CrossSuiteConnectionException(CrossSuiteConnectionFailure failure, string message)
        : this(failure, message, Array.Empty<CrossSuiteCandidateFailure>())
    {
    }

    public CrossSuiteConnectionFailure Failure { get; }

    public IReadOnlyList<CrossSuiteCandidateFailure> Attempts { get; }
}

/// <summary>Result of a fallback walk: either a live session or a structured failure.</summary>
public sealed class CrossSuiteConnectOutcome : IDisposable
{
    private CrossSuiteConnectOutcome(
        CrossSuiteChannelSession? session,
        CrossSuiteTransportClass? tierUsed,
        CrossSuiteConnectionFailure failure,
        string? failureDetail,
        IReadOnlyList<CrossSuiteCandidateFailure> attempts)
    {
        Session = session;
        TierUsed = tierUsed;
        Failure = failure;
        FailureDetail = failureDetail;
        Attempts = attempts;
    }

    public bool Connected => Session is not null;

    public CrossSuiteChannelSession? Session { get; }

    /// <summary>Which transport class actually established the session.</summary>
    public CrossSuiteTransportClass? TierUsed { get; }

    public CrossSuiteConnectionFailure Failure { get; }

    public string? FailureDetail { get; }

    public IReadOnlyList<CrossSuiteCandidateFailure> Attempts { get; }

    internal static CrossSuiteConnectOutcome Success(CrossSuiteChannelSession session, IReadOnlyList<CrossSuiteCandidateFailure> attempts) =>
        new(session, session.NegotiatedTransportClass, CrossSuiteConnectionFailure.None, null, attempts);

    internal static CrossSuiteConnectOutcome Failed(
        CrossSuiteConnectionFailure failure,
        string detail,
        IReadOnlyList<CrossSuiteCandidateFailure> attempts) =>
        new(null, null, failure, detail, attempts);

    public void Dispose() => Session?.Dispose();
}
