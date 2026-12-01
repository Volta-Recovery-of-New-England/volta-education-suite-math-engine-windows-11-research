// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

namespace Volta.CrossSuite.Client;

/// <summary>Outcome of a single-endpoint dial attempt.</summary>
public sealed class CrossSuiteDialResult
{
    private CrossSuiteDialResult(CrossSuiteChannelSession? session, CrossSuiteConnectionFailure failure, string detail)
    {
        Session = session;
        Failure = failure;
        Detail = detail;
    }

    public CrossSuiteChannelSession? Session { get; }

    public CrossSuiteConnectionFailure Failure { get; }

    public string Detail { get; }

    public bool Ok => Session is not null;

    public static CrossSuiteDialResult Connected(CrossSuiteChannelSession session) =>
        new(session, CrossSuiteConnectionFailure.None, string.Empty);

    public static CrossSuiteDialResult Rejected(CrossSuiteConnectionFailure failure, string detail) =>
        new(null, failure, detail ?? string.Empty);
}

/// <summary>
/// Transport seam for a single candidate. The real implementation
/// (<see cref="GrpcCrossSuiteConnector"/>) performs socket + TLS/mTLS + server
/// fingerprint pin + client-certificate auth + <c>Hello</c> + protocol-major +
/// required-capability checks. Tests substitute a fake.
/// </summary>
public interface ICrossSuiteConnector
{
    Task<CrossSuiteDialResult> DialAsync(
        CrossSuiteEndpoint endpoint,
        CrossSuiteConnectionPolicy policy,
        CancellationToken cancellationToken);
}
