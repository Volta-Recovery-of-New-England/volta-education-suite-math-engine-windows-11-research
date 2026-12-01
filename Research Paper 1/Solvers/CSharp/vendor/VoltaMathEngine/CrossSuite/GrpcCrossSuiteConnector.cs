// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using System.Net.Sockets;
using Grpc.Core;
using Pb = Vcs.Protocol.V1;

namespace Volta.CrossSuite.Client;

/// <summary>
/// Production <see cref="ICrossSuiteConnector"/> over <c>Grpc.Core</c>. Enforces,
/// in order: TCP reachability, TLS/mutual-TLS handshake, server-certificate
/// fingerprint pin, client-certificate acceptance, <c>Hello</c>, protocol-major
/// compatibility, required-capability availability. Plaintext is used only for an
/// explicit loopback-development candidate with no pinned fingerprint.
/// </summary>
public sealed class GrpcCrossSuiteConnector : ICrossSuiteConnector
{
    private readonly string _deviceId;
    private readonly string _model;
    private readonly string _softwareVersion;

    public GrpcCrossSuiteConnector(string deviceId = "volta-cross-suite-client", string model = "volta-cross-suite-client", string softwareVersion = "1.0")
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(deviceId);
        _deviceId = deviceId;
        _model = model;
        _softwareVersion = softwareVersion;
    }

    public async Task<CrossSuiteDialResult> DialAsync(
        CrossSuiteEndpoint endpoint,
        CrossSuiteConnectionPolicy policy,
        CancellationToken cancellationToken)
    {
        ArgumentNullException.ThrowIfNull(endpoint);
        ArgumentNullException.ThrowIfNull(policy);

        using var timeout = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
        timeout.CancelAfter(policy.ConnectionTimeout);

        var reachability = await ProbeTcpAsync(endpoint, timeout.Token, cancellationToken).ConfigureAwait(false);
        if (reachability is not null)
            return reachability;

        var secure = endpoint.HasPinnedFingerprint || endpoint.TransportClass != CrossSuiteTransportClass.Loopback;
        var pin = new ServerPinState(endpoint.ExpectedServerCertificateFingerprint);

        Channel channel;
        try
        {
            channel = secure ? BuildSecureChannel(endpoint, pin) : BuildInsecureChannel(endpoint);
        }
#pragma warning disable CA1031 // Configuration / key-material errors must fail this candidate, not the walk.
        catch (Exception)
        {
            return CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.ConfigurationInvalid, "CrossSuite TLS configuration is invalid");
        }
#pragma warning restore CA1031

        try
        {
            try
            {
                await channel.ConnectAsync(DateTime.UtcNow.Add(policy.ConnectionTimeout)).WaitAsync(timeout.Token).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                await ShutdownAsync(channel).ConfigureAwait(false);
                throw;
            }
            catch (Exception exception) when (exception is OperationCanceledException or RpcException or IOException)
            {
                return Classify(endpoint, pin, secure, exception, await ShutdownAsync(channel).ConfigureAwait(false));
            }

            var hello = new Pb.HelloRequest
            {
                ProtocolVersion = new Pb.ProtocolVersion { Major = policy.ExpectedProtocol.Major, Minor = policy.ExpectedProtocol.Minor },
                Device = new Pb.DeviceIdentity { DeviceId = _deviceId, Model = _model, SoftwareVersion = _softwareVersion },
            };
            foreach (var capability in policy.RequiredCapabilities)
                hello.RequiredCapabilities.Add(capability);

            var client = new Pb.CrossSuite.CrossSuiteClient(channel);
            Pb.HelloResponse response;
            try
            {
                response = await client.HelloAsync(hello, deadline: DateTime.UtcNow.Add(policy.ConnectionTimeout), cancellationToken: timeout.Token);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                await ShutdownAsync(channel).ConfigureAwait(false);
                throw;
            }
            catch (RpcException exception) when (cancellationToken.IsCancellationRequested && exception.StatusCode == StatusCode.Cancelled)
            {
                await ShutdownAsync(channel).ConfigureAwait(false);
                throw new OperationCanceledException("CrossSuite connection was canceled by the caller.", exception, cancellationToken);
            }
            catch (RpcException exception)
            {
                return Classify(endpoint, pin, secure, exception, await ShutdownAsync(channel).ConfigureAwait(false));
            }

            var verdict = Evaluate(policy, response);
            if (verdict != CrossSuiteConnectionFailure.None)
            {
                await ShutdownAsync(channel).ConfigureAwait(false);
                return CrossSuiteDialResult.Rejected(verdict, DescribeHello(response));
            }

            var session = new CrossSuiteChannelSession(
                channel, client, response, endpoint, endpoint.TransportClass, pin.Observed, secure);
            return CrossSuiteDialResult.Connected(session);
        }
#pragma warning disable CA1031 // Any residual failure fails this candidate only.
        catch (Exception exception) when (exception is not OperationCanceledException)
        {
            await ShutdownAsync(channel).ConfigureAwait(false);
            return CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.EndpointUnreachable, "CrossSuite candidate was unreachable");
        }
#pragma warning restore CA1031
    }

    private static async Task<CrossSuiteDialResult?> ProbeTcpAsync(
        CrossSuiteEndpoint endpoint, CancellationToken timeoutToken, CancellationToken callerToken)
    {
        using var tcp = new TcpClient();
        try
        {
            await tcp.ConnectAsync(endpoint.Host, endpoint.Port, timeoutToken).ConfigureAwait(false);
            return null;
        }
        catch (OperationCanceledException) when (callerToken.IsCancellationRequested)
        {
            throw;
        }
        catch (OperationCanceledException)
        {
            return CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.Timeout, $"TCP connect to {endpoint.Authority} timed out");
        }
        catch (SocketException exception)
        {
            return CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.EndpointUnreachable, $"{endpoint.Authority}: {exception.SocketErrorCode}");
        }
    }

    private Channel BuildInsecureChannel(CrossSuiteEndpoint endpoint) =>
        new(endpoint.Host, endpoint.Port, ChannelCredentials.Insecure);

    private Channel BuildSecureChannel(CrossSuiteEndpoint endpoint, ServerPinState pin)
    {
        if (string.IsNullOrWhiteSpace(endpoint.ServerCaCertificatesPemPath))
            throw new InvalidOperationException("ServerCaCertificatesPemPath is required for mutual TLS");
        if (endpoint.ClientCertificate.IsAbsent)
            throw new InvalidOperationException("a client certificate is required for mutual TLS");

        var caPem = File.ReadAllText(endpoint.ServerCaCertificatesPemPath);
        var keyMaterial = WindowsCertificateResolver.Resolve(endpoint.ClientCertificate);
        var credentials = new SslCredentials(
            caPem,
            new KeyCertificatePair(keyMaterial.CertificatePem, keyMaterial.PrivateKeyPem),
            pin.Verify);

        var options = new List<ChannelOption>
        {
            new(ChannelOptions.SslTargetNameOverride, endpoint.TlsServerName ?? endpoint.Host),
        };
        return new Channel(endpoint.Host, endpoint.Port, credentials, options);
    }

    private CrossSuiteConnectionFailure Evaluate(CrossSuiteConnectionPolicy policy, Pb.HelloResponse response)
    {
        if (!response.Compatible)
        {
            var code = response.Failure?.Code;
            return code == "VCS_CAPABILITY_UNAVAILABLE"
                ? CrossSuiteConnectionFailure.CapabilityUnavailable
                : CrossSuiteConnectionFailure.ProtocolIncompatible;
        }

        if (response.ProtocolVersion is null || response.ProtocolVersion.Major != policy.ExpectedProtocol.Major)
            return CrossSuiteConnectionFailure.ProtocolIncompatible;

        var granted = response.GrantedCapabilities.Select(capability => capability.CapabilityId).ToHashSet(StringComparer.Ordinal);
        return policy.RequiredCapabilities.All(granted.Contains)
            ? CrossSuiteConnectionFailure.None
            : CrossSuiteConnectionFailure.CapabilityUnavailable;
    }

    private static CrossSuiteDialResult Classify(
        CrossSuiteEndpoint endpoint, ServerPinState pin, bool secure, Exception exception, string _)
    {
        if (pin.Mismatch)
            return CrossSuiteDialResult.Rejected(
                CrossSuiteConnectionFailure.ServerFingerprintMismatch,
                $"{endpoint.Authority}: server certificate fingerprint {pin.Observed} does not match the pinned value");

        if (exception is RpcException rpc)
        {
            return rpc.StatusCode switch
            {
                StatusCode.Unauthenticated => CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.ClientCertificateUntrusted, "client certificate authentication failed"),
                StatusCode.DeadlineExceeded => CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.Timeout, "CrossSuite handshake timed out"),
                _ when secure => CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.TlsHandshakeFailed, "CrossSuite TLS handshake failed"),
                _ => CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.EndpointUnreachable, "CrossSuite endpoint was unreachable"),
            };
        }

        if (exception is OperationCanceledException)
            return CrossSuiteDialResult.Rejected(CrossSuiteConnectionFailure.Timeout, $"{endpoint.Authority}: handshake timed out");

        return CrossSuiteDialResult.Rejected(
            secure ? CrossSuiteConnectionFailure.TlsHandshakeFailed : CrossSuiteConnectionFailure.EndpointUnreachable,
            secure ? "CrossSuite TLS handshake failed" : "CrossSuite endpoint was unreachable");
    }

    private static string DescribeHello(Pb.HelloResponse response) =>
        response.Failure is { } failure ? failure.Code : $"host protocol {response.ProtocolVersion?.Major}.{response.ProtocolVersion?.Minor}";

    private static async Task<string> ShutdownAsync(Channel channel)
    {
        try
        {
            await channel.ShutdownAsync().ConfigureAwait(false);
        }
#pragma warning disable CA1031 // Best-effort cleanup.
        catch (Exception)
        {
            // ignored
        }
#pragma warning restore CA1031
        return string.Empty;
    }

    /// <summary>Mutable pin-verification state shared with the native handshake callback.</summary>
    private sealed class ServerPinState
    {
        private readonly string? _expected;

        public ServerPinState(string? expected) => _expected = expected;

        public string? Observed { get; private set; }

        public bool Mismatch { get; private set; }

        public bool Invoked { get; private set; }

        public bool Verify(VerifyPeerContext context)
        {
            Invoked = true;
            if (string.IsNullOrEmpty(context.PeerPem))
            {
                Mismatch = _expected is not null;
                return _expected is null;
            }

            try
            {
                Observed = CrossSuiteCertificateFingerprint.FromPem(context.PeerPem);
            }
#pragma warning disable CA1031 // A malformed peer PEM is a failed pin, not a crash.
            catch (Exception)
            {
                Mismatch = true;
                return false;
            }
#pragma warning restore CA1031

            if (_expected is null)
                return true;

            Mismatch = !CrossSuiteCertificateFingerprint.Matches(_expected, Observed);
            return !Mismatch;
        }
    }
}
