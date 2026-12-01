// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

using Grpc.Core;
using Pb = Vcs.Protocol.V1;

namespace Volta.CrossSuite.Client;

/// <summary>
/// A live, fully-validated CrossSuite channel: the underlying gRPC channel has
/// completed socket + TLS/mTLS + server-fingerprint pin + client-cert auth, and
/// <c>Hello</c> has negotiated a compatible protocol major with every required
/// capability granted. Disposing shuts the channel down.
/// </summary>
public sealed class CrossSuiteChannelSession : IDisposable
{
    private readonly Channel _channel;
    private bool _disposed;

    public CrossSuiteChannelSession(
        Channel channel,
        Pb.CrossSuite.CrossSuiteClient client,
        Pb.HelloResponse hello,
        CrossSuiteEndpoint endpoint,
        CrossSuiteTransportClass negotiatedTransportClass,
        string? observedServerFingerprint,
        bool secure)
    {
        _channel = channel;
        Client = client;
        Hello = hello;
        Endpoint = endpoint;
        NegotiatedTransportClass = negotiatedTransportClass;
        ObservedServerFingerprint = observedServerFingerprint;
        Secure = secure;
        GrantedCapabilities = hello.GrantedCapabilities.Select(capability => capability.CapabilityId).ToArray();
    }

    public Pb.CrossSuite.CrossSuiteClient Client { get; }

    public Pb.HelloResponse Hello { get; }

    public CrossSuiteEndpoint Endpoint { get; }

    public CrossSuiteTransportClass NegotiatedTransportClass { get; }

    /// <summary>SHA-256 (hex, lower-case) of the server leaf certificate actually presented, or null on a plaintext loopback session.</summary>
    public string? ObservedServerFingerprint { get; }

    /// <summary>False only for an explicit plaintext loopback-development session.</summary>
    public bool Secure { get; }

    public IReadOnlyList<string> GrantedCapabilities { get; }

    public void Dispose()
    {
        if (_disposed)
            return;
        _disposed = true;
        try
        {
            _channel.ShutdownAsync().Wait(TimeSpan.FromSeconds(5));
        }
        catch (AggregateException)
        {
            // Channel already faulted / shutting down; nothing actionable on dispose.
        }
    }
}
