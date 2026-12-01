// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

namespace Volta.CrossSuite.Client;

/// <summary>Expected CrossSuite wire protocol version. Major must match; a higher host minor is fine.</summary>
public readonly record struct CrossSuiteProtocolExpectation(uint Major, uint Minor)
{
    public static CrossSuiteProtocolExpectation Default { get; } = new(1, 0);
}

/// <summary>
/// The full client-side connection policy: the ordered candidate list plus the
/// knobs that gate plaintext, overlay use, timeouts and capability requirements.
/// </summary>
public sealed class CrossSuiteConnectionPolicy
{
    private readonly List<CrossSuiteEndpoint> _orderedCandidates;

    public CrossSuiteConnectionPolicy(
        IEnumerable<CrossSuiteEndpoint> candidates,
        IEnumerable<string> requiredCapabilities,
        TimeSpan connectionTimeout,
        bool allowLoopbackDevelopment,
        bool overlayEnabled,
        CrossSuiteProtocolExpectation? expectedProtocol = null)
    {
        ArgumentNullException.ThrowIfNull(candidates);
        ArgumentNullException.ThrowIfNull(requiredCapabilities);
        if (connectionTimeout <= TimeSpan.Zero)
            throw new ArgumentOutOfRangeException(nameof(connectionTimeout));

        RequiredCapabilities = requiredCapabilities
            .Where(capability => !string.IsNullOrWhiteSpace(capability))
            .Distinct(StringComparer.Ordinal)
            .ToArray();
        ConnectionTimeout = connectionTimeout;
        AllowLoopbackDevelopment = allowLoopbackDevelopment;
        OverlayEnabled = overlayEnabled;
        ExpectedProtocol = expectedProtocol ?? CrossSuiteProtocolExpectation.Default;
        _orderedCandidates = Order(candidates, overlayEnabled);
    }

    /// <summary>Candidates already materialised in deterministic fallback order.</summary>
    public IReadOnlyList<CrossSuiteEndpoint> OrderedCandidates => _orderedCandidates;

    public IReadOnlyList<string> RequiredCapabilities { get; }

    public TimeSpan ConnectionTimeout { get; }

    /// <summary>When true a loopback candidate with no pinned fingerprint may use plaintext.</summary>
    public bool AllowLoopbackDevelopment { get; }

    /// <summary>When false, overlay candidates are dropped entirely.</summary>
    public bool OverlayEnabled { get; }

    public CrossSuiteProtocolExpectation ExpectedProtocol { get; }

    private static int ClassRank(CrossSuiteTransportClass transportClass) => transportClass switch
    {
        CrossSuiteTransportClass.Loopback => 0,
        CrossSuiteTransportClass.PrivateNetwork => 1,
        CrossSuiteTransportClass.Overlay => 2,
        _ => 3,
    };

    private static List<CrossSuiteEndpoint> Order(IEnumerable<CrossSuiteEndpoint> candidates, bool overlayEnabled)
    {
        var ordered = new List<CrossSuiteEndpoint>();
        foreach (var candidate in candidates)
        {
            ArgumentNullException.ThrowIfNull(candidate);
            if (!overlayEnabled && candidate.TransportClass == CrossSuiteTransportClass.Overlay)
                continue;
            ordered.Add(candidate);
        }

        return ordered
            .Select((endpoint, index) => (endpoint, index))
            .OrderBy(pair => ClassRank(pair.endpoint.TransportClass))
            .ThenBy(pair => pair.endpoint.Priority)
            .ThenBy(pair => pair.index)
            .Select(pair => pair.endpoint)
            .ToList();
    }
}
