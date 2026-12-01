using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Substrate;

/// <summary>How a value moves along a promotion edge.</summary>
public enum PromotionEdgeClass { Exact, Lossy, Forbidden }

/// <summary>A registered numeric domain with its exactness and canonical-form rules.</summary>
public sealed record NumericDomainDescriptor(string DomainId, string OwningDomain, int SchemaVersion, bool IsExact, string CanonicalFormRule);

public sealed record PromotionEdge(string From, string To, PromotionEdgeClass Class, int Cost);

public sealed record PromotionPath(IReadOnlyList<string> Domains, int TotalCost, bool IsLossy);

public sealed record PromotionResolution(PromotionPath? Path, SubstrateDiagnostic Diagnostic);

/// <summary>
/// Promotion between domains as a directed graph. An exact path beats a lossy one at any cost, then the cheapest path wins;
/// equal-rank paths that differ are an ambiguity reported with a typed diagnostic rather than resolved by registration order.
/// </summary>
public sealed class NumericDomainGraph
{
    private readonly Dictionary<string, NumericDomainDescriptor> domains = new(StringComparer.Ordinal);
    private readonly List<PromotionEdge> edges = [];

    public SubstrateDiagnostic RegisterDomain(NumericDomainDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.DomainId) || string.IsNullOrWhiteSpace(descriptor.OwningDomain) || descriptor.SchemaVersion < 1 || string.IsNullOrWhiteSpace(descriptor.CanonicalFormRule))
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.DomainId ?? "", "A numeric domain needs an id, owner, schema version and canonical-form rule.");
        return domains.TryAdd(descriptor.DomainId, descriptor)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.DomainId, "A numeric domain id can be registered once.");
    }

    public SubstrateDiagnostic RegisterEdge(PromotionEdge edge)
    {
        if (!domains.ContainsKey(edge.From)) return new(SubstrateRefusalKind.UnknownIdentifier, edge.From, "The source domain is not registered.");
        if (!domains.ContainsKey(edge.To)) return new(SubstrateRefusalKind.UnknownIdentifier, edge.To, "The target domain is not registered.");
        if (edge.Cost < 0) return new(SubstrateRefusalKind.InvalidDescriptor, edge.From + ">" + edge.To, "Edge cost cannot be negative.");
        if (edges.Any(existing => existing.From == edge.From && existing.To == edge.To))
            return new(SubstrateRefusalKind.DuplicateIdentifier, edge.From + ">" + edge.To, "A promotion edge can be registered once.");
        edges.Add(edge);
        return SubstrateDiagnostic.None;
    }

    public IReadOnlyList<NumericDomainDescriptor> Domains => [.. domains.Values.OrderBy(static d => d.DomainId, StringComparer.Ordinal)];

    public PromotionResolution Resolve(string from, string to)
    {
        if (!domains.ContainsKey(from)) return new(null, new(SubstrateRefusalKind.UnknownIdentifier, from, "The source domain is not registered."));
        if (!domains.ContainsKey(to)) return new(null, new(SubstrateRefusalKind.UnknownIdentifier, to, "The target domain is not registered."));
        if (from == to) return new(new PromotionPath([from], 0, false), SubstrateDiagnostic.None);

        var usable = edges.Where(static e => e.Class != PromotionEdgeClass.Forbidden).ToList();
        var paths = new List<(List<string> Nodes, int Cost, bool Lossy)>();
        void Walk(List<string> nodes, int cost, bool lossy)
        {
            var tail = nodes[^1];
            if (tail == to) { paths.Add(([.. nodes], cost, lossy)); return; }
            foreach (var edge in usable.Where(e => e.From == tail && !nodes.Contains(e.To)))
            {
                nodes.Add(edge.To);
                Walk(nodes, cost + edge.Cost, lossy || edge.Class == PromotionEdgeClass.Lossy);
                nodes.RemoveAt(nodes.Count - 1);
            }
        }
        Walk([from], 0, false);

        if (paths.Count == 0)
            return new(null, new(SubstrateRefusalKind.UnknownIdentifier, from + ">" + to,
                edges.Any(e => e.From == from && e.To == to && e.Class == PromotionEdgeClass.Forbidden) ? "The promotion is forbidden." : "No promotion path exists."));
        var best = paths.OrderBy(static p => p.Lossy).ThenBy(static p => p.Cost).ToList();
        var top = best.Where(p => p.Lossy == best[0].Lossy && p.Cost == best[0].Cost).ToList();
        if (top.Count > 1)
            return new(null, new(SubstrateRefusalKind.InvalidDescriptor, from + ">" + to,
                "Ambiguous promotion: " + string.Join(" | ", top.Select(p => string.Join(">", p.Nodes)).OrderBy(static s => s, StringComparer.Ordinal))));
        return new(new PromotionPath(best[0].Nodes, best[0].Cost, best[0].Lossy), SubstrateDiagnostic.None);
    }
}

/// <summary>Values outside the finite reals, kept as named outcomes so host NaN and infinity never leak into results.</summary>
public enum ExtendedRealKind { Finite, PositiveInfinity, NegativeInfinity, Undefined }

public readonly record struct ExtendedReal(ExtendedRealKind Kind, decimal Value)
{
    public static ExtendedReal PositiveInfinity => new(ExtendedRealKind.PositiveInfinity, 0);
    public static ExtendedReal NegativeInfinity => new(ExtendedRealKind.NegativeInfinity, 0);
    public static ExtendedReal Undefined => new(ExtendedRealKind.Undefined, 0);
    public static ExtendedReal Of(decimal value) => new(ExtendedRealKind.Finite, value);

    /// <summary>Converts a host double; NaN becomes Undefined and infinities become the named infinities. Finite values outside decimal range are infinities of the same sign.</summary>
    public static ExtendedReal FromDouble(double value)
    {
        if (double.IsNaN(value)) return Undefined;
        if (double.IsPositiveInfinity(value) || value >= (double)decimal.MaxValue) return PositiveInfinity;
        if (double.IsNegativeInfinity(value) || value <= (double)decimal.MinValue) return NegativeInfinity;
        return Of((decimal)value);
    }

    public ExtendedReal Negate() => Kind switch
    {
        ExtendedRealKind.PositiveInfinity => NegativeInfinity,
        ExtendedRealKind.NegativeInfinity => PositiveInfinity,
        ExtendedRealKind.Finite => Of(-Value),
        _ => this
    };

    /// <summary>Sum: opposite infinities are Undefined, never silently finite.</summary>
    public ExtendedReal Add(ExtendedReal other)
    {
        if (Kind == ExtendedRealKind.Undefined || other.Kind == ExtendedRealKind.Undefined) return Undefined;
        if (Kind == ExtendedRealKind.Finite && other.Kind == ExtendedRealKind.Finite) return Of(Value + other.Value);
        if (Kind == ExtendedRealKind.Finite) return other;
        if (other.Kind == ExtendedRealKind.Finite) return this;
        return Kind == other.Kind ? this : Undefined;
    }

    /// <summary>Product: zero times infinity is Undefined.</summary>
    public ExtendedReal Multiply(ExtendedReal other)
    {
        if (Kind == ExtendedRealKind.Undefined || other.Kind == ExtendedRealKind.Undefined) return Undefined;
        if (Kind == ExtendedRealKind.Finite && other.Kind == ExtendedRealKind.Finite) return Of(Value * other.Value);
        var finite = Kind == ExtendedRealKind.Finite ? this : other;
        var infinite = Kind == ExtendedRealKind.Finite ? other : this;
        if (finite.Kind == ExtendedRealKind.Finite)
            return finite.Value == 0 ? Undefined : (finite.Value > 0 ? infinite : infinite.Negate());
        return Kind == other.Kind ? PositiveInfinity : NegativeInfinity;
    }

    /// <summary>Total order over comparable values; Undefined is unordered and yields null.</summary>
    public int? CompareTo(ExtendedReal other)
    {
        if (Kind == ExtendedRealKind.Undefined || other.Kind == ExtendedRealKind.Undefined) return null;
        static int Rank(ExtendedReal v) => v.Kind switch { ExtendedRealKind.NegativeInfinity => -1, ExtendedRealKind.PositiveInfinity => 1, _ => 0 };
        var (a, b) = (Rank(this), Rank(other));
        return a != b ? a.CompareTo(b) : a != 0 ? 0 : Value.CompareTo(other.Value);
    }
}

/// <summary>A certified interval [Lower, Upper] with exact rational endpoints. It is a proof of containment, never a heuristic estimate.</summary>
public sealed record CertifiedEnclosure
{
    public Rational Lower { get; }
    public Rational Upper { get; }

    public CertifiedEnclosure(Rational lower, Rational upper)
    {
        if (upper < lower) throw new ArgumentException("An enclosure needs lower <= upper.");
        Lower = lower;
        Upper = upper;
    }

    public static CertifiedEnclosure Exact(Rational value) => new(value, value);
    public Rational Width => Upper - Lower;
    public bool Contains(Rational value) => value >= Lower && value <= Upper;
    public CertifiedEnclosure Add(CertifiedEnclosure other) => new(Lower + other.Lower, Upper + other.Upper);
    public CertifiedEnclosure Subtract(CertifiedEnclosure other) => new(Lower - other.Upper, Upper - other.Lower);

    public CertifiedEnclosure Multiply(CertifiedEnclosure other)
    {
        var products = new[] { Lower * other.Lower, Lower * other.Upper, Upper * other.Lower, Upper * other.Upper };
        return new(products.Min(), products.Max());
    }

    /// <summary>Division is refused (null) when the divisor encloses zero, since the true quotient is then unbounded.</summary>
    public CertifiedEnclosure? Divide(CertifiedEnclosure other)
    {
        if (other.Contains(Rational.Zero)) return null;
        var quotients = new[] { Lower / other.Lower, Lower / other.Upper, Upper / other.Lower, Upper / other.Upper };
        return new(quotients.Min(), quotients.Max());
    }

    public bool Overlaps(CertifiedEnclosure other) => Lower <= other.Upper && other.Lower <= Upper;
}
