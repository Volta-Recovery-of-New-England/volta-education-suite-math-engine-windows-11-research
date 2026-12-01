using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Substrate;

/// <summary>Outcome of a substrate lookup or registration that can refuse without throwing.</summary>
public enum SubstrateRefusalKind { None, UnknownIdentifier, DuplicateIdentifier, ProviderUnavailable, IncompatibleSchema, InvalidDescriptor, OutsideDomain, PrecisionExhausted }

public sealed record SubstrateDiagnostic(SubstrateRefusalKind Kind, string Subject, string Detail)
{
    public static SubstrateDiagnostic None { get; } = new(SubstrateRefusalKind.None, "", "");
    public bool IsRefusal => Kind != SubstrateRefusalKind.None;
}

/// <summary>How a node family's payload participates in persistence.</summary>
public enum NodeSerializationPolicy { SourceText, StructuredPayload, NotPersisted }

/// <summary>
/// Stable identity of a node family. Semantics come from <see cref="FamilyId"/> and <see cref="SchemaVersion"/> only, never from
/// registration order, CLR type name, display label or plugin load order.
/// </summary>
public sealed record NodeFamilyDescriptor(string FamilyId, string OwningDomain, int SchemaVersion, NodeSerializationPolicy Serialization,
    int MinimumReadableSchemaVersion, string? RequiredProviderId = null)
{
    public SubstrateDiagnostic Validate()
    {
        if (string.IsNullOrWhiteSpace(FamilyId) || FamilyId.Any(char.IsWhiteSpace) || string.IsNullOrWhiteSpace(OwningDomain) ||
            SchemaVersion < 1 || MinimumReadableSchemaVersion < 1 || MinimumReadableSchemaVersion > SchemaVersion)
            return new(SubstrateRefusalKind.InvalidDescriptor, FamilyId ?? "", "A node family needs a token id, an owning domain and a coherent schema range.");
        return SubstrateDiagnostic.None;
    }

    /// <summary>Whether a payload written at <paramref name="writtenVersion"/> can be read by this family.</summary>
    public bool CanRead(int writtenVersion) => writtenVersion >= MinimumReadableSchemaVersion && writtenVersion <= SchemaVersion;
}

/// <summary>An expression node owned by a registered family; canonical form is derived from family id, schema version and payload.</summary>
public sealed class ExtensionExpression : ExpressionNode
{
    public ExtensionExpression(string familyId, int schemaVersion, string payload, IEnumerable<ExpressionNode>? children = null)
        : base(ExpressionNodeKind.Extension, [.. children ?? []])
    {
        FamilyId = Token(familyId, nameof(familyId), "Family id");
        if (schemaVersion < 1) throw new ArgumentOutOfRangeException(nameof(schemaVersion));
        SchemaVersion = schemaVersion;
        Payload = payload ?? throw new ArgumentNullException(nameof(payload));
    }

    public string FamilyId { get; }
    public int SchemaVersion { get; }
    public string Payload { get; }

    protected override void AppendCanonicalForm(System.Text.StringBuilder builder)
    {
        builder.Append($"extension({Quote(FamilyId)},{SchemaVersion},{Quote(Payload)};");
        AppendJoined(builder, Children);
        builder.Append(')');
    }
}

/// <summary>Registry of node families keyed by stable id. Registration order never changes what an id means.</summary>
public sealed class NodeFamilyRegistry
{
    private readonly Dictionary<string, NodeFamilyDescriptor> families = new(StringComparer.Ordinal);

    public SubstrateDiagnostic Register(NodeFamilyDescriptor descriptor)
    {
        var validity = descriptor.Validate();
        if (validity.IsRefusal) return validity;
        if (families.ContainsKey(descriptor.FamilyId))
            return new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.FamilyId, "A node family id can be registered once.");
        families[descriptor.FamilyId] = descriptor;
        return SubstrateDiagnostic.None;
    }

    public IReadOnlyList<NodeFamilyDescriptor> List() => [.. families.Values.OrderBy(static family => family.FamilyId, StringComparer.Ordinal)];

    public bool TryGet(string familyId, out NodeFamilyDescriptor descriptor)
        => families.TryGetValue(familyId, out descriptor!);

    /// <summary>Checks that a node can be used: its family is registered, readable at the written version, and its provider (if any) is present.</summary>
    public SubstrateDiagnostic Admit(ExtensionExpression node, IReadOnlySet<string> availableProviders)
    {
        if (!families.TryGetValue(node.FamilyId, out var family))
            return new(SubstrateRefusalKind.UnknownIdentifier, node.FamilyId, "No node family is registered under this id.");
        if (!family.CanRead(node.SchemaVersion))
            return new(SubstrateRefusalKind.IncompatibleSchema, node.FamilyId, $"Schema version {node.SchemaVersion} is outside {family.MinimumReadableSchemaVersion}..{family.SchemaVersion}.");
        if (family.RequiredProviderId is { } provider && !availableProviders.Contains(provider))
            return new(SubstrateRefusalKind.ProviderUnavailable, node.FamilyId, "provider-unavailable:" + provider);
        return SubstrateDiagnostic.None;
    }

    /// <summary>The first extension node in the tree that cannot be admitted, or none.</summary>
    public SubstrateDiagnostic AdmitTree(ExpressionNode root, IReadOnlySet<string> availableProviders)
    {
        foreach (var node in root.TraversePreOrder().OfType<ExtensionExpression>())
        {
            var result = Admit(node, availableProviders);
            if (result.IsRefusal) return result;
        }
        return SubstrateDiagnostic.None;
    }

    /// <summary>Compatibility manifest entries, sorted by id so the manifest is independent of registration order.</summary>
    public NodeSchemaManifest BuildManifest() => new(1, [.. List().Select(static family => new NodeSchemaManifestEntry(
        family.FamilyId, family.OwningDomain, family.SchemaVersion, family.MinimumReadableSchemaVersion, family.Serialization.ToString()))]);
}

public sealed record NodeSchemaManifestEntry(string FamilyId, string OwningDomain, int SchemaVersion, int MinimumReadableSchemaVersion, string Serialization);

/// <summary>Machine-readable record of which node schema versions this build writes and reads.</summary>
public sealed record NodeSchemaManifest(int ManifestVersion, ImmutableArray<NodeSchemaManifestEntry> Families)
{
    /// <summary>Whether data described by <paramref name="written"/> can be read by this manifest; every written family must be known and readable.</summary>
    public IReadOnlyList<SubstrateDiagnostic> CheckReadable(NodeSchemaManifest written)
    {
        var diagnostics = new List<SubstrateDiagnostic>();
        foreach (var entry in written.Families)
        {
            var known = Families.FirstOrDefault(family => family.FamilyId == entry.FamilyId);
            if (known is null) diagnostics.Add(new(SubstrateRefusalKind.UnknownIdentifier, entry.FamilyId, "The reading build does not know this family."));
            else if (entry.SchemaVersion < known.MinimumReadableSchemaVersion || entry.SchemaVersion > known.SchemaVersion)
                diagnostics.Add(new(SubstrateRefusalKind.IncompatibleSchema, entry.FamilyId, $"Written version {entry.SchemaVersion} is outside {known.MinimumReadableSchemaVersion}..{known.SchemaVersion}."));
        }
        return diagnostics;
    }
}
