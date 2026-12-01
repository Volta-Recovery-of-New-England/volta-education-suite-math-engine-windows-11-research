namespace VoltaMathEngine.Substrate;

/// <summary>A registered kind of result a composite reference may point at.</summary>
public sealed record ResultReferenceTypeDescriptor(string TypeId, string OwningDomain, int SchemaVersion);

/// <summary>Points at a part of a composite result by stable type id, result id and component path, never by position in a UI list.</summary>
public sealed record CompositeResultReference(string TypeId, string ResultId, IReadOnlyList<string> ComponentPath)
{
    public string Key => $"{TypeId}:{ResultId}/{string.Join("/", ComponentPath)}";

    /// <summary>Whether the key form is unambiguous: separators never appear inside an id or component, and a component path is present.</summary>
    public bool HasStableKey => IsKeyPart(TypeId, ':') && IsKeyPart(ResultId, '/') && ComponentPath.Count > 0 && ComponentPath.All(static part => IsKeyPart(part, '/'));

    /// <summary>Reads a reference back from <see cref="Key"/>; anything that is not a key is a refusal to read, not an exception.</summary>
    public static bool TryParseKey(string? key, out CompositeResultReference reference)
    {
        reference = null!;
        if (string.IsNullOrWhiteSpace(key)) return false;
        var colon = key.IndexOf(':');
        var slash = key.IndexOf('/');
        if (colon <= 0 || slash <= colon + 1 || slash == key.Length - 1) return false;
        var path = key[(slash + 1)..].Split('/');
        var parsed = new CompositeResultReference(key[..colon], key[(colon + 1)..slash], path);
        if (!parsed.HasStableKey) return false;
        reference = parsed;
        return true;
    }

    private static bool IsKeyPart(string part, char separator) => !string.IsNullOrWhiteSpace(part) && part.IndexOf(separator) < 0 && part.IndexOf(':') < 0 && part.IndexOf('/') < 0;
}

public sealed class ResultReferenceRegistry
{
    private readonly Dictionary<string, ResultReferenceTypeDescriptor> types = new(StringComparer.Ordinal);
    private readonly Dictionary<string, HashSet<string>> componentsByResult = new(StringComparer.Ordinal);

    public SubstrateDiagnostic RegisterType(ResultReferenceTypeDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.TypeId) || string.IsNullOrWhiteSpace(descriptor.OwningDomain) || descriptor.SchemaVersion < 1)
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.TypeId ?? "", "A result reference type needs an id, an owning domain and a schema version.");
        return types.TryAdd(descriptor.TypeId, descriptor)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.TypeId, "A result reference type id can be registered once.");
    }

    /// <summary>Declares that a result owns a component path so references to it can later be resolved.</summary>
    public SubstrateDiagnostic Publish(string typeId, string resultId, IEnumerable<string> componentPaths)
    {
        if (!types.ContainsKey(typeId)) return new(SubstrateRefusalKind.UnknownIdentifier, typeId, "No result reference type is registered under this id.");
        var key = typeId + ":" + resultId;
        if (!componentsByResult.TryGetValue(key, out var set)) componentsByResult[key] = set = new(StringComparer.Ordinal);
        foreach (var path in componentPaths) set.Add(path);
        return SubstrateDiagnostic.None;
    }

    /// <summary>Resolves a reference; a stale reference (unknown type, result or component) is a typed refusal, not an exception.</summary>
    public SubstrateDiagnostic Resolve(CompositeResultReference reference)
    {
        if (!types.ContainsKey(reference.TypeId)) return new(SubstrateRefusalKind.UnknownIdentifier, reference.TypeId, "No result reference type is registered under this id.");
        if (!componentsByResult.TryGetValue(reference.TypeId + ":" + reference.ResultId, out var set))
            return new(SubstrateRefusalKind.UnknownIdentifier, reference.ResultId, "The referenced result is not published.");
        return set.Contains(string.Join("/", reference.ComponentPath))
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.UnknownIdentifier, reference.Key, "The referenced component is not part of the result.");
    }
}
