using System.Collections.Immutable;
using System.Security.Cryptography;
using System.Text;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Substrate;

/// <summary>Whether an annotation changes what an expression means (and therefore its identity) or only describes it.</summary>
public enum AnnotationIdentityRole { Informational, IdentityParticipating }

/// <summary>A registered annotation kind. Identity role is declared by the kind, never inferred from the payload.</summary>
/// <param name="InvalidatedBy">Rewrite classes (for example "changes-value") after which this annotation no longer describes the result and must be dropped.</param>
public sealed record AnnotationKindDescriptor(string KindId, string OwningDomain, int SchemaVersion, AnnotationIdentityRole IdentityRole,
    ImmutableArray<string> InvalidatedBy = default)
{
    public bool IsInvalidatedBy(string rewriteClass) => !InvalidatedBy.IsDefaultOrEmpty && InvalidatedBy.Contains(rewriteClass, StringComparer.Ordinal);
}

public sealed record Annotation(string KindId, string Value);

public sealed class AnnotationKindRegistry
{
    private readonly Dictionary<string, AnnotationKindDescriptor> kinds = new(StringComparer.Ordinal);

    public SubstrateDiagnostic Register(AnnotationKindDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.KindId) || string.IsNullOrWhiteSpace(descriptor.OwningDomain) || descriptor.SchemaVersion < 1)
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.KindId ?? "", "An annotation kind needs an id, an owning domain and a schema version.");
        if (!kinds.TryAdd(descriptor.KindId, descriptor))
            return new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.KindId, "An annotation kind id can be registered once.");
        return SubstrateDiagnostic.None;
    }

    public bool TryGet(string kindId, out AnnotationKindDescriptor descriptor) => kinds.TryGetValue(kindId, out descriptor!);
    public IReadOnlyList<AnnotationKindDescriptor> List() => [.. kinds.Values.OrderBy(static kind => kind.KindId, StringComparer.Ordinal)];
}

/// <summary>
/// An expression paired with annotations. The node tree and its equality are untouched: annotations live beside the tree, so two
/// identical subtrees keep distinct annotation sets, and only identity-participating kinds feed <see cref="IdentityKey"/>.
/// </summary>
public sealed class AnnotatedExpression
{
    private readonly ImmutableSortedDictionary<string, ImmutableSortedSet<string>> byKind;

    private AnnotatedExpression(ExpressionNode node, ImmutableSortedDictionary<string, ImmutableSortedSet<string>> byKind, AnnotationKindRegistry registry)
    {
        Node = node;
        this.byKind = byKind;
        Registry = registry;
    }

    public ExpressionNode Node { get; }
    public AnnotationKindRegistry Registry { get; }

    public static AnnotatedExpression Create(ExpressionNode node, AnnotationKindRegistry registry)
        => new(node ?? throw new ArgumentNullException(nameof(node)), ImmutableSortedDictionary.Create<string, ImmutableSortedSet<string>>(StringComparer.Ordinal), registry);

    /// <summary>Adds an annotation; an unregistered kind is a refusal, never silently kept.</summary>
    public (AnnotatedExpression Result, SubstrateDiagnostic Diagnostic) With(Annotation annotation)
    {
        if (!Registry.TryGet(annotation.KindId, out _))
            return (this, new(SubstrateRefusalKind.UnknownIdentifier, annotation.KindId, "No annotation kind is registered under this id."));
        var values = byKind.TryGetValue(annotation.KindId, out var existing) ? existing : ImmutableSortedSet.Create<string>(StringComparer.Ordinal);
        return (new(Node, byKind.SetItem(annotation.KindId, values.Add(annotation.Value)), Registry), SubstrateDiagnostic.None);
    }

    /// <summary>
    /// Carries annotations across a rewrite. Kinds that declare the rewrite class as invalidating are dropped and returned so the caller can
    /// recompute them; kinds that are not registered are never carried.
    /// </summary>
    public (AnnotatedExpression Result, IReadOnlyList<Annotation> Dropped) AfterRewrite(ExpressionNode rewritten, string rewriteClass)
    {
        ArgumentNullException.ThrowIfNull(rewritten);
        var kept = ImmutableSortedDictionary.Create<string, ImmutableSortedSet<string>>(StringComparer.Ordinal);
        var dropped = new List<Annotation>();
        foreach (var (kind, values) in byKind)
        {
            if (Registry.TryGet(kind, out var descriptor) && !descriptor.IsInvalidatedBy(rewriteClass)) kept = kept.Add(kind, values);
            else dropped.AddRange(values.Select(value => new Annotation(kind, value)));
        }
        return (new(rewritten, kept, Registry), dropped);
    }

    public IReadOnlyList<Annotation> Annotations
        => [.. byKind.SelectMany(static pair => pair.Value.Select(value => new Annotation(pair.Key, value)))];

    /// <summary>Canonical text of the node plus only the identity-participating annotations, in kind then value order.</summary>
    public string IdentityKey
    {
        get
        {
            var builder = new StringBuilder(Node.CanonicalForm);
            foreach (var (kind, values) in byKind)
                if (Registry.TryGet(kind, out var descriptor) && descriptor.IdentityRole == AnnotationIdentityRole.IdentityParticipating)
                    builder.Append('|').Append(kind).Append('@').Append(descriptor.SchemaVersion).Append('=').Append(string.Join(";", values));
            return builder.ToString();
        }
    }

    /// <summary>Hash of <see cref="IdentityKey"/>, stable across processes.</summary>
    public string IdentityHash => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(IdentityKey)));
}
