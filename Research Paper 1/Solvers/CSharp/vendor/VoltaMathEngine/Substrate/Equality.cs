using System.Security.Cryptography;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>
/// Equality notions that sit beside, and never replace, <see cref="ExpressionNode.Equals(object?)"/>, which stays structural.
/// </summary>
public static class ExpressionEquality
{
    /// <summary>Equal up to renaming of bound variables.</summary>
    public static bool AlphaEqual(ExpressionNode left, ExpressionNode right) => AlphaEquivalence.AreEquivalent(left, right);

    /// <summary>Equal as unordered collections: the same members with the same multiplicities, in any order.</summary>
    public static bool UnorderedEqual(IEnumerable<ExpressionNode> left, IEnumerable<ExpressionNode> right, bool alphaAware = false)
    {
        var comparer = Comparer<ExpressionNode>.Create(CanonicalExpressionOrdering.Compare);
        Func<ExpressionNode, ExpressionNode> key = alphaAware ? AlphaEquivalence.Normalize : static node => node;
        var a = left.Select(key).Order(comparer).ToList();
        var b = right.Select(key).Order(comparer).ToList();
        return a.Count == b.Count && a.Zip(b).All(static pair => pair.First.Equals(pair.Second));
    }
}

/// <summary>What is known about whether two approximate quantities are the same. Tolerance agreement is never reported as equality.</summary>
public enum ApproximateEqualityStatus { ExactlyEqual, Distinct, WithinTolerance, Undecided }

public static class ApproximateEquality
{
    /// <summary>
    /// Enclosures of one point each that coincide are exactly equal; disjoint enclosures are provably distinct;
    /// overlapping enclosures prove nothing, so the answer is undecided unless a tolerance is supplied and the gap is inside it.
    /// </summary>
    public static ApproximateEqualityStatus Compare(CertifiedEnclosure left, CertifiedEnclosure right, Rational? tolerance = null)
    {
        if (left.Width == Rational.Zero && right.Width == Rational.Zero && left.Lower == right.Lower) return ApproximateEqualityStatus.ExactlyEqual;
        if (!left.Overlaps(right))
        {
            var gap = left.Upper < right.Lower ? right.Lower - left.Upper : left.Lower - right.Upper;
            return tolerance is { } limit && gap <= limit ? ApproximateEqualityStatus.WithinTolerance : ApproximateEqualityStatus.Distinct;
        }
        return tolerance is { } allowed && left.Width + right.Width <= allowed ? ApproximateEqualityStatus.WithinTolerance : ApproximateEqualityStatus.Undecided;
    }
}

/// <summary>
/// A hash of an expression's meaning rather than its shape: bound variable names do not matter, but the branch policy,
/// domain, special outcome and identity-participating annotations do. The version prefix changes whenever the recipe does.
/// </summary>
public static class SemanticHash
{
    public const int Version = 1;

    public static string Compute(ExpressionNode expression, string branchPolicyId, DomainSet? domain = null, SpecialOutcomeKind? outcome = null,
        IEnumerable<Annotation>? annotations = null, AnnotationKindRegistry? registry = null)
    {
        var normalized = AlphaEquivalence.Normalize(expression);
        var builder = new StringBuilder(SemanticIdentity.Key(normalized, branchPolicyId, domain, outcome));
        if (annotations is not null && registry is not null)
            foreach (var group in annotations.GroupBy(static a => a.KindId, StringComparer.Ordinal).OrderBy(static g => g.Key, StringComparer.Ordinal))
                if (registry.TryGet(group.Key, out var descriptor) && descriptor.IdentityRole == AnnotationIdentityRole.IdentityParticipating)
                    builder.Append('|').Append(group.Key).Append('@').Append(descriptor.SchemaVersion).Append('=')
                        .Append(string.Join(";", group.Select(static a => a.Value).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal)));
        return $"v{Version}:" + Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(builder.ToString())));
    }
}
