using System.Collections.Immutable;
using System.Numerics;
using System.Text.Json;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>Refinement of certified enclosures: every step must stay inside the previous one, or the sequence is not a proof of anything.</summary>
public static class EnclosureRefinement
{
    public static bool IsSubsetOf(this CertifiedEnclosure inner, CertifiedEnclosure outer) => inner.Lower >= outer.Lower && inner.Upper <= outer.Upper;

    /// <summary>Checks that each enclosure is contained in the one before it. The first violation is named, never repaired.</summary>
    public static SubstrateDiagnostic CheckNested(IReadOnlyList<CertifiedEnclosure> sequence)
    {
        for (var index = 1; index < sequence.Count; index++)
            if (!sequence[index].IsSubsetOf(sequence[index - 1]))
                return new(SubstrateRefusalKind.InvalidDescriptor, "refinement", $"Enclosure {index} is not contained in enclosure {index - 1}.");
        return SubstrateDiagnostic.None;
    }

    /// <summary>
    /// Enclosures of an algebraic number, one per bisection step, starting from its isolating interval. The interval is refined at most
    /// <paramref name="steps"/> times and stops early once its width is within <paramref name="targetWidth"/>.
    /// </summary>
    public static IReadOnlyList<CertifiedEnclosure> Sequence(AlgebraicNumber number, int steps, Rational? targetWidth = null)
    {
        ArgumentNullException.ThrowIfNull(number);
        if (steps < 0) throw new ArgumentOutOfRangeException(nameof(steps));
        var result = new List<CertifiedEnclosure> { new(number.LowerBound, number.UpperBound) };
        var current = number;
        for (var step = 0; step < steps && !(targetWidth is { } target && result[^1].Width <= target); step++)
        {
            current = current.Refined();
            result.Add(new(current.LowerBound, current.UpperBound));
        }
        return result;
    }
}

/// <summary>
/// Precision for an operation made of several constituents. One context, with the guard policy applied once, is handed to every
/// constituent, so a vector or matrix cannot be computed with different precisions in different slots.
/// </summary>
public static class CompositePrecision
{
    public static (IReadOnlyList<T> Results, EvaluationContext Context, SubstrateDiagnostic Diagnostic) Evaluate<T>(
        GuardPrecisionPolicyRegistry policies, string policyId, PrecisionOperation operation, EvaluationContext context,
        int constituents, Func<int, EvaluationContext, T> compute)
    {
        ArgumentNullException.ThrowIfNull(compute);
        if (constituents < 0) throw new ArgumentOutOfRangeException(nameof(constituents));
        var (applied, diagnostic) = policies.Apply(policyId, operation, context);
        if (diagnostic.IsRefusal) return ([], context, diagnostic);
        var results = new List<T>(constituents);
        for (var index = 0; index < constituents; index++) results.Add(compute(index, applied));
        return (results, applied, SubstrateDiagnostic.None);
    }
}

/// <summary>Elementwise approximate equality for vectors and matrices. The aggregate is only as strong as its weakest element.</summary>
public static class CompositeApproximateEquality
{
    public static ApproximateEqualityStatus CompareVectors(IReadOnlyList<CertifiedEnclosure> left, IReadOnlyList<CertifiedEnclosure> right, Rational? tolerance = null)
    {
        if (left.Count != right.Count) return ApproximateEqualityStatus.Distinct;
        var statuses = left.Select((value, index) => ApproximateEquality.Compare(value, right[index], tolerance)).ToList();
        if (statuses.Contains(ApproximateEqualityStatus.Distinct)) return ApproximateEqualityStatus.Distinct;
        if (statuses.Contains(ApproximateEqualityStatus.Undecided)) return ApproximateEqualityStatus.Undecided;
        return statuses.Contains(ApproximateEqualityStatus.WithinTolerance) ? ApproximateEqualityStatus.WithinTolerance : ApproximateEqualityStatus.ExactlyEqual;
    }

    public static ApproximateEqualityStatus CompareMatrices(IReadOnlyList<IReadOnlyList<CertifiedEnclosure>> left, IReadOnlyList<IReadOnlyList<CertifiedEnclosure>> right, Rational? tolerance = null)
    {
        if (left.Count != right.Count || left.Zip(right).Any(static pair => pair.First.Count != pair.Second.Count)) return ApproximateEqualityStatus.Distinct;
        return CompareVectors([.. left.SelectMany(static row => row)], [.. right.SelectMany(static row => row)], tolerance);
    }
}

/// <summary>
/// Text form of an extension node: family, schema version, payload and children. Reading goes back through the family registry, so an
/// unknown family, an unreadable schema or a missing provider is refused rather than silently reconstructed.
/// </summary>
public static class ExtensionNodeCodec
{
    public static string Serialize(ExtensionExpression node)
    {
        var (text, diagnostic) = TrySerialize(node);
        return diagnostic.IsRefusal ? throw new NotSupportedException(diagnostic.Detail) : text!;
    }

    public static (string? Text, SubstrateDiagnostic Diagnostic) TrySerialize(ExtensionExpression node)
    {
        var (element, diagnostic) = ToElement(node);
        return diagnostic.IsRefusal ? (null, diagnostic) : (JsonSerializer.Serialize(element), SubstrateDiagnostic.None);
    }

    public static (ExtensionExpression? Node, SubstrateDiagnostic Diagnostic) Deserialize(string text, NodeFamilyRegistry families, IReadOnlySet<string> availableProviders)
    {
        try
        {
            using var document = JsonDocument.Parse(text);
            var (node, diagnostic) = FromElement(document.RootElement, families, availableProviders);
            if (diagnostic.IsRefusal) return (null, diagnostic);
            return node is ExtensionExpression extension
                ? (extension, SubstrateDiagnostic.None)
                : (null, new(SubstrateRefusalKind.InvalidDescriptor, "extension", "The text does not describe an extension node."));
        }
        catch (Exception error) when (error is JsonException or InvalidOperationException or ArgumentException or FormatException)
        {
            // Wrong JSON types and invalid tokens (an empty symbol, a family id with spaces) are malformed input, not crashes.
            return (null, new(SubstrateRefusalKind.InvalidDescriptor, "extension", "The extension node text is not well formed."));
        }
    }

    private static (Dictionary<string, object?> Element, SubstrateDiagnostic Diagnostic) ToElement(ExpressionNode node)
    {
        switch (node)
        {
            case ExtensionExpression extension:
                var children = new List<object?>();
                foreach (var child in extension.Children)
                {
                    var (element, diagnostic) = ToElement(child);
                    if (diagnostic.IsRefusal) return (element, diagnostic);
                    children.Add(element);
                }
                return (new() { ["kind"] = "extension", ["family"] = extension.FamilyId, ["version"] = extension.SchemaVersion, ["payload"] = extension.Payload, ["children"] = children }, SubstrateDiagnostic.None);
            case SymbolExpression symbol:
                return (new() { ["kind"] = "symbol", ["name"] = symbol.Name }, SubstrateDiagnostic.None);
            case LiteralExpression { LiteralKind: LiteralKind.Integer } literal:
                return (new() { ["kind"] = "integer", ["value"] = literal.Value }, SubstrateDiagnostic.None);
            default:
                return ([], new(SubstrateRefusalKind.InvalidDescriptor, node.Kind.ToString(), $"A {node.Kind} child has no extension node form."));
        }
    }

    private static (ExpressionNode? Node, SubstrateDiagnostic Diagnostic) FromElement(JsonElement element, NodeFamilyRegistry families, IReadOnlySet<string> providers)
    {
        var bad = new SubstrateDiagnostic(SubstrateRefusalKind.InvalidDescriptor, "extension", "The extension node text is missing a required field.");
        if (element.ValueKind != JsonValueKind.Object || !element.TryGetProperty("kind", out var kindElement) || kindElement.GetString() is not { } kind) return (null, bad);
        switch (kind)
        {
            case "symbol" when element.TryGetProperty("name", out var name) && name.GetString() is { } symbolName:
                return (new SymbolExpression(symbolName), SubstrateDiagnostic.None);
            case "integer" when element.TryGetProperty("value", out var value) && BigInteger.TryParse(value.GetString(), out var integer):
                return (LiteralExpression.Integer(integer), SubstrateDiagnostic.None);
            case "extension":
                if (!element.TryGetProperty("family", out var family) || family.GetString() is not { } familyId
                    || !element.TryGetProperty("version", out var version) || !version.TryGetInt32(out var schemaVersion)
                    || !element.TryGetProperty("payload", out var payload) || payload.GetString() is not { } payloadText
                    || !element.TryGetProperty("children", out var childElements) || childElements.ValueKind != JsonValueKind.Array)
                    return (null, bad);
                var children = new List<ExpressionNode>();
                foreach (var childElement in childElements.EnumerateArray())
                {
                    var (child, diagnostic) = FromElement(childElement, families, providers);
                    if (diagnostic.IsRefusal) return (null, diagnostic);
                    children.Add(child!);
                }
                if (schemaVersion < 1) return (null, new(SubstrateRefusalKind.IncompatibleSchema, familyId, "A schema version starts at one."));
                var node = new ExtensionExpression(familyId, schemaVersion, payloadText, children);
                var admission = families.Admit(node, providers);
                return admission.IsRefusal ? (null, admission) : (node, SubstrateDiagnostic.None);
            default:
                return (null, bad);
        }
    }
}
