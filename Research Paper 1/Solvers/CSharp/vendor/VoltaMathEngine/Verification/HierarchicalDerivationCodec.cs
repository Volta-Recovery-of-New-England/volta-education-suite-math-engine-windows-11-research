using System.Text.Json;
using System.Text.Json.Serialization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Verification;

public sealed record HierarchicalDerivationArchive(
    HierarchicalDerivation Derivation,
    DerivationDependencyGraph? Dependencies = null,
    DerivationSourceMap? SourceMap = null,
    IReadOnlyList<CompressedDerivationStep>? Compression = null);

/// <summary>Versioned expression-source codec for durable derivation structure and verification metadata.</summary>
public static class HierarchicalDerivationCodec
{
    private const int CurrentVersion = 1;
    private static readonly JsonSerializerOptions Options = CreateOptions();

    public static string Serialize(HierarchicalDerivationArchive archive)
    {
        ArgumentNullException.ThrowIfNull(archive);
        archive.Derivation.Validate();
        archive.Dependencies?.Validate();
        archive.SourceMap?.Validate();
        var document = new Document(
            CurrentVersion,
            archive.Derivation.Coverage,
            WriteNode(archive.Derivation.Root),
            archive.Dependencies?.Steps.Select(step => new Dependency(step.Id, WriteTransformation(step.Transformation), step.DependsOn.ToArray())).ToArray(),
            archive.SourceMap is null ? null : new SourceMap(archive.SourceMap.SourceText, archive.SourceMap.Links.Select(link =>
                new SourceLink(link.StepId, link.ExpressionPath, link.SourceSpan?.Start, link.SourceSpan?.Length, link.SourceFragment, link.ProvenanceReference)).ToArray()),
            archive.Compression?.Select(step => new Compression(step.FirstStepNumber, step.LastStepNumber, ExpressionSourceSerializer.Serialize(step.Before), ExpressionSourceSerializer.Serialize(step.After), step.RuleId, step.SourceSteps.Select(WriteStep).ToArray())).ToArray());
        return JsonSerializer.Serialize(document, Options);
    }

    public static HierarchicalDerivationArchive Deserialize(string json)
    {
        if (string.IsNullOrWhiteSpace(json)) throw new ArgumentException("Derivation archive content is required.", nameof(json));
        var document = JsonSerializer.Deserialize<Document>(json, Options) ?? throw new ArgumentException("Derivation archive content is invalid.", nameof(json));
        if (document.Version != CurrentVersion) throw new NotSupportedException($"Derivation archive version '{document.Version}' is unsupported.");
        var derivation = new HierarchicalDerivation(ReadNode(document.Root), document.Coverage).Validate();
        var dependencies = document.Dependencies is null ? null : new DerivationDependencyGraph(document.Dependencies.Select(step =>
            new DerivationDependencyStep(step.Id, ReadTransformation(step.Transformation), step.DependsOn)).ToArray()).Validate();
        var sourceMap = document.SourceMap is null ? null : new DerivationSourceMap(document.SourceMap.SourceText, document.SourceMap.Links.Select(link =>
        {
            var hasStart = link.Start is not null;
            var hasLength = link.Length is not null;
            if (hasStart != hasLength) throw new ArgumentException("Serialized source spans require both a start and length.");
            return new DerivationSourceLink(link.StepId, link.ExpressionPath, hasStart ? new(link.Start!.Value, link.Length!.Value) : null, link.SourceFragment, link.ProvenanceReference);
        }).ToArray()).Validate();
        var compression = document.Compression?.Select(step => new CompressedDerivationStep(
            step.FirstStepNumber, step.LastStepNumber, Parse(step.Before), Parse(step.After), step.RuleId,
            step.SourceSteps.Select(ReadStep).ToArray())).ToArray();
        if (compression is not null && compression.Any(step => step.FirstStepNumber < 1 || step.LastStepNumber < step.FirstStepNumber || step.SourceSteps.Count == 0))
            throw new ArgumentException("Serialized compression metadata is invalid.");
        return new(derivation, dependencies, sourceMap, compression);
    }

    private static Node WriteNode(HierarchicalDerivationNode node)
        => new(node.Id, node.Order, WriteTransformation(node.Transformation),
            node.Children.Select(WriteNode).ToArray(),
            node.Alternatives.Select(branch => new Alternative(branch.Id, WriteNode(branch.Root),
                branch.Condition is null ? null : ExpressionSourceSerializer.Serialize(branch.Condition), branch.State, branch.DecisionEvidence)).ToArray());

    private static HierarchicalDerivationNode ReadNode(Node node)
    {
        ArgumentNullException.ThrowIfNull(node);
        return new(node.Id, node.Order, ReadTransformation(node.Transformation),
            node.Children.Select(ReadNode).ToArray(),
            node.Alternatives.Select(branch => new DerivationAlternative(branch.Id, ReadNode(branch.Root),
                branch.Condition is null ? null : Parse(branch.Condition), branch.State, branch.DecisionEvidence)).ToArray());
    }

    private static Step WriteStep(DerivationStep step)
        => new(step.Number, WriteTransformation(step.Transformation), step.ParentSteps.ToArray(), step.Label, step.Verification);

    private static DerivationStep ReadStep(Step step)
        => new(step.Number, ReadTransformation(step.Transformation), step.ParentSteps, step.Label, step.Verification);

    private static Transformation WriteTransformation(TransformationRecord record)
        => new(ExpressionSourceSerializer.Serialize(record.Before), ExpressionSourceSerializer.Serialize(record.After), record.OperationId, record.RuleId,
            record.Assumptions.OrderBy(pair => pair.Key, StringComparer.Ordinal).Select(pair => new Assumption(pair.Key, pair.Value)).ToArray(), record.Status, record.Provenance);

    private static TransformationRecord ReadTransformation(Transformation record)
        => new(Parse(record.Before), Parse(record.After), record.OperationId, record.RuleId,
            record.Assumptions.ToDictionary(pair => pair.Key, pair => pair.Value, StringComparer.Ordinal), record.Status, record.Provenance);

    private static ExpressionNode Parse(string source)
        => new MathExpressionParser().Parse(source).Expression ?? throw new ArgumentException("Serialized mathematical source did not parse.");

    private static JsonSerializerOptions CreateOptions()
    {
        var options = new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase };
        options.Converters.Add(new JsonStringEnumConverter());
        return options;
    }

    private sealed record Document(int Version, ProvenanceCoverage Coverage, Node Root, Dependency[]? Dependencies, SourceMap? SourceMap, Compression[]? Compression);
    private sealed record Node(string Id, int Order, Transformation Transformation, Node[] Children, Alternative[] Alternatives);
    private sealed record Alternative(string Id, Node Root, string? Condition, DerivationBranchState State, string? DecisionEvidence);
    private sealed record Transformation(string Before, string After, string OperationId, string? RuleId, Assumption[] Assumptions, SymbolicResultStatus Status, string? Provenance);
    private sealed record Assumption(string Key, string Value);
    private sealed record Dependency(string Id, Transformation Transformation, string[] DependsOn);
    private sealed record SourceMap(string SourceText, SourceLink[] Links);
    private sealed record SourceLink(string StepId, string ExpressionPath, int? Start, int? Length, string? SourceFragment, string? ProvenanceReference);
    private sealed record Step(int Number, Transformation Transformation, int[] ParentSteps, string Label, VerificationStatus Verification);
    private sealed record Compression(int FirstStepNumber, int LastStepNumber, string Before, string After, string? RuleId, Step[] SourceSteps);
}
