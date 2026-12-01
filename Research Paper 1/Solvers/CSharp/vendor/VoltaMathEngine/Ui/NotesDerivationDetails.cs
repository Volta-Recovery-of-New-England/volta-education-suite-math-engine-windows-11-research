using VoltaMathEngine.Application;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ui;

public sealed partial class NotesPage
{
    public StepExplanation BuildDerivationStepDetails(HierarchicalDerivation derivation, string nodeId)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        ArgumentException.ThrowIfNullOrWhiteSpace(nodeId);
        derivation.Validate();
        var node = FindDerivationNode(derivation.Root, nodeId) ?? throw new KeyNotFoundException($"Derivation node '{nodeId}' was not found.");
        return new DeterministicStepExplanationBuilder().Build(node.Transformation);
    }

    public NoteDerivationProvenanceLink LinkScratchworkDerivation(string groupId, HierarchicalDerivation derivation)
        => Workspace.LinkScratchworkDerivation(groupId, derivation);

    private static HierarchicalDerivationNode? FindDerivationNode(HierarchicalDerivationNode node, string id)
    {
        if (node.Id == id) return node;
        foreach (var child in node.Children)
            if (FindDerivationNode(child, id) is { } found) return found;
        foreach (var alternative in node.Alternatives)
        {
            if (alternative.Id == id) return alternative.Root;
            if (FindDerivationNode(alternative.Root, id) is { } found) return found;
        }
        return null;
    }
}
