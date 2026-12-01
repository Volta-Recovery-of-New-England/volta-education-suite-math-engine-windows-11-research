namespace VoltaMathEngine.Verification;

/// <summary>A derivation step with stable references to prerequisite steps.</summary>
public sealed record DerivationDependencyStep(
    string Id,
    TransformationRecord Transformation,
    IReadOnlyList<string> DependsOn);

/// <summary>Validates stable dependency references without requiring a linear expression history.</summary>
public sealed record DerivationDependencyGraph(IReadOnlyList<DerivationDependencyStep> Steps)
{
    public DerivationDependencyGraph Validate()
    {
        ArgumentNullException.ThrowIfNull(Steps);
        if (Steps.Count == 0) throw new ArgumentException("A dependency graph requires at least one derivation step.");
        var byId = new Dictionary<string, DerivationDependencyStep>(StringComparer.Ordinal);
        foreach (var step in Steps)
        {
            ArgumentNullException.ThrowIfNull(step);
            if (string.IsNullOrWhiteSpace(step.Id) || !byId.TryAdd(step.Id, step))
                throw new ArgumentException("Derivation step IDs must be non-empty and unique.");
            ArgumentNullException.ThrowIfNull(step.Transformation);
            if (step.Transformation.Before is null || step.Transformation.After is null || step.Transformation.Assumptions is null)
                throw new ArgumentException("Dependency steps must retain valid transformations.");
            ArgumentNullException.ThrowIfNull(step.DependsOn);
        }

        foreach (var step in Steps)
            foreach (var dependency in step.DependsOn)
                if (string.IsNullOrWhiteSpace(dependency) || dependency == step.Id || !byId.ContainsKey(dependency))
                    throw new ArgumentException($"Step '{step.Id}' contains a dangling or cyclic dependency reference.");

        var states = new Dictionary<string, byte>(StringComparer.Ordinal);
        foreach (var step in Steps) Visit(step.Id, byId, states);
        return this;
    }

    private static void Visit(string id, IReadOnlyDictionary<string, DerivationDependencyStep> byId, IDictionary<string, byte> states)
    {
        if (states.TryGetValue(id, out var state))
        {
            if (state == 1) throw new ArgumentException("Derivation dependency references contain a cycle.");
            if (state == 2) return;
        }

        states[id] = 1;
        foreach (var dependency in byId[id].DependsOn) Visit(dependency, byId, states);
        states[id] = 2;
    }
}
