using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Formulas;

public sealed record FormulaVariableValidationIssue(string Code, string Variable, string Detail);

public sealed record FormulaVariableValidationResult(
    bool IsValid,
    IReadOnlyDictionary<string, FormulaVariableDefinition> ResolvedDefinitions,
    IReadOnlyList<FormulaVariableValidationIssue> Issues)
{
    public FormulaVariableValidationResult Validate()
    {
        if (ResolvedDefinitions is null || Issues is null || IsValid != (Issues.Count == 0) || Issues.Any(issue => issue is null || string.IsNullOrWhiteSpace(issue.Code)))
            throw new ArgumentException("Formula variable validation result is inconsistent.");
        return this;
    }
}

/// <summary>Resolves local formula meanings before generic symbol meanings and rejects missing or conflicting local definitions.</summary>
public static class FormulaVariableDefinitionValidator
{
    public static FormulaVariableValidationResult Validate(FormulaLibraryEntry entry,
        IReadOnlyDictionary<string, FormulaVariableDefinition>? genericDefinitions = null)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        genericDefinitions ??= new Dictionary<string, FormulaVariableDefinition>(StringComparer.Ordinal);
        if (genericDefinitions.Any(pair => string.IsNullOrWhiteSpace(pair.Key) || pair.Value is null || pair.Key != pair.Value.Name))
            throw new ArgumentException("Generic symbol definitions require matching stable names.", nameof(genericDefinitions));
        foreach (var definition in genericDefinitions.Values) definition.Validate();

        var issues = new List<FormulaVariableValidationIssue>();
        var localGroups = entry.Variables.GroupBy(variable => variable.Name, StringComparer.Ordinal).ToArray();
        foreach (var group in localGroups.Where(group => group.Skip(1).Any()))
            if (group.Skip(1).Any(definition => !AreCompatible(group.First(), definition)))
                issues.Add(new("incompatible-local-definitions", group.Key, "A formula defines incompatible meanings or constraints for the same symbol."));

        var locals = localGroups.ToDictionary(group => group.Key, group => group.First(), StringComparer.Ordinal);
        var names = entry.CanonicalExpression.TraversePreOrder().OfType<SymbolExpression>()
            .Select(symbol => symbol.Name).Distinct(StringComparer.Ordinal);
        var resolved = new Dictionary<string, FormulaVariableDefinition>(StringComparer.Ordinal);
        foreach (var name in names)
        {
            if (locals.TryGetValue(name, out var local)) resolved[name] = local;
            else if (genericDefinitions.TryGetValue(name, out var generic)) resolved[name] = generic;
            else issues.Add(new("unbound-symbol", name, "The canonical formula contains a symbol without a local or generic definition."));
        }

        return new FormulaVariableValidationResult(issues.Count == 0, resolved, issues).Validate();
    }

    public static FormulaVariableDefinition? Resolve(string name, IReadOnlyList<FormulaVariableDefinition> localDefinitions,
        IReadOnlyDictionary<string, FormulaVariableDefinition>? genericDefinitions = null)
    {
        ArgumentNullException.ThrowIfNull(name);
        ArgumentNullException.ThrowIfNull(localDefinitions);
        var local = localDefinitions.FirstOrDefault(definition => definition.Name.Equals(name, StringComparison.Ordinal));
        if (local is not null) return local;
        return genericDefinitions is not null && genericDefinitions.TryGetValue(name, out var generic) ? generic : null;
    }

    private static bool AreCompatible(FormulaVariableDefinition left, FormulaVariableDefinition right)
        => left.Name == right.Name && left.Meaning == right.Meaning && left.MathematicalType == right.MathematicalType &&
            left.SignOrDomainConstraint == right.SignOrDomainConstraint && left.DefaultConvention == right.DefaultConvention &&
            DimensionsEqual(left.Dimension, right.Dimension);

    private static bool DimensionsEqual(FormulaDimension? left, FormulaDimension? right)
        => left is null ? right is null : right is not null && left.Exponents.Count == right.Exponents.Count &&
            left.Exponents.All(pair => right.Exponents.TryGetValue(pair.Key, out var exponent) && exponent == pair.Value);
}
