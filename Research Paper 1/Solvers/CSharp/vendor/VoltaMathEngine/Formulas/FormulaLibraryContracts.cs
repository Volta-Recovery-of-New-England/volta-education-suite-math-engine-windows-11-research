using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Formulas;

public enum FormulaMathematicalType { Scalar, Vector, Matrix, Equation, Function, Statistic, Geometry, Other }
public enum FormulaRelationshipKind { EquivalentForm, DerivedForm, Inverse, SolveForVariant, Prerequisite, RelatedTopic, Generalization, SpecialCase }
public enum FormulaConditionKind { Positive, Nonnegative, Nonzero, Integer, InInterval, Convergent, EqualTo, NotEqualTo, CustomPredicate }
[Flags]
public enum FormulaEvaluationSuitability { None = 0, Exact = 1, Numerical = 2, ExactAndNumerical = Exact | Numerical }

public sealed record FormulaDimension(IReadOnlyDictionary<string, int> Exponents)
{
    public FormulaDimension Validate()
    {
        if (Exponents is null || Exponents.Any(pair => string.IsNullOrWhiteSpace(pair.Key)))
            throw new ArgumentException("A formula dimension requires named exponents.");
        return this;
    }
}

public sealed record FormulaVariableDefinition(
    string Name,
    string Meaning,
    FormulaMathematicalType MathematicalType,
    FormulaDimension? Dimension = null,
    FormulaConditionKind? SignOrDomainConstraint = null,
    string? DefaultConvention = null,
    IReadOnlyList<string>? Aliases = null)
{
    public FormulaVariableDefinition Validate()
    {
        if (string.IsNullOrWhiteSpace(Name) || string.IsNullOrWhiteSpace(Meaning) || !Enum.IsDefined(MathematicalType) ||
            SignOrDomainConstraint is { } constraint && !Enum.IsDefined(constraint))
            throw new ArgumentException("Formula variable metadata is incomplete or invalid.");
        Dimension?.Validate();
        if (Aliases?.Any(string.IsNullOrWhiteSpace) == true) throw new ArgumentException("Formula variable aliases must not be blank.");
        return this;
    }
}

public sealed record FormulaApplicabilityCondition(
    string Id,
    string Predicate,
    FormulaConditionKind Kind,
    string Explanation,
    ExpressionNode? Expression = null,
    string? LowerBound = null,
    string? UpperBound = null)
{
    public FormulaApplicabilityCondition Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Predicate) || !Enum.IsDefined(Kind) || string.IsNullOrWhiteSpace(Explanation))
            throw new ArgumentException("Formula applicability metadata requires an identifier, predicate, type, and explanation.");
        return this;
    }
}

public sealed record FormulaRelationship(string FormulaId, FormulaRelationshipKind Kind, bool IsBidirectional)
{
    public FormulaRelationship Validate()
    {
        if (string.IsNullOrWhiteSpace(FormulaId) || !Enum.IsDefined(Kind)) throw new ArgumentException("Formula relationships require a stable target identifier and kind.");
        return this;
    }
}

/// <summary>A formula entry stores canonical math and structured metadata independently of its presentation.</summary>
public sealed record FormulaLibraryEntry(
    string Id,
    int ContentVersion,
    string Title,
    ExpressionNode CanonicalExpression,
    FormulaMathematicalType MathematicalType,
    IReadOnlyList<string> Categories,
    IReadOnlyList<string> Aliases,
    IReadOnlyList<FormulaVariableDefinition> Variables,
    IReadOnlyList<FormulaApplicabilityCondition> ApplicabilityConditions,
    FormulaDimension? OutputDimension,
    IReadOnlyList<string> SupportedSolveTargets,
    IReadOnlyList<FormulaRelationship> RelatedFormulas,
    string UsageGuidance,
    bool IsDeprecated = false,
    string? ReplacementFormulaId = null,
    FormulaEvaluationSuitability EvaluationSuitability = FormulaEvaluationSuitability.ExactAndNumerical)
{
    public string CanonicalSource => ExpressionSourceSerializer.Serialize(CanonicalExpression);

    public FormulaLibraryEntry Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || ContentVersion < 1 || string.IsNullOrWhiteSpace(Title) || CanonicalExpression is null ||
            !Enum.IsDefined(MathematicalType) || !Enum.IsDefined(EvaluationSuitability) || EvaluationSuitability == FormulaEvaluationSuitability.None || Categories is null || Aliases is null || Variables is null ||
            ApplicabilityConditions is null || SupportedSolveTargets is null || RelatedFormulas is null || UsageGuidance is null)
            throw new ArgumentException("Formula entries require stable identity, canonical math, and metadata collections.");
        if (Categories.Any(string.IsNullOrWhiteSpace) || Aliases.Any(string.IsNullOrWhiteSpace) || SupportedSolveTargets.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Formula categories, aliases, and solve targets must not be blank.");
        if (Variables.Any(variable => variable is null) || ApplicabilityConditions.Any(condition => condition is null) || RelatedFormulas.Any(related => related is null))
            throw new ArgumentException("Formula metadata collections must not contain null entries.");
        foreach (var variable in Variables) variable.Validate();
        foreach (var condition in ApplicabilityConditions) condition.Validate();
        foreach (var related in RelatedFormulas) related.Validate();
        OutputDimension?.Validate();
        if (IsDeprecated && string.IsNullOrWhiteSpace(ReplacementFormulaId)) throw new ArgumentException("Deprecated formulas require an explicit replacement identifier.");
        if (!IsDeprecated && ReplacementFormulaId is not null) throw new ArgumentException("Active formulas cannot declare a deprecated replacement.");
        return this;
    }
}
