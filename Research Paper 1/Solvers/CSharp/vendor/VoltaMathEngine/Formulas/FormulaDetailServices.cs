using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Formulas;

public sealed record FormulaDetailView(string Id, string Title, string CanonicalSource, FormulaMathematicalType MathematicalType,
    IReadOnlyList<string> Categories, IReadOnlyList<FormulaVariableDefinition> Variables, string UsageGuidance,
    IReadOnlyList<FormulaApplicabilityCondition> Conditions, IReadOnlyList<FormulaRelationship> RelatedFormulas,
    IReadOnlyList<string> SolveTargets, FormulaEvaluationSuitability Suitability,
    VoltaMathEngine.Ui.ExpressionLayoutResult MathPrintLayout);

public static class FormulaDetailBuilder
{
    public static FormulaDetailView Build(FormulaLibraryEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        var layout = new VoltaMathEngine.Ui.CanonicalExpressionLayoutEngine().Layout(entry.CanonicalExpression, source: entry.CanonicalSource);
        return new(entry.Id, entry.Title, entry.CanonicalSource, entry.MathematicalType, entry.Categories.ToArray(),
            entry.Variables.ToArray(), entry.UsageGuidance, entry.ApplicabilityConditions.ToArray(), entry.RelatedFormulas.ToArray(),
            entry.SupportedSolveTargets.ToArray(), entry.EvaluationSuitability, layout);
    }
}

public sealed record FormulaSubstitutionPreview(string SourceWithValues, EvaluationResult? Evaluation, string? Diagnostic,
    FormulaUnitValidationResult? UnitValidation = null)
{
    public bool IsEvaluated => Evaluation?.IsSuccess == true;
}

public sealed class FormulaSubstitutionPreviewService(MathExpressionParser? parser = null, NumericalEvaluator? evaluator = null)
{
    private readonly MathExpressionParser _parser = parser ?? new();
    private readonly NumericalEvaluator _evaluator = evaluator ?? new();

    public FormulaSubstitutionPreview Preview(FormulaLibraryEntry entry, IReadOnlyDictionary<string, string> values,
        EvaluationContext? context = null, IReadOnlyDictionary<string, string>? units = null)
    {
        ArgumentNullException.ThrowIfNull(entry);
        ArgumentNullException.ThrowIfNull(values);
        entry.Validate();
        var mappings = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        foreach (var (name, source) in values)
        {
            if (!entry.Variables.Any(variable => variable.Name == name)) return new(entry.CanonicalSource, null, $"Unknown formula variable '{name}'.");
            var parsed = _parser.Parse(source);
            if (!parsed.IsSuccess || parsed.Expression is null) return new(entry.CanonicalSource, null, $"Value for '{name}' is not a valid expression.");
            mappings.Add(name, parsed.Expression);
        }
        var substituted = SubstitutionService.Apply(entry.CanonicalExpression, mappings);
        if (!substituted.IsSuccess || substituted.Expression is null) return new(entry.CanonicalSource, null, substituted.Diagnostic);
        var sourceWithValues = ExpressionSourceSerializer.Serialize(substituted.Expression);
        var unitValidation = FormulaUnitValidationService.Validate(entry, units);
        if (unitValidation.Status == FormulaUnitValidationStatus.InvalidRequest)
            return new(sourceWithValues, null, unitValidation.Diagnostic, unitValidation);
        if (unitValidation.Status == FormulaUnitValidationStatus.ProviderUnavailable)
            return new(sourceWithValues, null, unitValidation.Diagnostic, unitValidation);
        var applicability = new FormulaApplicabilityEvaluator().Assess(entry, AssumptionSet.Empty, mappings);
        if (applicability.Status == FormulaApplicabilityStatus.Violated)
            return new(sourceWithValues, null, "formula-applicability-violated:" + string.Join(",", applicability.Conditions.Where(item => item.Status == FormulaApplicabilityStatus.Violated).Select(item => item.Condition.Id)), unitValidation);
        if (mappings.Count != entry.Variables.Count) return new(sourceWithValues, null, "Provide a value for every formula variable to evaluate the preview.", unitValidation);
        return new(sourceWithValues, _evaluator.Evaluate(substituted.Expression, context ?? new EvaluationContext(EvaluationIntent.Exact, 34, 0)), null, unitValidation);
    }
}

public enum FormulaSolveActionStatus { Available, UnsupportedTarget, ProviderUnavailable }

/// <summary>
/// The outcome of solving a formula for one variable. <see cref="Result"/> is the single closed-form answer when the solver found
/// exactly one; <see cref="Solution"/> always carries the solver's full result, including several answers, branches and the
/// provider it names when it cannot proceed.
/// </summary>
public sealed record FormulaSolveActionResult(FormulaSolveActionStatus Status, string Target, string? ProviderId, ExpressionNode? Result, SolveResult? Solution = null);

/// <summary>Solves only declared targets, through the shared relation solver. It never builds a private solver result.</summary>
public static class FormulaSolveForVariableAction
{
    public static FormulaSolveActionResult Prepare(FormulaLibraryEntry entry, string target)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        ArgumentException.ThrowIfNullOrWhiteSpace(target);
        return IsSolvable(entry, target)
            ? new(FormulaSolveActionStatus.Available, target, null, null)
            : new(FormulaSolveActionStatus.UnsupportedTarget, target, null, null);
    }

    /// <summary>Solves the canonical equation for <paramref name="target"/>. Every other variable stays a free parameter.</summary>
    public static FormulaSolveActionResult Solve(FormulaLibraryEntry entry, string target, SolveDomain domain = SolveDomain.Real)
    {
        var prepared = Prepare(entry, target);
        if (prepared.Status != FormulaSolveActionStatus.Available) return prepared;

        var result = RelationSolver.Solve(new SolverRequest(entry.CanonicalExpression, [target], domain));
        if (result.Status == SolveStatus.ProviderUnavailable)
            return new(FormulaSolveActionStatus.ProviderUnavailable, target, result.ProviderId, null, result);

        var single = result.Status == SolveStatus.Solved && result.Solutions is FiniteSolutionSet { Entries.Length: 1 } finite && finite.Entries[0].Multiplicity == 1
            ? finite.Entries[0].Value
            : null;
        return new(FormulaSolveActionStatus.Available, target, null, single, result);
    }

    private static bool IsSolvable(FormulaLibraryEntry entry, string target)
        => entry.SupportedSolveTargets.Contains(target, StringComparer.Ordinal)
            && entry.CanonicalExpression is BinaryExpression { Operator: "=" or "==" };
}

public sealed record FormulaConditionDisplay(string Predicate, FormulaConditionKind Kind, string Explanation, bool IsRequired);

public sealed record FormulaVariableConstraintDisplay(string Variable, FormulaConditionKind Kind, string Constraint, string? Convention);

public static class FormulaConditionDisplayBuilder
{
    public static IReadOnlyList<FormulaConditionDisplay> Build(FormulaLibraryEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        return entry.ApplicabilityConditions.Select(condition => new FormulaConditionDisplay(condition.Predicate, condition.Kind, condition.Explanation, true)).ToArray();
    }

    public static IReadOnlyList<FormulaVariableConstraintDisplay> BuildVariableConstraints(FormulaLibraryEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        return entry.Variables.Where(variable => variable.SignOrDomainConstraint is not null)
            .Select(variable => new FormulaVariableConstraintDisplay(variable.Name, variable.SignOrDomainConstraint!.Value,
                variable.SignOrDomainConstraint.Value.ToString(), variable.DefaultConvention)).ToArray();
    }
}

public enum FormulaHandoffTarget { Notes, Calculator }
public sealed record FormulaHandoff(FormulaHandoffTarget Target, string FormulaId, ExpressionNode Expression, string Source);

public static class FormulaHandoffBuilder
{
    public static FormulaHandoff Create(FormulaLibraryEntry entry, FormulaHandoffTarget target)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        if (!Enum.IsDefined(target)) throw new ArgumentOutOfRangeException(nameof(target));
        return new(target, entry.Id, entry.CanonicalExpression, entry.CanonicalSource);
    }
}

