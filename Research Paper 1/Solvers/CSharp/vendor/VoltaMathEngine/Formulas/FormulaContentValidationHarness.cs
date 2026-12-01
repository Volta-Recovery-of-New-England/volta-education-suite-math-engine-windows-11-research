using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Formulas;

public enum FormulaContentIssueSeverity { Error, Warning }

public sealed record FormulaSolveTargetExample(string FormulaId, string Target, string ExampleId,
    IReadOnlyDictionary<string, ExpressionNode> Assignments);

public sealed record FormulaContentValidationIssue(string FormulaId, string Code, FormulaContentIssueSeverity Severity, string Detail);

public sealed record FormulaContentValidationResult(IReadOnlyList<string> ValidatedFormulaIds,
    int CheckedSolveTargetExamples, IReadOnlyList<FormulaContentValidationIssue> Issues)
{
    public bool IsValid => Issues.All(issue => issue.Severity != FormulaContentIssueSeverity.Error);

    public FormulaContentValidationResult Validate()
    {
        if (ValidatedFormulaIds is null || CheckedSolveTargetExamples < 0 || Issues is null ||
            Issues.Any(issue => issue is null || !Enum.IsDefined(issue.Severity) || string.IsNullOrWhiteSpace(issue.Code)))
            throw new ArgumentException("Formula content validation result is inconsistent.");
        if (ValidatedFormulaIds.Distinct(StringComparer.Ordinal).Count() != ValidatedFormulaIds.Count)
            throw new ArgumentException("Validated formula identifiers must be unique.");
        return this;
    }
}

/// <summary>Build-time content gate for parser compatibility, metadata, dimensions, links, and declared substitution examples.</summary>
public sealed class FormulaContentValidationHarness
{
    private readonly MathExpressionParser _parser = new();
    private readonly SolverTransformationVerifier _solverVerifier = new();

    public FormulaContentValidationResult Validate(IEnumerable<FormulaLibraryEntry> entries,
        IEnumerable<FormulaSolveTargetExample>? solveExamples = null,
        IReadOnlyDictionary<string, FormulaVariableDefinition>? genericDefinitions = null)
    {
        ArgumentNullException.ThrowIfNull(entries);
        var formulas = entries.ToArray();
        var examples = (solveExamples ?? []).ToArray();
        if (formulas.Any(entry => entry is null) || examples.Any(example => example is null))
            throw new ArgumentException("Formula content validation inputs cannot contain null entries.");
        var issues = new List<FormulaContentValidationIssue>();
        var ids = new HashSet<string>(StringComparer.Ordinal);
        var validatedIds = new List<string>();
        var checkedExamples = 0;
        foreach (var formula in formulas)
        {
            if (!ids.Add(formula.Id))
            {
                issues.Add(new(formula.Id, "duplicate-formula-id", FormulaContentIssueSeverity.Error, "Formula identifiers must be unique."));
                continue;
            }
            var issueCount = issues.Count;
            try { formula.Validate(); }
            catch (ArgumentException error)
            {
                issues.Add(new(formula.Id, "invalid-entry-metadata", FormulaContentIssueSeverity.Error, error.Message));
                continue;
            }

            var parsed = _parser.Parse(formula.CanonicalSource);
            if (!parsed.IsSuccess || parsed.Expression is null || !SymbolicEngine.Canonicalize(parsed.Expression).Equals(SymbolicEngine.Canonicalize(formula.CanonicalExpression)))
                issues.Add(new(formula.Id, "canonical-source-roundtrip", FormulaContentIssueSeverity.Error,
                    parsed.Diagnostic ?? "The parser did not reproduce the canonical formula expression."));

            var variables = FormulaVariableDefinitionValidator.Validate(formula, genericDefinitions);
            foreach (var issue in variables.Issues)
                issues.Add(new(formula.Id, issue.Code, FormulaContentIssueSeverity.Error, issue.Detail));

            ValidateDimensions(formula, variables.ResolvedDefinitions, issues);
            if (!issues.Skip(issueCount).Any(issue => issue.Severity == FormulaContentIssueSeverity.Error)) validatedIds.Add(formula.Id);
        }

        foreach (var example in examples)
        {
            if (!ById(formulas).TryGetValue(example.FormulaId, out var formula))
            {
                issues.Add(new(example.FormulaId, "solve-example-formula-missing", FormulaContentIssueSeverity.Error, "Solve example references a formula outside this content set."));
                continue;
            }
            if (string.IsNullOrWhiteSpace(example.ExampleId) || !formula.SupportedSolveTargets.Contains(example.Target, StringComparer.Ordinal))
            {
                issues.Add(new(formula.Id, "solve-example-target-invalid", FormulaContentIssueSeverity.Error, "Solve example must reference a declared target and stable example identifier."));
                continue;
            }
            if (example.Assignments is null || formula.CanonicalExpression is not BinaryExpression { Operator: "=" or "==" })
            {
                issues.Add(new(formula.Id, "solve-example-invalid", FormulaContentIssueSeverity.Error, "Solve examples require assignments and a canonical equation."));
                continue;
            }
            var check = _solverVerifier.CheckCandidates(formula.CanonicalExpression, [example.Assignments]).Single();
            checkedExamples++;
            if (check.Status != CandidateSolutionStatus.SatisfiesSourceEquation)
                issues.Add(new(formula.Id, "solve-example-not-satisfied", FormulaContentIssueSeverity.Error, $"Solve example '{example.ExampleId}' did not verify: {check.Evidence}"));
        }

        foreach (var formula in formulas.Where(formula => !string.IsNullOrWhiteSpace(formula.Id)))
        foreach (var target in formula.SupportedSolveTargets)
            if (!examples.Any(example => example.FormulaId == formula.Id && example.Target == target))
                issues.Add(new(formula.Id, "solve-target-example-missing", FormulaContentIssueSeverity.Error, $"Declared solve target '{target}' has no canonical substitution example."));

        try { _ = new FormulaRelationshipGraph(formulas); }
        catch (ArgumentException error) { issues.Add(new("", "invalid-formula-relationships", FormulaContentIssueSeverity.Error, error.Message)); }

        return new FormulaContentValidationResult(validatedIds.Distinct(StringComparer.Ordinal).ToArray(), checkedExamples, issues).Validate();
    }

    private static IReadOnlyDictionary<string, FormulaLibraryEntry> ById(IEnumerable<FormulaLibraryEntry> formulas)
        => formulas.Where(formula => !string.IsNullOrWhiteSpace(formula.Id)).GroupBy(formula => formula.Id, StringComparer.Ordinal)
            .ToDictionary(group => group.Key, group => group.First(), StringComparer.Ordinal);

    private static void ValidateDimensions(FormulaLibraryEntry formula,
        IReadOnlyDictionary<string, FormulaVariableDefinition> variables, ICollection<FormulaContentValidationIssue> issues)
    {
        if (formula.OutputDimension is null && formula.Variables.All(variable => variable.Dimension is null)) return;
        try
        {
            FormulaDimension? actual;
            if (formula.CanonicalExpression is BinaryExpression { Operator: "=" or "==", Left: var left, Right: var right })
            {
                var leftDimension = DimensionOf(left, variables);
                var rightDimension = DimensionOf(right, variables);
                if (leftDimension is not null && rightDimension is not null && !DimensionsEqual(leftDimension, rightDimension))
                    issues.Add(new(formula.Id, "equation-dimension-mismatch", FormulaContentIssueSeverity.Error, "Both sides of the canonical equation have incompatible dimensions."));
                actual = leftDimension;
            }
            else actual = DimensionOf(formula.CanonicalExpression, variables);
            if (actual is not null && formula.OutputDimension is not null && !DimensionsEqual(actual, formula.OutputDimension))
                issues.Add(new(formula.Id, "output-dimension-mismatch", FormulaContentIssueSeverity.Error, "Declared output dimension does not match the canonical expression."));
        }
        catch (FormulaDimensionMismatchException error)
        {
            issues.Add(new(formula.Id, "expression-dimension-mismatch", FormulaContentIssueSeverity.Error, error.Message));
        }
        catch (Exception error) when (error is OverflowException or FormatException)
        {
            issues.Add(new(formula.Id, "invalid-dimension-exponent", FormulaContentIssueSeverity.Error, error.Message));
        }
        catch (InvalidOperationException error)
        {
            issues.Add(new(formula.Id, "dimension-analysis-unavailable", FormulaContentIssueSeverity.Warning, error.Message));
        }
    }

    private static FormulaDimension? DimensionOf(ExpressionNode expression, IReadOnlyDictionary<string, FormulaVariableDefinition> variables)
    {
        switch (expression)
        {
            case SymbolExpression symbol:
                return variables.TryGetValue(symbol.Name, out var definition) ? definition.Dimension : null;
            case LiteralExpression or NumericValueExpression or NamedConstantExpression:
                return new FormulaDimension(new Dictionary<string, int>());
            case BinaryExpression { Operator: "=" or "==", Left: var equationLeft, Right: var equationRight }:
                var equationLeftDimension = DimensionOf(equationLeft, variables);
                var equationRightDimension = DimensionOf(equationRight, variables);
                if (equationLeftDimension is not null && equationRightDimension is not null && !DimensionsEqual(equationLeftDimension, equationRightDimension))
                    throw new InvalidOperationException("Equation sides have incompatible dimensions.");
                return equationLeftDimension;
            case BinaryExpression binary when binary.Operator is "+" or "-":
                var leftDimension = DimensionOf(binary.Left, variables);
                var rightDimension = DimensionOf(binary.Right, variables);
                if (leftDimension is null || rightDimension is null) return null;
                if (leftDimension is not null && rightDimension is not null && !DimensionsEqual(leftDimension, rightDimension))
                    throw new FormulaDimensionMismatchException("Addition or subtraction combines incompatible dimensions.");
                return leftDimension;
            case BinaryExpression binary when binary.Operator is "*" or "/":
                return Combine(DimensionOf(binary.Left, variables), DimensionOf(binary.Right, variables), binary.Operator == "*" ? 1 : -1);
            case BinaryExpression { Operator: "^", Left: var basis, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var power } }:
                var basisDimension = DimensionOf(basis, variables);
                return basisDimension is null ? null : new FormulaDimension(basisDimension.Exponents.ToDictionary(pair => pair.Key,
                    pair => checked(pair.Value * int.Parse(power, System.Globalization.CultureInfo.InvariantCulture)), StringComparer.Ordinal));
            case FunctionExpression { Name: "abs", Arguments.Length: 1, Arguments: var absoluteArguments }:
                return DimensionOf(absoluteArguments[0], variables);
            case FunctionExpression function when function.Arguments.Length == 1 && function.Name is "sqrt" or "sin" or "cos" or "log" or "asin" or "acos" or "atan":
                var argumentDimension = DimensionOf(function.Arguments[0], variables);
                if (argumentDimension is null) return null;
                if (function.Name == "sqrt")
                {
                    if (argumentDimension.Exponents.Values.Any(value => value % 2 != 0)) throw new InvalidOperationException("Square root has fractional dimension exponents that this validator cannot represent.");
                    return new FormulaDimension(argumentDimension.Exponents.ToDictionary(pair => pair.Key, pair => pair.Value / 2, StringComparer.Ordinal));
                }
                if (argumentDimension.Exponents.Count != 0) throw new InvalidOperationException($"Function '{function.Name}' requires a dimensionless argument.");
                return new FormulaDimension(new Dictionary<string, int>());
            default:
                return null;
        }
    }

    private static FormulaDimension? Combine(FormulaDimension? left, FormulaDimension? right, int rightSign)
    {
        if (left is null || right is null) return null;
        var exponents = new Dictionary<string, int>(left.Exponents, StringComparer.Ordinal);
        foreach (var (dimension, exponent) in right.Exponents)
        {
            exponents.TryGetValue(dimension, out var current);
            exponents[dimension] = checked(current + rightSign * exponent);
        }
        return new FormulaDimension(exponents.Where(pair => pair.Value != 0).ToDictionary(pair => pair.Key, pair => pair.Value, StringComparer.Ordinal));
    }

    private static bool DimensionsEqual(FormulaDimension left, FormulaDimension right)
        => left.Exponents.Count == right.Exponents.Count && left.Exponents.All(pair => right.Exponents.TryGetValue(pair.Key, out var value) && value == pair.Value);

    private sealed class FormulaDimensionMismatchException(string message) : InvalidOperationException(message);
}
