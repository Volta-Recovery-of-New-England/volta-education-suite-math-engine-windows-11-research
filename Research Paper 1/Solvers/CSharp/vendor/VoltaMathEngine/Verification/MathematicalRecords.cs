using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Verification;

public sealed record TransformationRecord(ExpressionNode Before, ExpressionNode After, string OperationId, string? RuleId, IReadOnlyDictionary<string, string> Assumptions, SymbolicResultStatus Status, string? Provenance = null);
public sealed record DerivationStep(int Number, TransformationRecord Transformation, IReadOnlyList<int> ParentSteps, string Label, VerificationStatus Verification);
public enum ProvenanceCoverage { Complete, Partial, Unavailable }

public sealed record Derivation(IReadOnlyList<DerivationStep> Steps, ProvenanceCoverage Coverage = ProvenanceCoverage.Unavailable)
{
    public bool IsOrdered => Steps is not null && !Steps.Any(step => step is null || step.Transformation is null) && Steps.Select((step, index) => step.Number == index + 1).All(value => value);
    public bool HasContinuousExpressions => Steps is not null && !Steps.Any(step => step is null || step.Transformation is null || step.Transformation.Before is null || step.Transformation.After is null) && Steps.Zip(Steps.Skip(1)).All(pair => pair.First.Transformation.After.Equals(pair.Second.Transformation.Before));
    public bool IsValid => Steps is not null && Steps.Count > 0 && Enum.IsDefined(Coverage) && IsOrdered && HasContinuousExpressions && Steps.All(step => step.Transformation is not null && step.ParentSteps is not null && step.ParentSteps.All(parent => parent > 0 && parent < step.Number));
    public bool HasCompleteProvenance => IsValid && Coverage == ProvenanceCoverage.Complete;
    public static Derivation Compose(TransformationRecord root, IReadOnlyDictionary<string, Derivation> branches)
    {
        ArgumentNullException.ThrowIfNull(root); ArgumentNullException.ThrowIfNull(branches);
        var steps = new List<DerivationStep> { new(1, root, [], "branch-root", VerificationStatus.Verified) };
        foreach (var branch in branches.OrderBy(pair => pair.Key, StringComparer.Ordinal))
        {
            if (branch.Value is null || !branch.Value.IsValid) throw new ArgumentException("Every provenance branch must be valid.", nameof(branches));
            var offset = steps.Count;
            foreach (var step in branch.Value.Steps)
            {
                var parents = step.ParentSteps.Count == 0 ? [1] : step.ParentSteps.Select(parent => parent + offset).ToArray();
                steps.Add(step with { Number = step.Number + offset, ParentSteps = parents, Label = $"{branch.Key}:{step.Label}" });
            }
        }
        return new(steps);
    }
    private static int stepNumber(IReadOnlyList<DerivationStep> steps) => steps.Count == 0 ? 0 : steps.Max(step => step.Number);
}
public sealed record AssumptionSet(IReadOnlyDictionary<string, string> Values)
{
    public static AssumptionSet Empty => new(new Dictionary<string, string>(StringComparer.Ordinal));
    public bool ConflictsWith(AssumptionSet other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (Values is null || other.Values is null) throw new ArgumentException("Assumption sets require value collections.");
        return Values.Any(pair => other.Values.TryGetValue(pair.Key, out var value) && !value.Equals(pair.Value, StringComparison.OrdinalIgnoreCase));
    }
}
public enum VerificationStatus { Verified, Unverified, Indeterminate, Invalid, VerificationError }
public sealed record VerificationEvidence(string Strategy, string Detail, IReadOnlyDictionary<string, string> Data);
public sealed record VerificationResult(VerificationStatus Status, IReadOnlyList<VerificationEvidence> Evidence, string? Diagnostic = null)
{
    public static VerificationResult VerifiedBy(string strategy, string detail) => new(VerificationStatus.Verified, [new(strategy, detail, new Dictionary<string, string>())]);
    public static VerificationResult Indeterminate(string detail) => new(VerificationStatus.Indeterminate, [new("conservative-check", detail, new Dictionary<string, string>())]);
    public static VerificationResult Invalid(string detail) => new(VerificationStatus.Invalid, [], detail);
}
public sealed class ExpressionEquivalenceVerifier
{
    private readonly NumericalEvaluator _evaluator = new();

    public ExpressionEquivalenceOutcome VerifyExact(ExpressionNode left, ExpressionNode right, AssumptionSet assumptions, CasResourceProfile? resourceProfile = null)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        ArgumentNullException.ThrowIfNull(assumptions);
        if (assumptions.Values is null) throw new ArgumentException("Equivalence assumptions require a value collection.", nameof(assumptions));

        left = SymbolicEngine.Canonicalize(left);
        right = SymbolicEngine.Canonicalize(right);
        if (left.Equals(right))
            return ExpressionEquivalenceOutcome.Equivalent("canonical-identity", [], left, right);

        if (TryGetDomainSensitiveIdentity(left, right, out var knownConditions))
        {
            if (knownConditions.All(condition => IsImplied(condition, assumptions)))
                return ExpressionEquivalenceOutcome.Equivalent("domain-sensitive-identity", [], left, right);
            return ExpressionEquivalenceOutcome.Conditional("domain-preservation", knownConditions, left, right);
        }

        if (!left.TraversePreOrder().Any(node => node is SymbolExpression) &&
            !right.TraversePreOrder().Any(node => node is SymbolExpression))
        {
            var leftValue = _evaluator.Evaluate(left).Value;
            var rightValue = _evaluator.Evaluate(right).Value;
            if (IsExact(leftValue) && IsExact(rightValue))
                return leftValue!.Equals(rightValue)
                    ? ExpressionEquivalenceOutcome.Equivalent("exact-constant-evaluation", [], left, right)
                    : ExpressionEquivalenceOutcome.NonEquivalent("exact-constant-witness", left, right, leftValue!.ToString(), rightValue!.ToString());
        }

        var context = new SymbolicContext(
            new AssumptionContext(new Dictionary<string, string>(assumptions.Values, StringComparer.Ordinal)),
            RewriteBudget: 100,
            ResourceProfile: resourceProfile);
        var leftReduction = SymbolicEngine.Simplify(left, context);
        var rightReduction = SymbolicEngine.Simplify(right, context);
        if (leftReduction.Status != SymbolicResultStatus.Failed && rightReduction.Status != SymbolicResultStatus.Failed &&
            leftReduction.Expression is not null && rightReduction.Expression is not null && leftReduction.Expression.Equals(rightReduction.Expression) &&
            (leftReduction.Status == SymbolicResultStatus.Conditional || rightReduction.Status == SymbolicResultStatus.Conditional || leftReduction.ValidityConditions.Count > 0 || rightReduction.ValidityConditions.Count > 0))
        {
            var conditions = ToEquivalenceConditions(leftReduction).Concat(ToEquivalenceConditions(rightReduction))
                .DistinctBy(condition => $"{condition.Predicate}:{condition.Expression.CanonicalForm}").ToArray();
            if (conditions.All(condition => IsImplied(condition, assumptions)))
                return ExpressionEquivalenceOutcome.Equivalent("conditional-canonical-reduction", [], left, right);
            return ExpressionEquivalenceOutcome.Conditional("domain-preservation", conditions, left, right);
        }

        var difference = new BinaryExpression("-", left, right);
        var reduction = SymbolicEngine.Simplify(difference, context);
        var reduced = reduction.Expression ?? difference;
        var reductionDerivation = CreateReductionDerivation(difference, reduced, reduction, assumptions);
        if (reduction.Status != SymbolicResultStatus.Failed && reduced is not null && IsExactZero(reduced))
        {
            if (reduction.Status == SymbolicResultStatus.Conditional || reduction.ValidityConditions.Count > 0)
            {
                var conditions = ToEquivalenceConditions(reduction).ToArray();
                if (conditions.Length == 0 || conditions.Any(condition => !IsImplied(condition, assumptions)))
                    return ExpressionEquivalenceOutcome.Conditional("conditional-difference-reduction", conditions, left, right, reductionDerivation);
            }

            var domainConditions = DomainDifferences(left, right);
            if (domainConditions is null) return ExpressionEquivalenceOutcome.Unknown("domain-analysis-incomplete", left, right, reductionDerivation);
            if (domainConditions.Count == 0 || domainConditions.All(condition => IsImplied(condition, assumptions)))
                return ExpressionEquivalenceOutcome.Equivalent("exact-difference-reduction", [], left, right, reductionDerivation);
            return ExpressionEquivalenceOutcome.Conditional("domain-preservation", domainConditions, left, right, reductionDerivation);
        }

        return ExpressionEquivalenceOutcome.Unknown("exact-reduction-incomplete", left, right, reductionDerivation);
    }

    public VerificationResult Verify(ExpressionNode left, ExpressionNode right, AssumptionSet assumptions)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        ArgumentNullException.ThrowIfNull(assumptions);
        var outcome = VerifyExact(left, right, assumptions);
        return outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => VerificationResult.VerifiedBy(outcome.Strategy, "Exact equivalence evidence is available."),
            ExpressionEquivalenceStatus.ProvenNonEquivalent => new(VerificationStatus.Invalid,
                [new(outcome.Strategy, "Exact constant values differ.", new Dictionary<string, string> { ["left"] = outcome.LeftWitness!, ["right"] = outcome.RightWitness! })]),
            ExpressionEquivalenceStatus.EquivalentSubjectToConditions => Indeterminate(outcome, "Equivalence holds only under the recorded conditions."),
            _ => Indeterminate(outcome, "Exact equivalence could not be established.")
        };
    }

    public ExpressionEquivalenceOutcome VerifyWithNumericalCounterexampleSearch(ExpressionNode left, ExpressionNode right, AssumptionSet assumptions, int seed, int sampleCount = 128)
    {
        var exact = VerifyExact(left, right, assumptions);
        if (exact.Status != ExpressionEquivalenceStatus.Unknown) return exact;
        var numerical = new NumericalCounterexampleSearch().Search(left, right, assumptions, seed, sampleCount);
        if (numerical.Status == CounterexampleSearchStatus.CounterexampleFound)
        {
            return (ExpressionEquivalenceOutcome.NonEquivalent("seeded-numerical-counterexample", exact.Left, exact.Right,
                numerical.LeftValue!.Value.ToString("R", System.Globalization.CultureInfo.InvariantCulture),
                numerical.RightValue!.Value.ToString("R", System.Globalization.CultureInfo.InvariantCulture))
                with { ReductionDerivation = exact.ReductionDerivation, NumericalEvidence = numerical }).Validate();
        }
        return (exact with { Strategy = "exact-and-numerical-search-inconclusive", NumericalEvidence = numerical }).Validate();
    }

    private static VerificationResult Indeterminate(ExpressionEquivalenceOutcome outcome, string detail)
    {
        var data = new Dictionary<string, string>(StringComparer.Ordinal);
        if (outcome.Conditions.Count > 0)
            data["conditions"] = string.Join(";", outcome.Conditions.Select(condition => $"{condition.Predicate}:{condition.Expression.CanonicalForm}"));
        if (outcome.ReductionDerivation is not null)
            data["reductionCoverage"] = outcome.ReductionDerivation.Coverage.ToString();
        return new(VerificationStatus.Indeterminate, [new(outcome.Strategy, detail, data)]);
    }

    private static Derivation CreateReductionDerivation(ExpressionNode difference, ExpressionNode reduced, SymbolicResult reduction, AssumptionSet assumptions)
    {
        var verification = reduction.Status is SymbolicResultStatus.Evaluated or SymbolicResultStatus.Unchanged && reduction.ValidityConditions.Count == 0
            ? VerificationStatus.Verified
            : VerificationStatus.Indeterminate;
        var record = new TransformationRecord(difference, reduced, "equivalence-difference-reduction", reduction.AppliedRules.Count > 0 ? string.Join(",", reduction.AppliedRules) : reduction.Operation,
            new Dictionary<string, string>(assumptions.Values, StringComparer.Ordinal), reduction.Status, "symbolic-difference-reduction");
        var step = new DerivationStep(1, record, [], "Reduce the exact difference to zero", verification);
        // The reduction is recorded as one step; the individual rewrite rules are not retained, so coverage is never Complete.
        return new([step], ProvenanceCoverage.Partial);
    }

    private static IEnumerable<EquivalenceCondition> ToEquivalenceConditions(SymbolicResult reduction)
        => reduction.ValidityConditions.Select(condition => new EquivalenceCondition("symbolic-validity", condition))
            .Concat(reduction.Assumptions.Select(pair => TryGetAssumptionSymbol(pair.Key, out var symbol)
                ? new EquivalenceCondition(pair.Value, symbol)
                : null).OfType<EquivalenceCondition>());

    private static bool TryGetAssumptionSymbol(string key, out SymbolExpression symbol)
    {
        var name = key.StartsWith("symbol(", StringComparison.Ordinal) && key.EndsWith(')')
            ? key[7..^1]
            : key;
        if (!string.IsNullOrEmpty(name) && char.IsLetter(name[0]) && name.All(character => char.IsLetterOrDigit(character) || character == '_'))
        {
            symbol = new SymbolExpression(name);
            return true;
        }
        symbol = null!;
        return false;
    }

    private static bool IsExact(VoltaMathEngine.Numerics.NumericValue? value)
        => value?.Kind is VoltaMathEngine.Numerics.NumericKind.Integer or VoltaMathEngine.Numerics.NumericKind.Rational;

    private static bool IsExactZero(ExpressionNode expression)
        => expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }
            || expression is NumericValueExpression { Value.Kind: VoltaMathEngine.Numerics.NumericKind.Integer, Value.IntegerValue.IsZero: true }
            || expression is NumericValueExpression { Value.Kind: VoltaMathEngine.Numerics.NumericKind.Rational, Value.RationalValue.Numerator.IsZero: true };

    private static bool TryGetDomainSensitiveIdentity(ExpressionNode left, ExpressionNode right, out IReadOnlyList<EquivalenceCondition> conditions)
    {
        static bool IsSqrtSquare(ExpressionNode expression, out SymbolExpression symbol)
        {
            if (expression is FunctionExpression { Name: "sqrt", Arguments.Length: 1, Arguments: var args } &&
                args[0] is BinaryExpression { Operator: "^", Left: SymbolExpression value, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } })
            {
                symbol = value;
                return true;
            }
            symbol = null!;
            return false;
        }

        if (IsSqrtSquare(left, out var rootSymbol) && right is SymbolExpression rightSymbol && rootSymbol.Equals(rightSymbol) ||
            IsSqrtSquare(right, out rootSymbol) && left is SymbolExpression leftSymbol && rootSymbol.Equals(leftSymbol))
        {
            conditions = [new("nonnegative", rootSymbol)];
            return true;
        }

        if (TryGetLogProductIdentity(left, right, out var logSymbols) || TryGetLogProductIdentity(right, left, out logSymbols))
        {
            conditions = logSymbols.Select(symbol => new EquivalenceCondition("positive", symbol)).ToArray();
            return true;
        }

        if (TryGetInverseSineIdentity(left, right, out var inverseSineSymbol) || TryGetInverseSineIdentity(right, left, out inverseSineSymbol))
        {
            conditions = [new("principal-inverse-sine-range", inverseSineSymbol)];
            return true;
        }

        conditions = [];
        return false;
    }

    private static bool TryGetLogProductIdentity(ExpressionNode productLog, ExpressionNode sumLogs, out IReadOnlyList<SymbolExpression> symbols)
    {
        if (productLog is FunctionExpression { Name: "log", Arguments.Length: 1, Arguments: var productArguments } &&
            productArguments[0] is BinaryExpression { Operator: "*", Left: SymbolExpression left, Right: SymbolExpression right } &&
            sumLogs is BinaryExpression { Operator: "+", Left: FunctionExpression { Name: "log", Arguments.Length: 1, Arguments: var leftLog }, Right: FunctionExpression { Name: "log", Arguments.Length: 1, Arguments: var rightLog } } &&
            (leftLog[0].Equals(left) && rightLog[0].Equals(right) || leftLog[0].Equals(right) && rightLog[0].Equals(left)))
        {
            symbols = [left, right];
            return true;
        }
        symbols = [];
        return false;
    }

    private static bool TryGetInverseSineIdentity(ExpressionNode composition, ExpressionNode argument, out SymbolExpression symbol)
    {
        if (composition is FunctionExpression { Name: "asin", Arguments.Length: 1, Arguments: var inverseArguments } &&
            inverseArguments[0] is FunctionExpression { Name: "sin", Arguments.Length: 1, Arguments: var sineArguments } &&
            sineArguments[0] is SymbolExpression value && argument is SymbolExpression other && value.Equals(other))
        {
            symbol = value;
            return true;
        }
        symbol = null!;
        return false;
    }

    private static IReadOnlyList<EquivalenceCondition>? DomainDifferences(ExpressionNode left, ExpressionNode right)
    {
        var leftDomain = ExpressionDomainAnalyzer.Analyze(left);
        var rightDomain = ExpressionDomainAnalyzer.Analyze(right);
        if (!leftDomain.IsKnown || !rightDomain.IsKnown) return null;
        static string Key(DomainRestriction item) => $"{item.Kind}:{item.Expression.CanonicalForm}";
        var leftKeys = leftDomain.Restrictions.Select(Key).ToHashSet(StringComparer.Ordinal);
        var rightKeys = rightDomain.Restrictions.Select(Key).ToHashSet(StringComparer.Ordinal);
        return leftDomain.Restrictions.Where(item => !rightKeys.Contains(Key(item)))
            .Concat(rightDomain.Restrictions.Where(item => !leftKeys.Contains(Key(item))))
            .GroupBy(Key, StringComparer.Ordinal)
            .Select(group => new EquivalenceCondition(group.First().Kind switch
            {
                DomainRestrictionKind.ExcludedZero => "nonzero",
                DomainRestrictionKind.Nonnegative => "nonnegative",
                DomainRestrictionKind.Positive => "positive",
                _ => throw new InvalidOperationException("Domain restriction kind is unsupported.")
            }, group.First().Expression))
            .ToArray();
    }

    private bool IsImplied(EquivalenceCondition condition, AssumptionSet assumptions)
    {
        if (condition.Predicate == "symbolic-validity") return false;
        var value = _evaluator.Evaluate(condition.Expression).Value;
        if (IsExact(value))
        {
            var exact = value!;
            var isZero = exact.Kind == VoltaMathEngine.Numerics.NumericKind.Integer
                ? exact.IntegerValue.IsZero
                : exact.RationalValue.Numerator.IsZero;
            var positive = exact.Kind == VoltaMathEngine.Numerics.NumericKind.Integer ? exact.IntegerValue.Sign > 0 : exact.RationalValue.Numerator.Sign > 0;
            var negative = exact.Kind == VoltaMathEngine.Numerics.NumericKind.Integer ? exact.IntegerValue.Sign < 0 : exact.RationalValue.Numerator.Sign < 0;
            return condition.Predicate switch
            {
                "nonzero" => positive || negative,
                "nonnegative" => positive || isZero,
                "positive" => positive,
                _ => false
            };
        }
        if (condition.Expression is not SymbolExpression symbol || !assumptions.Values.TryGetValue(symbol.Name, out var assumption)) return false;
        return condition.Predicate switch
        {
            "nonzero" => assumption.Equals("nonzero", StringComparison.OrdinalIgnoreCase) || assumption.Equals("positive", StringComparison.OrdinalIgnoreCase) || assumption.Equals("negative", StringComparison.OrdinalIgnoreCase),
            "nonnegative" => assumption.Equals("positive", StringComparison.OrdinalIgnoreCase),
            "positive" => assumption.Equals("positive", StringComparison.OrdinalIgnoreCase),
            _ => false
        };
    }
}
public sealed record ExplanationPayload(string Operation, string Before, string After, string? RuleId, IReadOnlyDictionary<string, string> Assumptions, IReadOnlyDictionary<string, string> Parameters);
public sealed record ReproducibleComputationMetadata(string EngineVersion, string Operation, PrecisionSettings Precision, IReadOnlyDictionary<string, string> Assumptions, string InputCanonicalForm);
public static class VerificationDataFactory
{
    public static ExplanationPayload Explain(TransformationRecord record, IReadOnlyDictionary<string, string>? parameters = null) => new(record.OperationId, record.Before.CanonicalForm, record.After.CanonicalForm, record.RuleId, record.Assumptions, parameters ?? new Dictionary<string, string>());
    public static ReproducibleComputationMetadata Metadata(string operation, ExpressionNode input, PrecisionSettings precision, IReadOnlyDictionary<string, string>? assumptions = null) => new("0.1.0", operation, precision, assumptions ?? new Dictionary<string, string>(), input.CanonicalForm);
}
