using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Formulas;

public enum FormulaApplicabilityStatus { Satisfied, Violated, NotEstablished }

public sealed record FormulaConditionAssessment(FormulaApplicabilityCondition Condition, FormulaApplicabilityStatus Status, string Evidence);

public sealed record FormulaApplicabilityAssessment(FormulaApplicabilityStatus Status, IReadOnlyList<FormulaConditionAssessment> Conditions)
{
    public FormulaApplicabilityAssessment Validate()
    {
        if (!Enum.IsDefined(Status) || Conditions is null || Conditions.Any(condition => condition is null || !Enum.IsDefined(condition.Status)))
            throw new ArgumentException("Formula applicability assessment is inconsistent.");
        var expected = Conditions.Any(condition => condition.Status == FormulaApplicabilityStatus.Violated) ? FormulaApplicabilityStatus.Violated
            : Conditions.Any(condition => condition.Status == FormulaApplicabilityStatus.NotEstablished) ? FormulaApplicabilityStatus.NotEstablished
            : FormulaApplicabilityStatus.Satisfied;
        if (Status != expected) throw new ArgumentException("Formula applicability status does not match its conditions.");
        return this;
    }
}

/// <summary>Evaluates only explicit, locally available facts; unknown applicability never becomes a theorem.</summary>
public sealed class FormulaApplicabilityEvaluator
{
    private readonly NumericalEvaluator _evaluator = new();

    public FormulaApplicabilityAssessment Assess(FormulaLibraryEntry entry, AssumptionSet assumptions,
        IReadOnlyDictionary<string, ExpressionNode>? bindings = null)
    {
        ArgumentNullException.ThrowIfNull(entry);
        ArgumentNullException.ThrowIfNull(assumptions);
        entry.Validate();
        if (assumptions.Values is null) throw new ArgumentException("Formula assumptions require a value collection.", nameof(assumptions));
        bindings ??= new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        var results = entry.ApplicabilityConditions.Select(condition => AssessCondition(condition, assumptions, bindings)).ToArray();
        var status = results.Any(result => result.Status == FormulaApplicabilityStatus.Violated) ? FormulaApplicabilityStatus.Violated
            : results.Any(result => result.Status == FormulaApplicabilityStatus.NotEstablished) ? FormulaApplicabilityStatus.NotEstablished
            : FormulaApplicabilityStatus.Satisfied;
        return new FormulaApplicabilityAssessment(status, results).Validate();
    }

    private FormulaConditionAssessment AssessCondition(FormulaApplicabilityCondition condition, AssumptionSet assumptions,
        IReadOnlyDictionary<string, ExpressionNode> bindings)
    {
        if (condition.Expression is SymbolExpression symbol)
        {
            if (bindings.TryGetValue(symbol.Name, out var binding)) return AssessValue(condition, binding);
            if (assumptions.Values.TryGetValue(symbol.Name, out var assumption))
            {
                var status = (condition.Kind, assumption.ToLowerInvariant()) switch
                {
                    (FormulaConditionKind.Positive, "positive") or (FormulaConditionKind.Nonnegative, "positive") or
                    (FormulaConditionKind.Nonzero, "positive" or "negative" or "nonzero") => FormulaApplicabilityStatus.Satisfied,
                    (FormulaConditionKind.Positive or FormulaConditionKind.Nonnegative, "negative") or
                    (FormulaConditionKind.Positive or FormulaConditionKind.Nonzero, "zero") => FormulaApplicabilityStatus.Violated,
                    (FormulaConditionKind.Nonnegative, "nonnegative") => FormulaApplicabilityStatus.Satisfied,
                    _ => FormulaApplicabilityStatus.NotEstablished
                };
                return new(condition, status, $"Assumption '{assumption}' was checked against the structured predicate.");
            }
        }
        if (condition.Expression is not null && !condition.Expression.TraversePreOrder().Any(node => node is SymbolExpression))
            return AssessValue(condition, condition.Expression);
        return new(condition, FormulaApplicabilityStatus.NotEstablished, "The required applicability fact is not available in the local assumptions or bindings.");
    }

    private FormulaConditionAssessment AssessValue(FormulaApplicabilityCondition condition, ExpressionNode expression)
    {
        var evaluated = _evaluator.Evaluate(expression);
        if (!evaluated.IsSuccess || evaluated.Value is not { Exactness: Exactness.Exact } value)
            return new(condition, FormulaApplicabilityStatus.NotEstablished, "The predicate expression could not be evaluated exactly.");
        // Integers and rationals are compared exactly: converting to double would turn 1/10^400 into 0
        // (or round a bound) and give a wrong Satisfied/Violated verdict.
        var exact = TryExactParts(value, out var numerator, out var denominator);
        var number = exact ? 0 : value.ToDouble();
        var sign = exact ? numerator.Sign : Math.Sign(number);
        var status = condition.Kind switch
        {
            FormulaConditionKind.Positive => sign > 0 ? FormulaApplicabilityStatus.Satisfied : FormulaApplicabilityStatus.Violated,
            FormulaConditionKind.Nonnegative => sign >= 0 ? FormulaApplicabilityStatus.Satisfied : FormulaApplicabilityStatus.Violated,
            FormulaConditionKind.Nonzero => sign != 0 ? FormulaApplicabilityStatus.Satisfied : FormulaApplicabilityStatus.Violated,
            FormulaConditionKind.Integer => value.Kind == NumericKind.Integer || value.Kind == NumericKind.Rational && value.RationalValue.Denominator.IsOne
                ? FormulaApplicabilityStatus.Satisfied : FormulaApplicabilityStatus.Violated,
            FormulaConditionKind.InInterval when decimal.TryParse(condition.LowerBound, NumberStyles.Float, CultureInfo.InvariantCulture, out var lower) &&
                decimal.TryParse(condition.UpperBound, NumberStyles.Float, CultureInfo.InvariantCulture, out var upper)
                => (exact ? CompareExact(numerator, denominator, lower) >= 0 && CompareExact(numerator, denominator, upper) <= 0
                          : number >= (double)lower && number <= (double)upper)
                    ? FormulaApplicabilityStatus.Satisfied : FormulaApplicabilityStatus.Violated,
            _ => FormulaApplicabilityStatus.NotEstablished
        };
        var shown = exact ? (denominator.IsOne ? numerator.ToString(CultureInfo.InvariantCulture) : $"{numerator}/{denominator}") : number.ToString("G17", CultureInfo.InvariantCulture);
        return new(condition, status, $"The structured predicate was evaluated at {shown}.");
    }

    private static bool TryExactParts(NumericValue value, out System.Numerics.BigInteger numerator, out System.Numerics.BigInteger denominator)
    {
        switch (value.Kind)
        {
            case NumericKind.Integer: numerator = value.IntegerValue; denominator = System.Numerics.BigInteger.One; return true;
            case NumericKind.Rational: numerator = value.RationalValue.Numerator; denominator = value.RationalValue.Denominator; return true;
            default: numerator = default; denominator = System.Numerics.BigInteger.One; return false;
        }
    }

    /// <summary>Compares numerator/denominator (denominator positive) with a decimal bound without rounding.</summary>
    private static int CompareExact(System.Numerics.BigInteger numerator, System.Numerics.BigInteger denominator, decimal bound)
    {
        var parts = decimal.GetBits(bound);
        var mantissa = new System.Numerics.BigInteger(new decimal(parts[0], parts[1], parts[2], false, 0));
        if (bound < 0) mantissa = -mantissa;
        var scale = System.Numerics.BigInteger.Pow(10, (parts[3] >> 16) & 0xFF);
        return (numerator * scale).CompareTo(mantissa * denominator);
    }
}
