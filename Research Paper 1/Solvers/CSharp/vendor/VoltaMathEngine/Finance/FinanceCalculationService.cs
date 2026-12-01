using System.Collections.ObjectModel;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Finance;

public sealed class FinanceCalculationService
{
    private static readonly FinanceFormulaReference SimpleInterestFormula = new("finance.simple-interest", "A = P(1 + rt)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time]);
    private static readonly FinanceFormulaReference LumpSumFutureValueFormula = new("finance.tvm.lump-sum-future-value", "FV = PV(1 + r)^N", [FinanceVariableRole.PresentValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods]);

    public CommandResult<FinanceCalculationResult> CalculateSimpleInterest(FinanceCalculationRequest request)
    {
        try
        {
            ArgumentNullException.ThrowIfNull(request);
            request.Validate();
            RequirePeriodicRateConvention(request);
            RequireWorkflow(request, "finance.simple-interest");
            var principal = request.Require(FinanceVariableRole.Principal);
            var rate = request.Require(FinanceVariableRole.Rate);
            var time = request.Require(FinanceVariableRole.Time);
            RequireNonNegative(time, FinanceVariableRole.Time);
            var result = NumericOperations.Multiply(principal, NumericOperations.Add(NumericValue.Integer(1), NumericOperations.Multiply(rate, time)));
            return CommandResult<FinanceCalculationResult>.Success(new FinanceCalculationResult(request.WorkflowId, SimpleInterestFormula, result, CopyInputs(request.Variables), request.Conventions, result.Exactness, []) { CashFlows = request.CashFlows?.ToArray() }.Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
        catch (InvalidOperationException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.domain.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateLumpSumFutureValue(FinanceCalculationRequest request)
    {
        try
        {
            ArgumentNullException.ThrowIfNull(request);
            request.Validate();
            RequirePeriodicRateConvention(request);
            RequireWorkflow(request, "finance.tvm.lump-sum-future-value");
            var presentValue = request.Require(FinanceVariableRole.PresentValue);
            var rate = request.Require(FinanceVariableRole.Rate);
            var periods = request.Require(FinanceVariableRole.Periods);
            var periodCount = RequireIntegerPeriods(periods);
            var baseValue = NumericOperations.Add(NumericValue.Integer(1), rate);
            if (baseValue.ToDouble() <= 0) throw new ArgumentException("The discount or accumulation base must be positive.");
            if (ExceedsExactPowerBudget(baseValue, periodCount)) throw new ArgumentException("The exact future-value calculation exceeds the supported numeric complexity budget.");
            var result = NumericOperations.Multiply(presentValue, IntegerPower(baseValue, periodCount));
            return CommandResult<FinanceCalculationResult>.Success(new FinanceCalculationResult(request.WorkflowId, LumpSumFutureValueFormula, result, CopyInputs(request.Variables), request.Conventions, result.Exactness, []) { CashFlows = request.CashFlows?.ToArray() }.Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
        catch (InvalidOperationException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.domain.invalid", exception.Message); }
    }

    private static void RequireWorkflow(FinanceCalculationRequest request, string expected) { if (!string.Equals(request.WorkflowId, expected, StringComparison.Ordinal)) throw new ArgumentException($"Workflow '{request.WorkflowId}' is not supported by this calculation."); }
    private static void RequireNonNegative(NumericValue value, FinanceVariableRole role) { if (value.ToDouble() < 0) throw new ArgumentException($"{role} must be non-negative."); }
    private static void RequirePeriodicRateConvention(FinanceCalculationRequest request) { if (request.Conventions.RateConvention != FinanceRateConvention.Periodic) throw new ArgumentException("This workflow supports periodic rates only."); }
    private static int RequireIntegerPeriods(NumericValue value)
    {
        var number = value.ToDouble();
        if (!double.IsFinite(number) || number < 0 || number > FinanceWorkflowService.MaximumFinancePeriods || number != Math.Truncate(number)) throw new ArgumentException($"Periods must be a finite non-negative integer no greater than {FinanceWorkflowService.MaximumFinancePeriods} for this workflow.");
        return checked((int)number);
    }
    private static NumericValue IntegerPower(NumericValue value, int exponent)
    {
        var result = NumericValue.Integer(1);
        var factor = value;
        var remaining = exponent;
        while (remaining > 0)
        {
            if ((remaining & 1) != 0) result = NumericOperations.Multiply(result, factor);
            remaining >>= 1;
            if (remaining > 0) factor = NumericOperations.Multiply(factor, factor);
        }
        return result;
    }

    private static bool ExceedsExactPowerBudget(NumericValue value, int exponent)
    {
        if (exponent == 0 || value.Exactness != Exactness.Exact) return false;
        var bits = value.Kind switch
        {
            NumericKind.Integer => value.IntegerValue.GetBitLength(),
            NumericKind.Rational => Math.Max(value.RationalValue.Numerator.GetBitLength(), value.RationalValue.Denominator.GetBitLength()),
            _ => 0
        };
        return bits > 0 && (long)bits * exponent > FinanceWorkflowService.MaximumExactPowerBits;
    }

    private static IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> CopyInputs(IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> inputs)
        => new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs.ToDictionary(pair => pair.Key, pair => pair.Value));
}
