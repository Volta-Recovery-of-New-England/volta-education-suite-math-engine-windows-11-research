using VoltaMathEngine.Application;

namespace VoltaMathEngine.Finance;

public sealed record FinanceScenarioRecalculation(FinanceScenario? Scenario, IReadOnlyList<CommandIssue> Issues)
{
    public bool IsSuccess => Scenario is not null && Issues.Count == 0;
}

/// <summary>
/// Recalculates an existing scenario identity (restored from a duplicate or an import) and records the
/// result against the revision captured before calculating, so an edit made in between is never overwritten.
/// </summary>
public sealed class FinanceScenarioRecalculator
{
    private readonly FinanceWorkflowService _workflow;
    private readonly FinanceCalculationService _calculation;

    public FinanceScenarioRecalculator(FinanceWorkflowService? workflow = null, FinanceCalculationService? calculation = null)
    {
        _workflow = workflow ?? new FinanceWorkflowService();
        _calculation = calculation ?? new FinanceCalculationService();
    }

    public static bool Supports(string workflowId) => workflowId is
        "finance.simple-interest" or "finance.compound-growth" or "finance.tvm.lump-sum-future-value" or "finance.tvm.lump-sum-present-value"
        or "finance.loan.level-payment" or "finance.tvm.growing-annuity-present-value" or "finance.cash-flow.npv";

    public FinanceScenarioRecalculation Recalculate(FinanceScenarioStore store, string scenarioId)
    {
        ArgumentNullException.ThrowIfNull(store);
        FinanceScenario scenario;
        try { scenario = store.Get(scenarioId); }
        catch (KeyNotFoundException) { return Failure("finance.scenario.missing", "The finance scenario does not exist."); }
        var request = scenario.Request;
        var revision = scenario.Revision;
        var result = Calculate(request);
        if (result is null) return Failure("finance.scenario.unsupported", $"Scenario workflow '{request.WorkflowId}' cannot be recalculated from its saved inputs.");
        if (!result.IsSuccess) return new(null, result.Issues);
        try { return new(store.RecordResult(scenarioId, result.Value!, revision), []); }
        catch (InvalidOperationException exception) { return Failure("finance.scenario.stale", exception.Message); }
        catch (ArgumentException exception) { return Failure("finance.scenario.mismatch", exception.Message); }
    }

    private CommandResult<FinanceCalculationResult>? Calculate(FinanceCalculationRequest request) => request.WorkflowId switch
    {
        "finance.simple-interest" => _calculation.CalculateSimpleInterest(request),
        "finance.compound-growth" => _workflow.CalculateCompoundGrowth(request),
        "finance.tvm.lump-sum-future-value" => _calculation.CalculateLumpSumFutureValue(request),
        "finance.tvm.lump-sum-present-value" => _workflow.CalculatePresentValue(request),
        "finance.loan.level-payment" => _workflow.CalculateLevelPayment(request),
        "finance.tvm.growing-annuity-present-value" => _workflow.CalculateGrowingAnnuityPresentValue(request),
        "finance.cash-flow.npv" when request.CashFlows is not null && request.Variables.TryGetValue(FinanceVariableRole.Rate, out var rate)
            => _workflow.CalculateNetPresentValue(request.CashFlows, rate.Value, request.Conventions),
        _ => null
    };

    private static FinanceScenarioRecalculation Failure(string code, string message) => new(null, [new CommandIssue(code, message)]);
}
