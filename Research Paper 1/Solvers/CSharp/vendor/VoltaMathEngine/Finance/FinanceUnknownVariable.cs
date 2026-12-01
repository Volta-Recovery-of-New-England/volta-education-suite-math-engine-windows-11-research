using System.Collections.ObjectModel;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Formulas;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Finance;

public sealed partial class FinanceWorkflowService
{
    private sealed record InverseFormula(string LibraryId, string Expression, IReadOnlyDictionary<FinanceVariableRole, string> Symbols, string Label);

    private static readonly IReadOnlyDictionary<string, InverseFormula> InverseFormulas = new Dictionary<string, InverseFormula>(StringComparer.Ordinal)
    {
        ["finance.simple-interest"] = new("finance.simple-interest", "A=P(1+rt)", new Dictionary<FinanceVariableRole, string>
        {
            [FinanceVariableRole.FutureValue] = "A", [FinanceVariableRole.Principal] = "P", [FinanceVariableRole.Rate] = "r", [FinanceVariableRole.Time] = "t",
        }, "simple-interest"),
        ["finance.compound-growth"] = new("finance.compound-future-value", "A = P(1 + r/n)^(nt)", new Dictionary<FinanceVariableRole, string>
        {
            [FinanceVariableRole.FutureValue] = "FV", [FinanceVariableRole.Principal] = "P", [FinanceVariableRole.Rate] = "r", [FinanceVariableRole.Time] = "t",
            [FinanceVariableRole.CompoundingFrequency] = "n",
        }, "compound-growth"),
    };

    /// <summary>
    /// Solves one unbound role of a supported formula through the shared relation solver, then evaluates the answer at the bound values.
    /// A degenerate or conditional outcome is refused with its reason instead of being given a number.
    /// </summary>
    public CommandResult<FinanceCalculationResult> SolveUnknownVariable(FinanceCalculationRequest request, FinanceVariableRole unknown)
    {
        try
        {
            ValidateRequest(request);
            if (!Enum.IsDefined(unknown) || request.Variables.ContainsKey(unknown)) throw new ArgumentException("The unknown variable must be a defined, unbound finance role.");
            if (!InverseFormulas.TryGetValue(request.WorkflowId, out var formula))
                return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.Denied, "finance.provider.unavailable", "Unknown-variable solving is available for the simple-interest and compound-growth formulas; other formulas have no registered inverse.");
            if (unknown == FinanceVariableRole.CompoundingFrequency) throw new ArgumentException("The compounding frequency is a setting of the formula and cannot be solved for. Choose future value, principal, rate or time.");
            if (!formula.Symbols.TryGetValue(unknown, out var target)) throw new ArgumentException($"The selected unknown is not part of the {formula.Label} formula.");

            var variables = request.Variables.ToDictionary(pair => pair.Key, pair => pair.Value);
            var known = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
            foreach (var (role, symbol) in formula.Symbols)
            {
                if (role == unknown) continue;
                if (variables.TryGetValue(role, out var binding)) { known[symbol] = new NumericValueExpression(binding.Value); continue; }
                if (role == FinanceVariableRole.CompoundingFrequency) { known[symbol] = new NumericValueExpression(NumericValue.Approximate(request.Conventions.CompoundingPeriodsPerYear)); continue; }
                throw new ArgumentException($"Inverse solving of the {formula.Label} formula requires {role}.");
            }

            var entry = Mu2FormulaLibraryCatalog.Create().Entries.Single(candidate => candidate.Id == formula.LibraryId);
            var action = FormulaSolveForVariableAction.Solve(entry, target);
            if (action.Solution is not { Status: SolveStatus.Solved } solution)
                return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.Denied, "finance.provider.unavailable", $"The shared solver cannot isolate {unknown} in the {formula.Label} formula.");

            var chosen = solution.Solutions is ConditionalSolutionSet conditional ? SolutionSetOperations.SelectBranch(conditional, known) : solution.Solutions;
            if (chosen is not FiniteSolutionSet { Entries.Length: 1 } finite)
                throw new ArgumentException(chosen is EmptySolutionSet
                    ? $"No real {unknown} satisfies the {formula.Label} formula for these values."
                    : $"The {unknown} of the {formula.Label} formula is not determined by these values.");
            var number = SolverSupport.Number(finite.Entries[0].Value, known);
            if (number is not { } value || !double.IsFinite(value)) throw new ArgumentException($"The solved {formula.Label} value is outside the supported finite domain.");

            variables[unknown] = new FinanceVariableBinding(unknown, NumericValue.Approximate(value), DefinitionForRole(unknown).Unit);
            var ordered = new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(variables);
            return Success(request with { Variables = ordered }, request.WorkflowId, formula.Expression, NumericValue.Approximate(value),
                [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time, FinanceVariableRole.FutureValue], ["shared-solver-inverse"]);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }
}
