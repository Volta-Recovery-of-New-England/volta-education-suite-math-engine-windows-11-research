using System.Globalization;
using System.Numerics;
using System.Text.Json;
using System.Text.Json.Serialization;
using VoltaMathEngine.Numerics;
using System.Collections.ObjectModel;

namespace VoltaMathEngine.Finance;

public enum FinanceVariableRole
{
    Principal,
    Rate,
    Time,
    Periods,
    PresentValue,
    FutureValue,
    Payment,
    CompoundingFrequency,
    CouponRate,
    GrowthRate,
    DownPayment,
    Quantity
}

public enum FinanceGrowthModel { Simple, Discrete, Continuous }

public sealed record FinancePaymentEvent(int Period, NumericValue Amount, bool IsExtra = true, int? RepeatEveryPeriods = null, int? EndPeriod = null)
{
    public FinancePaymentEvent Validate()
    {
        if (Period < 1 || Period > FinanceWorkflowService.MaximumFinancePeriods) throw new ArgumentOutOfRangeException(nameof(Period));
        if (EndPeriod is > FinanceWorkflowService.MaximumFinancePeriods) throw new ArgumentOutOfRangeException(nameof(EndPeriod));
        if (RepeatEveryPeriods is > FinanceWorkflowService.MaximumFinancePeriods) throw new ArgumentOutOfRangeException(nameof(RepeatEveryPeriods));
        if (RepeatEveryPeriods is <= 0) throw new ArgumentOutOfRangeException(nameof(RepeatEveryPeriods));
        if (EndPeriod is not null && (RepeatEveryPeriods is null || EndPeriod < Period)) throw new ArgumentException("Recurring payment events require an end period at or after their start period.");
        ArgumentNullException.ThrowIfNull(Amount);
        if (Amount.Kind == NumericKind.Complex || !double.IsFinite(Amount.ToDouble())) throw new ArgumentException("Payment events must be finite real values.");
        if (Amount.ToDouble() < 0) throw new ArgumentException("Extra principal events must be non-negative.");
        return this;
    }
}

public enum FinancePaymentTiming { EndOfPeriod, BeginningOfPeriod }
public enum FinanceRateConvention { Periodic, NominalAnnual, EffectiveAnnual }
public enum FinanceDayCountConvention { NotApplicable, Actual365, Actual360, Thirty360 }
public enum FinanceCashFlowSignConvention { InflowsPositive, OutflowsPositive }

public sealed record FinanceConventionSnapshot(
    FinancePaymentTiming PaymentTiming = FinancePaymentTiming.EndOfPeriod,
    FinanceRateConvention RateConvention = FinanceRateConvention.Periodic,
    int CompoundingPeriodsPerYear = 1,
    FinanceDayCountConvention DayCount = FinanceDayCountConvention.NotApplicable,
    FinanceCashFlowSignConvention CashFlowSign = FinanceCashFlowSignConvention.InflowsPositive,
    RoundingPolicy Rounding = RoundingPolicy.ToEven,
    bool RoundedAccounting = false,
    string ConventionId = "finance-convention-v1")
{
    public FinanceConventionSnapshot Validate()
    {
        if (string.IsNullOrWhiteSpace(ConventionId) || ConventionId.Length > 120 || !Enum.IsDefined(PaymentTiming) || !Enum.IsDefined(RateConvention) || !Enum.IsDefined(DayCount) || !Enum.IsDefined(CashFlowSign) || !Enum.IsDefined(Rounding))
            throw new ArgumentException("Finance convention contains an unknown value.");
        if (CompoundingPeriodsPerYear < 1) throw new ArgumentOutOfRangeException(nameof(CompoundingPeriodsPerYear));
        return this;
    }
}

public sealed record FinanceVariableBinding(FinanceVariableRole Role, NumericValue Value, string Unit)
{
    public FinanceVariableBinding Validate()
    {
        ArgumentNullException.ThrowIfNull(Value);
        if (!Enum.IsDefined(Role) || string.IsNullOrWhiteSpace(Unit) || Unit.Length > 80) throw new ArgumentException("Finance variable metadata is invalid.");
        if (Value.Kind == NumericKind.Complex) throw new ArgumentException("Finance variables must be real values.");
        if (!double.IsFinite(Value.ToDouble())) throw new ArgumentException("Finance variables must be finite.");
        return this;
    }
}

public sealed record FinanceCalculationRequest(
    string WorkflowId,
    IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> Variables,
    FinanceConventionSnapshot Conventions,
    EvaluationContext? Evaluation = null)
{
    public IReadOnlyList<FinanceCashFlow>? CashFlows { get; init; }

    public FinanceCalculationRequest Validate()
    {
        if (string.IsNullOrWhiteSpace(WorkflowId) || WorkflowId.Length > 120) throw new ArgumentException("Finance workflow identity is invalid.");
        ArgumentNullException.ThrowIfNull(Variables);
        if (Variables.Count == 0 || Variables.Any(pair => pair.Value is null || pair.Key != pair.Value.Role)) throw new ArgumentException("Finance variable roles and bindings must agree.");
        foreach (var binding in Variables.Values) { ArgumentNullException.ThrowIfNull(binding); binding.Validate(); }
        (Evaluation ?? new EvaluationContext()).Validate();
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        if (CashFlows is not null)
        {
            if (CashFlows.Count == 0) throw new ArgumentException("A finance request cash-flow series cannot be empty.");
            foreach (var cashFlow in CashFlows) { ArgumentNullException.ThrowIfNull(cashFlow); cashFlow.Validate(); }
        }
        var variables = new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(Variables.ToDictionary(pair => pair.Key, pair => pair.Value));
        return this with { Variables = variables, CashFlows = CashFlows?.ToArray() };
    }

    public NumericValue Require(FinanceVariableRole role)
        => Variables.TryGetValue(role, out var binding) ? binding.Value : throw new ArgumentException($"Finance workflow requires {role}.");
}

public sealed record FinanceFormulaReference(string FormulaId, string SymbolicExpression, IReadOnlyList<FinanceVariableRole> Inputs)
{
    public FinanceFormulaReference Validate()
    {
        if (string.IsNullOrWhiteSpace(FormulaId) || string.IsNullOrWhiteSpace(SymbolicExpression) || Inputs is null || Inputs.Count == 0 || Inputs.Distinct().Count() != Inputs.Count || Inputs.Any(input => !Enum.IsDefined(input)))
            throw new ArgumentException("Finance formula reference is incomplete.");
        return this;
    }
}

public sealed record FinanceVariableDefinition(FinanceVariableRole Role, string Symbol, string Definition, string Unit, string SignConvention, string Timing)
{
    public FinanceVariableDefinition Validate()
    {
        if (!Enum.IsDefined(Role) || new[] { Symbol, Definition, Unit, SignConvention, Timing }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Finance variable definition is incomplete.");
        return this;
    }
}

public sealed record FinanceFormulaDefinition(string FormulaId, string SymbolicExpression, IReadOnlyList<FinanceVariableDefinition> Variables, IReadOnlyList<FinanceVariableRole> SupportedUnknowns, string Domain, string Provider, IReadOnlyList<string> ExplanationSteps)
{
    public FinanceFormulaDefinition Validate()
    {
        if (string.IsNullOrWhiteSpace(FormulaId) || string.IsNullOrWhiteSpace(SymbolicExpression) || Variables is null || Variables.Count == 0 || Variables.Any(variable => variable is null) || Variables.Select(variable => variable.Role).Distinct().Count() != Variables.Count || SupportedUnknowns is null || SupportedUnknowns.Distinct().Count() != SupportedUnknowns.Count || string.IsNullOrWhiteSpace(Domain) || string.IsNullOrWhiteSpace(Provider) || ExplanationSteps is null || ExplanationSteps.Count == 0 || ExplanationSteps.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Finance formula definition is incomplete.");
        foreach (var variable in Variables) { ArgumentNullException.ThrowIfNull(variable); variable.Validate(); }
        if (SupportedUnknowns.Any(unknown => !Variables.Any(variable => variable.Role == unknown))) throw new ArgumentException("Finance formula unknowns must be declared variables.");
        return this;
    }
}

public sealed record FinanceCalculationResult(
    string WorkflowId,
    FinanceFormulaReference Formula,
    NumericValue Value,
    IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> Inputs,
    FinanceConventionSnapshot Conventions,
    Exactness Exactness,
    IReadOnlyList<string> Warnings)
{
    public IReadOnlyList<FinanceCashFlow>? CashFlows { get; init; }

    public FinanceCalculationResult Validate()
    {
        if (string.IsNullOrWhiteSpace(WorkflowId)) throw new ArgumentException("Finance result workflow identity is required.");
        ArgumentNullException.ThrowIfNull(Value);
        if (Value.Kind == NumericKind.Complex || !double.IsFinite(Value.ToDouble())) throw new ArgumentException("Finance results must be finite real values.");
        Formula.Validate();
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        if (Inputs is null || Warnings is null || Inputs.Any(pair => pair.Value is null || pair.Key != pair.Value.Role) || Formula.Inputs.Any(input => !Inputs.ContainsKey(input))) throw new ArgumentException("Finance result input provenance is invalid.");
        foreach (var binding in Inputs.Values) { ArgumentNullException.ThrowIfNull(binding); binding.Validate(); }
        if (CashFlows is not null)
        {
            if (CashFlows.Count == 0) throw new ArgumentException("A finance result cash-flow series cannot be empty.");
            foreach (var cashFlow in CashFlows) { ArgumentNullException.ThrowIfNull(cashFlow); cashFlow.Validate(); }
        }
        return this;
    }
}

public sealed record FinanceCashFlow(int Period, NumericValue Value, DateTimeOffset? Date = null)
{
    public FinanceCashFlow Validate()
    {
        if (Period < 0 || Period > FinanceWorkflowService.MaximumFinancePeriods) throw new ArgumentOutOfRangeException(nameof(Period));
        ArgumentNullException.ThrowIfNull(Value);
        if (Value.Kind == NumericKind.Complex || !double.IsFinite(Value.ToDouble())) throw new ArgumentException("Cash-flow values must be finite real values.");
        return this;
    }
}

public sealed record FinanceScheduleRow(int Period, NumericValue OpeningBalance, NumericValue Payment, NumericValue Interest, NumericValue Principal, NumericValue ClosingBalance)
{
    public FinanceScheduleRow Validate()
    {
        if (Period < 1) throw new ArgumentOutOfRangeException(nameof(Period));
        foreach (var value in new[] { OpeningBalance, Payment, Interest, Principal, ClosingBalance })
        {
            ArgumentNullException.ThrowIfNull(value);
            if (value.Kind == NumericKind.Complex || !double.IsFinite(value.ToDouble())) throw new ArgumentException("Schedule values must be finite real values.");
        }
        if (OpeningBalance.ToDouble() < 0 || Payment.ToDouble() < 0 || Principal.ToDouble() < 0 || ClosingBalance.ToDouble() < 0) throw new ArgumentException("Schedule balances and payments must be non-negative.");
        if (Math.Abs(OpeningBalance.ToDouble() - Principal.ToDouble() - ClosingBalance.ToDouble()) > 1e-7 || Math.Abs(Payment.ToDouble() - Interest.ToDouble() - Principal.ToDouble()) > 1e-7) throw new ArgumentException("Schedule row does not reconcile payment, interest, principal, and balance.");
        return this;
    }
}

public sealed record FinanceScheduleResult(
    string ScheduleId,
    IReadOnlyList<FinanceScheduleRow> Rows,
    FinanceConventionSnapshot Conventions,
    bool IsComplete,
    IReadOnlyList<string> Warnings)
{
    public FinanceScheduleResult Validate()
    {
        if (string.IsNullOrWhiteSpace(ScheduleId) || Rows is null || Rows.Count == 0 || Warnings is null || Rows.Any(row => row is null) || Rows.Select(row => row.Period).Distinct().Count() != Rows.Count) throw new ArgumentException("Finance schedule identity or rows are invalid.");
        foreach (var row in Rows) { ArgumentNullException.ThrowIfNull(row); row.Validate(); }
        if (Rows.Select((row, index) => row.Period == index + 1).Any(isSequential => !isSequential)) throw new ArgumentException("Finance schedule periods must be contiguous and one-based.");
        for (var index = 1; index < Rows.Count; index++) if (Math.Abs(Rows[index - 1].ClosingBalance.ToDouble() - Rows[index].OpeningBalance.ToDouble()) > 1e-7) throw new ArgumentException("Finance schedule rows do not carry the closing balance into the next opening balance.");
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        return this;
    }
}

public sealed record FinanceRootEvidence(
    string Domain,
    IReadOnlyList<double> Brackets,
    IReadOnlyList<NumericValue> Roots,
    IReadOnlyList<NumericValue> Residuals,
    bool EnumerationComplete,
    string Strategy)
{
    public FinanceRootEvidence Validate()
    {
        if (string.IsNullOrWhiteSpace(Domain) || Brackets is null || Brackets.Count != 2 || !double.IsFinite(Brackets[0]) || !double.IsFinite(Brackets[1]) || Brackets[0] > Brackets[1] || Roots is null || Residuals is null || Roots.Count != Residuals.Count || string.IsNullOrWhiteSpace(Strategy)) throw new ArgumentException("Finance root evidence is incomplete.");
        if (Roots.Any(root => root is null || root.Kind == NumericKind.Complex || !double.IsFinite(root.ToDouble()) || root.ToDouble() < Brackets[0] || root.ToDouble() > Brackets[1]) || Residuals.Any(residual => residual is null || residual.Kind == NumericKind.Complex || !double.IsFinite(residual.ToDouble()) || residual.ToDouble() < 0)) throw new ArgumentException("Finance root evidence contains invalid roots or residuals.");
        return this;
    }
}

public sealed record FinanceVerificationObservation(string CaseId, string FeatureId, string Invariant, string Details, string Provenance, bool Passed)
{
    public FinanceVerificationObservation Validate()
    {
        if (new[] { CaseId, FeatureId, Invariant, Details, Provenance }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Finance verification evidence is incomplete.");
        return this;
    }
}

public sealed record FinanceVerificationManifest(string Version, IReadOnlyList<FinanceVerificationObservation> Observations, IReadOnlyList<FinanceReferenceCase>? References = null)
{
    [JsonIgnore]
    public IReadOnlyList<FinanceVerificationObservation> Failures => Observations?.Where(observation => observation is { Passed: false }).ToArray() ?? [];

    [JsonIgnore]
    public bool Passed => Observations is { Count: > 0 } && Observations.All(observation => observation is { Passed: true });

    /// <summary>
    /// Checks that the manifest is structurally sound. A manifest that records failing observations is
    /// well-formed evidence, not an invalid manifest; use <see cref="RequirePassing"/> to gate on the result.
    /// </summary>
    public FinanceVerificationManifest Validate()
    {
        if (string.IsNullOrWhiteSpace(Version) || Observations is null || Observations.Count == 0 || Observations.Any(observation => observation is null) || Observations.Select(observation => observation.CaseId).Distinct(StringComparer.Ordinal).Count() != Observations.Count) throw new ArgumentException("Finance verification manifest is incomplete.");
        foreach (var observation in Observations) observation.Validate();
        if (References is not null) { if (References.Count == 0 || References.Any(reference => reference is null)) throw new ArgumentException("Finance verification references are incomplete."); foreach (var reference in References) reference.Validate(); }
        return this;
    }

    /// <summary>
    /// Validates the manifest and refuses to advance when any observation failed, naming every failing case.
    /// </summary>
    public FinanceVerificationManifest RequirePassing()
    {
        Validate();
        if (!Passed) throw new InvalidOperationException($"Finance verification manifest '{Version}' did not pass: {string.Join(", ", Failures.Select(failure => $"{failure.CaseId} ({failure.Invariant}) — {failure.Details}"))}.");
        return this;
    }
}

public sealed record FinanceReferenceCase(string CaseId, string FeatureId, string SourceTitle, string SourceUrl, string ConventionId, NumericValue ExpectedValue, double Tolerance, string IndependenceRootId)
{
    public FinanceReferenceCase Validate()
    {
        if (new[] { CaseId, FeatureId, SourceTitle, SourceUrl, ConventionId, IndependenceRootId }.Any(string.IsNullOrWhiteSpace) || !Uri.TryCreate(SourceUrl, UriKind.Absolute, out var source) || source.Scheme != Uri.UriSchemeHttps || Tolerance < 0 || !double.IsFinite(Tolerance)) throw new ArgumentException("Finance reference identity or tolerance is invalid.");
        ArgumentNullException.ThrowIfNull(ExpectedValue);
        if (ExpectedValue.Kind == NumericKind.Complex || !double.IsFinite(ExpectedValue.ToDouble())) throw new ArgumentException("Finance reference values must be finite real values.");
        return this;
    }
}

public sealed record FinanceReferenceManifest(string Version, IReadOnlyList<FinanceReferenceCase> Cases)
{
    public FinanceReferenceManifest Validate()
    {
        if (string.IsNullOrWhiteSpace(Version) || Cases is null || Cases.Count == 0 || Cases.Any(reference => reference is null) || Cases.Select(reference => reference.CaseId).Distinct(StringComparer.Ordinal).Count() != Cases.Count) throw new ArgumentException("Finance reference manifest is incomplete.");
        foreach (var reference in Cases) reference.Validate();
        return this;
    }
}

public sealed record FinanceRootCalculationInput(string Name, NumericValue Value, string Unit)
{
    public FinanceRootCalculationInput Validate()
    {
        if (string.IsNullOrWhiteSpace(Name) || string.IsNullOrWhiteSpace(Unit)) throw new ArgumentException("Finance root input metadata is incomplete.");
        ArgumentNullException.ThrowIfNull(Value);
        if (Value.Kind == NumericKind.Complex || !double.IsFinite(Value.ToDouble())) throw new ArgumentException("Finance root inputs must be finite real values.");
        return this;
    }
}

public sealed record FinanceRootCalculationResult(
    string WorkflowId,
    IReadOnlyList<NumericValue> Roots,
    FinanceRootEvidence Evidence,
    IReadOnlyList<string> Warnings,
    IReadOnlyList<FinanceRootCalculationInput>? Inputs = null,
    IReadOnlyList<FinanceCashFlow>? CashFlows = null,
    FinanceConventionSnapshot? Conventions = null)
{
    public FinanceRootCalculationResult Validate()
    {
        if (string.IsNullOrWhiteSpace(WorkflowId) || Roots is null || Warnings is null) throw new ArgumentException("Finance root result is incomplete.");
        ArgumentNullException.ThrowIfNull(Evidence);
        Evidence.Validate();
        if (Roots.Count != Evidence.Roots.Count || Roots.Zip(Evidence.Roots).Any(pair => !Equals(pair.First, pair.Second))) throw new ArgumentException("Finance root result does not match its evidence roots.");
        if (Roots.Any(root => root is null || root.Kind == NumericKind.Complex || !double.IsFinite(root.ToDouble()))) throw new ArgumentException("Finance root result contains an invalid root.");
        if (Inputs is not null) foreach (var input in Inputs) { ArgumentNullException.ThrowIfNull(input); input.Validate(); }
        if (CashFlows is not null) foreach (var cashFlow in CashFlows) { ArgumentNullException.ThrowIfNull(cashFlow); cashFlow.Validate(); }
        Conventions?.Validate();
        return this;
    }
}

public sealed record FinanceDepreciationRow(int Period, NumericValue OpeningBookValue, NumericValue Depreciation, NumericValue ClosingBookValue)
{
    public FinanceDepreciationRow Validate()
    {
        if (Period < 1) throw new ArgumentOutOfRangeException(nameof(Period));
        foreach (var value in new[] { OpeningBookValue, Depreciation, ClosingBookValue }) ArgumentNullException.ThrowIfNull(value);
        if (new[] { OpeningBookValue, Depreciation, ClosingBookValue }.Any(value => value.Kind == NumericKind.Complex || !double.IsFinite(value.ToDouble())) || Depreciation.ToDouble() < 0 || OpeningBookValue.ToDouble() < 0 || ClosingBookValue.ToDouble() < 0) throw new ArgumentException("Depreciation row values must be finite non-negative real values.");
        if (Math.Abs(OpeningBookValue.ToDouble() - Depreciation.ToDouble() - ClosingBookValue.ToDouble()) > 1e-7) throw new ArgumentException("Depreciation row does not reconcile opening value, depreciation, and closing value.");
        return this;
    }
}

public sealed record FinanceRateConversionResult(string ConversionId, NumericValue SourceRate, NumericValue ConvertedRate, FinanceRateConvention SourceConvention, FinanceRateConvention TargetConvention, int CompoundingPeriodsPerYear)
{
    public FinanceRateConversionResult Validate()
    {
        if (string.IsNullOrWhiteSpace(ConversionId)) throw new ArgumentException("Rate conversion identity is required.");
        ArgumentNullException.ThrowIfNull(SourceRate); ArgumentNullException.ThrowIfNull(ConvertedRate);
        if (!Enum.IsDefined(SourceConvention) || !Enum.IsDefined(TargetConvention) || CompoundingPeriodsPerYear < 1 || SourceRate.Kind == NumericKind.Complex || ConvertedRate.Kind == NumericKind.Complex || !double.IsFinite(SourceRate.ToDouble()) || !double.IsFinite(ConvertedRate.ToDouble())) throw new ArgumentException("Rate conversion conventions or values are invalid.");
        return this;
    }
}

public sealed record FinanceTimelineEntry(int Period, NumericValue Value, string Role)
{
    public FinanceTimelineEntry Validate()
    {
        if (Period < 0 || Period > FinanceWorkflowService.MaximumFinancePeriods || string.IsNullOrWhiteSpace(Role)) throw new ArgumentException("Finance timeline entry is invalid.");
        ArgumentNullException.ThrowIfNull(Value);
        if (Value.Kind == NumericKind.Complex || !double.IsFinite(Value.ToDouble())) throw new ArgumentException("Finance timeline values must be finite real values.");
        return this;
    }
}

public sealed record FinanceSensitivityRow(NumericValue Rate, NumericValue NetPresentValue)
{
    public FinanceSensitivityRow Validate()
    {
        ArgumentNullException.ThrowIfNull(Rate); ArgumentNullException.ThrowIfNull(NetPresentValue);
        if (Rate.Kind == NumericKind.Complex || NetPresentValue.Kind == NumericKind.Complex || !double.IsFinite(Rate.ToDouble()) || !double.IsFinite(NetPresentValue.ToDouble())) throw new ArgumentException("Finance sensitivity values must be finite real values.");
        return this;
    }
}

public sealed record FinanceDepreciationScheduleResult(string ScheduleId, IReadOnlyList<FinanceDepreciationRow> Rows, NumericValue DepreciableBase, bool IsComplete)
{
    public FinanceDepreciationScheduleResult Validate()
    {
        if (string.IsNullOrWhiteSpace(ScheduleId) || Rows is null || Rows.Count == 0 || Rows.Any(row => row is null) || !IsComplete) throw new ArgumentException("Depreciation schedule is incomplete.");
        foreach (var row in Rows) row.Validate();
        ArgumentNullException.ThrowIfNull(DepreciableBase);
        if (DepreciableBase.Kind == NumericKind.Complex || !double.IsFinite(DepreciableBase.ToDouble()) || DepreciableBase.ToDouble() < 0) throw new ArgumentException("Depreciation base must be a finite non-negative real value.");
        if (Rows.Select((row, index) => row.Period == index + 1).Any(isSequential => !isSequential)) throw new ArgumentException("Depreciation periods must be contiguous and one-based.");
        for (var index = 1; index < Rows.Count; index++) if (Math.Abs(Rows[index - 1].ClosingBookValue.ToDouble() - Rows[index].OpeningBookValue.ToDouble()) > 1e-7) throw new ArgumentException("Depreciation rows do not carry the closing value into the next opening value.");
        if (Math.Abs(Rows.Sum(row => row.Depreciation.ToDouble()) - DepreciableBase.ToDouble()) > 1e-7) throw new ArgumentException("Depreciation rows do not reconcile to the declared depreciable base.");
        return this;
    }
}

public sealed record FinanceSupportCapability(string WorkflowId, string Formula, IReadOnlyList<FinanceVariableRole> Inputs, IReadOnlyList<FinanceVariableRole> SupportedOutputs, string Domain, string Provider, string Completeness)
{
    public FinanceSupportCapability Validate()
    {
        if (new[] { WorkflowId, Formula, Domain, Provider, Completeness }.Any(string.IsNullOrWhiteSpace) || Inputs is null || Inputs.Count == 0 || SupportedOutputs is null || Inputs.Distinct().Count() != Inputs.Count || SupportedOutputs.Distinct().Count() != SupportedOutputs.Count || Inputs.Any(input => !Enum.IsDefined(input)) || SupportedOutputs.Any(output => !Enum.IsDefined(output))) throw new ArgumentException("Finance support capability is incomplete.");
        return this;
    }
}

public sealed record FinanceSupportManifest(string Version, IReadOnlyList<FinanceSupportCapability> Capabilities)
{
    public FinanceSupportManifest Validate()
    {
        if (string.IsNullOrWhiteSpace(Version) || Capabilities is null || Capabilities.Count == 0 || Capabilities.Any(capability => capability is null) || Capabilities.Select(capability => capability.WorkflowId).Distinct(StringComparer.Ordinal).Count() != Capabilities.Count) throw new ArgumentException("Finance support manifest is incomplete.");
        foreach (var capability in Capabilities) capability.Validate();
        return this;
    }
}

public sealed record FinanceDepreciationWorksheetResult(string WorksheetId, FinanceDepreciationScheduleResult Schedule, int FirstYearMonth, int SelectedPeriod, FinanceDepreciationRow SelectedRow, NumericValue RemainingBookValue, NumericValue RemainingDepreciableValue)
{
    public FinanceDepreciationWorksheetResult Validate()
    {
        ArgumentNullException.ThrowIfNull(Schedule); ArgumentNullException.ThrowIfNull(SelectedRow); ArgumentNullException.ThrowIfNull(RemainingBookValue); ArgumentNullException.ThrowIfNull(RemainingDepreciableValue); Schedule.Validate(); SelectedRow.Validate();
        if (string.IsNullOrWhiteSpace(WorksheetId) || FirstYearMonth is < 1 or > 12 || SelectedPeriod < 1 || SelectedPeriod > Schedule.Rows.Count || Schedule.Rows[SelectedPeriod - 1] != SelectedRow || RemainingBookValue.Kind == NumericKind.Complex || RemainingDepreciableValue.Kind == NumericKind.Complex || !double.IsFinite(RemainingBookValue.ToDouble()) || !double.IsFinite(RemainingDepreciableValue.ToDouble()) || RemainingBookValue.ToDouble() < 0 || RemainingDepreciableValue.ToDouble() < 0) throw new ArgumentException("Depreciation worksheet result is incomplete or inconsistent.");
        return this;
    }
}

public sealed record FinanceDayCountResult(string CalculationId, DateOnly StartDate, DateOnly EndDate, int Days, NumericValue YearFraction, FinanceDayCountConvention Convention, string ConventionId)
{
    public FinanceDayCountResult Validate()
    {
        if (string.IsNullOrWhiteSpace(CalculationId) || string.IsNullOrWhiteSpace(ConventionId) || !Enum.IsDefined(Convention) || Convention == FinanceDayCountConvention.NotApplicable || YearFraction is null || YearFraction.Kind == NumericKind.Complex || !double.IsFinite(YearFraction.ToDouble()) || Math.Abs(YearFraction.ToDouble() - Days / (Convention == FinanceDayCountConvention.Actual365 ? 365d : Convention == FinanceDayCountConvention.Actual360 ? 360d : 360d)) > 1e-12) throw new ArgumentException("Finance day-count result is incomplete or inconsistent.");
        return this;
    }
}

public sealed record FinanceDateArithmeticResult(string CalculationId, DateOnly StartDate, int OffsetDays, DateOnly ResultDate)
{
    public FinanceDateArithmeticResult Validate()
    {
        if (string.IsNullOrWhiteSpace(CalculationId) || ResultDate.DayNumber - StartDate.DayNumber != OffsetDays)
            throw new ArgumentException("Finance date arithmetic result is incomplete or inconsistent.");
        return this;
    }
}

public sealed record FinanceBondSettlementResult(string CalculationId, DateOnly SettlementDate, DateOnly PreviousCouponDate, DateOnly NextCouponDate, DateOnly RedemptionDate, NumericValue CouponAmount, NumericValue AccruedInterest, NumericValue CleanPrice, NumericValue DirtyPrice, NumericValue AccruedFraction, FinanceDayCountConvention DayCount, string ConventionId)
{
    public FinanceBondSettlementResult Validate()
    {
        var values = new[] { CouponAmount, AccruedInterest, CleanPrice, DirtyPrice, AccruedFraction };
        if (string.IsNullOrWhiteSpace(CalculationId) || string.IsNullOrWhiteSpace(ConventionId) || !Enum.IsDefined(DayCount) || DayCount == FinanceDayCountConvention.NotApplicable || SettlementDate < PreviousCouponDate || NextCouponDate <= PreviousCouponDate || SettlementDate > NextCouponDate || RedemptionDate < NextCouponDate || values.Any(value => value is null || value.Kind == NumericKind.Complex || !double.IsFinite(value.ToDouble())) || AccruedFraction.ToDouble() is < 0 or > 1 || AccruedInterest.ToDouble() < 0 || CleanPrice.ToDouble() < 0 || DirtyPrice.ToDouble() < 0 || Math.Abs(DirtyPrice.ToDouble() - CleanPrice.ToDouble() - AccruedInterest.ToDouble()) > 1e-7) throw new ArgumentException("Bond settlement result is incomplete or inconsistent.");
        return this;
    }
}

public enum FinanceCapabilityStatus
{
    Implemented,
    ProviderGated,
    Partial,
    Unsupported
}

public sealed record FinanceCoverageEntry(string CapabilityId, FinanceCapabilityStatus Status, string Disposition, string? Provider, string? WorkflowId)
{
    public FinanceCoverageEntry Validate()
    {
        if (string.IsNullOrWhiteSpace(CapabilityId) || string.IsNullOrWhiteSpace(Disposition) || !Enum.IsDefined(Status) || (Status == FinanceCapabilityStatus.ProviderGated && string.IsNullOrWhiteSpace(Provider)) || (Status == FinanceCapabilityStatus.Implemented && string.IsNullOrWhiteSpace(WorkflowId))) throw new ArgumentException("Finance coverage entry is incomplete.");
        return this;
    }
}

public sealed record FinanceCoverageMatrix(string Version, IReadOnlyList<FinanceCoverageEntry> Entries)
{
    public FinanceCoverageMatrix Validate()
    {
        if (string.IsNullOrWhiteSpace(Version) || Entries is null || Entries.Count == 0 || Entries.Any(entry => entry is null) || Entries.Select(entry => entry.CapabilityId).Distinct(StringComparer.Ordinal).Count() != Entries.Count) throw new ArgumentException("Finance coverage matrix is incomplete.");
        foreach (var entry in Entries) entry.Validate();
        return this;
    }
}

public sealed record FinanceScenario(string ScenarioId, string Name, FinanceCalculationRequest Request, FinanceCalculationResult? Result, int Revision, bool IsStale)
{
    public FinanceScenario Validate()
    {
        if (string.IsNullOrWhiteSpace(ScenarioId) || string.IsNullOrWhiteSpace(Name) || Request is null || Revision < 1 || (Result is not null && Result.WorkflowId != Request.WorkflowId) || (Result is not null && Result.Conventions.ConventionId != Request.Conventions.ConventionId) || (!IsStale && Result is null)) throw new ArgumentException("Finance scenario is incomplete or inconsistent.");
        Request.Validate(); Result?.Validate(); return this;
    }
}

public sealed record FinanceScenarioComparison(string LeftScenarioId, string RightScenarioId, string FormulaId, NumericValue LeftValue, NumericValue RightValue, NumericValue Difference, int LeftRevision, int RightRevision)
{
    public FinanceScenarioComparison Validate()
    {
        foreach (var value in new[] { LeftValue, RightValue, Difference }) ArgumentNullException.ThrowIfNull(value);
        if (string.IsNullOrWhiteSpace(LeftScenarioId) || string.IsNullOrWhiteSpace(RightScenarioId) || string.IsNullOrWhiteSpace(FormulaId) || LeftValue.Kind == NumericKind.Complex || RightValue.Kind == NumericKind.Complex || Difference.Kind == NumericKind.Complex || !double.IsFinite(LeftValue.ToDouble()) || !double.IsFinite(RightValue.ToDouble()) || Math.Abs(Difference.ToDouble() - (RightValue.ToDouble() - LeftValue.ToDouble())) > 1e-10 || LeftRevision < 1 || RightRevision < 1) throw new ArgumentException("Finance scenario comparison is incomplete or inconsistent.");
        return this;
    }
}

public sealed record FinanceScenarioAuditRecord(DateTimeOffset Timestamp, string Action, string ScenarioId, int Revision, string WorkflowId, string FormulaId, string ConventionId)
{
    public FinanceScenarioAuditRecord Validate()
    {
        if (Timestamp == default || string.IsNullOrWhiteSpace(Action) || string.IsNullOrWhiteSpace(ScenarioId) || Revision < 1 || string.IsNullOrWhiteSpace(WorkflowId) || string.IsNullOrWhiteSpace(FormulaId) || string.IsNullOrWhiteSpace(ConventionId)) throw new ArgumentException("Finance scenario audit record is incomplete.");
        return this;
    }
}

public sealed class FinanceScenarioStore
{
    private readonly Dictionary<string, FinanceScenario> _scenarios = new(StringComparer.Ordinal);
    private readonly List<FinanceScenarioAuditRecord> _auditTrail = [];

    public IReadOnlyList<FinanceScenarioAuditRecord> AuditTrail => _auditTrail.AsReadOnly();

    public FinanceScenario Create(string scenarioId, string name, FinanceCalculationRequest request)
    {
        if (_scenarios.ContainsKey(scenarioId)) throw new ArgumentException("A finance scenario with this identity already exists.");
        var scenario = new FinanceScenario(scenarioId, name, request.Validate(), null, 1, true).Validate(); _scenarios.Add(scenarioId, scenario); RecordAudit("created", scenario, scenario.Request.WorkflowId); return scenario;
    }

    public FinanceScenario Duplicate(string sourceScenarioId, string scenarioId, string name)
    {
        if (!_scenarios.TryGetValue(sourceScenarioId, out var source)) throw new KeyNotFoundException("The source finance scenario does not exist.");
        var scenario = Create(scenarioId, name, source.Request); RecordAudit("duplicated", scenario, source.ScenarioId); return scenario;
    }

    public FinanceScenario UpdateRequest(string scenarioId, FinanceCalculationRequest request)
    {
        var current = Get(scenarioId); var updated = current with { Request = request.Validate(), Result = null, Revision = checked(current.Revision + 1), IsStale = true }; _scenarios[scenarioId] = updated.Validate(); RecordAudit("request-updated", updated, updated.Request.WorkflowId); return updated;
    }

    public FinanceScenario RecordResult(string scenarioId, FinanceCalculationResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var current = Get(scenarioId);
        if (!MatchesRequest(current.Request, result)) throw new ArgumentException("The finance result does not match the current scenario request.");
        if (current.Revision != 1) throw new InvalidOperationException("Updated finance scenarios require the revision captured before calculation.");
        return RecordResult(scenarioId, result, current.Revision);
    }

    public FinanceScenario RecordResult(string scenarioId, FinanceCalculationResult result, int expectedRevision)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (expectedRevision < 1) throw new ArgumentOutOfRangeException(nameof(expectedRevision));
        var current = Get(scenarioId);
        if (current.Revision != expectedRevision) throw new InvalidOperationException("The finance result was calculated for a stale scenario revision.");
        if (!MatchesRequest(current.Request, result)) throw new ArgumentException("The finance result does not match the current scenario request.");
        var updated = current with { Result = result, IsStale = false }; _scenarios[scenarioId] = updated.Validate(); RecordAudit("result-recorded", updated, result.Formula.FormulaId); return updated;
    }

    public FinanceScenario Get(string scenarioId) => _scenarios.TryGetValue(scenarioId, out var scenario) ? scenario : throw new KeyNotFoundException("The finance scenario does not exist.");

    public FinanceScenarioComparison Compare(string leftScenarioId, string rightScenarioId)
    {
        var left = Get(leftScenarioId); var right = Get(rightScenarioId); if (left.IsStale || right.IsStale || left.Result is null || right.Result is null) throw new InvalidOperationException("Finance scenarios must have current results before comparison."); if (left.Result.Formula.FormulaId != right.Result.Formula.FormulaId) throw new ArgumentException("Finance scenarios must use the same formula for comparison.");
        return new FinanceScenarioComparison(left.ScenarioId, right.ScenarioId, left.Result.Formula.FormulaId, left.Result.Value, right.Result.Value, NumericValue.Approximate(right.Result.Value.ToDouble() - left.Result.Value.ToDouble()), left.Revision, right.Revision).Validate();
    }

    public string ExportSnapshot() => FinanceScenarioPersistence.Export(_scenarios.Values);
    public string ExportAudit() => FinanceScenarioPersistence.ExportAudit(_auditTrail);

    public void ImportSnapshot(string json)
    {
        var imported = FinanceScenarioPersistence.Import(json);
        _scenarios.Clear();
        _auditTrail.Clear();
        foreach (var scenario in imported) _scenarios.Add(scenario.ScenarioId, scenario);
        foreach (var scenario in imported) RecordAudit("imported", scenario, scenario.Request.WorkflowId);
    }

    private void RecordAudit(string action, FinanceScenario scenario, string formulaId)
        => _auditTrail.Add(new FinanceScenarioAuditRecord(DateTimeOffset.UtcNow, action, scenario.ScenarioId, scenario.Revision, scenario.Request.WorkflowId, formulaId, scenario.Request.Conventions.ConventionId).Validate());

    private static bool MatchesRequest(FinanceCalculationRequest request, FinanceCalculationResult result)
    {
        if (!string.Equals(result.WorkflowId, request.WorkflowId, StringComparison.Ordinal) ||
            result.Conventions != request.Conventions ||
            result.Inputs.Count != request.Variables.Count ||
            request.Variables.Any(pair => !result.Inputs.TryGetValue(pair.Key, out var input) ||
                input.Role != pair.Value.Role ||
                !string.Equals(input.Unit, pair.Value.Unit, StringComparison.Ordinal) ||
                !input.Value.Equals(pair.Value.Value))) return false;

        if (request.CashFlows is null) return true;
        if (result.CashFlows is null) return false;
        return request.CashFlows.Count == result.CashFlows.Count &&
            request.CashFlows.Zip(result.CashFlows).All(pair =>
                pair.First.Period == pair.Second.Period &&
                pair.First.Date == pair.Second.Date &&
                pair.First.Value.Equals(pair.Second.Value));
    }
}

public sealed record FinanceScenarioSnapshot(string SchemaVersion, IReadOnlyList<FinanceScenarioSnapshotItem> Scenarios);
public sealed record FinanceScenarioSnapshotItem(string ScenarioId, string Name, string WorkflowId, FinanceConventionSnapshot Conventions, IReadOnlyList<FinanceScenarioVariableSnapshot> Variables, int Revision, string FormulaId)
{
    public IReadOnlyList<FinanceScenarioCashFlowSnapshot>? CashFlows { get; init; }
}
public sealed record FinanceScenarioVariableSnapshot(FinanceVariableRole Role, NumericKind Kind, string Value, string Unit);
public sealed record FinanceScenarioCashFlowSnapshot(int Period, NumericKind Kind, string Value, DateTimeOffset? Date);

public static class FinanceScenarioPersistence
{
    private const string SchemaVersion = "finance-scenarios-v1";
    private static readonly JsonSerializerOptions JsonOptions = new() { WriteIndented = true, Converters = { new JsonStringEnumConverter() } };

    public static string Export(IEnumerable<FinanceScenario> scenarios)
    {
        ArgumentNullException.ThrowIfNull(scenarios);
        var items = scenarios.Select(scenario =>
        {
            scenario.Validate();
            var cashFlows = scenario.Request.CashFlows?.Select(flow => new FinanceScenarioCashFlowSnapshot(flow.Period, flow.Value.Kind, flow.Value.ToString(), flow.Date)).ToArray();
            return new FinanceScenarioSnapshotItem(scenario.ScenarioId, scenario.Name, scenario.Request.WorkflowId, scenario.Request.Conventions, scenario.Request.Variables.Values.OrderBy(variable => variable.Role).Select(variable => new FinanceScenarioVariableSnapshot(variable.Role, variable.Value.Kind, variable.Value.ToString(), variable.Unit)).ToArray(), scenario.Revision, scenario.Result?.Formula.FormulaId ?? scenario.Request.WorkflowId) { CashFlows = cashFlows };
        }).ToArray();
        return JsonSerializer.Serialize(new FinanceScenarioSnapshot(SchemaVersion, items), JsonOptions);
    }

    public static string ExportAudit(IEnumerable<FinanceScenarioAuditRecord> records)
    {
        ArgumentNullException.ThrowIfNull(records);
        var validated = records.Select(record => record.Validate()).ToArray();
        return JsonSerializer.Serialize(new FinanceAuditSnapshot("finance-audit-v1", validated), JsonOptions);
    }

    public static IReadOnlyList<FinanceScenario> Import(string json)
    {
        if (string.IsNullOrWhiteSpace(json)) throw new ArgumentException("A finance scenario snapshot is required.", nameof(json));
        var snapshot = JsonSerializer.Deserialize<FinanceScenarioSnapshot>(json, JsonOptions) ?? throw new ArgumentException("The finance scenario snapshot is invalid.", nameof(json));
        if (snapshot.SchemaVersion != SchemaVersion || snapshot.Scenarios is null || snapshot.Scenarios.Any(item => item is null) || snapshot.Scenarios.Select(item => item.ScenarioId).Distinct(StringComparer.Ordinal).Count() != snapshot.Scenarios.Count) throw new ArgumentException("The finance scenario snapshot schema is unsupported or inconsistent.", nameof(json));
        return snapshot.Scenarios.Select(item =>
        {
            if (string.IsNullOrWhiteSpace(item.ScenarioId) || string.IsNullOrWhiteSpace(item.Name) || string.IsNullOrWhiteSpace(item.WorkflowId) || item.Revision < 1 || item.Variables is null || item.Variables.Count == 0) throw new ArgumentException("The finance scenario snapshot contains an incomplete item.", nameof(json));
            var variables = item.Variables.ToDictionary(variable => variable.Role, variable => new FinanceVariableBinding(variable.Role, ParseValue(variable.Kind, variable.Value), variable.Unit));
            var cashFlows = item.CashFlows?.Select(flow => new FinanceCashFlow(flow.Period, ParseValue(flow.Kind, flow.Value), flow.Date)).ToArray();
            return new FinanceScenario(item.ScenarioId, item.Name, new FinanceCalculationRequest(item.WorkflowId, variables, item.Conventions) { CashFlows = cashFlows }.Validate(), null, item.Revision, true).Validate();
        }).ToArray();
    }

    private static NumericValue ParseValue(NumericKind kind, string value)
    {
        if (string.IsNullOrWhiteSpace(value)) throw new ArgumentException("A persisted finance value is empty.");
        return kind switch
        {
            NumericKind.Integer => NumericValue.Integer(BigInteger.Parse(value, CultureInfo.InvariantCulture)),
            NumericKind.Rational => ParseRational(value),
            NumericKind.Approximate => NumericValue.Approximate(double.Parse(value, NumberStyles.Float, CultureInfo.InvariantCulture)),
            _ => throw new ArgumentException("Complex finance values are not supported in scenario persistence.")
        };
    }

    private static NumericValue ParseRational(string value)
    {
        var parts = value.Split('/', StringSplitOptions.TrimEntries); if (parts.Length != 2) throw new ArgumentException("A persisted rational finance value is malformed."); return NumericValue.Rational(new Rational(BigInteger.Parse(parts[0], CultureInfo.InvariantCulture), BigInteger.Parse(parts[1], CultureInfo.InvariantCulture)));
    }
}

public sealed record FinanceAuditSnapshot(string SchemaVersion, IReadOnlyList<FinanceScenarioAuditRecord> Records);

public sealed record FinanceExportResult(string FormatId, string Content, string Provenance)
{
    public FinanceExportResult Validate()
    {
        if (string.IsNullOrWhiteSpace(FormatId) || string.IsNullOrWhiteSpace(Content) || string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("Finance export is incomplete.");
        return this;
    }
}

public sealed record FinanceLoanMetrics(NumericValue TotalPaid, NumericValue TotalInterest, NumericValue TotalPrincipal, FinanceConventionSnapshot Conventions)
{
    public FinanceLoanMetrics Validate()
    {
        foreach (var value in new[] { TotalPaid, TotalInterest, TotalPrincipal }) ArgumentNullException.ThrowIfNull(value);
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        var paid = TotalPaid.ToDouble(); var interest = TotalInterest.ToDouble(); var principal = TotalPrincipal.ToDouble();
        if (new[] { TotalPaid, TotalInterest, TotalPrincipal }.Any(value => value.Kind == NumericKind.Complex) || new[] { paid, interest, principal }.Any(value => !double.IsFinite(value)) || paid < 0 || principal < 0 || Math.Abs(paid - interest - principal) > 1e-7) throw new ArgumentException("Loan metrics must be finite, non-negative where applicable, and reconcile.");
        return this;
    }
}

public sealed record FinanceBondScheduleRow(int Period, NumericValue Coupon, NumericValue Principal, NumericValue TotalCashFlow)
{
    public FinanceBondScheduleRow Validate()
    {
        if (Period < 1) throw new ArgumentOutOfRangeException(nameof(Period));
        foreach (var value in new[] { Coupon, Principal, TotalCashFlow }) ArgumentNullException.ThrowIfNull(value);
        if (new[] { Coupon, Principal, TotalCashFlow }.Any(value => value.Kind == NumericKind.Complex || !double.IsFinite(value.ToDouble()) || value.ToDouble() < 0) || Math.Abs(TotalCashFlow.ToDouble() - Coupon.ToDouble() - Principal.ToDouble()) > 1e-7) throw new ArgumentException("Bond schedule values must be finite, non-negative, and reconcile.");
        return this;
    }
}

public sealed record FinanceGrowthScheduleRow(int Period, NumericValue OpeningValue, NumericValue GrowthAmount, NumericValue ClosingValue)
{
    public FinanceGrowthScheduleRow Validate()
    {
        if (Period < 1) throw new ArgumentOutOfRangeException(nameof(Period));
        foreach (var value in new[] { OpeningValue, GrowthAmount, ClosingValue }) ArgumentNullException.ThrowIfNull(value);
        if (new[] { OpeningValue, GrowthAmount, ClosingValue }.Any(value => value.Kind == NumericKind.Complex || !double.IsFinite(value.ToDouble())) || OpeningValue.ToDouble() < 0 || ClosingValue.ToDouble() < 0 || Math.Abs(OpeningValue.ToDouble() + GrowthAmount.ToDouble() - ClosingValue.ToDouble()) > 1e-7) throw new ArgumentException("Growth schedule values must be finite and reconcile.");
        return this;
    }
}

public sealed record FinanceGrowthScheduleResult(string ScheduleId, FinanceGrowthModel Model, IReadOnlyList<FinanceGrowthScheduleRow> Rows, FinanceConventionSnapshot Conventions, bool IsComplete, IReadOnlyList<string> Warnings)
{
    public FinanceGrowthScheduleResult Validate()
    {
        if (string.IsNullOrWhiteSpace(ScheduleId) || !Enum.IsDefined(Model) || Rows is null || Rows.Count == 0 || Warnings is null || !IsComplete || Rows.Any(row => row is null) || Rows.Select(row => row.Period).Distinct().Count() != Rows.Count) throw new ArgumentException("Growth schedule identity or rows are invalid.");
        foreach (var row in Rows) { ArgumentNullException.ThrowIfNull(row); row.Validate(); }
        if (Rows.Select((row, index) => row.Period == index + 1).Any(isSequential => !isSequential)) throw new ArgumentException("Growth schedule periods must be contiguous and one-based.");
        for (var index = 1; index < Rows.Count; index++) if (Math.Abs(Rows[index - 1].ClosingValue.ToDouble() - Rows[index].OpeningValue.ToDouble()) > 1e-7) throw new ArgumentException("Growth schedule rows do not carry the closing value into the next opening value.");
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        return this;
    }
}

public sealed record FinanceMortgageSummary(NumericValue PurchasePrice, NumericValue DownPayment, NumericValue FinancedPrincipal, NumericValue ContractualPayment, NumericValue NonFinancingRecurringCosts, NumericValue TotalPeriodicHousingCost, FinanceConventionSnapshot Conventions)
{
    public FinanceMortgageSummary Validate()
    {
        foreach (var value in new[] { PurchasePrice, DownPayment, FinancedPrincipal, ContractualPayment, NonFinancingRecurringCosts, TotalPeriodicHousingCost }) ArgumentNullException.ThrowIfNull(value);
        ArgumentNullException.ThrowIfNull(Conventions);
        Conventions.Validate();
        var purchasePrice = PurchasePrice.ToDouble();
        var downPayment = DownPayment.ToDouble();
        var financedPrincipal = FinancedPrincipal.ToDouble();
        var contractualPayment = ContractualPayment.ToDouble();
        var recurringCosts = NonFinancingRecurringCosts.ToDouble();
        var totalHousingCost = TotalPeriodicHousingCost.ToDouble();
        if (!new[] { purchasePrice, downPayment, financedPrincipal, contractualPayment, recurringCosts, totalHousingCost }.All(double.IsFinite) || purchasePrice <= 0 || downPayment < 0 || downPayment >= purchasePrice || financedPrincipal < 0 || contractualPayment < 0 || recurringCosts < 0 || Math.Abs(financedPrincipal - (purchasePrice - downPayment)) > 1e-8 || Math.Abs(totalHousingCost - (contractualPayment + recurringCosts)) > 1e-8) throw new ArgumentException("Mortgage summary values violate principal or housing-cost identities.");
        return this;
    }
}
