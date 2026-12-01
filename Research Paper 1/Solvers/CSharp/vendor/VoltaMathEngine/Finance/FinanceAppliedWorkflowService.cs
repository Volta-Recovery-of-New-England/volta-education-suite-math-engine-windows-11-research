using System.Collections.ObjectModel;
using System.Globalization;
using System.Text;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Finance;

public sealed class FinanceAppliedWorkflowService
{
    public CommandResult<FinanceDepreciationScheduleResult> GenerateStraightLineDepreciation(NumericValue cost, NumericValue salvage, int life)
    {
        try
        {
            var c = Real(cost); var s = Real(salvage); if (life < 1 || life > FinanceWorkflowService.MaximumFinancePeriods || c < 0 || s < 0 || s > c) throw new ArgumentException("Straight-line depreciation inputs are invalid.");
            var amount = (c - s) / life; var rows = Enumerable.Range(1, life).Select(period => new FinanceDepreciationRow(period, NumericValue.Approximate(c - amount * (period - 1)), NumericValue.Approximate(amount), NumericValue.Approximate(c - amount * period))).ToArray();
            return CommandResult<FinanceDepreciationScheduleResult>.Success(new FinanceDepreciationScheduleResult("finance.depreciation.straight-line", new ReadOnlyCollection<FinanceDepreciationRow>(rows), NumericValue.Approximate(c - s), true).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDepreciationScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.depreciation.invalid", exception.Message); }
    }

    public CommandResult<FinanceDepreciationScheduleResult> GenerateDecliningBalanceDepreciation(NumericValue cost, NumericValue salvage, int life, double rate, bool doubleDeclining = false)
    {
        try
        {
            var c = Real(cost); var s = Real(salvage); if (life < 1 || life > FinanceWorkflowService.MaximumFinancePeriods || c < 0 || s < 0 || s > c || !double.IsFinite(rate) || rate <= 0 || rate > 1) throw new ArgumentException("Declining-balance depreciation inputs are invalid.");
            var effectiveRate = doubleDeclining ? Math.Min(1, 2d / life) : rate; var balance = c; var rows = new List<FinanceDepreciationRow>(life);
            for (var period = 1; period <= life; period++) { var opening = balance; var amount = period == life ? Math.Max(0, opening - s) : Math.Min(Math.Max(0, opening - s), opening * effectiveRate); balance = Math.Max(s, opening - amount); rows.Add(new(period, NumericValue.Approximate(opening), NumericValue.Approximate(amount), NumericValue.Approximate(balance))); }
            return CommandResult<FinanceDepreciationScheduleResult>.Success(new FinanceDepreciationScheduleResult("finance.depreciation.declining-balance", new ReadOnlyCollection<FinanceDepreciationRow>(rows), NumericValue.Approximate(c - s), balance == s || Math.Abs(balance - s) < 1e-9).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDepreciationScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.depreciation.invalid", exception.Message); }
    }

    public CommandResult<FinanceDepreciationWorksheetResult> GenerateStraightLineDepreciationWorksheet(NumericValue cost, NumericValue salvage, int life, int firstYearMonth, int selectedPeriod)
    {
        try
        {
            var c = Real(cost); var s = Real(salvage); if (life < 1 || life > FinanceWorkflowService.MaximumFinancePeriods || c < 0 || s < 0 || s > c || firstYearMonth is < 1 or > 12) throw new ArgumentException("Straight-line worksheet inputs are invalid.");
            var firstMonths = 13 - firstYearMonth; var annual = (c - s) / life; var periods = firstMonths == 12 ? life : life + 1; if (selectedPeriod < 1 || selectedPeriod > periods) throw new ArgumentException("The selected depreciation period is outside the worksheet.");
            var balance = c; var rows = new List<FinanceDepreciationRow>(periods);
            for (var period = 1; period <= periods; period++)
            {
                var amount = period == 1 && firstMonths < 12 ? annual * firstMonths / 12 : period == periods && firstMonths < 12 ? annual * (12 - firstMonths) / 12 : annual; amount = Math.Min(amount, balance - s); var closing = Math.Max(s, balance - amount); rows.Add(new FinanceDepreciationRow(period, NumericValue.Approximate(balance), NumericValue.Approximate(amount), NumericValue.Approximate(closing)).Validate()); balance = closing;
            }
            var selected = rows[selectedPeriod - 1]; var schedule = new FinanceDepreciationScheduleResult("finance.depreciation.straight-line.worksheet", new ReadOnlyCollection<FinanceDepreciationRow>(rows), NumericValue.Approximate(c - s), Math.Abs(balance - s) < 1e-9).Validate();
            return CommandResult<FinanceDepreciationWorksheetResult>.Success(new FinanceDepreciationWorksheetResult("finance.depreciation.straight-line.worksheet", schedule, firstYearMonth, selectedPeriod, selected, selected.ClosingBookValue, NumericValue.Approximate(Math.Max(0, selected.ClosingBookValue.ToDouble() - s))).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDepreciationWorksheetResult>.Failure(CommandResultStatus.ValidationFailed, "finance.depreciation.invalid", exception.Message); }
    }

    public CommandResult<FinanceDepreciationScheduleResult> GenerateDecliningBalanceToStraightLineDepreciation(NumericValue cost, NumericValue salvage, int life, double factor = 2)
    {
        try
        {
            var c = Real(cost); var s = Real(salvage); if (life < 1 || life > FinanceWorkflowService.MaximumFinancePeriods || c < 0 || s < 0 || s > c || !double.IsFinite(factor) || factor <= 0) throw new ArgumentException("Declining-balance crossover inputs are invalid.");
            var depreciableBase = c - s; var balance = c; var rows = new List<FinanceDepreciationRow>(life);
            for (var period = 1; period <= life; period++)
            {
                var remainingLife = life - period + 1; var declining = balance * factor / life; var straightLine = Math.Max(0, (balance - s) / remainingLife); var depreciation = Math.Min(balance - s, Math.Max(declining, straightLine)); var closing = Math.Max(s, balance - depreciation);
                rows.Add(new FinanceDepreciationRow(period, NumericValue.Approximate(balance), NumericValue.Approximate(depreciation), NumericValue.Approximate(closing)).Validate()); balance = closing;
            }
            return CommandResult<FinanceDepreciationScheduleResult>.Success(new FinanceDepreciationScheduleResult("finance.depreciation.declining-balance-to-straight-line", new ReadOnlyCollection<FinanceDepreciationRow>(rows), NumericValue.Approximate(depreciableBase), Math.Abs(balance - s) < 1e-9).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDepreciationScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.depreciation.invalid", exception.Message); }
    }

    public CommandResult<FinanceDepreciationScheduleResult> GenerateSumOfYearsDigitsDepreciation(NumericValue cost, NumericValue salvage, int life)
    {
        try
        {
            var c = Real(cost); var s = Real(salvage); if (life < 1 || life > FinanceWorkflowService.MaximumFinancePeriods || c < 0 || s < 0 || s > c) throw new ArgumentException("Sum-of-years-digits inputs are invalid."); var denominator = life * (life + 1d) / 2d; var rows = new List<FinanceDepreciationRow>(life); var balance = c;
            for (var period = 1; period <= life; period++) { var amount = (c - s) * (life - period + 1) / denominator; var opening = balance; balance -= amount; rows.Add(new(period, NumericValue.Approximate(opening), NumericValue.Approximate(amount), NumericValue.Approximate(Math.Max(s, balance)))); }
            return CommandResult<FinanceDepreciationScheduleResult>.Success(new FinanceDepreciationScheduleResult("finance.depreciation.sum-of-years-digits", new ReadOnlyCollection<FinanceDepreciationRow>(rows), NumericValue.Approximate(c - s), true).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDepreciationScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.depreciation.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateBreakEvenQuantity(NumericValue fixedCost, NumericValue variableCostPerUnit, NumericValue pricePerUnit)
    {
        try
        {
            var fixedCostValue = Real(fixedCost); var variable = Real(variableCostPerUnit); var price = Real(pricePerUnit); var margin = price - variable; if (fixedCostValue < 0 || margin <= 0) throw new ArgumentException("Break-even quantity requires a non-negative fixed cost and positive contribution margin."); var result = NumericValue.Approximate(fixedCostValue / margin); var inputs = new Dictionary<FinanceVariableRole, FinanceVariableBinding> { [FinanceVariableRole.Principal] = new(FinanceVariableRole.Principal, fixedCost, "currency"), [FinanceVariableRole.Payment] = new(FinanceVariableRole.Payment, variableCostPerUnit, "currency-per-unit"), [FinanceVariableRole.FutureValue] = new(FinanceVariableRole.FutureValue, pricePerUnit, "currency-per-unit") }; var formula = new FinanceFormulaReference("finance.break-even.quantity", "q = fixed-cost/(price - variable-cost)", [FinanceVariableRole.Principal, FinanceVariableRole.Payment, FinanceVariableRole.FutureValue]); return CommandResult<FinanceCalculationResult>.Success(new FinanceCalculationResult("finance.break-even.quantity", formula, result, new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs), new(), result.Exactness, []).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.break-even.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateBondPrice(NumericValue faceValue, NumericValue couponRate, NumericValue yieldRate, int periods, int paymentsPerYear)
    {
        try
        {
            var face = Real(faceValue); var coupon = Real(couponRate); var yield = Real(yieldRate);
            if (face <= 0 || coupon < 0 || yield <= -1 || periods < 1 || periods > FinanceWorkflowService.MaximumFinancePeriods || paymentsPerYear < 1) throw new ArgumentException("Bond pricing inputs are invalid.");
            var periodicCoupon = face * coupon / paymentsPerYear; var periodicYield = yield / paymentsPerYear;
            var price = Math.Abs(periodicYield) < 1e-12 ? periodicCoupon * periods + face : periodicCoupon * (1 - Math.Pow(1 + periodicYield, -periods)) / periodicYield + face / Math.Pow(1 + periodicYield, periods);
            var formula = new FinanceFormulaReference("finance.bond.price", "Price = Σ coupon/(1+y)^t + face/(1+y)^N", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods]);
            var inputs = new Dictionary<FinanceVariableRole, FinanceVariableBinding> { [FinanceVariableRole.Principal] = new(FinanceVariableRole.Principal, faceValue, "currency"), [FinanceVariableRole.CouponRate] = new(FinanceVariableRole.CouponRate, couponRate, "annual-coupon-rate"), [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, yieldRate, "annual-yield"), [FinanceVariableRole.Periods] = new(FinanceVariableRole.Periods, NumericValue.Integer(periods), "periods") };
            return CommandResult<FinanceCalculationResult>.Success(new FinanceCalculationResult("finance.bond.price", formula, NumericValue.Approximate(price), new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs), new(RateConvention: FinanceRateConvention.NominalAnnual, CompoundingPeriodsPerYear: paymentsPerYear), Exactness.Approximate, []).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.bond.invalid", exception.Message); }
    }

    public CommandResult<FinanceBondSettlementResult> CalculateBondSettlementPrices(NumericValue faceValue, NumericValue couponRate, NumericValue yieldRate, int periods, int paymentsPerYear, DateOnly settlementDate, DateOnly previousCouponDate, DateOnly nextCouponDate, DateOnly redemptionDate, FinanceDayCountConvention dayCount)
    {
        try
        {
            var face = Real(faceValue); var coupon = Real(couponRate); var yield = Real(yieldRate); if (face <= 0 || coupon < 0 || yield <= -1 || periods < 1 || periods > FinanceWorkflowService.MaximumFinancePeriods || paymentsPerYear < 1) throw new ArgumentException("Bond settlement inputs are invalid.");
            if (settlementDate < previousCouponDate || nextCouponDate <= previousCouponDate || settlementDate > nextCouponDate || redemptionDate < nextCouponDate) throw new ArgumentException("Bond settlement dates must be ordered around the settlement date.");
            var dayCountService = new FinanceWorkflowService(); var elapsed = dayCountService.CalculateDayCount(previousCouponDate, settlementDate, dayCount); var interval = dayCountService.CalculateDayCount(previousCouponDate, nextCouponDate, dayCount); if (!elapsed.IsSuccess || !interval.IsSuccess || interval.Value!.Days <= 0) throw new ArgumentException("Bond settlement dates do not produce a positive coupon interval.");
            var fraction = elapsed.Value!.YearFraction.ToDouble() / interval.Value.YearFraction.ToDouble(); if (!double.IsFinite(fraction) || fraction < 0 || fraction > 1) throw new ArgumentException("Bond settlement fraction is outside the coupon interval.");
            var periodicCoupon = face * coupon / paymentsPerYear; var periodicYield = yield / paymentsPerYear; var dirtyPrice = Enumerable.Range(0, periods).Sum(index => (index == periods - 1 ? periodicCoupon + face : periodicCoupon) / Math.Pow(1 + periodicYield, index + 1 - fraction)); var accruedInterest = periodicCoupon * fraction; var cleanPrice = dirtyPrice - accruedInterest;
            return CommandResult<FinanceBondSettlementResult>.Success(new FinanceBondSettlementResult("finance.bond.settlement", settlementDate, previousCouponDate, nextCouponDate, redemptionDate, NumericValue.Approximate(periodicCoupon), NumericValue.Approximate(accruedInterest), NumericValue.Approximate(cleanPrice), NumericValue.Approximate(dirtyPrice), NumericValue.Approximate(fraction), dayCount, $"finance-bond-settlement:{dayCount}").Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceBondSettlementResult>.Failure(CommandResultStatus.ValidationFailed, "finance.bond.invalid", exception.Message); }
    }

    public IReadOnlyList<FinanceSensitivityRow> CreateNpvSensitivity(IReadOnlyList<FinanceCashFlow> cashFlows, IEnumerable<double> rates, FinanceConventionSnapshot conventions)
    {
        ArgumentNullException.ThrowIfNull(rates);
        var result = new FinanceWorkflowService();
        var rows = new List<FinanceSensitivityRow>();
        foreach (var rate in rates)
        {
            if (rows.Count >= FinanceWorkflowService.MaximumSensitivityRates) throw new ArgumentException($"Sensitivity rate sets must contain no more than {FinanceWorkflowService.MaximumSensitivityRates} values.");
            if (!double.IsFinite(rate)) throw new ArgumentException("Sensitivity rates must be finite.");
            var npv = result.CalculateNetPresentValue(cashFlows, NumericValue.Approximate(rate), conventions);
            if (!npv.IsSuccess) throw new ArgumentException(npv.Issues[0].Message);
            rows.Add(new FinanceSensitivityRow(NumericValue.Approximate(rate), npv.Value!.Value).Validate());
        }
        return rows;
    }

    public IReadOnlyList<FinanceTimelineEntry> CreateTimeline(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue? payment = null, NumericValue? futureValue = null, FinanceConventionSnapshot? conventions = null)
    {
        if (cashFlows is null || cashFlows.Count == 0) throw new ArgumentException("A timeline requires cash flows."); if (conventions is not null) conventions.Validate(); ValidateCashFlows(cashFlows); var entries = cashFlows.Select(flow => new FinanceTimelineEntry(flow.Period, flow.Value, flow.Period == 0 ? "period-zero-cash-flow" : "cash-flow")).ToList(); if (payment is not null) { Real(payment); var max = cashFlows.Max(flow => flow.Period); var firstPaymentPeriod = conventions?.PaymentTiming == FinancePaymentTiming.BeginningOfPeriod ? 0 : 1; var paymentCount = conventions?.PaymentTiming == FinancePaymentTiming.BeginningOfPeriod ? max : Math.Max(0, max - firstPaymentPeriod + 1); entries.AddRange(Enumerable.Range(firstPaymentPeriod, paymentCount).Select(period => new FinanceTimelineEntry(period, payment, "recurring-payment"))); } if (futureValue is not null) { Real(futureValue); entries.Add(new FinanceTimelineEntry(cashFlows.Max(flow => flow.Period), futureValue, "terminal-value")); } return entries.OrderBy(entry => entry.Period).ToArray();
    }

    public CommandResult<FinanceCalculationResult> CalculatePaybackPeriod(IReadOnlyList<FinanceCashFlow> cashFlows)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count < 2) throw new ArgumentException("Payback requires an initial outflow and subsequent cash flows."); ValidateCashFlows(cashFlows); if (cashFlows[0].Period != 0 || Real(cashFlows[0].Value) >= 0) throw new ArgumentException("Payback requires a negative period-zero investment.");
            if (cashFlows.Zip(cashFlows.Skip(1)).Any(pair => pair.Second.Period <= pair.First.Period)) throw new ArgumentException("Payback cash flows must have strictly increasing periods.");
            var cumulative = 0d;
            for (var index = 0; index < cashFlows.Count; index++) { var amount = Real(cashFlows[index].Value); var next = cumulative + amount; if (index > 0 && next >= 0) { var fraction = Math.Abs(cumulative) < 1e-12 ? 0 : Math.Abs(cumulative) / Math.Max(Math.Abs(amount), 1e-12); var elapsedPeriods = cashFlows[index].Period - cashFlows[index - 1].Period; return CashFlowResult("finance.cash-flow.payback", "payback period", NumericValue.Approximate(cashFlows[index - 1].Period + fraction * elapsedPeriods), TypedInputs((FinanceVariableRole.PresentValue, NumericValue.Approximate(Math.Abs(Real(cashFlows[0].Value))), "currency")), ["fractional-period-interpolation"], cashFlows: cashFlows); } cumulative = next; }
            throw new ArgumentException("The investment does not pay back within the supplied horizon.");
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateDiscountedPaybackPeriod(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue rate)
    {
        try { if (cashFlows is null || cashFlows.Count < 2) throw new ArgumentException("Discounted payback requires cash flows."); ValidateCashFlows(cashFlows); if (cashFlows.Zip(cashFlows.Skip(1)).Any(pair => pair.Second.Period <= pair.First.Period)) throw new ArgumentException("Discounted payback cash flows must have strictly increasing periods."); var discount = Real(rate); if (1 + discount <= 0 || cashFlows[0].Period != 0 || Real(cashFlows[0].Value) >= 0) throw new ArgumentException("Discounted payback requires a valid discount base and period-zero investment."); var cumulative = 0d; for (var index = 0; index < cashFlows.Count; index++) { var discounted = Real(cashFlows[index].Value) / Math.Pow(1 + discount, cashFlows[index].Period); var next = cumulative + discounted; if (index > 0 && next >= 0) { var fraction = Math.Abs(cumulative) < 1e-12 ? 0 : Math.Abs(cumulative) / Math.Max(Math.Abs(discounted), 1e-12); var elapsedPeriods = cashFlows[index].Period - cashFlows[index - 1].Period; return CashFlowResult("finance.cash-flow.discounted-payback", "first t where ΣCF_t/(1+r)^t >= 0", NumericValue.Approximate(cashFlows[index - 1].Period + fraction * elapsedPeriods), TypedInputs((FinanceVariableRole.Rate, rate, "per-period"), (FinanceVariableRole.Time, NumericValue.Integer(cashFlows[^1].Period), "periods")), ["discounted-fractional-period-interpolation"], cashFlows: cashFlows); } cumulative = next; } throw new ArgumentException("The investment does not pay back within the supplied discounted horizon."); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateModifiedInternalRateOfReturn(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue financeRate, NumericValue reinvestmentRate)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count < 2) throw new ArgumentException("MIRR requires at least two cash flows."); ValidateCashFlows(cashFlows); var finance = Real(financeRate); var reinvestment = Real(reinvestmentRate); if (1 + finance <= 0 || 1 + reinvestment <= 0 || !cashFlows.Any(flow => Real(flow.Value) < 0) || !cashFlows.Any(flow => Real(flow.Value) > 0)) throw new ArgumentException("MIRR requires valid rates and both inflows and outflows."); var horizon = cashFlows.Max(flow => flow.Period); var presentOutflows = cashFlows.Where(flow => Real(flow.Value) < 0).Sum(flow => Real(flow.Value) / Math.Pow(1 + finance, flow.Period)); var futureInflows = cashFlows.Where(flow => Real(flow.Value) > 0).Sum(flow => Real(flow.Value) * Math.Pow(1 + reinvestment, horizon - flow.Period)); var value = Math.Pow(futureInflows / -presentOutflows, 1d / horizon) - 1; if (!double.IsFinite(value)) throw new ArgumentException("The MIRR result is outside the supported finite domain."); return CashFlowResult("finance.cash-flow.mirr", "MIRR=(FV positive cash flows/-PV negative cash flows)^(1/N)-1", NumericValue.Approximate(value), TypedInputs((FinanceVariableRole.Rate, financeRate, "per-period"), (FinanceVariableRole.GrowthRate, reinvestmentRate, "per-period"), (FinanceVariableRole.Time, NumericValue.Integer(horizon), "periods")), [], cashFlows: cashFlows);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateContributionMargin(NumericValue pricePerUnit, NumericValue variableCostPerUnit)
    {
        try { var price = Real(pricePerUnit); var variable = Real(variableCostPerUnit); if (price <= 0 || variable < 0 || variable > price) throw new ArgumentException("Contribution margin inputs are invalid."); return CashFlowResult("finance.break-even.contribution-margin", "CM=price-variable-cost", NumericValue.Approximate(price - variable), TypedInputs((FinanceVariableRole.FutureValue, pricePerUnit, "currency-per-unit"), (FinanceVariableRole.Payment, variableCostPerUnit, "currency-per-unit")), []); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.break-even.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateMortgagePrincipal(NumericValue purchasePrice, NumericValue downPayment)
    {
        try { var price = Real(purchasePrice); var down = Real(downPayment); if (price <= 0 || down < 0 || down >= price) throw new ArgumentException("Mortgage price and down-payment inputs are invalid."); var inputs = new Dictionary<FinanceVariableRole, FinanceVariableBinding> { [FinanceVariableRole.FutureValue] = new(FinanceVariableRole.FutureValue, purchasePrice, "purchase-price"), [FinanceVariableRole.DownPayment] = new(FinanceVariableRole.DownPayment, downPayment, "currency") }; var formula = new FinanceFormulaReference("finance.mortgage.principal", "P=purchase-price-down-payment", [FinanceVariableRole.FutureValue, FinanceVariableRole.DownPayment]); var result = new FinanceCalculationResult("finance.mortgage.principal", formula, NumericValue.Approximate(price - down), new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs), new(), Exactness.Approximate, ["non-financing-costs-excluded"]); return CommandResult<FinanceCalculationResult>.Success(result.Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.mortgage.invalid", exception.Message); }
    }

    public CommandResult<FinanceMortgageSummary> CalculateMortgageSummary(NumericValue purchasePrice, NumericValue downPayment, NumericValue periodicRate, NumericValue periods, NumericValue nonFinancingRecurringCosts, FinanceConventionSnapshot conventions)
    {
        try
        {
            ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); if (conventions.RateConvention != FinanceRateConvention.Periodic || conventions.PaymentTiming != FinancePaymentTiming.EndOfPeriod) throw new ArgumentException("Mortgage summary supports periodic rates and end-of-period payments only.");
            var price = Real(purchasePrice); var down = Real(downPayment); var rate = Real(periodicRate); var count = Real(periods); var recurring = Real(nonFinancingRecurringCosts);
            if (price <= 0 || down < 0 || down >= price || count < 1 || count > FinanceWorkflowService.MaximumFinancePeriods || count != Math.Truncate(count) || recurring < 0 || 1 + rate <= 0) throw new ArgumentException("Mortgage summary inputs are invalid.");
            var principal = price - down; var payment = Math.Abs(rate) < 1e-12 ? principal / count : principal * rate / (1 - Math.Pow(1 + rate, -count));
            if (!double.IsFinite(payment)) throw new ArgumentException("Mortgage payment is outside the supported finite domain.");
            return CommandResult<FinanceMortgageSummary>.Success(new FinanceMortgageSummary(NumericValue.Approximate(price), NumericValue.Approximate(down), NumericValue.Approximate(principal), NumericValue.Approximate(payment), NumericValue.Approximate(recurring), NumericValue.Approximate(payment + recurring), conventions).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceMortgageSummary>.Failure(CommandResultStatus.ValidationFailed, "finance.mortgage.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateContributionMarginRatio(NumericValue pricePerUnit, NumericValue variableCostPerUnit)
    {
        try { var price = Real(pricePerUnit); var variable = Real(variableCostPerUnit); if (price <= 0 || variable < 0 || variable > price) throw new ArgumentException("Contribution margin ratio inputs are invalid."); return CashFlowResult("finance.break-even.contribution-margin-ratio", "CMR=(price-variable-cost)/price", NumericValue.Approximate((price - variable) / price), TypedInputs((FinanceVariableRole.FutureValue, pricePerUnit, "currency-per-unit"), (FinanceVariableRole.Payment, variableCostPerUnit, "currency-per-unit")), []); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.break-even.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateMarkup(NumericValue cost, NumericValue sellingPrice)
    {
        try { var c = Real(cost); var sell = Real(sellingPrice); if (c == 0) throw new ArgumentException("Markup requires a non-zero cost basis."); return CashFlowResult("finance.business.markup", "markup=(sell-cost)/cost", NumericValue.Approximate((sell - c) / c), TypedInputs((FinanceVariableRole.Principal, cost, "currency"), (FinanceVariableRole.FutureValue, sellingPrice, "currency")), ["percentage-base:cost"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateMarkdown(NumericValue originalPrice, NumericValue sellingPrice)
    {
        try { var original = Real(originalPrice); var sell = Real(sellingPrice); if (original == 0) throw new ArgumentException("Markdown requires a non-zero original-price basis."); return CashFlowResult("finance.business.markdown", "markdown=(original-sell)/original", NumericValue.Approximate((original - sell) / original), TypedInputs((FinanceVariableRole.Principal, originalPrice, "currency"), (FinanceVariableRole.FutureValue, sellingPrice, "currency")), ["percentage-base:original-price"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculatePercentChange(NumericValue originalValue, NumericValue newValue)
    {
        try { var original = Real(originalValue); var current = Real(newValue); if (original == 0) throw new ArgumentException("Percent change requires a non-zero original-value basis."); return CashFlowResult("finance.business.percent-change", "percent-change=(new-original)/original", NumericValue.Approximate((current - original) / original), TypedInputs((FinanceVariableRole.Principal, originalValue, "value"), (FinanceVariableRole.FutureValue, newValue, "value")), ["percentage-base:original-value"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateBreakEvenSalesValue(NumericValue fixedCost, NumericValue contributionMarginRatio)
    {
        try { var fixedValue = Real(fixedCost); var ratio = Real(contributionMarginRatio); if (fixedValue < 0 || ratio <= 0) throw new ArgumentException("Break-even sales value requires non-negative fixed cost and positive contribution-margin ratio."); return CashFlowResult("finance.break-even.sales-value", "sales=fixed-cost/contribution-margin-ratio", NumericValue.Approximate(fixedValue / ratio), TypedInputs((FinanceVariableRole.Principal, fixedCost, "currency"), (FinanceVariableRole.FutureValue, contributionMarginRatio, "ratio")), ["percentage-base:sales"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.break-even.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateSellingPriceFromMarkup(NumericValue cost, NumericValue markup)
    {
        try { var c = Real(cost); var m = Real(markup); if (c <= 0 || 1 + m <= 0) throw new ArgumentException("Selling-price inverse requires a positive cost and valid markup base."); return CashFlowResult("finance.business.inverse-selling-price", "sell=cost(1+markup)", NumericValue.Approximate(c * (1 + m)), TypedInputs((FinanceVariableRole.Principal, cost, "currency"), (FinanceVariableRole.Rate, markup, "ratio")), ["inverse:markup"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateCostFromMarkup(NumericValue sellingPrice, NumericValue markup)
    {
        try { var sell = Real(sellingPrice); var m = Real(markup); if (sell < 0 || 1 + m <= 0) throw new ArgumentException("Cost inverse requires a non-negative selling price and valid markup base."); return CashFlowResult("finance.business.inverse-cost", "cost=sell/(1+markup)", NumericValue.Approximate(sell / (1 + m)), TypedInputs((FinanceVariableRole.FutureValue, sellingPrice, "currency"), (FinanceVariableRole.Rate, markup, "ratio")), ["inverse:markup"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateOriginalPriceFromMarkdown(NumericValue sellingPrice, NumericValue markdown)
    {
        try { var sell = Real(sellingPrice); var m = Real(markdown); if (sell < 0 || m < 0 || m >= 1) throw new ArgumentException("Original-price inverse requires a non-negative selling price and markdown below one."); return CashFlowResult("finance.business.inverse-original-price", "original=sell/(1-markdown)", NumericValue.Approximate(sell / (1 - m)), TypedInputs((FinanceVariableRole.FutureValue, sellingPrice, "currency"), (FinanceVariableRole.Rate, markdown, "ratio")), ["inverse:markdown"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateVariableCostFromMargin(NumericValue sellingPrice, NumericValue contributionMargin)
    {
        try { var sell = Real(sellingPrice); var margin = Real(contributionMargin); if (sell < 0 || margin < 0 || margin > sell) throw new ArgumentException("Variable-cost inverse requires a non-negative price and margin not exceeding price."); return CashFlowResult("finance.business.inverse-variable-cost", "variable-cost=price-margin", NumericValue.Approximate(sell - margin), TypedInputs((FinanceVariableRole.FutureValue, sellingPrice, "currency-per-unit"), (FinanceVariableRole.Payment, contributionMargin, "currency-per-unit")), ["inverse:contribution-margin"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateFixedCostFromBreakEvenQuantity(NumericValue breakEvenQuantity, NumericValue contributionMargin)
    {
        try { var quantity = Real(breakEvenQuantity); var margin = Real(contributionMargin); if (quantity < 0 || margin <= 0) throw new ArgumentException("Fixed-cost inverse requires a non-negative quantity and positive contribution margin."); return CashFlowResult("finance.business.inverse-fixed-cost", "fixed-cost=quantity*contribution-margin", NumericValue.Approximate(quantity * margin), TypedInputs((FinanceVariableRole.Quantity, breakEvenQuantity, "units"), (FinanceVariableRole.FutureValue, contributionMargin, "currency-per-unit")), ["inverse:break-even-quantity"]); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.business.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateProfitabilityIndex(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue rate)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count == 0) throw new ArgumentException("Profitability index requires cash flows."); ValidateCashFlows(cashFlows); var discount = Real(rate); if (1 + discount <= 0) throw new ArgumentException("The profitability-index discount base must be positive."); var investment = -cashFlows.Where(flow => flow.Period == 0 && Real(flow.Value) < 0).Sum(flow => Real(flow.Value)); if (investment <= 0) throw new ArgumentException("Profitability index requires a negative period-zero investment."); var inflows = cashFlows.Where(flow => flow.Period > 0 && Real(flow.Value) > 0).Sum(flow => Real(flow.Value) / Math.Pow(1 + discount, flow.Period)); return CashFlowResult("finance.cash-flow.profitability-index", "PI=PV(future inflows)/initial investment", NumericValue.Approximate(inflows / investment), TypedInputs((FinanceVariableRole.Rate, rate, "per-period"), (FinanceVariableRole.PresentValue, NumericValue.Approximate(investment), "currency")), [], cashFlows: cashFlows);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateBondDuration(NumericValue faceValue, NumericValue couponRate, NumericValue yieldRate, int periods, int paymentsPerYear)
    {
        try
        {
            var face = Real(faceValue); var coupon = Real(couponRate); var yield = Real(yieldRate); if (face <= 0 || coupon < 0 || yield <= -1 || periods < 1 || periods > FinanceWorkflowService.MaximumFinancePeriods || paymentsPerYear < 1) throw new ArgumentException("Bond duration inputs are invalid."); var y = yield / paymentsPerYear; var c = face * coupon / paymentsPerYear; var price = Enumerable.Range(1, periods).Sum(period => (period == periods ? c + face : c) / Math.Pow(1 + y, period)); var macaulayPeriods = Enumerable.Range(1, periods).Sum(period => period * (period == periods ? c + face : c) / Math.Pow(1 + y, period)) / price; var modifiedPeriods = macaulayPeriods / (1 + y); return CashFlowResult("finance.bond.duration", "D_mod=D_mac/(1+y)", NumericValue.Approximate(modifiedPeriods / paymentsPerYear), TypedInputs((FinanceVariableRole.Principal, faceValue, "currency"), (FinanceVariableRole.CouponRate, couponRate, "annual-coupon-rate"), (FinanceVariableRole.Rate, yieldRate, "annual-yield"), (FinanceVariableRole.Periods, NumericValue.Integer(periods), "periods")), ["macaulay-and-modified-duration;years"], new FinanceConventionSnapshot(RateConvention: FinanceRateConvention.NominalAnnual, CompoundingPeriodsPerYear: paymentsPerYear));
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.bond.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateBondConvexity(NumericValue faceValue, NumericValue couponRate, NumericValue yieldRate, int periods, int paymentsPerYear)
    {
        try
        {
            var face = Real(faceValue); var coupon = Real(couponRate); var yield = Real(yieldRate); if (face <= 0 || coupon < 0 || yield <= -1 || periods < 1 || periods > FinanceWorkflowService.MaximumFinancePeriods || paymentsPerYear < 1) throw new ArgumentException("Bond convexity inputs are invalid."); var y = yield / paymentsPerYear; var c = face * coupon / paymentsPerYear; var price = Enumerable.Range(1, periods).Sum(period => (period == periods ? c + face : c) / Math.Pow(1 + y, period)); var convexity = Enumerable.Range(1, periods).Sum(period => period * (period + 1d) * (period == periods ? c + face : c) / Math.Pow(1 + y, period + 2)) / price; return CashFlowResult("finance.bond.convexity", "C=Σt(t+1)CF_t/(1+y)^(t+2)/Price", NumericValue.Approximate(convexity / (paymentsPerYear * (double)paymentsPerYear)), TypedInputs((FinanceVariableRole.Principal, faceValue, "currency"), (FinanceVariableRole.CouponRate, couponRate, "annual-coupon-rate"), (FinanceVariableRole.Rate, yieldRate, "annual-yield"), (FinanceVariableRole.Periods, NumericValue.Integer(periods), "periods")), ["discrete-period-convexity;years-squared"], new FinanceConventionSnapshot(RateConvention: FinanceRateConvention.NominalAnnual, CompoundingPeriodsPerYear: paymentsPerYear));
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.bond.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportCashFlowsCsv(IReadOnlyList<FinanceCashFlow> cashFlows)
    {
        try { if (cashFlows is null || cashFlows.Count == 0) throw new ArgumentException("At least one cash flow is required for export."); ValidateCashFlows(cashFlows); var lines = new List<string> { "period,value,date" }; lines.AddRange(cashFlows.Select(flow => CsvRow(flow.Period, flow.Value, flow.Date?.ToString("O", CultureInfo.InvariantCulture) ?? string.Empty))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.cash-flow.csv", string.Join(Environment.NewLine, lines), "typed-finance-cash-flow-contract").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportScheduleCsv(FinanceScheduleResult schedule)
    {
        try { ArgumentNullException.ThrowIfNull(schedule); schedule.Validate(); var lines = new List<string> { "period,opening,payment,interest,principal,closing" }; lines.AddRange(schedule.Rows.Select(row => CsvRow(row.Period, row.OpeningBalance, row.Payment, row.Interest, row.Principal, row.ClosingBalance))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.schedule.csv", string.Join(Environment.NewLine, lines), $"typed-finance-schedule-contract:{schedule.ScheduleId}").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportBondScheduleCsv(IReadOnlyList<FinanceBondScheduleRow> rows)
    {
        try { if (rows is null || rows.Count == 0) throw new ArgumentException("At least one bond schedule row is required for export."); if (rows.Any(row => row is null)) throw new ArgumentException("Bond schedule exports cannot contain null rows."); foreach (var row in rows) row.Validate(); var lines = new List<string> { "period,coupon,principal,total-cash-flow" }; lines.AddRange(rows.Select(row => CsvRow(row.Period, row.Coupon, row.Principal, row.TotalCashFlow))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.bond.schedule.csv", string.Join(Environment.NewLine, lines), "typed-finance-bond-schedule-contract").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportDepreciationScheduleCsv(FinanceDepreciationScheduleResult schedule)
    {
        try { ArgumentNullException.ThrowIfNull(schedule); schedule.Validate(); var lines = new List<string> { "period,opening-book-value,depreciation,closing-book-value" }; lines.AddRange(schedule.Rows.Select(row => CsvRow(row.Period, row.OpeningBookValue, row.Depreciation, row.ClosingBookValue))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.depreciation.schedule.csv", string.Join(Environment.NewLine, lines), $"typed-finance-depreciation-schedule-contract:{schedule.ScheduleId}").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportGrowthScheduleCsv(FinanceGrowthScheduleResult schedule)
    {
        try { ArgumentNullException.ThrowIfNull(schedule); schedule.Validate(); var lines = new List<string> { "period,opening-value,growth-amount,closing-value" }; lines.AddRange(schedule.Rows.Select(row => CsvRow(row.Period, row.OpeningValue, row.GrowthAmount, row.ClosingValue))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.growth.schedule.csv", string.Join(Environment.NewLine, lines), $"typed-finance-growth-schedule-contract:{schedule.ScheduleId}").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportSensitivityCsv(IReadOnlyList<FinanceSensitivityRow> rows)
    {
        try { if (rows is null || rows.Count == 0) throw new ArgumentException("At least one sensitivity row is required for export."); if (rows.Any(row => row is null)) throw new ArgumentException("Sensitivity exports cannot contain null rows."); foreach (var row in rows) row.Validate(); var lines = new List<string> { "rate,net-present-value" }; lines.AddRange(rows.Select(row => CsvRow(row.Rate, row.NetPresentValue))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.npv.sensitivity.csv", string.Join(Environment.NewLine, lines), "typed-finance-sensitivity-contract").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportTimelineCsv(IReadOnlyList<FinanceTimelineEntry> entries)
    {
        try { if (entries is null || entries.Count == 0) throw new ArgumentException("At least one timeline entry is required for export."); if (entries.Any(entry => entry is null)) throw new ArgumentException("Timeline exports cannot contain null entries."); foreach (var entry in entries) entry.Validate(); var lines = new List<string> { "period,value,role" }; lines.AddRange(entries.Select(entry => CsvRow(entry.Period, entry.Value, entry.Role))); return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.timeline.csv", string.Join(Environment.NewLine, lines), "typed-finance-timeline-contract").Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportCalculationCsv(FinanceCalculationResult calculation)
    {
        try
        {
            ArgumentNullException.ThrowIfNull(calculation);
            calculation.Validate();
            var lines = new List<string> { "kind,id,expression,result,exactness,rate-convention,payment-timing" };
            lines.Add(CsvRow("formula", calculation.Formula.FormulaId, calculation.Formula.SymbolicExpression, calculation.Value, calculation.Exactness, calculation.Conventions.RateConvention, calculation.Conventions.PaymentTiming));
            lines.Add("input,role,value,unit");
            lines.AddRange(calculation.Inputs.Values.OrderBy(input => input.Role).Select(input => CsvRow("input", input.Role, input.Value, input.Unit)));
            if (calculation.CashFlows is not null)
            {
                lines.Add("cash-flow,period,value,date");
                lines.AddRange(calculation.CashFlows.Select(flow => CsvRow("cash-flow", flow.Period, flow.Value, flow.Date?.ToString("O", CultureInfo.InvariantCulture) ?? string.Empty)));
            }
            return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.calculation.csv", string.Join(Environment.NewLine, lines), $"typed-finance-calculation-contract:{calculation.Formula.FormulaId}").Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    public CommandResult<FinanceExportResult> ExportRootCalculationCsv(FinanceRootCalculationResult calculation)
    {
        try
        {
            ArgumentNullException.ThrowIfNull(calculation);
            calculation.Validate();
            var lines = new List<string> { "kind,workflow,domain,brackets,root,residual,enumeration-complete,strategy,warnings" };
            for (var index = 0; index < calculation.Roots.Count; index++)
                lines.Add(CsvRow("root", calculation.WorkflowId, calculation.Evidence.Domain, string.Join("..", calculation.Evidence.Brackets.Select(value => value.ToString("G17", CultureInfo.InvariantCulture))), calculation.Roots[index], calculation.Evidence.Residuals[index], calculation.Evidence.EnumerationComplete, calculation.Evidence.Strategy, string.Join(";", calculation.Warnings)));
            lines.Add("input,name,value,unit");
            if (calculation.Inputs is not null) lines.AddRange(calculation.Inputs.Select(input => CsvRow("input", input.Name, input.Value, input.Unit)));
            lines.Add("cash-flow,period,value,date");
            if (calculation.CashFlows is not null) lines.AddRange(calculation.CashFlows.Select(flow => CsvRow("cash-flow", flow.Period, flow.Value, flow.Date?.ToString("O", CultureInfo.InvariantCulture) ?? string.Empty)));
            if (calculation.Conventions is not null)
            {
                lines.Add("convention,key,value");
                lines.AddRange(new[]
                {
                    CsvRow("convention", "payment-timing", calculation.Conventions.PaymentTiming),
                    CsvRow("convention", "rate-convention", calculation.Conventions.RateConvention),
                    CsvRow("convention", "compounding-periods-per-year", calculation.Conventions.CompoundingPeriodsPerYear),
                    CsvRow("convention", "day-count", calculation.Conventions.DayCount),
                    CsvRow("convention", "cash-flow-sign", calculation.Conventions.CashFlowSign),
                    CsvRow("convention", "rounding", calculation.Conventions.Rounding),
                    CsvRow("convention", "rounded-accounting", calculation.Conventions.RoundedAccounting),
                    CsvRow("convention", "convention-id", calculation.Conventions.ConventionId)
                });
            }
            return CommandResult<FinanceExportResult>.Success(new FinanceExportResult("finance.root-calculation.csv", string.Join(Environment.NewLine, lines), $"typed-finance-root-contract:{calculation.WorkflowId}").Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceExportResult>.Failure(CommandResultStatus.ValidationFailed, "finance.export.invalid", exception.Message); }
    }

    private static string CsvRow(params object?[] values) => string.Join(',', values.Select(CsvField));
    private static string CsvField(object? value)
    {
        var text = Convert.ToString(value, CultureInfo.InvariantCulture) ?? string.Empty;
        var firstNonWhitespace = text.FirstOrDefault(character => !char.IsWhiteSpace(character));
        if (value is string && (firstNonWhitespace is '=' or '+' or '-' or '@')) text = "'" + text;
        return text.IndexOfAny([',', '"', '\r', '\n']) >= 0 ? $"\"{text.Replace("\"", "\"\"", StringComparison.Ordinal)}\"" : text;
    }

    private static void ValidateCashFlows(IReadOnlyList<FinanceCashFlow> cashFlows)
    {
        if (cashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries.");
        foreach (var flow in cashFlows) flow.Validate();
    }

    private static double Real(NumericValue value) { ArgumentNullException.ThrowIfNull(value); if (value.Kind == NumericKind.Complex) throw new ArgumentException("Finance values must be real."); var number = value.ToDouble(); if (!double.IsFinite(number)) throw new ArgumentException("Finance values must be finite."); return number; }
    private static CommandResult<FinanceCalculationResult> CashFlowResult(string id, string expression, NumericValue value, IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> inputs, IReadOnlyList<string> warnings, FinanceConventionSnapshot? conventions = null, IReadOnlyList<FinanceCashFlow>? cashFlows = null)
    {
        var formula = new FinanceFormulaReference(id, expression, inputs.Keys.ToArray()).Validate(); var result = new FinanceCalculationResult(id, formula, value, new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs.ToDictionary(pair => pair.Key, pair => pair.Value)), conventions ?? new(), value.Exactness, warnings) { CashFlows = cashFlows?.ToArray() }; return CommandResult<FinanceCalculationResult>.Success(result.Validate());
    }
    private static IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> TypedInputs(params (FinanceVariableRole Role, NumericValue Value, string Unit)[] bindings)
        => new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(bindings.ToDictionary(binding => binding.Role, binding => new FinanceVariableBinding(binding.Role, binding.Value, binding.Unit)));
}

public sealed class FinanceCsvFileExporter
{
    public void Export(FinanceExportResult export, string destination)
    {
        ArgumentNullException.ThrowIfNull(export);
        export.Validate();
        if (string.IsNullOrWhiteSpace(destination)) throw new ArgumentException("An export destination is required.", nameof(destination));
        File.WriteAllText(destination, export.Content, new UTF8Encoding(false));
    }
}
