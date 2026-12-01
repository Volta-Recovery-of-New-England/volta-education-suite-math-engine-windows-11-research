using System.Collections.ObjectModel;
using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Finance;

public sealed partial class FinanceWorkflowService
{
    internal const int MaximumFinancePeriods = 100_000;
    internal const int MaximumSensitivityRates = 100_000;
    internal const int MaximumRootSamples = 100_000;
    internal const long MaximumExactPowerBits = 4_000_000;
    public CommandResult<FinanceCalculationResult> CalculateCompoundGrowth(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request);
            Require(request, "finance.compound-growth", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time);
            var principal = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var time = Real(request.Require(FinanceVariableRole.Time));
            if (time < 0) throw new ArgumentException("Time must be non-negative.");
            var frequency = request.Variables.TryGetValue(FinanceVariableRole.CompoundingFrequency, out var frequencyBinding) ? Real(frequencyBinding.Value) : request.Conventions.CompoundingPeriodsPerYear;
            if (!double.IsFinite(frequency) || frequency <= 0 || frequency != Math.Truncate(frequency) || 1 + rate / frequency <= 0) throw new ArgumentException("Compounding frequency or accumulation base is invalid.");
            var value = NumericValue.Approximate(principal * Math.Exp(frequency * time * Log1pAccurate(rate / frequency)));
            return Success(request, "finance.compound-growth", "A = P(1 + r/n)^(nt)", value, [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculatePresentValue(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); Require(request, "finance.tvm.lump-sum-present-value", FinanceVariableRole.FutureValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods);
            var future = Real(request.Require(FinanceVariableRole.FutureValue)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = NonNegativeIntegerPeriods(request.Require(FinanceVariableRole.Periods)); var basis = 1 + rate;
            if (basis <= 0) throw new ArgumentException("The discount base must be positive for a present-value calculation.");
            var value = NumericValue.Approximate(future * Math.Exp(-periods * Log1pAccurate(rate)));
            return Success(request, "finance.tvm.lump-sum-present-value", "PV = FV/(1 + r)^N", value, [FinanceVariableRole.FutureValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods], []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateContinuousGrowth(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request); Require(request, "finance.continuous-growth", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time);
            var principal = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var time = Real(request.Require(FinanceVariableRole.Time));
            if (principal < 0 || time < 0) throw new ArgumentException("Principal and time must be non-negative.");
            var value = NumericValue.Approximate(principal * Math.Exp(rate * time));
            if (!double.IsFinite(value.ApproximateValue)) throw new ArgumentException("The continuous-growth result is outside the supported finite domain.");
            return Success(request, "finance.continuous-growth", "A = Pe^(rt)", value, [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateGrowthThresholdTime(FinanceCalculationRequest request, FinanceGrowthModel model, bool doubling)
    {
        try
        {
            ValidateRequest(request);
            var workflow = doubling ? "finance.growth.doubling-time" : "finance.growth.half-life";
            Require(request, workflow, FinanceVariableRole.Rate);
            if (!Enum.IsDefined(model)) throw new ArgumentException("The growth model is invalid.");
            var rate = Real(request.Require(FinanceVariableRole.Rate));
            var frequency = request.Variables.TryGetValue(FinanceVariableRole.CompoundingFrequency, out var frequencyBinding) ? Real(frequencyBinding.Value) : request.Conventions.CompoundingPeriodsPerYear;
            if (model == FinanceGrowthModel.Discrete && (frequency <= 0 || !double.IsFinite(frequency) || frequency != Math.Truncate(frequency))) throw new ArgumentException("Discrete growth frequency must be a positive integer.");
            var baseFactor = model switch
            {
                FinanceGrowthModel.Simple => 1 + rate,
                FinanceGrowthModel.Discrete => 1 + rate / frequency,
                FinanceGrowthModel.Continuous => Math.Exp(rate),
                _ => throw new ArgumentException("The growth model is invalid.")
            };
            var target = doubling ? 2d : .5d;
            if (model == FinanceGrowthModel.Simple)
            {
                if (!double.IsFinite(rate) || (doubling ? rate <= 0 : rate >= 0)) throw new ArgumentException(doubling ? "Simple growth doubling requires a positive rate." : "Simple growth half-life requires a negative rate.");
            }
            else if (!double.IsFinite(baseFactor) || baseFactor <= 0 || (doubling ? rate <= 0 : rate >= 0)) throw new ArgumentException(doubling ? "Doubling requires a growth factor greater than one." : "Half-life requires a growth factor between zero and one.");
            var time = model switch
            {
                FinanceGrowthModel.Simple => doubling ? 1d / rate : -.5d / rate,
                FinanceGrowthModel.Discrete => Math.Log(target) / (frequency * Log1pAccurate(rate / frequency)),
                FinanceGrowthModel.Continuous => Math.Log(target) / rate,
                _ => throw new ArgumentException("The growth model is invalid.")
            };
            if (!double.IsFinite(time) || time <= 0) throw new ArgumentException("The threshold time is outside the supported finite domain.");
            var formula = model switch
            {
                FinanceGrowthModel.Simple => doubling ? "T2=1/r" : "T1/2=-.5/r",
                FinanceGrowthModel.Continuous => doubling ? "T2=ln(2)/r" : "T1/2=ln(1/2)/r",
                _ => doubling ? "T2=ln(2)/(n*ln(1+r/n))" : "T1/2=ln(1/2)/(n*ln(1+r/n))"
            };
            return Success(request, workflow, formula, NumericValue.Approximate(time), [FinanceVariableRole.Rate], model == FinanceGrowthModel.Discrete ? ["discrete-growth-factor", $"frequency={frequency.ToString(CultureInfo.InvariantCulture)}"] : ["logarithmic-threshold"]);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceGrowthScheduleResult> GenerateGrowthSchedule(FinanceCalculationRequest request, FinanceGrowthModel model, CancellationToken cancellationToken = default)
    {
        try
        {
            ValidateRequest(request); Require(request, "finance.growth.schedule", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods);
            if (!Enum.IsDefined(model)) throw new ArgumentException("The growth model is invalid.");
            var principal = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods));
            var frequency = request.Variables.TryGetValue(FinanceVariableRole.CompoundingFrequency, out var frequencyBinding) ? Real(frequencyBinding.Value) : request.Conventions.CompoundingPeriodsPerYear;
            if (principal < 0 || (model == FinanceGrowthModel.Discrete && (frequency <= 0 || !double.IsFinite(frequency) || frequency != Math.Truncate(frequency) || 1 + rate / frequency <= 0))) throw new ArgumentException("Growth schedule inputs are invalid.");
            var rows = new List<FinanceGrowthScheduleRow>(periods);
            for (var period = 1; period <= periods; period++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                var opening = GrowthValue(principal, rate, frequency, model, period - 1); var closing = GrowthValue(principal, rate, frequency, model, period);
                if (!double.IsFinite(opening) || !double.IsFinite(closing)) throw new ArgumentException("The growth schedule is outside the supported finite domain.");
                rows.Add(new FinanceGrowthScheduleRow(period, NumericValue.Approximate(opening), NumericValue.Approximate(closing - opening), NumericValue.Approximate(closing)).Validate());
            }
            return CommandResult<FinanceGrowthScheduleResult>.Success(new FinanceGrowthScheduleResult("finance.growth.schedule", model, new ReadOnlyCollection<FinanceGrowthScheduleRow>(rows), request.Conventions, true, model == FinanceGrowthModel.Simple ? ["direct-formula-evaluation"] : ["direct-formula-evaluation", "unrounded-recurrence"]).Validate());
        }
        catch (OperationCanceledException) { return CommandResult<FinanceGrowthScheduleResult>.Failure(CommandResultStatus.Canceled, "finance.schedule.canceled", "Finance schedule generation was canceled."); }
        catch (ArgumentException exception) { return CommandResult<FinanceGrowthScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateAnnuityFutureValue(FinanceCalculationRequest request, bool due = false)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireTiming(request, due); Require(request, due ? "finance.tvm.annuity-due-future-value" : "finance.tvm.annuity-future-value", FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods);
            var payment = Real(request.Require(FinanceVariableRole.Payment)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods));
            if (!due && 1 + rate <= 0) throw new ArgumentException("The annuity accumulation base must be positive.");
            var value = rate == 0 ? payment * periods : payment * Expm1Accurate(periods * Log1pAccurate(rate)) / rate;
            if (due) value *= 1 + rate;
            if (!double.IsFinite(value)) throw new ArgumentException("The annuity future value is outside the supported finite domain.");
            return Success(request, due ? "finance.tvm.annuity-due-future-value" : "finance.tvm.annuity-future-value", due ? "FV_due = PMT((1 + r)^N - 1)/r(1 + r)" : "FV = PMT((1 + r)^N - 1)/r", NumericValue.Approximate(value), [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], rate == 0 ? ["zero-rate-limit"] : []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateOrdinaryAnnuityPresentValue(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireEndOfPeriod(request); Require(request, "finance.tvm.annuity-present-value", FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods);
            var payment = Real(request.Require(FinanceVariableRole.Payment)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods));
            if (1 + rate <= 0) throw new ArgumentException("The annuity discount base must be positive.");
            var value = rate == 0 ? payment * periods : payment * (-Expm1Accurate(-periods * Log1pAccurate(rate))) / rate;
            if (!double.IsFinite(value)) throw new ArgumentException("The annuity present value is outside the supported finite domain.");
            return Success(request, "finance.tvm.annuity-present-value", "PV = PMT(1 - (1 + r)^(-N))/r", NumericValue.Approximate(value), [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], rate == 0 ? ["zero-rate-limit"] : []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateLevelPayment(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireEndOfPeriod(request); Require(request, "finance.loan.level-payment", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods);
            var principal = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods));
            if (principal < 0) throw new ArgumentException("The level-payment domain is invalid.");
            var payment = rate == 0 ? principal / periods : principal * rate / (-Expm1Accurate(-periods * Log1pAccurate(rate)));
            if (!double.IsFinite(payment) || payment < 0) throw new ArgumentException("The level-payment domain is invalid.");
            return Success(request, "finance.loan.level-payment", "PMT = P r/(1 - (1 + r)^(-N))", NumericValue.Approximate(payment), [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods], rate == 0 ? ["zero-rate-limit"] : []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceScheduleResult> GenerateAmortization(FinanceCalculationRequest request, bool roundedAccounting = false, CancellationToken cancellationToken = default)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireEndOfPeriod(request); Require(request, "finance.loan.amortization", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment);
            var balance = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods)); var payment = Real(request.Require(FinanceVariableRole.Payment));
            if (balance < 0 || payment < 0 || 1 + rate <= 0 || rate < -1) throw new ArgumentException("The amortization domain is invalid.");
            if (balance > 0 && rate >= 0 && payment <= balance * rate) throw new ArgumentException("The payment does not exceed periodic interest, so the loan cannot amortize.");
            var rows = new List<FinanceScheduleRow>(periods);
            for (var period = 1; period <= periods; period++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                var opening = balance; var interest = opening * rate; var principal = payment - interest; var actualPayment = payment;
                if (principal > opening) { principal = opening; actualPayment = interest + principal; }
                var closing = Math.Max(0, opening - principal);
                if (roundedAccounting) { actualPayment = Math.Round(actualPayment, 2, Midpoint(request.Conventions.Rounding)); interest = Math.Round(interest, 2, Midpoint(request.Conventions.Rounding)); principal = Math.Round(Math.Min(opening, actualPayment - interest), 2, Midpoint(request.Conventions.Rounding)); closing = Math.Max(0, Math.Round(opening - principal, 2, Midpoint(request.Conventions.Rounding))); }
                rows.Add(new(period, NumericValue.Approximate(opening), NumericValue.Approximate(actualPayment), NumericValue.Approximate(interest), NumericValue.Approximate(principal), NumericValue.Approximate(closing)));
                balance = closing;
                if (balance <= 1e-10) break;
            }
            var result = new FinanceScheduleResult("finance.loan.amortization", new ReadOnlyCollection<FinanceScheduleRow>(rows), request.Conventions with { RoundedAccounting = roundedAccounting }, rows.Count == periods || balance <= 1e-10, roundedAccounting ? ["rounded-ledger-recurrence"] : []);
            return CommandResult<FinanceScheduleResult>.Success(result.Validate());
        }
        catch (OperationCanceledException) { return CommandResult<FinanceScheduleResult>.Failure(CommandResultStatus.Canceled, "finance.schedule.canceled", "Finance schedule generation was canceled."); }
        catch (ArgumentException exception) { return CommandResult<FinanceScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceScheduleResult> GenerateAmortizationWithExtraPayments(FinanceCalculationRequest request, IReadOnlyList<FinancePaymentEvent> events, bool roundedAccounting = false, CancellationToken cancellationToken = default)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireEndOfPeriod(request); Require(request, "finance.loan.amortization", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment); if (events is null) throw new ArgumentException("Payment events are required."); if (events.Any(paymentEvent => paymentEvent is null)) throw new ArgumentException("Payment-event collections cannot contain null entries."); foreach (var paymentEvent in events) paymentEvent.Validate(); if (events.GroupBy(paymentEvent => paymentEvent.Period).Any(group => group.Any(paymentEvent => !paymentEvent.IsExtra))) throw new ArgumentException("Only explicit extra principal events are supported by this workflow.");
            var balance = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods)); var contractualPayment = Real(request.Require(FinanceVariableRole.Payment)); if (events.Any(paymentEvent => paymentEvent.Period > periods)) throw new ArgumentException("Extra principal events must fall within the declared loan horizon."); if (balance < 0 || contractualPayment < 0 || 1 + rate <= 0) throw new ArgumentException("The amortization domain is invalid."); var rows = new List<FinanceScheduleRow>(periods);
             for (var period = 1; period <= periods && balance > 1e-10; period++) { cancellationToken.ThrowIfCancellationRequested(); var opening = balance; var interest = opening * rate; var extra = events.Where(paymentEvent => paymentEvent.Period <= period && (paymentEvent.RepeatEveryPeriods is null ? paymentEvent.Period == period : (period - paymentEvent.Period) % paymentEvent.RepeatEveryPeriods == 0 && (paymentEvent.EndPeriod is null || period <= paymentEvent.EndPeriod))).Sum(paymentEvent => Real(paymentEvent.Amount)); var payment = contractualPayment + Math.Max(0, extra); if (opening > 0 && rate >= 0 && payment <= interest) throw new ArgumentException("The payment does not exceed periodic interest, so the loan cannot amortize."); var principal = Math.Min(opening, Math.Max(0, payment - interest)); var actualPayment = interest + principal; var closing = Math.Max(0, opening - principal); if (roundedAccounting) { actualPayment = Math.Round(actualPayment, 2, Midpoint(request.Conventions.Rounding)); interest = Math.Round(interest, 2, Midpoint(request.Conventions.Rounding)); principal = Math.Round(Math.Min(opening, actualPayment - interest), 2, Midpoint(request.Conventions.Rounding)); closing = Math.Max(0, Math.Round(opening - principal, 2, Midpoint(request.Conventions.Rounding))); } rows.Add(new(period, NumericValue.Approximate(opening), NumericValue.Approximate(actualPayment), NumericValue.Approximate(interest), NumericValue.Approximate(principal), NumericValue.Approximate(closing))); balance = closing; }
            return CommandResult<FinanceScheduleResult>.Success(new FinanceScheduleResult("finance.loan.amortization.extra-payments", new ReadOnlyCollection<FinanceScheduleRow>(rows), request.Conventions with { RoundedAccounting = roundedAccounting }, balance <= 1e-10, ["contractual-payment-preserved", "explicit-extra-principal-events", events.Any(paymentEvent => paymentEvent.RepeatEveryPeriods is not null) ? "recurring-extra-principal-events" : "one-time-extra-principal-events"]).Validate());
        }
        catch (OperationCanceledException) { return CommandResult<FinanceScheduleResult>.Failure(CommandResultStatus.Canceled, "finance.schedule.canceled", "Finance schedule generation was canceled."); }
        catch (ArgumentException exception) { return CommandResult<FinanceScheduleResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateRemainingLoanBalance(FinanceCalculationRequest request, int paymentsMade, bool afterPayment = true)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); RequireEndOfPeriod(request); Require(request, "finance.loan.remaining-balance", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment); var principal = Real(request.Require(FinanceVariableRole.Principal)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods)); var payment = Real(request.Require(FinanceVariableRole.Payment)); if (principal < 0 || payment < 0 || paymentsMade < 0 || paymentsMade > periods || 1 + rate <= 0) throw new ArgumentException("The remaining-balance domain is invalid."); var k = afterPayment ? paymentsMade : Math.Max(0, paymentsMade - 1); var balance = rate == 0 ? principal - payment * k : principal * Math.Exp(k * Log1pAccurate(rate)) - payment * Expm1Accurate(k * Log1pAccurate(rate)) / rate; return Success(request, "finance.loan.remaining-balance", "B_k=P(1+r)^k-PMT((1+r)^k-1)/r", NumericValue.Approximate(Math.Max(0, balance)), [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], afterPayment ? [] : ["before-payment-balance"]);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateLoanPayoffTerm(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request);
            RequirePeriodicRateConvention(request);
            RequireEndOfPeriod(request);
            Require(request, "finance.loan.payoff-term", FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Payment);
            var principal = Real(request.Require(FinanceVariableRole.Principal));
            var rate = Real(request.Require(FinanceVariableRole.Rate));
            var payment = Real(request.Require(FinanceVariableRole.Payment));
            if (principal < 0 || payment < 0 || !double.IsFinite(rate) || 1 + rate <= 0)
                throw new ArgumentException("The payoff-term domain is invalid.");
            if (principal > 0 && payment <= principal * rate)
                throw new ArgumentException("The payment does not exceed periodic interest, so the loan cannot amortize.");
            var periods = principal == 0 ? 0 : rate == 0
                ? principal / payment
                : -Log1pAccurate(-principal * rate / payment) / Log1pAccurate(rate);
            if (!double.IsFinite(periods) || periods < 0) throw new ArgumentException("The payoff term is outside the supported finite domain.");
            return Success(request, "finance.loan.payoff-term", "N=ln(PMT/(PMT-Pr)) / ln(1+r)", NumericValue.Approximate(periods), [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Payment], rate == 0 ? ["zero-rate-limit", "fractional-payoff-term"] : ["fractional-payoff-term"]);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceLoanMetrics> SummarizeLoanSchedule(FinanceScheduleResult schedule)
    {
        try { ArgumentNullException.ThrowIfNull(schedule); schedule.Validate(); return CommandResult<FinanceLoanMetrics>.Success(new FinanceLoanMetrics(NumericValue.Approximate(schedule.Rows.Sum(row => row.Payment.ToDouble())), NumericValue.Approximate(schedule.Rows.Sum(row => row.Interest.ToDouble())), NumericValue.Approximate(schedule.Rows.Sum(row => row.Principal.ToDouble())), schedule.Conventions).Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceLoanMetrics>.Failure(CommandResultStatus.ValidationFailed, "finance.schedule.invalid", exception.Message); }
    }

    public CommandResult<IReadOnlyList<FinanceBondScheduleRow>> GenerateBondSchedule(NumericValue faceValue, NumericValue couponRate, int periods, int paymentsPerYear)
    {
        try { var face = Real(faceValue); var coupon = Real(couponRate); if (face <= 0 || coupon < 0 || periods < 1 || periods > MaximumFinancePeriods || paymentsPerYear < 1) throw new ArgumentException("Bond schedule inputs are invalid."); var rows = Enumerable.Range(1, periods).Select(period => new FinanceBondScheduleRow(period, NumericValue.Approximate(face * coupon / paymentsPerYear), NumericValue.Approximate(period == periods ? face : 0), NumericValue.Approximate(face * coupon / paymentsPerYear + (period == periods ? face : 0))).Validate()).ToArray(); return CommandResult<IReadOnlyList<FinanceBondScheduleRow>>.Success(rows); }
        catch (ArgumentException exception) { return CommandResult<IReadOnlyList<FinanceBondScheduleRow>>.Failure(CommandResultStatus.ValidationFailed, "finance.bond.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateGrowingAnnuityPresentValue(FinanceCalculationRequest request)
    {
        try
        {
            ValidateRequest(request); RequirePeriodicRateConvention(request); Require(request, "finance.tvm.growing-annuity-present-value", FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.GrowthRate, FinanceVariableRole.Periods); var payment = Real(request.Require(FinanceVariableRole.Payment)); var rate = Real(request.Require(FinanceVariableRole.Rate)); var growth = Real(request.Require(FinanceVariableRole.GrowthRate)); var periods = IntegerPeriods(request.Require(FinanceVariableRole.Periods)); if (1 + rate <= 0 || 1 + growth <= 0) throw new ArgumentException("Growing-annuity accumulation bases must be positive."); var value = rate == growth ? payment * periods / (1 + rate) : payment * (-Expm1Accurate(periods * (Log1pAccurate(growth) - Log1pAccurate(rate)))) / (rate - growth); if (!double.IsFinite(value)) throw new ArgumentException("The growing-annuity result is outside the supported finite domain."); return Success(request, "finance.tvm.growing-annuity-present-value", "PV=PMT(1-((1+g)/(1+r))^N)/(r-g)", NumericValue.Approximate(value), [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.GrowthRate, FinanceVariableRole.Periods], rate == growth ? ["equal-rate-limit"] : []);
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateGrowingPerpetuityPresentValue(NumericValue payment, NumericValue discountRate, NumericValue growthRate)
    {
        try { var p = Real(payment); var r = Real(discountRate); var g = Real(growthRate); if (p < 0 || r <= g || 1 + r <= 0) throw new ArgumentException("Growing perpetuity requires discount rate greater than growth rate and a positive discount base."); return StandaloneResult("finance.tvm.growing-perpetuity-present-value", "PV=PMT/(r-g)", NumericValue.Approximate(p / (r - g)), TypedInputs((FinanceVariableRole.Payment, payment, "currency"), (FinanceVariableRole.Rate, discountRate, "per-period"), (FinanceVariableRole.GrowthRate, growthRate, "per-period"))); }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceRootCalculationResult> CalculateYieldToMaturity(IReadOnlyList<FinanceCashFlow> bondCashFlows, NumericValue price, FinanceConventionSnapshot conventions)
    {
            try { if (bondCashFlows is null || bondCashFlows.Count < 2) throw new ArgumentException("A bond cash-flow series is required."); if (bondCashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries."); foreach (var flow in bondCashFlows) flow.Validate(); if (bondCashFlows.Zip(bondCashFlows.Skip(1)).Any(pair => pair.Second.Period <= pair.First.Period)) throw new ArgumentException("Bond cash-flow periods must be strictly increasing."); var bondPrice = Real(price); if (bondPrice <= 0) throw new ArgumentException("Bond price must be positive."); ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); RequirePeriodicCashFlowConvention(conventions);
                var normalized = bondCashFlows[0].Period == 0 ? bondCashFlows.ToArray() : [new FinanceCashFlow(0, NumericValue.Approximate(-bondPrice)), .. bondCashFlows];
                if (!normalized.Any(flow => Real(flow.Value) < 0) || !normalized.Any(flow => Real(flow.Value) > 0)) throw new ArgumentException("A bond yield requires both an outflow and an inflow.");
                double Npv(double candidate) => normalized.Sum(flow => Real(flow.Value) / Math.Pow(1 + candidate, flow.Period));
                const double minimumRate = -.999;
                const double maximumRate = 10;
                const int samples = 2048;
                var roots = new NumericalRootFindingService().FindRoots(Npv, minimumRate, maximumRate, samples, 1e-10).OrderBy(root => root.X).ToArray();
                var values = roots.Select(root => NumericValue.Approximate(root.X)).ToArray();
                var residuals = values.Select(value => NumericValue.Approximate(Math.Abs(Npv(value.ApproximateValue)))).ToArray();
                var evidence = new FinanceRootEvidence($"[{minimumRate.ToString("G17", CultureInfo.InvariantCulture)},{maximumRate.ToString("G17", CultureInfo.InvariantCulture)}]", [minimumRate, maximumRate], values, residuals, false, $"shared-numerical-root-finding:samples={samples};price-normalization={(bondCashFlows[0].Period == 0 ? "signed-series" : "prepend-price")}");
                return CommandResult<FinanceRootCalculationResult>.Success(new FinanceRootCalculationResult("finance.cash-flow.ytm", values, evidence, ["search-limited-domain", "enumeration-not-proven-complete"], [new("bond-price", price, "currency")], bondCashFlows, conventions).Validate()); }
        catch (ArgumentException exception) { return CommandResult<FinanceRootCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.request.invalid", exception.Message); }
    }

    public CommandResult<FinanceRootCalculationResult> CalculateYieldToCall(IReadOnlyList<FinanceCashFlow> bondCashFlows, NumericValue price, NumericValue callValue, int callPeriod, FinanceConventionSnapshot conventions)
    {
        try
        {
            if (bondCashFlows is null || bondCashFlows.Count == 0) throw new ArgumentException("A bond cash-flow series is required.");
            if (bondCashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries.");
            foreach (var flow in bondCashFlows) flow.Validate();
            if (bondCashFlows.Zip(bondCashFlows.Skip(1)).Any(pair => pair.Second.Period <= pair.First.Period)) throw new ArgumentException("Bond cash-flow periods must be strictly increasing.");
            var bondPrice = Real(price); var redemption = Real(callValue);
            if (bondPrice <= 0 || redemption <= 0 || callPeriod < 1 || callPeriod > MaximumFinancePeriods) throw new ArgumentException("Yield-to-call inputs are invalid.");
            ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); RequirePeriodicCashFlowConvention(conventions);
            if (bondCashFlows.Any(flow => flow.Period > callPeriod)) throw new ArgumentException("Cash flows after the call period are not part of a yield-to-call calculation.");
            var futureFlows = bondCashFlows.Where(flow => flow.Period > 0).ToDictionary(flow => flow.Period, flow => Real(flow.Value));
            futureFlows[callPeriod] = futureFlows.GetValueOrDefault(callPeriod) + redemption;
            if (!futureFlows.Values.Any(value => value > 0)) throw new ArgumentException("A yield-to-call series requires a positive future cash flow.");
            double Npv(double candidate) => -bondPrice + futureFlows.Sum(flow => flow.Value / Math.Pow(1 + candidate, flow.Key));
            const double minimumRate = -.999;
            const double maximumRate = 10;
            const int samples = 2048;
            var roots = new NumericalRootFindingService().FindRoots(Npv, minimumRate, maximumRate, samples, 1e-10).OrderBy(root => root.X).ToArray();
            var values = roots.Select(root => NumericValue.Approximate(root.X)).ToArray();
            var residuals = values.Select(value => NumericValue.Approximate(Math.Abs(Npv(value.ApproximateValue)))).ToArray();
            var evidence = new FinanceRootEvidence($"[{minimumRate.ToString("G17", CultureInfo.InvariantCulture)},{maximumRate.ToString("G17", CultureInfo.InvariantCulture)}]", [minimumRate, maximumRate], values, residuals, false, $"shared-numerical-root-finding:samples={samples};call-period={callPeriod}");
            return CommandResult<FinanceRootCalculationResult>.Success(new FinanceRootCalculationResult("finance.cash-flow.ytc", values, evidence, ["search-limited-domain", "enumeration-not-proven-complete"], [new("bond-price", price, "currency"), new("call-value", callValue, "currency"), new("call-period", NumericValue.Integer(callPeriod), "periods")], bondCashFlows, conventions).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceRootCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceCalculationResult> CalculateNetPresentValue(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue rate, FinanceConventionSnapshot conventions)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count == 0) throw new ArgumentException("At least one cash flow is required."); if (cashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries."); foreach (var flow in cashFlows) flow.Validate(); ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); RequirePeriodicCashFlowConvention(conventions);
            var discountRate = Real(rate); if (1 + discountRate <= 0) throw new ArgumentException("The NPV discount base must be positive.");
            var value = cashFlows.Sum(flow => Real(flow.Value) / Math.Pow(1 + discountRate, flow.Period));
            if (!double.IsFinite(value)) throw new ArgumentException("The NPV result is outside the supported finite domain.");
            var variables = new Dictionary<FinanceVariableRole, FinanceVariableBinding> { [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, rate, "per-period") };
            var result = new FinanceCalculationResult("finance.cash-flow.npv", new("finance.cash-flow.npv", "NPV = Σ CF_t/(1 + r)^t", [FinanceVariableRole.Rate]), NumericValue.Approximate(value), new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(variables), conventions, Exactness.Approximate, []) { CashFlows = cashFlows.ToArray() };
            return CommandResult<FinanceCalculationResult>.Success(result.Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceScheduleResult> GenerateRoundedAccountingLedger(FinanceCalculationRequest request, CancellationToken cancellationToken = default)
    {
        var result = GenerateAmortization(request, roundedAccounting: true, cancellationToken: cancellationToken);
        return result.IsSuccess ? CommandResult<FinanceScheduleResult>.Success((result.Value! with { ScheduleId = "finance.rounding-ledger", Conventions = result.Value.Conventions with { RoundedAccounting = true }, Warnings = result.Value.Warnings.Append("standalone-rounded-accounting-ledger").ToArray() }).Validate()) : result;
    }

    public CommandResult<FinanceCalculationResult> CalculateNetFutureValue(IReadOnlyList<FinanceCashFlow> cashFlows, NumericValue rate, FinanceConventionSnapshot conventions, int? terminalPeriod = null)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count == 0) throw new ArgumentException("At least one cash flow is required."); if (cashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries."); foreach (var flow in cashFlows) flow.Validate(); ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); RequirePeriodicCashFlowConvention(conventions);
            var discountRate = Real(rate); if (1 + discountRate <= 0) throw new ArgumentException("The NFV accumulation base must be positive.");
            var horizon = terminalPeriod ?? cashFlows.Max(flow => flow.Period); if (horizon < cashFlows.Max(flow => flow.Period) || horizon < 0 || horizon > MaximumFinancePeriods) throw new ArgumentException("The NFV terminal period is outside the supported cash-flow horizon.");
            var value = cashFlows.Sum(flow => Real(flow.Value) * Math.Pow(1 + discountRate, horizon - flow.Period)); if (!double.IsFinite(value)) throw new ArgumentException("The NFV result is outside the supported finite domain.");
            var variables = new Dictionary<FinanceVariableRole, FinanceVariableBinding> { [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, rate, "per-period"), [FinanceVariableRole.Time] = new(FinanceVariableRole.Time, NumericValue.Integer(horizon), "periods") };
            var result = new FinanceCalculationResult("finance.cash-flow.nfv", new("finance.cash-flow.nfv", "NFV = Σ CF_t(1 + r)^(N - t)", [FinanceVariableRole.Rate, FinanceVariableRole.Time]), NumericValue.Approximate(value), new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(variables), conventions, Exactness.Approximate, [$"terminal-period:{horizon}"]) { CashFlows = cashFlows.ToArray() };
            return CommandResult<FinanceCalculationResult>.Success(result.Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceDayCountResult> CalculateDayCount(DateOnly startDate, DateOnly endDate, FinanceDayCountConvention convention)
    {
        try
        {
            if (!Enum.IsDefined(convention) || convention == FinanceDayCountConvention.NotApplicable) throw new ArgumentException("A concrete finance day-count convention is required.");
            var direction = endDate >= startDate ? 1 : -1; var first = direction > 0 ? startDate : endDate; var last = direction > 0 ? endDate : startDate;
            var days = convention switch
            {
                FinanceDayCountConvention.Actual365 => last.DayNumber - first.DayNumber,
                FinanceDayCountConvention.Actual360 => last.DayNumber - first.DayNumber,
                FinanceDayCountConvention.Thirty360 => CalculateThirty360Days(first, last),
                _ => throw new ArgumentException("The finance day-count convention is unsupported.")
            } * direction;
            var denominator = convention == FinanceDayCountConvention.Actual365 ? 365d : 360d;
            return CommandResult<FinanceDayCountResult>.Success(new FinanceDayCountResult("finance.date-day-count", startDate, endDate, days, NumericValue.Approximate(days / denominator), convention, $"finance-day-count:{convention}").Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceDayCountResult>.Failure(CommandResultStatus.ValidationFailed, "finance.date.invalid", exception.Message); }
    }

    public CommandResult<FinanceDateArithmeticResult> AddFinanceDays(DateOnly startDate, int offsetDays)
    {
        try
        {
            var resultDate = startDate.AddDays(offsetDays);
            return CommandResult<FinanceDateArithmeticResult>.Success(new FinanceDateArithmeticResult("finance.date-add-days", startDate, offsetDays, resultDate).Validate());
        }
        catch (ArgumentOutOfRangeException exception) { return CommandResult<FinanceDateArithmeticResult>.Failure(CommandResultStatus.ValidationFailed, "finance.date.invalid", exception.Message); }
    }

    public CommandResult<FinanceRootCalculationResult> CalculateInternalRatesOfReturn(IReadOnlyList<FinanceCashFlow> cashFlows, FinanceConventionSnapshot conventions, double minimumRate = -0.999, double maximumRate = 10, int samples = 2048)
    {
        try
        {
            if (cashFlows is null || cashFlows.Count < 2) throw new ArgumentException("At least two cash flows are required for an internal-rate calculation."); if (cashFlows.Any(flow => flow is null)) throw new ArgumentException("Cash-flow collections cannot contain null entries."); foreach (var flow in cashFlows) flow.Validate(); ArgumentNullException.ThrowIfNull(conventions); conventions.Validate(); RequirePeriodicCashFlowConvention(conventions);
            if (!double.IsFinite(minimumRate) || !double.IsFinite(maximumRate) || minimumRate <= -1 || minimumRate >= maximumRate) throw new ArgumentException("The IRR search domain is invalid.");
            if (samples < 2 || samples > MaximumRootSamples) throw new ArgumentOutOfRangeException(nameof(samples), $"The IRR search requires between two and {MaximumRootSamples} samples.");
            if (!cashFlows.Any(flow => Real(flow.Value) > 0) || !cashFlows.Any(flow => Real(flow.Value) < 0)) throw new ArgumentException("An IRR requires at least one inflow and one outflow; signs are never silently flipped.");
            double Npv(double candidate) => cashFlows.Sum(flow => Real(flow.Value) / Math.Pow(1 + candidate, flow.Period));
            var roots = new NumericalRootFindingService().FindRoots(Npv, minimumRate, maximumRate, samples, 1e-10).OrderBy(root => root.X).ToArray();
            var values = roots.Select(root => NumericValue.Approximate(root.X)).ToArray(); var residuals = values.Select(value => NumericValue.Approximate(Math.Abs(Npv(value.ApproximateValue)))).ToArray();
            var evidence = new FinanceRootEvidence($"[{minimumRate.ToString("G17", CultureInfo.InvariantCulture)},{maximumRate.ToString("G17", CultureInfo.InvariantCulture)}]", [minimumRate, maximumRate], values, residuals, false, $"shared-numerical-root-finding:samples={samples}");
            return CommandResult<FinanceRootCalculationResult>.Success(new FinanceRootCalculationResult("finance.cash-flow.irr", values, evidence, ["search-limited-domain", "enumeration-not-proven-complete"], [], cashFlows, conventions).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceRootCalculationResult>.Failure(CommandResultStatus.ValidationFailed, "finance.cash-flow.invalid", exception.Message); }
    }

    public CommandResult<FinanceRateConversionResult> ConvertRate(NumericValue sourceRate, FinanceRateConvention sourceConvention, FinanceRateConvention targetConvention, int compoundingPeriodsPerYear)
    {
        try
        {
            if (!Enum.IsDefined(sourceConvention) || !Enum.IsDefined(targetConvention) || compoundingPeriodsPerYear < 1) throw new ArgumentException("Rate conversion conventions are invalid."); var source = Real(sourceRate); var sourceBase = sourceConvention switch { FinanceRateConvention.Periodic => 1 + source, FinanceRateConvention.NominalAnnual => 1 + source / compoundingPeriodsPerYear, FinanceRateConvention.EffectiveAnnual => 1 + source, _ => throw new ArgumentException("Rate convention is unsupported.") }; if (!double.IsFinite(sourceBase) || sourceBase <= 0) throw new ArgumentException("The source accumulation factor must be positive."); double effective = sourceConvention switch { FinanceRateConvention.Periodic => Math.Pow(sourceBase, compoundingPeriodsPerYear) - 1, FinanceRateConvention.NominalAnnual => Math.Pow(sourceBase, compoundingPeriodsPerYear) - 1, FinanceRateConvention.EffectiveAnnual => source, _ => throw new ArgumentException("Rate convention is unsupported.") }; if (!double.IsFinite(effective) || effective <= -1) throw new ArgumentException("The accumulation factor must be positive."); var targetBase = 1 + effective; if (!double.IsFinite(targetBase) || targetBase <= 0) throw new ArgumentException("The target accumulation factor must be positive."); var target = targetConvention switch { FinanceRateConvention.Periodic => Math.Pow(targetBase, 1d / compoundingPeriodsPerYear) - 1, FinanceRateConvention.NominalAnnual => compoundingPeriodsPerYear * (Math.Pow(targetBase, 1d / compoundingPeriodsPerYear) - 1), FinanceRateConvention.EffectiveAnnual => effective, _ => throw new ArgumentException("Rate convention is unsupported.") }; if (!double.IsFinite(target)) throw new ArgumentException("The converted rate is outside the supported finite domain."); return CommandResult<FinanceRateConversionResult>.Success(new FinanceRateConversionResult("finance.rate-conversion", sourceRate, NumericValue.Approximate(target), sourceConvention, targetConvention, compoundingPeriodsPerYear).Validate());
        }
        catch (ArgumentException exception) { return CommandResult<FinanceRateConversionResult>.Failure(CommandResultStatus.ValidationFailed, "finance.rate.invalid", exception.Message); }
    }


    private static CommandResult<FinanceCalculationResult> Success(FinanceCalculationRequest request, string id, string expression, NumericValue value, IReadOnlyList<FinanceVariableRole> inputs, IReadOnlyList<string> warnings)
    {
        var formula = new FinanceFormulaReference(id, expression, inputs).Validate(); var result = new FinanceCalculationResult(request.WorkflowId, formula, value, new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(request.Variables.ToDictionary(pair => pair.Key, pair => pair.Value)), request.Conventions, value.Exactness, warnings) { CashFlows = request.CashFlows?.ToArray() }; return CommandResult<FinanceCalculationResult>.Success(result.Validate());
    }
    private static CommandResult<FinanceCalculationResult> StandaloneResult(string id, string expression, NumericValue value, IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> inputs)
    {
        var formula = new FinanceFormulaReference(id, expression, inputs.Keys.ToArray()).Validate(); var result = new FinanceCalculationResult(id, formula, value, new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(inputs.ToDictionary(pair => pair.Key, pair => pair.Value)), new(), value.Exactness, []); return CommandResult<FinanceCalculationResult>.Success(result.Validate());
    }
    private static IReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding> TypedInputs(params (FinanceVariableRole Role, NumericValue Value, string Unit)[] bindings)
        => new ReadOnlyDictionary<FinanceVariableRole, FinanceVariableBinding>(bindings.ToDictionary(binding => binding.Role, binding => new FinanceVariableBinding(binding.Role, binding.Value, binding.Unit)));
    private static void Require(FinanceCalculationRequest request, string workflow, params FinanceVariableRole[] roles) { if (!string.Equals(request.WorkflowId, workflow, StringComparison.Ordinal)) throw new ArgumentException($"Workflow '{request.WorkflowId}' is not supported by this capability."); foreach (var role in roles) request.Require(role); }

    private static double GrowthValue(double principal, double rate, double frequency, FinanceGrowthModel model, int period) => model switch
    {
        FinanceGrowthModel.Simple => principal * (1 + rate * period),
        FinanceGrowthModel.Discrete => principal * Math.Exp(frequency * period * Log1pAccurate(rate / frequency)),
        FinanceGrowthModel.Continuous => principal * Math.Exp(rate * period),
        _ => throw new ArgumentException("The growth model is invalid.")
    };
    private static FinanceVariableDefinition DefinitionForRole(FinanceVariableRole role) => role switch
    {
        FinanceVariableRole.Principal => new(role, "P", "principal or initial amount", "currency", "workflow-defined cash-flow sign", "period zero"),
        FinanceVariableRole.Rate => new(role, "r", "rate under the selected finance convention", "rate", "signed mathematical rate", "per declared period"),
        FinanceVariableRole.Time => new(role, "t", "elapsed time or payoff period", "time units", "non-negative where required", "elapsed or discrete"),
        FinanceVariableRole.Periods => new(role, "N", "number of periods or useful life", "periods", "non-negative integer where required", "discrete"),
        FinanceVariableRole.PresentValue => new(role, "PV", "present value of a cash flow or investment", "currency", "explicit cash-flow sign", "period zero"),
        FinanceVariableRole.FutureValue => new(role, "FV", "future value, terminal amount, or salvage value", "currency", "workflow-defined cash-flow sign", "terminal period"),
        FinanceVariableRole.Payment => new(role, "PMT", "recurring payment, coupon, or unit cost", "currency per declared unit", "explicit cash-flow sign", "beginning or end per convention"),
        FinanceVariableRole.CompoundingFrequency => new(role, "n", "compounding periods per year", "periods per year", "positive integer", "within the declared year"),
        FinanceVariableRole.CouponRate => new(role, "c", "coupon rate", "rate", "non-negative where required", "per declared year"),
        FinanceVariableRole.GrowthRate => new(role, "g", "growth rate", "rate", "domain-specific signed rate", "per declared period"),
        FinanceVariableRole.DownPayment => new(role, "D", "amount paid before financing", "currency", "non-negative", "period zero"),
        FinanceVariableRole.Quantity => new(role, "q", "quantity or number of units", "units", "non-negative where required", "decision quantity"),
        _ => throw new ArgumentOutOfRangeException(nameof(role))
    };
    private static void RequireEndOfPeriod(FinanceCalculationRequest request)
    {
        if (request.Conventions.PaymentTiming != FinancePaymentTiming.EndOfPeriod) throw new ArgumentException("This workflow supports end-of-period payments only.");
    }
    private static void RequireTiming(FinanceCalculationRequest request, bool due)
    {
        var expected = due ? FinancePaymentTiming.BeginningOfPeriod : FinancePaymentTiming.EndOfPeriod;
        if (request.Conventions.PaymentTiming != expected) throw new ArgumentException("Annuity workflow timing does not match its selected payment timing.");
    }
    private static void RequirePeriodicCashFlowConvention(FinanceConventionSnapshot conventions)
    {
        if (conventions.RateConvention != FinanceRateConvention.Periodic || conventions.CashFlowSign != FinanceCashFlowSignConvention.InflowsPositive || conventions.DayCount != FinanceDayCountConvention.NotApplicable) throw new ArgumentException("This workflow supports periodic rates, inflows positive, and no day-count adjustment.");
    }
    private static void RequirePeriodicRateConvention(FinanceCalculationRequest request)
    {
        if (request.Conventions.RateConvention != FinanceRateConvention.Periodic) throw new ArgumentException("This workflow supports periodic rates only.");
    }
    private static int CalculateThirty360Days(DateOnly first, DateOnly last)
    {
        var firstDay = Math.Min(30, first.Day);
        var lastDay = Math.Min(30, last.Day);
        if (first.Month == 2 && first.Day == DateTime.DaysInMonth(first.Year, first.Month)) firstDay = 30;
        if (last.Month == 2 && last.Day == DateTime.DaysInMonth(last.Year, last.Month)) lastDay = 30;
        return 360 * (last.Year - first.Year) + 30 * (last.Month - first.Month) + lastDay - firstDay;
    }
    /// <summary>log(1 + x) without cancellation for small x: the rounded sum u = 1 + x is corrected by the ratio x / (u - 1).</summary>
    private static double Log1pAccurate(double x)
    {
        var u = 1 + x;
        if (u == 1) return x;
        return Math.Log(u) * (x / (u - 1));
    }
    /// <summary>exp(x) - 1 without cancellation for small x: the rounded exponential u is corrected by x / log(u) (Kahan's form).</summary>
    private static double Expm1Accurate(double x)
    {
        var u = Math.Exp(x);
        if (u == 1) return x;
        if (double.IsPositiveInfinity(u)) return u;
        var um1 = u - 1;
        if (um1 == -1) return -1;
        return um1 * x / Math.Log(u);
    }
    private static void ValidateRequest(FinanceCalculationRequest request) { ArgumentNullException.ThrowIfNull(request); request.Validate(); }
    private static double Real(NumericValue value) { var number = value.ToDouble(); if (!double.IsFinite(number)) throw new ArgumentException("Finance values must be finite."); return number; }
    private static int IntegerPeriods(NumericValue value) { var number = Real(value); if (number < 1 || number > MaximumFinancePeriods || number != Math.Truncate(number)) throw new ArgumentException($"Periods must be a positive integer no greater than {MaximumFinancePeriods}."); return checked((int)number); }
    private static int NonNegativeIntegerPeriods(NumericValue value) { var number = Real(value); if (number < 0 || number > MaximumFinancePeriods || number != Math.Truncate(number)) throw new ArgumentException($"Periods must be a non-negative integer no greater than {MaximumFinancePeriods}."); return checked((int)number); }
    private static MidpointRounding Midpoint(RoundingPolicy policy) => policy switch { RoundingPolicy.ToEven => MidpointRounding.ToEven, RoundingPolicy.AwayFromZero => MidpointRounding.AwayFromZero, RoundingPolicy.TowardZero => MidpointRounding.ToZero, _ => throw new ArgumentOutOfRangeException(nameof(policy)) };
}
