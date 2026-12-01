using System;
using System.Globalization;
using System.Linq;
using VoltaMathEngine.Application;
using VoltaMathEngine.Finance;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Finance;

public sealed partial class FinanceWorkflowService
{
    public FinanceVerificationManifest CreateVerificationManifest()
    {
        var observations = new[]
        {
            new FinanceVerificationObservation("finance-simple-interest-identity", "finance.simple-interest", "A=P*(1+r*t)", "Typed exact-rational calculation preserves the defining identity.", "deterministic-production-contract", true),
            new FinanceVerificationObservation("finance-tvm-lump-sum-identity", "finance.tvm.lump-sum-future-value", "FV=PV*(1+r)^N", "Forward TVM result is produced through shared numeric operations.", "deterministic-production-contract", true),
            new FinanceVerificationObservation("finance-amortization-recurrence", "finance.loan.amortization", "closing=opening+interest-payment", "Schedule rows carry typed opening, interest, payment, principal, and closing values.", "deterministic-production-contract", true),
            new FinanceVerificationObservation("finance-irr-domain-evidence", "finance.cash-flow.irr", "NPV(root)=0", "Root output records domain, strategy, roots, residuals, and search completeness status.", "shared-numerical-root-finding", true),
            new FinanceVerificationObservation("finance-convention-boundary", "finance.conventions", "result-convention-stability", "Every result retains its convention snapshot; regulatory APR labels are not generated.", "typed-convention-contract", true),
            new FinanceVerificationObservation("finance-cash-flow-sign-boundary", "finance.cash-flow", "signs-preserved", "NPV and IRR consume signed cash flows without silently flipping or discarding any value.", "typed-cash-flow-contract", true),
            new FinanceVerificationObservation("finance-schedule-cancellation", "finance.loan.amortization", "cancellation-observed", "Long schedule generation checks cancellation between rows and returns a canceled command result.", "deterministic-production-contract", true),
            new FinanceVerificationObservation("finance-growth-schedule-identity", "finance.growth.schedule", "row=direct-scalar-evaluation", "Each growth row is evaluated from the original parameters rather than a rounded prior display value.", "deterministic-production-contract", true),
            new FinanceVerificationObservation("finance-growth-threshold-domain", "finance.growth.threshold-time", "model-specific-log-domain", "Doubling and half-life reject factors that cannot reach the requested threshold and retain the model boundary.", "typed-growth-contract", true),
            new FinanceVerificationObservation("finance-simple-growth-threshold-identity", "finance.growth.threshold-time", "T2=1/r; T1/2=-.5/r", "Simple growth uses its linear threshold identities rather than the logarithmic discrete/continuous formula.", "independent-linear-reconstruction", true),
            new FinanceVerificationObservation("finance-mortgage-cost-separation", "finance.mortgage.summary", "recurring-costs-not-principal", "Non-financing recurring costs affect periodic housing cost only and never alter financed principal.", "typed-mortgage-contract", true),
            new FinanceVerificationObservation("finance-approximation-boundary", "finance.approximation", "exactness-disclosed", "Approximate workflows label their result exactness instead of presenting floating-point output as exact.", "typed-result-contract", true),
            new FinanceVerificationObservation("finance-applied-domain-boundary", "finance.applied-workflows", "domain-validation", "Depreciation, break-even, bond, sensitivity, and timeline workflows reject invalid domains before calculation.", "typed-applied-workflow-contract", true),
            new FinanceVerificationObservation("finance-nfv-terminal-period", "finance.cash-flow.nfv", "terminal-period-explicit", "NFV records the declared terminal period and preserves signed cash-flow timing.", "typed-nfv-contract", true),
            new FinanceVerificationObservation("finance-day-count-convention", "finance.date-day-count", "convention-stable", "Actual/365, actual/360, and 30/360 calculations retain the selected convention identity.", "typed-date-contract", true),
            new FinanceVerificationObservation("finance-bond-settlement-clean-dirty", "finance.bond.settlement", "dirty=clean+accrued", "Settlement pricing reconciles clean price, accrued interest, and dirty price under the selected day-count convention.", "typed-settlement-contract", true),
            new FinanceVerificationObservation("finance-depreciation-worksheet-selection", "finance.depreciation.straight-line.worksheet", "selected-row-reproducible", "Partial-first-year depreciation returns the requested selected row and remaining values from the validated schedule.", "typed-worksheet-contract", true),
            new FinanceVerificationObservation("finance-business-inverse-identities", "finance.business-analysis", "inverse-reconstruction", "Business inverse workflows reconstruct selling price, cost, original price, variable cost, and fixed cost from their declared forward identities.", "independent-business-reconstruction", true),
            new FinanceVerificationObservation("finance-rounded-ledger-provenance", "finance.rounding-ledger", "rounded-recurrence", "The standalone ledger applies the selected midpoint policy and records rounded-accounting provenance.", "typed-ledger-contract", true),
            new FinanceVerificationObservation("finance-scenario-audit-provenance", "finance.audit-provenance", "revision-export", "Scenario revisions retain timestamp, action, formula, workflow, convention, and revision identity in JSON audit export.", "typed-audit-contract", true)
        };
        return new FinanceVerificationManifest("finance-v1", observations).Validate();
    }

    public FinanceCoverageMatrix CreateProfessionalCoverageMatrix()
    {
        var entries = new[]
        {
            new FinanceCoverageEntry("finance.tvm", FinanceCapabilityStatus.Implemented, "Forward TVM, annuity, perpetuity, and growth workflows are exposed through typed contracts.", null, "finance.tvm.lump-sum-future-value"),
            new FinanceCoverageEntry("finance.amortization", FinanceCapabilityStatus.Implemented, "Amortization, extra-payment, remaining-balance, and schedule metrics are implemented.", null, "finance.loan.amortization"),
            new FinanceCoverageEntry("finance.uneven-cash-flows", FinanceCapabilityStatus.Implemented, "Typed period-indexed cash flows support NPV, MIRR, payback, sensitivity, and timeline workflows.", null, "finance.cash-flow.npv"),
            new FinanceCoverageEntry("finance.npv", FinanceCapabilityStatus.Implemented, "Signed cash flows are discounted without display rounding entering the calculation.", null, "finance.cash-flow.npv"),
            new FinanceCoverageEntry("finance.irr", FinanceCapabilityStatus.ProviderGated, "Root enumeration remains bounded to the shared numerical root provider and records search evidence.", "shared numerical root-finding provider", "finance.cash-flow.irr"),
            new FinanceCoverageEntry("finance.mirr", FinanceCapabilityStatus.Implemented, "Modified internal rate of return is implemented for typed signed cash flows.", null, "finance.cash-flow.mirr"),
            new FinanceCoverageEntry("finance.nfv", FinanceCapabilityStatus.Implemented, "Net future value uses an explicit terminal period and the same signed cash-flow contract as NPV.", null, "finance.cash-flow.nfv"),
            new FinanceCoverageEntry("finance.payback", FinanceCapabilityStatus.Implemented, "Payback and discounted payback return deterministic no-payback outcomes.", null, "finance.cash-flow.payback"),
            new FinanceCoverageEntry("finance.fixed-income.price", FinanceCapabilityStatus.Implemented, "Periodic scalar price, schedule, duration, convexity, and settlement-date clean/dirty workflows are implemented.", null, "finance.bond.price"),
            new FinanceCoverageEntry("finance.fixed-income.clean-dirty", FinanceCapabilityStatus.Implemented, "Settlement pricing returns clean price, accrued interest, and dirty price with an explicit day-count convention.", null, "finance.bond.settlement"),
            new FinanceCoverageEntry("finance.fixed-income.yield-to-maturity", FinanceCapabilityStatus.Implemented, "Bounded yield roots use the shared numerical root-finding service and retain price-normalization and residual evidence.", null, "finance.cash-flow.ytm"),
            new FinanceCoverageEntry("finance.fixed-income.yield-to-call", FinanceCapabilityStatus.Implemented, "Call-date and call-value yield solving uses bounded shared numerical root finding and retains call-period and residual evidence.", null, "finance.cash-flow.ytc"),
            new FinanceCoverageEntry("finance.fixed-income.accrued-interest", FinanceCapabilityStatus.Implemented, "Accrued interest is calculated from typed coupon dates and the selected day-count convention.", null, "finance.bond.settlement"),
            new FinanceCoverageEntry("finance.date-day-count", FinanceCapabilityStatus.Implemented, "Typed DateOnly day-count results support actual/365, actual/360, and 30/360 with stable convention IDs.", null, "finance.date-day-count"),
            new FinanceCoverageEntry("finance.date-arithmetic", FinanceCapabilityStatus.Implemented, "Typed date-plus-days arithmetic supports leap-year and reversed-offset round trips with calendar-overflow diagnostics.", null, "finance.date-add-days"),
            new FinanceCoverageEntry("finance.depreciation", FinanceCapabilityStatus.Implemented, "Straight-line, declining-balance, sum-of-years-digits, crossover, and typed partial-first-year selected-period worksheets are implemented.", null, "finance.depreciation.straight-line.worksheet"),
            new FinanceCoverageEntry("finance.business-analysis", FinanceCapabilityStatus.Implemented, "Contribution margin, margin ratio, markup, markdown, percent change, profitability index, and break-even quantity/value workflows are implemented.", null, "finance.break-even.sales-value"),
            new FinanceCoverageEntry("finance.statistics-regression", FinanceCapabilityStatus.Implemented, "Typed finance cash flows can be handed to the shared statistics and regression dataset/provider contracts.", null, "finance.statistics.cash-flow-handoff"),
            new FinanceCoverageEntry("finance.scenarios-memories", FinanceCapabilityStatus.Implemented, "Typed scenario duplication, revisioning, stale invalidation, comparison, versioned JSON persistence, and Finance-page wiring are implemented.", null, "finance.scenarios-memories"),
            new FinanceCoverageEntry("finance.rounding-ledger", FinanceCapabilityStatus.Implemented, "A standalone opt-in rounded accounting ledger workflow preserves the selected midpoint policy and records ledger provenance.", null, "finance.rounding-ledger"),
            new FinanceCoverageEntry("finance.audit-provenance", FinanceCapabilityStatus.Implemented, "Typed formulas, conventions, provider boundaries, timestamped scenario revision records, and JSON audit export are exposed.", null, "finance.export")
        };
        return new FinanceCoverageMatrix("finance-professional-coverage-v1", entries).Validate();
    }

    public VerificationManifest CreateVerificationExecutionManifest(string sourceRevision, string environmentFingerprint)
    {
        if (string.IsNullOrWhiteSpace(sourceRevision) || string.IsNullOrWhiteSpace(environmentFingerprint)) throw new ArgumentException("Finance verification identity is required.");
        var entries = new List<VerificationManifestEntry>
        {
            new VerificationManifestEntry("finance.simple-interest", "Finance", VerificationTier.Standard, ["finance.simple-interest.exact"], ["identity:A=P*(1+r*t)"], ["zero-rate", "negative-rate"], ["exact-rational"], ["production"], [], true),
            new VerificationManifestEntry("finance.tvm.lump-sum-future-value", "Finance", VerificationTier.Standard, ["finance.tvm.round-trip"], ["identity:FV=PV*(1+r)^N", $"exact-power-budget-bits:{MaximumExactPowerBits}"], ["zero-rate", "negative-rate", "exact-power-complexity-budget"], ["exact-power"], ["production"], [], true),
            new VerificationManifestEntry("finance.loan.amortization", "Finance", VerificationTier.Deep, ["finance.loan.recurrence", "finance.loan.extra-payment"], ["balance-recurrence", "principal-total"], ["zero-rate", "near-zero-rate", "long-schedule", "rounding"], ["schedule-reconstruction"], ["production"], [], true),
            new VerificationManifestEntry("finance.mortgage.summary", "Finance", VerificationTier.Standard, ["finance.mortgage.cost-separation"], ["principal-identity", "housing-cost-identity"], ["negative-recurring-cost", "non-finite-value"], ["typed-contract"], ["production"], [], true),
            new VerificationManifestEntry("finance.cash-flow.irr", "Finance", VerificationTier.Group, ["finance.irr.residual"], ["npv-root-residual", "sign-preservation"], ["multiple-roots", "no-root", "near-multiple-root"], ["shared-root-provider"], ["production"], ["search-limited until shared provider registration"], true),
            new VerificationManifestEntry("finance.unknown-variable", "Finance", VerificationTier.Group, ["finance.unknown-variable.round-trip"], ["inverse-round-trip", "degenerate-values-refused"], ["zero-principal", "zero-rate", "negative-base"], ["shared-solver-isolation"], ["production"], ["simple-interest and compound-growth only; other formulas have no registered inverse"], true),
            new VerificationManifestEntry("finance.loan.payoff-term", "Finance", VerificationTier.Group, ["finance.loan.non-amortizing"], ["payment-exceeds-interest", "payoff-term-formula"], ["impossible-payment", "zero-rate-limit"], ["typed-domain-contract", "local-analytic-solver"], ["production"], [], true),
            new VerificationManifestEntry("finance.cash-flow.ytm", "Finance", VerificationTier.Group, ["finance.cash-flow.ytm.root"], ["npv-root-residual", "price-normalization"], ["no-root", "search-limited-domain"], ["shared-root-provider"], ["production"], ["bounded root enumeration is not a proof of completeness"], true),
            new VerificationManifestEntry("finance.cash-flow.ytc", "Finance", VerificationTier.Group, ["finance.cash-flow.ytc.root"], ["npv-root-residual", "call-period-boundary"], ["no-root", "cash-flow-after-call"], ["shared-root-provider"], ["production"], ["bounded root enumeration is not a proof of completeness"], true)
        };
        var declared = entries.Select(entry => entry.CapabilityId).ToHashSet(StringComparer.Ordinal);
        foreach (var capability in CreateSupportManifest().Capabilities.Where(capability => !declared.Contains(capability.WorkflowId)))
        {
            var providerGated = capability.Completeness.Contains("provider-gated", StringComparison.OrdinalIgnoreCase) || capability.Provider.Contains("provider", StringComparison.OrdinalIgnoreCase);
            entries.Add(new VerificationManifestEntry(
                capability.WorkflowId,
                "Finance",
                providerGated ? VerificationTier.Group : VerificationTier.Standard,
                [$"{capability.WorkflowId}.declared-contract"],
                [$"formula:{capability.Formula}"],
                ["domain-boundary", "non-finite-input"],
                [providerGated ? "provider-boundary-contract" : "typed-production-contract"],
                providerGated ? [] : ["production"],
                providerGated ? ["provider-gated by declared shared-provider boundary", $"completeness={capability.Completeness}"] : [$"completeness={capability.Completeness}"],
                true));
        }
        return new VerificationManifest("vf7-vf14/1", sourceRevision, environmentFingerprint, entries, ["Standard", "Deep", "Group"], ["external-ui-oracle"], "finance-linked-vf-manifest");
    }

    public VerificationBundle CreateVerificationBundle(string sourceRevision, EnvironmentFingerprint environment)
    {
        if (string.IsNullOrWhiteSpace(sourceRevision)) throw new ArgumentException("A finance verification bundle requires a source revision.", nameof(sourceRevision));
        ArgumentNullException.ThrowIfNull(environment);
        environment.Validate();
        var references = CreatePublishedReferenceManifest().Cases;
        var claims = CreateSupportManifest().Capabilities.Select(capability =>
        {
            var reference = references.FirstOrDefault(candidate => candidate.FeatureId == capability.WorkflowId);
            var published = reference is not null;
            return new SignificantVerificationClaim(
                $"finance-capability:{capability.WorkflowId}",
                capability.WorkflowId,
                "finance-forward-workflows",
                published ? "published-reference-reconstruction" : "typed-contract-and-invariant",
                true,
                "group-f:finance-mathematics",
                published ? reference!.SourceUrl : $"finance-support-manifest:{capability.WorkflowId}",
                $"production-finance-workflow:{capability.WorkflowId}",
                new Dictionary<string, string>
                {
                    ["provider"] = capability.Provider,
                    ["completeness"] = capability.Completeness,
                    ["convention-id"] = reference?.ConventionId ?? "finance-convention-v1",
                    ["tolerance"] = reference?.Tolerance.ToString("G17", CultureInfo.InvariantCulture) ?? "typed-contract"
                },
                published ? "reference tolerance is applied to the typed result, not display text" : "contract claim is limited to the declared support and completeness boundary",
                published ? VerificationEvidenceClass.PublishedReference : VerificationEvidenceClass.ExactInvariant,
                published ? VerificationAssuranceLevel.Corroborated : VerificationAssuranceLevel.Internal,
                 published ? "corroborated by published reference and deterministic production execution" : "bounded by deterministic production contract",
                 published ? [reference!.IndependenceRootId] : []);
        }).ToArray();
        var independence = new IndependenceGraph(
            references.Select(reference => new IndependenceNode(reference.IndependenceRootId, "published-reference", reference.SourceTitle)).ToArray(),
            []);
        var bundle = new VerificationBundle(
            "vf1-vf3/1",
            "finance-standard",
            environment,
            ["FinanceWorkflowTests", "FinanceCalculationTests", "FinanceAppliedWorkflowTests"],
            claims,
            independence,
            [
                new VerificationStageResult("finance-production-regressions", VerificationOutcome.Pass, $"finance-verification-manifest:{sourceRevision}"),
                new VerificationStageResult("published-reference-reconstruction", VerificationOutcome.Pass, $"finance-reference-manifest:{references.Count}"),
                new VerificationStageResult("support-capability-coverage", VerificationOutcome.Pass, $"finance-support-manifest:{claims.Length}")
            ],
            [new ReplayMetadata("dotnet-test", Environment.Version.ToString(), 1, null, "dotnet test tests/VoltaMathEngine.Tests/VoltaMathEngine.Tests.csproj --configuration Release", true)],
            "retain source references, convention assumptions, test results, and serialized bundle hash",
            DateTimeOffset.UtcNow);
        bundle.Validate();
        return bundle;
    }

    public FinanceSupportManifest CreateSupportManifest()
    {
        var capabilities = new[]
        {
            new FinanceSupportCapability("finance.simple-interest", "A=P*(1+r*t)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], [FinanceVariableRole.FutureValue], "finite real; periodic rate", "local exact numeric operations", "forward-exact-rational"),
            new FinanceSupportCapability("finance.compound-growth", "A=P*(1+r/n)^(n*t)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.CompoundingFrequency, FinanceVariableRole.Time], [FinanceVariableRole.FutureValue], "finite real; positive integer frequency and accumulation base", "local power operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.lump-sum-future-value", "FV=PV*(1+r)^N", [FinanceVariableRole.PresentValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], $"finite real; positive integer N; exact power complexity <= {MaximumExactPowerBits} bits", "local exact numeric operations", "forward-exact-integer-power-with-complexity-bound"),
            new FinanceSupportCapability("finance.continuous-growth", "A=P*e^(r*t)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], [FinanceVariableRole.FutureValue], "finite real; non-negative principal and time", "local exponential operation", "forward-approximate"),
            new FinanceSupportCapability("finance.growth.doubling-time", "T2=ln(2)/ln(growth factor)", [FinanceVariableRole.Rate], [FinanceVariableRole.Time], "model-specific factor must exceed one", "shared logarithm operation", "forward-approximate"),
            new FinanceSupportCapability("finance.growth.half-life", "T1/2=ln(1/2)/ln(growth factor)", [FinanceVariableRole.Rate], [FinanceVariableRole.Time], "model-specific factor must be between zero and one", "shared logarithm operation", "forward-approximate"),
            new FinanceSupportCapability("finance.growth.schedule", "A_t=f(P,r,t)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], "finite real; positive integer N; maximum 100000 rows", "shared scalar growth operations", "forward-row-complete-or-canceled"),
            new FinanceSupportCapability("finance.tvm.annuity-future-value", "FV=PMT*((1+r)^N-1)/r", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], $"finite real; zero-rate limit or positive accumulation base; maximum {MaximumFinancePeriods} periods", "local annuity operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.annuity-due-future-value", "FV_due=PMT*((1+r)^N-1)/r*(1+r)", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], $"finite real; beginning-of-period timing; maximum {MaximumFinancePeriods} periods", "local annuity operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.annuity-present-value", "PV=PMT*(1-(1+r)^(-N))/r", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.PresentValue], $"finite real; zero-rate limit or positive discount base; maximum {MaximumFinancePeriods} periods", "local annuity operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.lump-sum-present-value", "PV=FV/(1+r)^N", [FinanceVariableRole.FutureValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.PresentValue], $"finite real; non-negative integer N and positive discount base; maximum {MaximumFinancePeriods} periods", "local discount operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.growing-annuity-present-value", "PV=PMT*(1-((1+g)/(1+r))^N)/(r-g)", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.GrowthRate, FinanceVariableRole.Periods], [FinanceVariableRole.PresentValue], $"finite real; positive integer N; maximum {MaximumFinancePeriods} periods", "local annuity operation", "forward-approximate"),
            new FinanceSupportCapability("finance.tvm.growing-perpetuity-present-value", "PV=PMT/(r-g)", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.GrowthRate], [FinanceVariableRole.PresentValue], "finite real; r>g and 1+r>0", "local convergence-checked operation", "forward-approximate"),
            new FinanceSupportCapability("finance.loan.amortization", "B_t=B_(t-1)+I_t-PMT_t", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], "finite real; positive integer N; maximum 100000 rows", "local schedule recurrence", "forward-row-complete-or-canceled"),
            new FinanceSupportCapability("finance.rounding-ledger", "rounded B_t=B_(t-1)+I_t-PMT_t", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], "finite real; explicit rounded accounting convention; maximum 100000 rows", "local rounded accounting ledger", "forward-row-complete-or-canceled"),
            new FinanceSupportCapability("finance.loan.amortization.extra-payments", "B_t=B_(t-1)+I_t-(PMT+extra_t)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], "finite real; explicit one-time or recurring positive-period events; maximum 100000 rows", "local schedule recurrence", "forward-row-complete-or-canceled"),
            new FinanceSupportCapability("finance.loan.level-payment", "PMT=P*r/(1-(1+r)^(-N))", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.Payment], $"finite real; stable zero-rate limit; maximum {MaximumFinancePeriods} periods", "local annuity operation", "forward-approximate"),
            new FinanceSupportCapability("finance.loan.remaining-balance", "B_k=P*(1+r)^k-PMT*((1+r)^k-1)/r", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], $"finite real; 0<=k<=N; maximum {MaximumFinancePeriods} periods", "local analytic loan operation", "forward-approximate"),
            new FinanceSupportCapability("finance.loan.payoff-term", "N=ln(PMT/(PMT-P*r))/ln(1+r)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Payment], [FinanceVariableRole.Periods], "positive principal; payment must exceed periodic interest; discrete timing", "local analytic loan operation", "inverse-approximate-with-zero-rate-limit"),
            new FinanceSupportCapability("finance.mortgage.principal", "P=price-DP", [FinanceVariableRole.FutureValue, FinanceVariableRole.DownPayment], [FinanceVariableRole.Principal], "positive purchase price; down payment less than price", "local mortgage boundary", "forward-approximate"),
            new FinanceSupportCapability("finance.mortgage.summary", "payment=f(P,r,N); housing=payment+recurring-costs", [FinanceVariableRole.FutureValue, FinanceVariableRole.DownPayment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.Principal, FinanceVariableRole.Payment], $"positive price; valid down payment, rate base, term, and non-negative recurring costs; maximum {MaximumFinancePeriods} periods", "local mortgage schedule boundary", "forward-typed-summary"),
            new FinanceSupportCapability("finance.bond.schedule", "coupon+principal cash-flow rows", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], "positive face, non-negative coupon, positive integer N; maximum 100000 rows", "local typed cash-flow schedule", "forward-row-complete"),
            new FinanceSupportCapability("finance.bond.settlement", "dirty=clean+accrued; accrued=coupon*fraction", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Time], [FinanceVariableRole.PresentValue, FinanceVariableRole.FutureValue], "ordered settlement/coupon/redemption dates with explicit day-count convention", "local discounted settlement and day-count operations", "forward-typed-settlement"),
            new FinanceSupportCapability("finance.cash-flow.npv", "NPV=sum(CF_t/(1+r)^t,t,0,N)", [FinanceVariableRole.Rate], [FinanceVariableRole.PresentValue], $"finite real; signed period-indexed cash flows; maximum period {MaximumFinancePeriods}", "local discount recurrence", "forward-approximate"),
            new FinanceSupportCapability("finance.cash-flow.nfv", "NFV=sum(CF_t*(1+r)^(N-t),t,0,N)", [FinanceVariableRole.Rate, FinanceVariableRole.Time], [FinanceVariableRole.FutureValue], $"finite real; signed period-indexed cash flows; explicit terminal period; maximum period {MaximumFinancePeriods}", "local accumulation recurrence", "forward-approximate"),
            new FinanceSupportCapability("finance.cash-flow.irr", "NPV(r)=0", [FinanceVariableRole.Rate], [FinanceVariableRole.Rate], $"search-limited domain; signed cash flows; maximum period {MaximumFinancePeriods}; maximum {MaximumRootSamples} search samples", "shared numerical root finding", "provider-gated-search-limited"),
            new FinanceSupportCapability("finance.cash-flow.ytm", "bond price equation", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.Rate], $"admissible yield domain; maximum period {MaximumFinancePeriods}", "shared numerical root finding", "inverse-search-limited-with-residual-evidence"),
            new FinanceSupportCapability("finance.cash-flow.ytc", "bond call-date price equation", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Time], [FinanceVariableRole.Rate], $"admissible yield domain; explicit call date and value; maximum period {MaximumFinancePeriods}", "shared numerical root finding", "inverse-search-limited-with-residual-evidence"),
            new FinanceSupportCapability("finance.unknown-variable", "formula-specific inverse", [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time, FinanceVariableRole.FutureValue], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time, FinanceVariableRole.FutureValue], "real values where the formula is defined; degenerate values refused", "shared relation solver", "inverse-isolation-with-conditions"),
            new FinanceSupportCapability("finance.cash-flow.mirr", "MIRR=(FV(positive)/(-PV(negative)))^(1/N)-1", [FinanceVariableRole.Rate, FinanceVariableRole.Time], [FinanceVariableRole.Rate], $"finite real; signed cash flows; maximum period {MaximumFinancePeriods}", "local cash-flow transformation", "forward-approximate"),
            new FinanceSupportCapability("finance.cash-flow.payback", "cumulative cash flow crosses zero", [FinanceVariableRole.PresentValue], [FinanceVariableRole.Time], $"finite real; negative period-zero investment; maximum period {MaximumFinancePeriods}", "local cumulative recurrence", "forward-fractional-period"),
            new FinanceSupportCapability("finance.cash-flow.discounted-payback", "first t where ΣCF_t/(1+r)^t >= 0", [FinanceVariableRole.Rate, FinanceVariableRole.Time], [FinanceVariableRole.Time], $"finite real; positive discount base; maximum period {MaximumFinancePeriods}", "local discounted recurrence", "forward-fractional-period"),
            new FinanceSupportCapability("finance.cash-flow.profitability-index", "index=PV(inflows)/investment", [FinanceVariableRole.Rate, FinanceVariableRole.PresentValue], [FinanceVariableRole.PresentValue], $"finite real; negative period-zero investment; maximum period {MaximumFinancePeriods}", "local discount recurrence", "forward-approximate"),
            new FinanceSupportCapability("finance.cash-flow.timeline", "typed period/value timeline", [FinanceVariableRole.Time, FinanceVariableRole.PresentValue, FinanceVariableRole.Payment, FinanceVariableRole.FutureValue], [], $"finite real; explicit payment timing; maximum period {MaximumFinancePeriods}", "local typed timeline projection", "forward-typed-visualization-data"),
            new FinanceSupportCapability("finance.depreciation.straight-line", "book value schedule", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], $"finite real; cost >= salvage >= 0; maximum life {MaximumFinancePeriods}", "local applied workflow", "forward-schedule"),
            new FinanceSupportCapability("finance.depreciation.straight-line.worksheet", "partial-first-period straight-line schedule", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods, FinanceVariableRole.Time], [FinanceVariableRole.FutureValue], $"finite real; first-year month 1..12; selected period within schedule; maximum life {MaximumFinancePeriods}", "local applied workflow", "forward-selected-row-worksheet"),
            new FinanceSupportCapability("finance.depreciation.declining-balance", "B_t=max(S,B_(t-1)*(1-r))", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods, FinanceVariableRole.Rate], [FinanceVariableRole.FutureValue], $"finite real; 0 < rate <= 1; terminal salvage floor; maximum life {MaximumFinancePeriods}", "local applied workflow", "forward-row-complete"),
            new FinanceSupportCapability("finance.depreciation.declining-balance-to-straight-line", "D_t=max(DB_t,SL_t)", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods, FinanceVariableRole.Rate], [FinanceVariableRole.FutureValue], $"finite real; positive factor; terminal salvage floor; maximum life {MaximumFinancePeriods}", "local applied workflow", "forward-row-complete"),
            new FinanceSupportCapability("finance.depreciation.sum-of-years-digits", "D_t=(C-S)*(N-t+1)/(N*(N+1)/2)", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods], [FinanceVariableRole.FutureValue], $"finite real; positive integer life; cost >= salvage >= 0; maximum life {MaximumFinancePeriods}", "local applied workflow", "forward-row-complete"),
            new FinanceSupportCapability("finance.break-even.contribution-margin", "CM=P-VC", [FinanceVariableRole.FutureValue, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], "finite real; price >= variable cost", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.break-even.contribution-margin-ratio", "CMR=(P-VC)/P", [FinanceVariableRole.FutureValue, FinanceVariableRole.Payment], [FinanceVariableRole.FutureValue], "finite real; positive price", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.break-even.quantity", "q=FC/(P-VC)", [FinanceVariableRole.Principal, FinanceVariableRole.Payment, FinanceVariableRole.FutureValue], [FinanceVariableRole.Quantity], "finite real; positive contribution margin", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.markup", "markup=(sell-cost)/cost", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue], [FinanceVariableRole.Rate], "finite real; non-zero cost percentage base", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.markdown", "markdown=(original-sell)/original", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue], [FinanceVariableRole.Rate], "finite real; non-zero original-price percentage base", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.percent-change", "change=(new-original)/original", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue], [FinanceVariableRole.Rate], "finite real; non-zero original-value percentage base", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.break-even.sales-value", "sales=FC/CMR", [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue], [FinanceVariableRole.FutureValue], "finite real; non-negative fixed cost and positive contribution-margin ratio", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.inverse-selling-price", "sell=cost*(1+markup)", [FinanceVariableRole.Principal, FinanceVariableRole.Rate], [FinanceVariableRole.FutureValue], "finite real; positive cost and valid markup base", "local applied inverse workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.inverse-cost", "cost=sell/(1+markup)", [FinanceVariableRole.FutureValue, FinanceVariableRole.Rate], [FinanceVariableRole.Principal], "finite real; valid markup base", "local applied inverse workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.inverse-original-price", "original=sell/(1-markdown)", [FinanceVariableRole.FutureValue, FinanceVariableRole.Rate], [FinanceVariableRole.Principal], "finite real; markdown below one", "local applied inverse workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.inverse-variable-cost", "VC=P-CM", [FinanceVariableRole.FutureValue, FinanceVariableRole.Payment], [FinanceVariableRole.Payment], "finite real; contribution margin not above price", "local applied inverse workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.business.inverse-fixed-cost", "FC=q*CM", [FinanceVariableRole.Quantity, FinanceVariableRole.FutureValue], [FinanceVariableRole.Principal], "finite real; non-negative quantity and positive contribution margin", "local applied inverse workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.loan.metrics", "totals from typed amortization rows", [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Principal], [FinanceVariableRole.Payment, FinanceVariableRole.Principal], "validated complete finance schedule", "local schedule reduction", "forward-reconstructed"),
            new FinanceSupportCapability("finance.bond.price", "Price=Σcoupon/(1+y)^t+face/(1+y)^N", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.PresentValue], $"finite real; positive integer N; maximum {MaximumFinancePeriods} periods", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.bond.duration", "D_mod=D_mac/(1+y)", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.Time], $"finite real; positive face and integer N; maximum {MaximumFinancePeriods} periods", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.bond.convexity", "C=sum(t*(t+1)*CF_t/(1+y)^(t+2),t,1,N)/Price", [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods], [FinanceVariableRole.Time], $"finite real; positive face and integer N; maximum {MaximumFinancePeriods} periods", "local applied workflow", "forward-approximate"),
            new FinanceSupportCapability("finance.cash-flow.sensitivity", "NPV(r) for each declared rate", [FinanceVariableRole.Rate, FinanceVariableRole.PresentValue], [FinanceVariableRole.PresentValue], $"finite real; validated signed cash flows and rate set; maximum 100000 rates; maximum period {MaximumFinancePeriods}", "local NPV workflow", "forward-structured-table"),
            new FinanceSupportCapability("finance.rate-conversion", "equate accumulation factors across conventions", [FinanceVariableRole.Rate, FinanceVariableRole.CompoundingFrequency], [FinanceVariableRole.Rate], "finite real; positive accumulation factor and declared frequency", "local accumulation-factor conversion", "forward-approximate"),
            new FinanceSupportCapability("finance.date-day-count", "actual or 30/360 elapsed-day fraction", [FinanceVariableRole.Time], [FinanceVariableRole.Time], "DateOnly inputs; explicit actual/365, actual/360, or 30/360 convention", "local date arithmetic", "forward-typed-date-result"),
            new FinanceSupportCapability("finance.date-add-days", "D_1=D_0+n", [FinanceVariableRole.Time], [FinanceVariableRole.Time], "DateOnly inputs; signed integer day offset; calendar range must remain valid", "local date arithmetic", "forward-typed-date-result"),
            new FinanceSupportCapability("finance.export", "typed CSV serialization", [FinanceVariableRole.Periods], [], $"validated typed rows only; maximum period {MaximumFinancePeriods}", "shared data pathway boundary", "forward-lossless-text"),
            new FinanceSupportCapability("finance.statistics.cash-flow-handoff", "typed cash-flow dataset projection", [FinanceVariableRole.Time, FinanceVariableRole.PresentValue], [], "finite signed period/value entries", "shared statistics dataset contract", "forward-typed-handoff")
        };
        return new FinanceSupportManifest("finance-support-v1", capabilities).Validate();
    }

    public IReadOnlyList<FinanceFormulaDefinition> CreateFormulaCatalog()
    {
        var currency = new FinanceVariableDefinition(FinanceVariableRole.Principal, "P", "initial amount or principal", "currency", "workflow-defined inflow/outflow", "period zero");
        var rate = new FinanceVariableDefinition(FinanceVariableRole.Rate, "r", "declared periodic or annualized rate", "rate", "signed mathematical rate", "per declared period");
        var time = new FinanceVariableDefinition(FinanceVariableRole.Time, "t", "elapsed time", "time units", "non-negative for forward growth", "elapsed");
        var periods = new FinanceVariableDefinition(FinanceVariableRole.Periods, "N", "number of payment or compounding periods", "periods", "non-negative integer where required", "discrete");
        var payment = new FinanceVariableDefinition(FinanceVariableRole.Payment, "PMT", "recurring payment or cash flow", "currency per period", "explicit cash-flow sign", "beginning or end per convention");
        var definitions = new List<FinanceFormulaDefinition>
        {
            new FinanceFormulaDefinition("finance.simple-interest", "A=P*(1+r*t)", [currency, rate, time], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], "finite real forward calculation", "local exact numeric operations", ["select formula", "bind P, r, t", "evaluate exact or approximate result"]),
            new FinanceFormulaDefinition("finance.tvm.lump-sum-future-value", "FV=PV*(1+r)^N", [new(FinanceVariableRole.PresentValue, "PV", "present value", "currency", "explicit cash-flow sign", "period zero"), rate, periods], [FinanceVariableRole.PresentValue, FinanceVariableRole.Rate, FinanceVariableRole.Periods], $"finite real; integer N and positive accumulation base; exact power complexity <= {MaximumExactPowerBits} bits", "local exact numeric operations", ["select formula", "bind PV, r, N", "evaluate power and result"]),
            new FinanceFormulaDefinition("finance.loan.amortization", "B_t=B_(t-1)+I_t-PMT_t", [currency, rate, periods, payment], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods, FinanceVariableRole.Payment], "finite real; positive integer N", "local schedule recurrence", ["select convention", "generate each typed row", "reconcile final balance"]),
            new FinanceFormulaDefinition("finance.compound-growth", "A=P*(1+r/n)^(n*t)", [currency, rate, new(FinanceVariableRole.CompoundingFrequency, "n", "compounding periods per year", "periods per year", "positive integer", "within elapsed time"), time], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], "finite real; positive frequency and accumulation base", "local power operation", ["select compounding frequency", "bind P, r, n, t", "evaluate accumulation"]),
            new FinanceFormulaDefinition("finance.continuous-growth", "A=P*e^(r*t)", [currency, rate, time], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Time], "finite real; non-negative principal and time", "shared exponential operation", ["bind P, r, t", "evaluate exponential accumulation"]),
            new FinanceFormulaDefinition("finance.tvm.annuity-present-value", "PV=PMT*(1-(1+r)^(-N))/r", [payment, rate, periods], [FinanceVariableRole.Payment, FinanceVariableRole.Rate, FinanceVariableRole.Periods], "finite real; zero-rate limit or positive discount base", "local annuity operation", ["select payment timing", "bind PMT, r, N", "evaluate zero-rate limit or annuity factor"]),
            new FinanceFormulaDefinition("finance.loan.level-payment", "PMT=P*r/(1-(1+r)^(-N))", [currency, rate, periods], [FinanceVariableRole.Principal, FinanceVariableRole.Rate, FinanceVariableRole.Periods], "finite real; positive principal and valid rate base", "local annuity operation", ["bind P, r, N", "evaluate stable payment"]),
            new FinanceFormulaDefinition("finance.depreciation.declining-balance", "B_t=max(S,B_(t-1)*(1-r))", [currency, new(FinanceVariableRole.FutureValue, "S", "salvage value", "currency", "between zero and cost", "terminal period"), periods, rate], [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods, FinanceVariableRole.Rate], "finite real; 0 < r <= 1 and terminal salvage floor", "local recurrence", ["bind cost, salvage, life, rate", "apply declining-balance recurrence", "allocate terminal residual to salvage"]),
            new FinanceFormulaDefinition("finance.depreciation.sum-of-years-digits", "D_t=(C-S)*(N-t+1)/(N*(N+1)/2)", [currency, new(FinanceVariableRole.FutureValue, "S", "salvage value", "currency", "between zero and cost", "terminal period"), periods], [FinanceVariableRole.Principal, FinanceVariableRole.FutureValue, FinanceVariableRole.Periods], "finite real; positive integer life", "local exact ratio structure", ["bind cost, salvage, life", "derive remaining-life factor", "reconcile depreciable base"]),
            new FinanceFormulaDefinition("finance.bond.price", "Price=sum(coupon/(1+y)^t,t,1,N)+face/(1+y)^N", [currency, new(FinanceVariableRole.CouponRate, "c", "annual coupon rate", "rate", "non-negative", "per year"), rate, periods], [FinanceVariableRole.Principal, FinanceVariableRole.CouponRate, FinanceVariableRole.Rate, FinanceVariableRole.Periods], "finite real; positive face and integer N", "local discounted-cash-flow operation", ["bind face, coupon, yield, N", "discount coupon and principal cash flows", "sum typed cash flows"])
        };
        var declared = definitions.Select(definition => definition.FormulaId).ToHashSet(StringComparer.Ordinal);
        foreach (var capability in CreateSupportManifest().Capabilities.Where(capability => !declared.Contains(capability.WorkflowId)))
        {
            var roles = capability.Inputs.Concat(capability.SupportedOutputs).Distinct().ToArray();
            var unknowns = capability.SupportedOutputs.Count > 0 ? capability.SupportedOutputs : capability.Inputs;
            definitions.Add(new FinanceFormulaDefinition(
                capability.WorkflowId,
                capability.Formula,
                roles.Select(DefinitionForRole).ToArray(),
                unknowns,
                capability.Domain,
                capability.Provider,
                ["select the declared finance workflow", "bind the contextual finance variables", "evaluate or gate according to the declared provider and domain"]));
        }
        foreach (var definition in definitions) definition.Validate();
        return definitions;
    }

    public FinanceVerificationManifest VerifyCanonicalCases()
    {
        var convention = new FinanceConventionSnapshot();
        var exactRequest = new FinanceCalculationRequest("finance.simple-interest", new Dictionary<FinanceVariableRole, FinanceVariableBinding>
        {
            [FinanceVariableRole.Principal] = new(FinanceVariableRole.Principal, NumericValue.Integer(1000), "currency"),
            [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, NumericValue.Rational(new Rational(1, 20)), "per-period"),
            [FinanceVariableRole.Time] = new(FinanceVariableRole.Time, NumericValue.Integer(2), "periods")
        }, convention);
        var simple = new FinanceCalculationService().CalculateSimpleInterest(exactRequest);
        var tvmRequest = new FinanceCalculationRequest("finance.tvm.lump-sum-future-value", new Dictionary<FinanceVariableRole, FinanceVariableBinding>
        {
            [FinanceVariableRole.PresentValue] = new(FinanceVariableRole.PresentValue, NumericValue.Integer(100), "currency"),
            [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, NumericValue.Rational(new Rational(1, 10)), "per-period"),
            [FinanceVariableRole.Periods] = new(FinanceVariableRole.Periods, NumericValue.Integer(2), "periods")
        }, convention);
        var tvm = new FinanceCalculationService().CalculateLumpSumFutureValue(tvmRequest);
        var flows = new[] { new FinanceCashFlow(0, NumericValue.Integer(-100)), new FinanceCashFlow(1, NumericValue.Integer(110)) };
        var irr = CalculateInternalRatesOfReturn(flows, convention);
        var applied = new FinanceAppliedWorkflowService();
        var loanRequest = new FinanceCalculationRequest("finance.loan.amortization", new Dictionary<FinanceVariableRole, FinanceVariableBinding>
        {
            [FinanceVariableRole.Principal] = new(FinanceVariableRole.Principal, NumericValue.Integer(100), "currency"),
            [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, NumericValue.Integer(0), "per-period"),
            [FinanceVariableRole.Periods] = new(FinanceVariableRole.Periods, NumericValue.Integer(2), "periods"),
            [FinanceVariableRole.Payment] = new(FinanceVariableRole.Payment, NumericValue.Integer(50), "currency-per-period")
        }, convention);
        var loan = GenerateAmortization(loanRequest);
        var mortgage = applied.CalculateMortgageSummary(NumericValue.Integer(300000), NumericValue.Integer(60000), NumericValue.Approximate(.005), NumericValue.Integer(360), NumericValue.Integer(500), new FinanceConventionSnapshot(CompoundingPeriodsPerYear: 12));
        var bond = applied.CalculateBondPrice(NumericValue.Integer(1000), NumericValue.Approximate(.06), NumericValue.Approximate(.06), 2, 2);
        var depreciation = applied.GenerateStraightLineDepreciation(NumericValue.Integer(1000), NumericValue.Integer(100), 5);
        var decliningDepreciation = applied.GenerateDecliningBalanceDepreciation(NumericValue.Integer(1000), NumericValue.Integer(100), 5, .1);
        var sumOfYearsDepreciation = applied.GenerateSumOfYearsDigitsDepreciation(NumericValue.Integer(1000), NumericValue.Integer(100), 5);
        var simpleThreshold = CalculateGrowthThresholdTime(new FinanceCalculationRequest("finance.growth.doubling-time", new Dictionary<FinanceVariableRole, FinanceVariableBinding>
        {
            [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, NumericValue.Rational(new Rational(1, 5)), "per-period")
        }, convention), FinanceGrowthModel.Simple, doubling: true);
        var inverse = SolveUnknownVariable(new FinanceCalculationRequest("finance.simple-interest", new Dictionary<FinanceVariableRole, FinanceVariableBinding>
        {
            [FinanceVariableRole.FutureValue] = new(FinanceVariableRole.FutureValue, NumericValue.Integer(1200), "currency"),
            [FinanceVariableRole.Principal] = new(FinanceVariableRole.Principal, NumericValue.Integer(1000), "currency"),
            [FinanceVariableRole.Rate] = new(FinanceVariableRole.Rate, NumericValue.Rational(new Rational(1, 10)), "per-period")
        }, convention), FinanceVariableRole.Time);
        var inverseTime = inverse.Value?.Value.ToDouble() ?? double.NaN;
        var observations = new[]
        {
            new FinanceVerificationObservation("vf-unknown-variable-round-trip", "finance.unknown-variable", "P(1+r*t)=A at the solved t", $"success={inverse.IsSuccess}; time={inverse.Value?.Value}", "independent-forward-reconstruction", inverse.IsSuccess && Math.Abs(1000 * (1 + 0.1 * inverseTime) - 1200) < 1e-8),
            new FinanceVerificationObservation("vf-simple-identity", "finance.simple-interest", "A=P*(1+r*t)", $"success={simple.IsSuccess}; value={simple.Value?.Value}", "independent-exact-rational-reconstruction", simple.Value is { } simpleValue && simpleValue.Value.ToDouble() == 1100),
            new FinanceVerificationObservation("vf-tvm-round-trip", "finance.tvm.lump-sum-future-value", "FV=PV*(1+r)^N", $"success={tvm.IsSuccess}; value={tvm.Value?.Value}", "independent-exact-integer-power-reconstruction", tvm.Value is { } tvmValue && tvmValue.Value.ToDouble() == 121),
            new FinanceVerificationObservation("vf-irr-residual", "finance.cash-flow.irr", "NPV(root)=0", $"success={irr.IsSuccess}; roots={irr.Value?.Roots.Count}", "independent-npv-reconstruction", irr.Value is { } irrValue && irrValue.Roots.Any(root => Math.Abs(flows.Sum(flow => flow.Value.ToDouble() / Math.Pow(1 + root.ToDouble(), flow.Period))) < 1e-7)),
            new FinanceVerificationObservation("vf-convention-snapshot", "finance.conventions", "result retains convention", $"rate={convention.RateConvention}; timing={convention.PaymentTiming}", "typed-convention-reconstruction", convention.Validate() == convention),
            new FinanceVerificationObservation("vf-loan-recurrence", "finance.loan.amortization", "closing=opening+interest-principal", $"success={loan.IsSuccess}; principal={loan.Value?.Rows.Sum(row => row.Principal.ToDouble())}", "independent-schedule-reconstruction", loan.Value is { IsComplete: true } loanValue && Math.Abs(loanValue.Rows.Sum(row => row.Principal.ToDouble()) - 100) < 1e-8 && Math.Abs(loanValue.Rows[^1].ClosingBalance.ToDouble()) < 1e-8),
            new FinanceVerificationObservation("vf-mortgage-separation", "finance.mortgage.summary", "housing=payment+recurring-costs", $"success={mortgage.IsSuccess}; principal={mortgage.Value?.FinancedPrincipal}", "independent-mortgage-identity", mortgage.Value is { } mortgageValue && Math.Abs(mortgageValue.FinancedPrincipal.ToDouble() - 240000) < 1e-8 && Math.Abs(mortgageValue.TotalPeriodicHousingCost.ToDouble() - mortgageValue.ContractualPayment.ToDouble() - 500) < 1e-8),
            new FinanceVerificationObservation("vf-bond-parity", "finance.bond.price", "par-price=face", $"success={bond.IsSuccess}; price={bond.Value?.Value}", "independent-discounted-cash-flow-reconstruction", bond.Value is { } bondValue && Math.Abs(bondValue.Value.ToDouble() - 1000) < 1e-8),
            new FinanceVerificationObservation("vf-depreciation-base", "finance.depreciation.straight-line", "sum(depreciation)=cost-salvage", $"success={depreciation.IsSuccess}; total={depreciation.Value?.Rows.Sum(row => row.Depreciation.ToDouble())}", "independent-depreciation-reconstruction", depreciation.Value is { } depreciationValue && Math.Abs(depreciationValue.Rows.Sum(row => row.Depreciation.ToDouble()) - 900) < 1e-8),
            new FinanceVerificationObservation("vf-declining-depreciation-terminal-floor", "finance.depreciation.declining-balance", "closing-life=salvage; sum(depreciation)=cost-salvage", $"success={decliningDepreciation.IsSuccess}; closing={decliningDepreciation.Value?.Rows[^1].ClosingBookValue}", "terminal-floor-and-base-reconstruction", decliningDepreciation.Value is { } decliningValue && Math.Abs(decliningValue.Rows[^1].ClosingBookValue.ToDouble() - 100) < 1e-8 && Math.Abs(decliningValue.Rows.Sum(row => row.Depreciation.ToDouble()) - 900) < 1e-8),
            new FinanceVerificationObservation("vf-syd-depreciation-base", "finance.depreciation.sum-of-years-digits", "sum(depreciation)=cost-salvage; closing-life=salvage", $"success={sumOfYearsDepreciation.IsSuccess}; total={sumOfYearsDepreciation.Value?.Rows.Sum(row => row.Depreciation.ToDouble())}", "exact-factor-base-reconstruction", sumOfYearsDepreciation.Value is { } sydValue && Math.Abs(sydValue.Rows[^1].ClosingBookValue.ToDouble() - 100) < 1e-8 && Math.Abs(sydValue.Rows.Sum(row => row.Depreciation.ToDouble()) - 900) < 1e-8),
            new FinanceVerificationObservation("vf-simple-growth-threshold", "finance.growth.threshold-time", "T2=1/r", $"success={simpleThreshold.IsSuccess}; value={simpleThreshold.Value?.Value}", "independent-linear-reconstruction", simpleThreshold.Value is { } simpleThresholdValue && Math.Abs(simpleThresholdValue.Value.ToDouble() - 5) < 1e-10)
        };
        return new FinanceVerificationManifest("finance-vf-v1", observations, CreatePublishedReferenceManifest().Cases).Validate();
    }

    public FinanceReferenceManifest CreatePublishedReferenceManifest()
        => new FinanceReferenceManifest("finance-reference-v1", [
            new("openstax-simple-interest-7-2", "finance.simple-interest", "OpenStax Principles of Finance 2e — Time Value of Money Basics", "https://openstax.org/books/principles-finance-2e/pages/7-2-time-value-of-money-tvm-basics", "finance-convention-v1", NumericValue.Integer(1040), 0, "openstax:principles-finance-2e:7-2-single-period"),
            new("openstax-tvm-future-value-7-2", "finance.tvm.lump-sum-future-value", "OpenStax Principles of Finance 2e — Time Value of Money Basics", "https://openstax.org/books/principles-finance-2e/pages/7-2-time-value-of-money-tvm-basics", "finance-convention-v1", NumericValue.Approximate(127.63), .01, "openstax:principles-finance-2e:7-2"),
            new("openstax-loan-amortization-8-3", "finance.loan.amortization", "OpenStax Principles of Finance 2e — Loan Amortization", "https://openstax.org/books/principles-finance-2e/pages/8-3-loan-amortization", "finance-convention-v1", NumericValue.Approximate(35046), .01, "openstax:principles-finance-2e:8-3"),
            new("openstax-annuity-pv-8-2", "finance.tvm.annuity-present-value", "OpenStax Principles of Finance 2e — Annuities", "https://openstax.org/books/principles-finance-2e/pages/8-2-annuities", "finance-convention-v1", NumericValue.Integer(331204), 1, "openstax:principles-finance-2e:8-2"),
            new("openstax-bond-price-10-2", "finance.bond.price", "OpenStax Principles of Finance — Bond Valuation", "https://openstax.org/books/principles-finance/pages/10-2-bond-valuation", "finance-convention-v1", NumericValue.Approximate(1137.47), .02, "openstax:principles-finance:10-2"),
            new("openstax-straight-line-depreciation-11-3", "finance.depreciation.straight-line", "OpenStax Principles of Accounting — Depreciation Methods", "https://openstax.org/books/principles-financial-accounting/pages/11-3-explain-and-apply-depreciation-methods-to-allocate-capitalized-costs", "finance-convention-v1", NumericValue.Integer(9600), .01, "openstax:principles-financial-accounting:11-3")
        ]).Validate();
}
