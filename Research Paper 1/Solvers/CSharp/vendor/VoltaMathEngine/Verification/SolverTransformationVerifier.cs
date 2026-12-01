using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Verification;

public enum SolverTransformationKind { EquivalencePreserving, SquaringBothSides, MultiplyingByPotentiallyZeroExpression, AbsoluteValueBranchSplit, PiecewiseBranchSplit, LogarithmicOrExponentialTransform, Elimination, NumericalSolving }
public enum CandidateSolutionStatus { SatisfiesSourceEquation, Extraneous, Indeterminate }

public sealed record CandidateSolutionCheck(
    IReadOnlyDictionary<string, ExpressionNode> Assignments,
    CandidateSolutionStatus Status,
    string? Residual,
    string Evidence);

public sealed record CandidateSolutionProposal(
    IReadOnlyDictionary<string, ExpressionNode> Assignments,
    IReadOnlyList<ExpressionNode> BranchConditions);

public sealed record SolverTransformationAssessment(
    SolverTransformationKind Kind,
    VerificationStatus Status,
    bool RequiresCandidateSubstitution,
    VerificationResult StepEvidence,
    IReadOnlyList<CandidateSolutionCheck> CandidateChecks)
{
    public SolverTransformationAssessment Validate()
    {
        if (!Enum.IsDefined(Kind) || !Enum.IsDefined(Status) || StepEvidence is null || CandidateChecks is null || CandidateChecks.Any(check => check is null || !Enum.IsDefined(check.Status)))
            throw new ArgumentException("Solver-transformation evidence is inconsistent.");
        if (CandidateChecks.Any(check => check.Assignments is null || string.IsNullOrWhiteSpace(check.Evidence)))
            throw new ArgumentException("Every candidate check requires assignments and evidence.");
        if (!RequiresCandidateSubstitution && CandidateChecks.Count > 0)
            throw new ArgumentException("Candidate checks require an implication-only or branch-split transformation.");
        return this;
    }
}

/// <summary>Checks equation steps and proposed roots without implementing a solving algorithm.</summary>
public sealed class SolverTransformationVerifier
{
    private readonly ExpressionEquivalenceVerifier _equivalence = new();
    private readonly NumericalEvaluator _evaluator = new();

    public SolverTransformationAssessment VerifyStep(ExpressionNode sourceEquation, ExpressionNode transformedEquation,
        SolverTransformationKind kind, AssumptionSet assumptions)
    {
        ArgumentNullException.ThrowIfNull(sourceEquation);
        ArgumentNullException.ThrowIfNull(transformedEquation);
        ArgumentNullException.ThrowIfNull(assumptions);
        if (!Enum.IsDefined(kind)) throw new ArgumentOutOfRangeException(nameof(kind));

        if (kind != SolverTransformationKind.EquivalencePreserving)
        {
            var label = kind switch
            {
                SolverTransformationKind.SquaringBothSides => "Squaring may introduce roots that fail substitution into the source equation.",
                SolverTransformationKind.MultiplyingByPotentiallyZeroExpression => "Multiplication by a potentially zero expression may change the solution set.",
                SolverTransformationKind.AbsoluteValueBranchSplit => "Absolute-value branches require the source equation and branch conditions to be checked.",
                SolverTransformationKind.PiecewiseBranchSplit => "Piecewise branches require the source equation and branch conditions to be checked.",
                SolverTransformationKind.LogarithmicOrExponentialTransform => "Taking a logarithm or exponential can change the domain, so each answer must be checked in the source equation.",
                SolverTransformationKind.Elimination => "Eliminating a variable can add answers that fail the source system, so each tuple must be checked against every source equation.",
                SolverTransformationKind.NumericalSolving => "A numerical root is an approximation and must be checked against the source equation at higher precision.",
                _ => throw new ArgumentOutOfRangeException(nameof(kind))
            };
            return new SolverTransformationAssessment(kind, VerificationStatus.Indeterminate, true,
                VerificationResult.Indeterminate(label), []).Validate();
        }

        var sourceResidual = GetResidual(sourceEquation);
        var transformedResidual = GetResidual(transformedEquation);
        if (sourceResidual is null || transformedResidual is null)
            return new SolverTransformationAssessment(kind, VerificationStatus.Indeterminate, false,
                VerificationResult.Indeterminate("Both solver steps must be equations for exact residual comparison."), []).Validate();

        var outcome = _equivalence.VerifyExact(sourceResidual, transformedResidual, assumptions);
        var evidence = new VerificationResult(outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => VerificationStatus.Verified,
            ExpressionEquivalenceStatus.ProvenNonEquivalent => VerificationStatus.Invalid,
            ExpressionEquivalenceStatus.EquivalentSubjectToConditions or ExpressionEquivalenceStatus.Unknown => VerificationStatus.Indeterminate,
            _ => VerificationStatus.VerificationError
        }, [new VerificationEvidence(outcome.Strategy, "Equation residuals were compared under the declared assumptions.", new Dictionary<string, string>())]);
        return new SolverTransformationAssessment(kind, evidence.Status, false, evidence, []).Validate();
    }

    public IReadOnlyList<CandidateSolutionCheck> CheckCandidates(ExpressionNode sourceEquation,
        IEnumerable<IReadOnlyDictionary<string, ExpressionNode>> candidates)
        => CheckCandidates(sourceEquation, candidates.Select(candidate => new CandidateSolutionProposal(candidate, [])));

    public IReadOnlyList<CandidateSolutionCheck> CheckCandidates(ExpressionNode sourceEquation,
        IEnumerable<CandidateSolutionProposal> candidates)
    {
        ArgumentNullException.ThrowIfNull(sourceEquation);
        ArgumentNullException.ThrowIfNull(candidates);
        var residual = GetResidual(sourceEquation) ?? throw new ArgumentException("Candidate checking requires an equality expression.", nameof(sourceEquation));
        var results = new List<CandidateSolutionCheck>();
        foreach (var proposal in candidates)
        {
            ArgumentNullException.ThrowIfNull(proposal);
            var candidate = proposal.Assignments;
            if (candidate.Count == 0 || candidate.Any(pair => pair.Value is null || string.IsNullOrWhiteSpace(pair.Key)))
                throw new ArgumentException("Each candidate requires at least one named value.", nameof(candidates));
            var substituted = SymbolicEngine.Substitute(residual, candidate);
            var branchResult = CheckBranchConditions(proposal.BranchConditions, candidate);
            if (branchResult is not null)
            {
                results.Add(new(candidate, branchResult.Value.Status, null, branchResult.Value.Evidence));
                continue;
            }
            var simplified = SymbolicEngine.Simplify(substituted, new SymbolicContext(new AssumptionContext(new Dictionary<string, string>()), RewriteBudget: 100));
            if (simplified.Status != SymbolicResultStatus.Failed && simplified.Expression is not null && IsExactZero(simplified.Expression))
            {
                results.Add(new(candidate, CandidateSolutionStatus.SatisfiesSourceEquation, simplified.Expression.CanonicalForm, "Exact substitution reduced the source equation residual to zero."));
                continue;
            }

            var numeric = _evaluator.Evaluate(substituted);
            if (numeric.IsSuccess && numeric.Value is { Exactness: Exactness.Exact } value)
            {
                var zero = value.Kind switch
                {
                    NumericKind.Integer => value.IntegerValue.IsZero,
                    NumericKind.Rational => value.RationalValue.Numerator.IsZero,
                    _ => false
                };
                results.Add(new(candidate, zero ? CandidateSolutionStatus.SatisfiesSourceEquation : CandidateSolutionStatus.Extraneous,
                    value.ToString(), zero ? "Exact source substitution evaluates to zero." : "Exact source substitution is nonzero."));
                continue;
            }

            results.Add(new(candidate, numeric.FailureKind is NumericFailureKind.Domain or NumericFailureKind.DivisionByZero or NumericFailureKind.Undefined
                    ? CandidateSolutionStatus.Extraneous
                    : CandidateSolutionStatus.Indeterminate,
                numeric.IsSuccess ? numeric.Value?.ToString() : null,
                numeric.FailureKind is NumericFailureKind.Domain or NumericFailureKind.DivisionByZero or NumericFailureKind.Undefined
                    ? "The candidate is outside the source equation's real domain."
                    : "Exact source substitution could not establish whether the candidate satisfies the equation."));
        }
        return results;
    }

    private (CandidateSolutionStatus Status, string Evidence)? CheckBranchConditions(IReadOnlyList<ExpressionNode> conditions,
        IReadOnlyDictionary<string, ExpressionNode> assignments)
    {
        ArgumentNullException.ThrowIfNull(conditions);
        foreach (var condition in conditions)
        {
            ArgumentNullException.ThrowIfNull(condition);
            var evaluated = _evaluator.Evaluate(SymbolicEngine.Substitute(condition, assignments));
            if (!evaluated.IsSuccess || evaluated.TruthValue is null)
                return (CandidateSolutionStatus.Indeterminate, "A branch condition could not be evaluated for this candidate.");
            if (evaluated.TruthValue == false)
                return (CandidateSolutionStatus.Extraneous, "The candidate does not satisfy its recorded branch condition.");
        }
        return null;
    }

    private static ExpressionNode? GetResidual(ExpressionNode equation)
        => equation is BinaryExpression { Operator: "=" or "==", Left: var left, Right: var right }
            ? new BinaryExpression("-", left, right)
            : null;

    private static bool IsExactZero(ExpressionNode expression)
        => expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }
            || expression is NumericValueExpression { Value.Kind: NumericKind.Integer, Value.IntegerValue.IsZero: true }
            || expression is NumericValueExpression { Value.Kind: NumericKind.Rational, Value.RationalValue.Numerator.IsZero: true };
}
