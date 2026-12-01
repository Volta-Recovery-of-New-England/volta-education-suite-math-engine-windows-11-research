using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Verification;

public enum CounterexampleSearchStatus { CounterexampleFound, Inconclusive }

public sealed record NumericalCounterexampleResult(
    CounterexampleSearchStatus Status,
    int Seed,
    int SamplesRequested,
    int SamplesEvaluated,
    int SamplesRejectedByDomain,
    IReadOnlyDictionary<string, double>? Witness,
    double? LeftValue,
    double? RightValue,
    double? AbsoluteDifference,
    ReplayMetadata Replay,
    string Method)
{
    public NumericalCounterexampleResult Validate()
    {
        if (!Enum.IsDefined(Status) || SamplesRequested < 1 || SamplesEvaluated < 0 || SamplesRejectedByDomain < 0 ||
            SamplesEvaluated + SamplesRejectedByDomain > SamplesRequested || Replay is null || string.IsNullOrWhiteSpace(Method))
            throw new ArgumentException("Counterexample search evidence is inconsistent.");
        var hasWitness = Status == CounterexampleSearchStatus.CounterexampleFound;
        if (hasWitness != (Witness is not null && LeftValue is not null && RightValue is not null && AbsoluteDifference is not null))
            throw new ArgumentException("Counterexample witness values must agree with the search status.");
        if (hasWitness && (Witness!.Count == 0 || !double.IsFinite(LeftValue!.Value) || !double.IsFinite(RightValue!.Value) || !double.IsFinite(AbsoluteDifference!.Value) || AbsoluteDifference <= 0))
            throw new ArgumentException("A numerical witness must contain finite, differing values.");
        Replay.Validate();
        return this;
    }
}

/// <summary>Uses deterministic approximate samples only to refute claims; it never proves equivalence.</summary>
public sealed class NumericalCounterexampleSearch
{
    public const string MethodId = "seeded-rational-sampling-with-15-digit-approximation-fallback";
    private readonly NumericalEvaluator _evaluator = new();

    public NumericalCounterexampleResult Search(
        ExpressionNode left,
        ExpressionNode right,
        AssumptionSet assumptions,
        int seed,
        int sampleCount = 128,
        double minimumAbsoluteDifference = 1e-10,
        double minimumRelativeDifference = 1e-10)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        ArgumentNullException.ThrowIfNull(assumptions);
        if (assumptions.Values is null) throw new ArgumentException("Counterexample assumptions require a value collection.", nameof(assumptions));
        if (sampleCount is < 1 or > 1_000_000) throw new ArgumentOutOfRangeException(nameof(sampleCount));
        if (!double.IsFinite(minimumAbsoluteDifference) || minimumAbsoluteDifference < 0) throw new ArgumentOutOfRangeException(nameof(minimumAbsoluteDifference));
        if (!double.IsFinite(minimumRelativeDifference) || minimumRelativeDifference < 0) throw new ArgumentOutOfRangeException(nameof(minimumRelativeDifference));

        var symbols = left.TraversePreOrder().Concat(right.TraversePreOrder()).OfType<SymbolExpression>()
            .Select(symbol => symbol.Name).Distinct(StringComparer.Ordinal).OrderBy(name => name, StringComparer.Ordinal).ToArray();
        if (symbols.Length == 0)
        {
            if (assumptions.Values.Count > 0) throw new ArgumentException("Counterexample assumptions cannot apply when the expressions have no free symbols.", nameof(assumptions));
            return Build(CounterexampleSearchStatus.Inconclusive, seed, sampleCount, 0, 0, null, null, null, null);
        }
        ValidateAssumptions(assumptions, symbols);

        var random = new Random(seed);
        var evaluated = 0;
        var rejected = 0;
        for (var index = 0; index < sampleCount; index++)
        {
            var point = symbols.ToDictionary(name => name, _ => (double)random.Next(-10, 11), StringComparer.Ordinal);
            if (!SatisfiesAssumptions(point, assumptions))
            {
                rejected++;
                continue;
            }

            var substitutions = point.ToDictionary(pair => pair.Key,
                pair => (ExpressionNode)new NumericValueExpression(NumericValue.Approximate(pair.Value)), StringComparer.Ordinal);
            var leftEvaluation = _evaluator.Evaluate(SymbolicEngine.Substitute(left, substitutions), new EvaluationContext(EvaluationIntent.Exact, 15, 2, DomainPreference: EvaluationDomainPreference.RealOnly));
            var rightEvaluation = _evaluator.Evaluate(SymbolicEngine.Substitute(right, substitutions), new EvaluationContext(EvaluationIntent.Exact, 15, 2, DomainPreference: EvaluationDomainPreference.RealOnly));
            if (!leftEvaluation.IsSuccess || !rightEvaluation.IsSuccess || leftEvaluation.Value is null || rightEvaluation.Value is null ||
                leftEvaluation.Value.Kind == NumericKind.Complex || rightEvaluation.Value.Kind == NumericKind.Complex)
            {
                rejected++;
                continue;
            }

            evaluated++;
            var leftValue = leftEvaluation.Value.ToDouble();
            var rightValue = rightEvaluation.Value.ToDouble();
            if (!double.IsFinite(leftValue) || !double.IsFinite(rightValue))
            {
                evaluated--;
                rejected++;
                continue;
            }

            var difference = Math.Abs(leftValue - rightValue);
            var threshold = Math.Max(minimumAbsoluteDifference, minimumRelativeDifference * Math.Max(Math.Abs(leftValue), Math.Abs(rightValue)));
            var bothExact = leftEvaluation.Value.Exactness == Exactness.Exact && rightEvaluation.Value.Exactness == Exactness.Exact;
            if (bothExact && leftEvaluation.Value.Equals(rightEvaluation.Value)) continue;
            if (bothExact || difference > threshold)
                return Build(CounterexampleSearchStatus.CounterexampleFound, seed, sampleCount, evaluated, rejected,
                    point, leftValue, rightValue, difference);
        }

        return Build(CounterexampleSearchStatus.Inconclusive, seed, sampleCount, evaluated, rejected, null, null, null, null);
    }

    private static void ValidateAssumptions(AssumptionSet assumptions, IReadOnlyCollection<string> symbols)
    {
        foreach (var pair in assumptions.Values)
        {
            if (!symbols.Contains(pair.Key, StringComparer.Ordinal)) throw new ArgumentException($"Assumption symbol '{pair.Key}' does not occur in the expressions.", nameof(assumptions));
            if (pair.Value is not ("positive" or "negative" or "nonzero" or "nonnegative"))
                throw new ArgumentException($"Assumption predicate '{pair.Value}' cannot be sampled deterministically.", nameof(assumptions));
        }
    }

    private static bool SatisfiesAssumptions(IReadOnlyDictionary<string, double> point, AssumptionSet assumptions)
    {
        foreach (var (name, predicate) in assumptions.Values)
        {
            var value = point[name];
            if (predicate == "positive" && value <= 0 || predicate == "negative" && value >= 0 ||
                predicate == "nonzero" && value == 0 || predicate == "nonnegative" && value < 0) return false;
        }
        return true;
    }

    private static NumericalCounterexampleResult Build(CounterexampleSearchStatus status, int seed, int requested, int evaluated, int rejected,
        IReadOnlyDictionary<string, double>? witness, double? left, double? right, double? difference)
    {
        var replay = new ReplayMetadata("seeded-real-sampling", "1", seed,
            witness is null ? null : string.Join(",", witness.OrderBy(pair => pair.Key, StringComparer.Ordinal).Select(pair => $"{pair.Key}={pair.Value:R}")),
            $"NumericalCounterexampleSearch.Search(seed: {seed}, sampleCount: {requested})", true);
        return new NumericalCounterexampleResult(status, seed, requested, evaluated, rejected, witness, left, right, difference, replay, MethodId).Validate();
    }
}
