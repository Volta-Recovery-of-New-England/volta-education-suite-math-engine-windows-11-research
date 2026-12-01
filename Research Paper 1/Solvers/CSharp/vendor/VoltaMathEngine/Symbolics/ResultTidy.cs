using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

/// <summary>Final clean-up of a symbolic answer: special values such as exp(0) and ln(e) are folded, then like terms are collected and shared factors cancelled.</summary>
internal static class ResultTidy
{
    private static readonly HashSet<string> Untouched = new(StringComparer.OrdinalIgnoreCase) { "factor", "expand", "partial-fractions", "matrix" };

    internal static SymbolicResult? Apply(SymbolicResult? result)
    {
        if (result is not { IsSuccess: true, Expression: { } expression }) return result;
        if (result.Operation is { } operation && Untouched.Contains(operation)) return result;
        var folded = SpecialValues.Fold(expression);
        var tidy = AlgebraicNormalizer.Normalize(folded);
        if (tidy.Expression.CanonicalForm == expression.CanonicalForm) return result;
        var tidied = result with { Expression = tidy.Expression };
        return tidy.Conditions.Aggregate(tidied, static (current, condition) => current.WithCondition(condition));
    }
}
