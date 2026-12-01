using System.Numerics;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public enum AssumptionTruthValue { True, False, Unknown }

public static class AssumptionPredicateService
{
    public static AssumptionTruthValue Query(ExpressionNode expression, AssumptionPredicateKind predicate, AssumptionContext assumptions)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(assumptions);
        if (expression is SymbolExpression symbol)
        {
            if (assumptions.Has(symbol.Name, predicate)) return AssumptionTruthValue.True;
            if (assumptions.Has(symbol.Name, Opposite(predicate))) return AssumptionTruthValue.False;
            return AssumptionTruthValue.Unknown;
        }
        if (TryGetInteger(expression, out var integer))
            return EvaluateInteger(integer, predicate);
        if (expression is NamedConstantExpression { Name: var constant } && constant.Equals("pi", StringComparison.OrdinalIgnoreCase))
            return predicate == AssumptionPredicateKind.Positive || predicate == AssumptionPredicateKind.Real ? AssumptionTruthValue.True : AssumptionTruthValue.Unknown;
        return AssumptionTruthValue.Unknown;
    }

    private static AssumptionTruthValue EvaluateInteger(BigInteger value, AssumptionPredicateKind predicate) => predicate switch
    {
        AssumptionPredicateKind.Positive => value > 0 ? AssumptionTruthValue.True : AssumptionTruthValue.False,
        AssumptionPredicateKind.Negative => value < 0 ? AssumptionTruthValue.True : AssumptionTruthValue.False,
        AssumptionPredicateKind.Nonzero => value != 0 ? AssumptionTruthValue.True : AssumptionTruthValue.False,
        AssumptionPredicateKind.Real or AssumptionPredicateKind.Integer or AssumptionPredicateKind.Rational => AssumptionTruthValue.True,
        AssumptionPredicateKind.Complex => AssumptionTruthValue.True,
        _ => AssumptionTruthValue.Unknown
    };

    private static AssumptionPredicateKind Opposite(AssumptionPredicateKind predicate) => predicate switch
    {
        AssumptionPredicateKind.Positive => AssumptionPredicateKind.Negative,
        AssumptionPredicateKind.Negative => AssumptionPredicateKind.Positive,
        _ => predicate
    };

    private static bool TryGetInteger(ExpressionNode expression, out BigInteger value)
    {
        if (expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && BigInteger.TryParse(text, out value)) return true;
        if (expression is UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var negativeText } } && BigInteger.TryParse(negativeText, out var positive)) { value = -positive; return true; }
        value = BigInteger.Zero;
        return false;
    }
}
