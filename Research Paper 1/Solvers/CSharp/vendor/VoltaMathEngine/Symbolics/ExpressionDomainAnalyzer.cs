using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public enum DomainRestrictionKind { ExcludedZero, Nonnegative, Positive }
public sealed record DomainRestriction(DomainRestrictionKind Kind, ExpressionNode Expression);
public sealed record DomainAnalysisResult(bool IsKnown, IReadOnlyList<DomainRestriction> Restrictions)
{
    public static DomainAnalysisResult Unknown => new(false, []);
}

public static class ExpressionDomainAnalyzer
{
    public static DomainAnalysisResult Analyze(ExpressionNode expression, EvaluationDomainPreference domain = EvaluationDomainPreference.RealOnly)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var restrictions = new List<DomainRestriction>();
        if (!Visit(expression, domain, restrictions)) return DomainAnalysisResult.Unknown;
        return new(true, restrictions);
    }

    private static bool Visit(ExpressionNode expression, EvaluationDomainPreference domain, List<DomainRestriction> restrictions)
    {
        switch (expression)
        {
            case LiteralExpression:
            case NumericValueExpression:
            case NamedConstantExpression:
            case SymbolExpression:
                return true;
            case UnaryExpression unary:
                return Visit(unary.Operand, domain, restrictions);
            case BinaryExpression binary:
                if (!Visit(binary.Left, domain, restrictions) || !Visit(binary.Right, domain, restrictions)) return false;
                if (binary.Operator == "/") restrictions.Add(new(DomainRestrictionKind.ExcludedZero, binary.Right));
                if (binary.Operator == "^" && IsNegativeInteger(binary.Right)) restrictions.Add(new(DomainRestrictionKind.ExcludedZero, binary.Left));
                return true;
            case FunctionExpression function when function.Arguments.Length == 1:
                if (!Visit(function.Arguments[0], domain, restrictions)) return false;
                if (domain == EvaluationDomainPreference.RealOnly && function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase)) restrictions.Add(new(DomainRestrictionKind.Nonnegative, function.Arguments[0]));
                if (domain == EvaluationDomainPreference.RealOnly && function.Name.Equals("log", StringComparison.OrdinalIgnoreCase)) restrictions.Add(new(DomainRestrictionKind.Positive, function.Arguments[0]));
                return true;
            case PiecewiseExpression piecewise:
                foreach (var branch in piecewise.Branches)
                    if (!Visit(branch.Condition, domain, restrictions) || !Visit(branch.Value, domain, restrictions)) return false;
                return piecewise.Otherwise is null || Visit(piecewise.Otherwise, domain, restrictions);
            default:
                return false;
        }
    }

    private static bool IsNegativeInteger(ExpressionNode expression)
        => (expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value } && value.StartsWith("-", StringComparison.Ordinal))
            || expression is UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer } };
}
