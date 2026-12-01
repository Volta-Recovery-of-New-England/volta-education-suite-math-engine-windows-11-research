using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

public enum DomainMembership { Inside, Outside, Unknown }

/// <summary>
/// The domain of a multivariable function as an intersection of structured predicates. Each constraint is a <see cref="DomainCondition"/>, so
/// no part of the description is prose. Conditions the analyzer cannot turn into a predicate are kept in <see cref="Unresolved"/> instead of being dropped.
/// </summary>
public sealed record MultivariableDomain(ImmutableArray<string> Variables, ImmutableArray<DomainCondition> Constraints, ImmutableArray<ExpressionNode> Unresolved)
{
    /// <summary>True when the analyzer found no restriction at all, so the domain is the whole space.</summary>
    public bool IsEntireSpace => Constraints.Length == 0 && Unresolved.Length == 0;

    public bool IsFullyResolved => Unresolved.Length == 0;

    /// <summary>Tests a point against every constraint. Outside when any constraint fails, Unknown while unresolved conditions remain.</summary>
    public DomainMembership Contains(IReadOnlyList<double> point)
    {
        if (point.Count != Variables.Length) return DomainMembership.Outside;
        var unknown = Unresolved.Length > 0;
        foreach (var constraint in Constraints)
        {
            switch (Check(constraint, point))
            {
                case false: return DomainMembership.Outside;
                case null: unknown = true; break;
            }
        }
        return unknown ? DomainMembership.Unknown : DomainMembership.Inside;
    }

    private bool? Check(DomainCondition constraint, IReadOnlyList<double> point)
    {
        if (constraint.Relation == DomainRelation.Holds) return EvaluateRelation(constraint.Subject, point);
        if (!DoubleFunction.TryCompileN(constraint.Subject, Variables, out var f)) return null;
        var value = f([.. point]);
        if (double.IsNaN(value)) return false;
        return constraint.Relation switch
        {
            DomainRelation.NonZero => value != 0,
            DomainRelation.Positive => value > 0,
            DomainRelation.NonNegative => value >= 0,
            _ => null
        };
    }

    private bool? EvaluateRelation(ExpressionNode relation, IReadOnlyList<double> point)
    {
        if (relation is BinaryExpression { Operator: "and" or "&&" } both)
        {
            var left = EvaluateRelation(both.Left, point);
            var right = EvaluateRelation(both.Right, point);
            return left == false || right == false ? false : left is null || right is null ? null : true;
        }
        if (relation is not BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "==" or "=" or "!=" } comparison) return null;
        if (!DoubleFunction.TryCompileN(comparison.Left, Variables, out var l) || !DoubleFunction.TryCompileN(comparison.Right, Variables, out var r)) return null;
        var values = point.ToArray();
        var (a, b) = (l(values), r(values));
        if (double.IsNaN(a) || double.IsNaN(b)) return false;
        return comparison.Operator switch
        {
            "<" => a < b,
            "<=" => a <= b,
            ">" => a > b,
            ">=" => a >= b,
            "!=" => a != b,
            _ => Math.Abs(a - b) <= 1e-12 * Math.Max(1.0, Math.Abs(a))
        };
    }

    /// <summary>The predicates as expressions, for display and handoff.</summary>
    public ImmutableArray<ExpressionNode> ToExpressions() => [.. Constraints.Select(static c => c.ToExpression())];
}

/// <summary>Derives the domain of a multivariable function from its body, piecewise conditions and explicit restrictions.</summary>
public static class MultivariableDomainAnalyzer
{
    public static MultivariableDomain Analyze(MultivariableFunction function)
    {
        var constraints = new List<DomainCondition>();
        var unresolved = new List<ExpressionNode>();
        Visit(function.Body, constraints, unresolved);
        foreach (var restriction in function.Restrictions)
            constraints.Add(new(restriction, DomainRelation.Holds, "Explicit region restriction."));
        var distinct = new List<DomainCondition>();
        foreach (var constraint in constraints)
            if (!distinct.Any(existing => existing.Relation == constraint.Relation && existing.Subject.Equals(constraint.Subject))) distinct.Add(constraint);
        return new(function.Variables, [.. distinct], [.. unresolved]);
    }

    private static void Visit(ExpressionNode node, List<DomainCondition> constraints, List<ExpressionNode> unresolved)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "/" } quotient:
                AddIfVariable(quotient.Right, DomainRelation.NonZero, "A denominator must not be zero.", constraints);
                break;
            case BinaryExpression { Operator: "^" } power:
                AddPower(power, constraints);
                break;
            case FunctionExpression function:
                AddFunction(function, constraints);
                break;
            case PiecewiseExpression piecewise:
                foreach (var branch in piecewise.Branches) unresolved.Add(branch.Condition);
                break;
        }
        foreach (var child in node.Children) Visit(child, constraints, unresolved);
    }

    private static void AddPower(BinaryExpression power, List<DomainCondition> constraints)
    {
        if (!Ex.TryRational(power.Right, out var exponent)) return;
        if (exponent < Numerics.Rational.Zero) AddIfVariable(power.Left, DomainRelation.NonZero, "A negative power needs a nonzero base.", constraints);
        if (exponent.Denominator % 2 == 0) AddIfVariable(power.Left, DomainRelation.NonNegative, "An even root needs a nonnegative radicand.", constraints);
    }

    private static void AddFunction(FunctionExpression function, List<DomainCondition> constraints)
    {
        if (function.Arguments.Length == 0) return;
        var argument = function.Arguments[0];
        switch (function.Name.ToLowerInvariant())
        {
            case "sqrt":
                AddIfVariable(argument, DomainRelation.NonNegative, "A square root needs a nonnegative radicand.", constraints);
                break;
            case "ln" or "log" or "log10" or "log2":
                AddIfVariable(argument, DomainRelation.Positive, "A logarithm needs a positive argument.", constraints);
                break;
            case "asin" or "acos" or "arcsin" or "arccos":
                AddIfVariable(Ex.Sub(Ex.Int(1), Ex.Pow(argument, 2)), DomainRelation.NonNegative, "An inverse sine or cosine needs an argument in [-1, 1].", constraints);
                break;
            case "tan" or "sec":
                AddIfVariable(Ex.Fn("cos", argument), DomainRelation.NonZero, "Tangent and secant are undefined where cosine is zero.", constraints);
                break;
            case "cot" or "csc":
                AddIfVariable(Ex.Fn("sin", argument), DomainRelation.NonZero, "Cotangent and cosecant are undefined where sine is zero.", constraints);
                break;
        }
    }

    private static void AddIfVariable(ExpressionNode subject, DomainRelation relation, string reason, List<DomainCondition> constraints)
    {
        if (Ex.TryRational(subject, out var constant))
        {
            var holds = relation switch
            {
                DomainRelation.NonZero => constant != Numerics.Rational.Zero,
                DomainRelation.Positive => constant > Numerics.Rational.Zero,
                _ => constant >= Numerics.Rational.Zero
            };
            if (holds) return;
        }
        constraints.Add(new(Ex.SimplifyKeeping(subject, []), relation, reason));
    }
}
