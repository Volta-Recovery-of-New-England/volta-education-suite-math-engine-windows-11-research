using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Works a numeric expression one operation at a time in the order the expression tree fixes: the innermost operation that has only
/// numbers left in it, leftmost first. Every step is computed by the numerical evaluator, never by this class, and the walk stops
/// as soon as an operation has no exact result, so a step can never state a value the evaluator would not.
/// </summary>
public static class ArithmeticWorking
{
    private const int MaximumSteps = 40;

    public sealed record Result(IReadOnlyList<SolveDisplayLine> Steps, ExpressionNode Last, bool Complete);

    public static Result Work(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var evaluator = new NumericalEvaluator();
        var steps = new List<SolveDisplayLine>();
        var current = expression;
        while (steps.Count < MaximumSteps && Next(current) is { } target)
        {
            var evaluated = evaluator.Evaluate(target);
            if (!evaluated.IsSuccess || evaluated.Value is not { } value) return new(steps, current, false);
            ExpressionNode replacement;
            if (value.Kind == NumericKind.Integer) replacement = LiteralExpression.Integer(value.IntegerValue);
            else if (value.Kind == NumericKind.Rational) replacement = new NumericValueExpression(value);
            else if (ExactSquareRoot(target) is { } root) replacement = LiteralExpression.Integer(root);
            else return new(steps, current, false);
            current = Replace(current, target, replacement);
            steps.Add(new SolveDisplayLine(Caption(target), current));
        }
        return new(steps, current, Next(current) is null && IsValue(current));
    }

    /// <summary>One operation of the working: the expression before it, the operation picked, and the expression after it.</summary>
    public sealed record Move(ExpressionNode Before, ExpressionNode Target, ExpressionNode After);

    /// <summary>The same walk as <see cref="Work"/>, keeping the operation each step picked so a picture can point at it. Empty when the walk cannot finish exactly.</summary>
    public static IReadOnlyList<Move> Moves(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var evaluator = new NumericalEvaluator();
        var moves = new List<Move>();
        var current = expression;
        while (moves.Count < MaximumSteps && Next(current) is { } target)
        {
            var evaluated = evaluator.Evaluate(target);
            if (!evaluated.IsSuccess || evaluated.Value is not { } value) return [];
            ExpressionNode replacement;
            if (value.Kind == NumericKind.Integer) replacement = LiteralExpression.Integer(value.IntegerValue);
            else if (value.Kind == NumericKind.Rational) replacement = new NumericValueExpression(value);
            else return [];
            var next = Replace(current, target, replacement);
            moves.Add(new Move(current, target, next));
            current = next;
        }
        return Next(current) is null && IsValue(current) ? moves : [];
    }

    /// <summary>The evaluator reports a square root as approximate even when it is exact; a perfect square of a whole number is proved here by squaring back.</summary>
    private static System.Numerics.BigInteger? ExactSquareRoot(ExpressionNode target)
    {
        if (target is not FunctionExpression { Name: var name, Arguments: [LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text }] }
            || !name.Equals("sqrt", StringComparison.OrdinalIgnoreCase)
            || !System.Numerics.BigInteger.TryParse(text, out var square) || square.Sign < 0 || square > long.MaxValue) return null;
        var root = (System.Numerics.BigInteger)Math.Round(Math.Sqrt((double)square));
        return root * root == square ? root : null;
    }

    private static string Caption(ExpressionNode target) => target switch
    {
        BinaryExpression { Operator: "^" } => $"Evaluate the power {ReadableMathFormatter.Format(target)}.",
        BinaryExpression { Operator: "*" } => $"Multiply {ReadableMathFormatter.Format(target)}.",
        BinaryExpression { Operator: "/" } => $"Divide {ReadableMathFormatter.Format(target)}.",
        BinaryExpression { Operator: "+" } => $"Add {ReadableMathFormatter.Format(target)}.",
        BinaryExpression { Operator: "-" } => $"Subtract {ReadableMathFormatter.Format(target)}.",
        FunctionExpression => $"Evaluate {ReadableMathFormatter.Format(target)}.",
        _ => $"Evaluate {ReadableMathFormatter.Format(target)}."
    };

    private static bool IsLeaf(ExpressionNode node) => node is NumericValueExpression or LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal };

    /// <summary>A number as written: a plain number, or a number with a minus sign in front of it.</summary>
    private static bool IsValue(ExpressionNode node) => IsLeaf(node) || node is UnaryExpression { Operator: "-", Operand: var operand } && IsLeaf(operand);

    private static ExpressionNode? Next(ExpressionNode node)
    {
        foreach (var child in node.Children)
            if (Next(child) is { } inner) return inner;
        return node switch
        {
            BinaryExpression { Operator: "+" or "-" or "*" or "/" or "^", Left: var left, Right: var right } when IsValue(left) && IsValue(right) => node,
            FunctionExpression function when function.Arguments.All(IsValue) => node,
            UnaryExpression { Operator: "-", Operand: var operand } when !IsLeaf(operand) && IsValue(operand) => node,
            _ => null
        };
    }

    private static ExpressionNode Replace(ExpressionNode root, ExpressionNode target, ExpressionNode replacement)
    {
        if (ReferenceEquals(root, target)) return replacement;
        if (root.Children.IsEmpty) return root;
        var children = root.Children.Select(child => Replace(child, target, replacement)).ToArray();
        if (children.Zip(root.Children, ReferenceEquals).All(static same => same)) return root;
        return root switch
        {
            BinaryExpression binary => new BinaryExpression(binary.Operator, children[0], children[1]),
            UnaryExpression unary => new UnaryExpression(unary.Operator, children[0]),
            FunctionExpression function => new FunctionExpression(function.Name, children),
            _ => root
        };
    }
}
