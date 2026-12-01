using System.Globalization;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus.AutoDiff;

internal enum AdOp { Input, Constant, Add, Sub, Mul, Div, Neg, PowConst, Unary, Max, Min, Implicit }

/// <summary>
/// One operation of the evaluated program. Input nodes carry their input index in <see cref="A"/>. An implicit node is y = root of F near a start
/// value; it depends on the inputs through <see cref="Implicit"/> and is differentiated by the implicit-function rule, never through the solver steps.
/// </summary>
internal sealed record AdNode(AdOp Op, int A = -1, int B = -1, double Constant = 0, AdPrimitive? Primitive = null, AdImplicit? Implicit = null);

/// <summary>F traced with the outer inputs followed by y, at the solved y, and ∂F/∂y there.</summary>
internal sealed record AdImplicit(AdTape Inner, double Fy, string Variable);

/// <summary>
/// The straight-line program that ran at one point: the operations in evaluation order with their values, the outputs, and the flags. A piecewise
/// expression contributes only the branch it took, so a tape is valid at the point where it was traced and every sweep reads it there.
/// </summary>
internal sealed class AdTape
{
    internal List<AdNode> Nodes { get; } = [];
    internal List<double> Values { get; } = [];
    internal List<bool> Depends { get; } = [];
    internal List<int> Outputs { get; } = [];
    internal int InputCount { get; init; }

    /// <summary>Points where the derivative of the program is not the mathematical derivative: kinks, jumps, ties and branch boundaries.</summary>
    internal List<string> Flags { get; } = [];

    /// <summary>How the program was differentiated where that is not plain operation-by-operation: implicit roots and the branches taken.</summary>
    internal List<string> Notes { get; } = [];

    internal double Output(int i) => Values[Outputs[i]];
}

/// <summary>
/// Traces an expression at a point into an <see cref="AdTape"/>. It evaluates as it goes, so the taken branch of each piecewise expression is known and
/// tangents follow values rather than names. It never calls the symbolic differentiator.
/// </summary>
internal sealed class AdTracer
{
    private const int MaximumNodes = 200_000;
    private readonly AdTape _tape;
    private readonly Dictionary<string, int> _variables;

    private AdTracer(IReadOnlyList<string> variables, IReadOnlyList<double> point)
    {
        _tape = new AdTape { InputCount = variables.Count };
        _variables = new(StringComparer.Ordinal);
        for (var i = 0; i < variables.Count; i++)
        {
            _variables[variables[i]] = i;
            Push(new AdNode(AdOp.Input, A: i), point[i], true);
        }
    }

    internal static AdTape Trace(IReadOnlyList<ExpressionNode> outputs, IReadOnlyList<string> variables, IReadOnlyList<double> point)
    {
        var tracer = new AdTracer(variables, point);
        foreach (var output in outputs) tracer._tape.Outputs.Add(tracer.Node(output));
        return tracer._tape;
    }

    private int Push(AdNode node, double value, bool depends)
    {
        if (_tape.Nodes.Count >= MaximumNodes) throw new AdException($"{AdCodes.ResourceLimited}: the program has more than {MaximumNodes} operations, the tape limit.");
        if (!double.IsFinite(value)) throw new AdException($"The function is not defined at the point: {Describe(node)} has no finite real value there.");
        _tape.Nodes.Add(node);
        _tape.Values.Add(value);
        _tape.Depends.Add(depends);
        return _tape.Nodes.Count - 1;
    }

    private static string Describe(AdNode node) => node.Op switch
    {
        AdOp.Unary => node.Primitive!.Name,
        AdOp.Div => "a quotient",
        AdOp.PowConst => "a power",
        _ => "an operation",
    };

    private double V(int i) => _tape.Values[i];

    private bool D(int i) => _tape.Depends[i];

    private int Constant(double value) => Push(new AdNode(AdOp.Constant, Constant: value), value, false);

    private int Binary(AdOp op, int a, int b)
    {
        var value = op switch
        {
            AdOp.Add => V(a) + V(b),
            AdOp.Sub => V(a) - V(b),
            AdOp.Mul => V(a) * V(b),
            AdOp.Div => V(b) == 0 ? double.NaN : V(a) / V(b),
            AdOp.Max => Math.Max(V(a), V(b)),
            _ => Math.Min(V(a), V(b)),
        };
        if (op is AdOp.Max or AdOp.Min && V(a) == V(b) && (D(a) || D(b)))
            _tape.Flags.Add($"{(op == AdOp.Max ? "max" : "min")} is at a tie ({Number(V(a))}); the derivative uses the first argument's, a one-sided derivative");
        return Push(new AdNode(op, a, b), value, D(a) || D(b));
    }

    private int Unary(AdPrimitive primitive, int a)
    {
        var node = new AdNode(AdOp.Unary, a, Primitive: primitive);
        var index = Push(node, primitive.Value(V(a)), D(a));
        if (D(a) && primitive.Kink(V(a)) is { } kink) _tape.Flags.Add(kink);
        return index;
    }

    private int Power(int b, int e)
    {
        if (!D(e)) return Push(new AdNode(AdOp.PowConst, b, Constant: V(e)), DoubleFunction.RealPower(V(b), V(e)), D(b));
        // b^e with a varying exponent is exp(e ln b), which needs b > 0.
        if (!AdPrimitives.TryGet("ln", out var ln) || !AdPrimitives.TryGet("exp", out var exp)) throw new InvalidOperationException();
        if (!(V(b) > 0)) throw new AdException($"A power with a varying exponent is exp(e ln b) and needs a positive base; the base is {Number(V(b))}.");
        return Unary(exp, Binary(AdOp.Mul, e, Unary(ln, b)));
    }

    private int Node(ExpressionNode expression)
    {
        switch (expression)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal:
                return Constant(double.Parse(literal.Value, CultureInfo.InvariantCulture));
            case NumericValueExpression numeric: return Constant(numeric.Value.ToDouble());
            case NamedConstantExpression { Name: "pi" }: return Constant(Math.PI);
            case NamedConstantExpression { Name: "e" }: return Constant(Math.E);
            case SymbolExpression { Name: var name } when _variables.TryGetValue(name, out var input): return input;
            case SymbolExpression { Name: "pi" }: return Constant(Math.PI);
            case SymbolExpression { Name: "e" }: return Constant(Math.E);
            case SymbolExpression symbol: throw new AdException($"The symbol '{symbol.Name}' has no value; list it as a variable or give it a number.");
            case UnaryExpression { Operator: "+", Operand: var operand }: return Node(operand);
            case UnaryExpression { Operator: "-", Operand: var operand }: { var a = Node(operand); return Push(new AdNode(AdOp.Neg, a), -V(a), D(a)); }
            case BinaryExpression { Operator: "+" } sum: return Binary(AdOp.Add, Node(sum.Left), Node(sum.Right));
            case BinaryExpression { Operator: "-" } difference: return Binary(AdOp.Sub, Node(difference.Left), Node(difference.Right));
            case BinaryExpression { Operator: "*" } product: return Binary(AdOp.Mul, Node(product.Left), Node(product.Right));
            case BinaryExpression { Operator: "/" } quotient: return Binary(AdOp.Div, Node(quotient.Left), Node(quotient.Right));
            case BinaryExpression { Operator: "^" } power: return Power(Node(power.Left), Node(power.Right));
            case FunctionExpression function: return Function(function);
            case PiecewiseExpression piecewise: return Piecewise(piecewise);
            default: throw new AdException($"{AdCodes.UnsupportedPrimitive}: the expression form {expression.GetType().Name} has no differentiation rule.");
        }
    }

    private int Function(FunctionExpression function)
    {
        var name = function.Name.ToLowerInvariant();
        var arguments = function.Arguments;
        if (name == "implicitroot") return Implicit(function);
        if (name is "max" or "min" && arguments.Length >= 2)
        {
            var result = Node(arguments[0]);
            for (var i = 1; i < arguments.Length; i++) result = Binary(name == "max" ? AdOp.Max : AdOp.Min, result, Node(arguments[i]));
            return result;
        }
        if (name == "log" && arguments.Length == 2 && AdPrimitives.TryGet("ln", out var ln))
            return Binary(AdOp.Div, Unary(ln, Node(arguments[1])), Unary(ln, Node(arguments[0])));
        if (arguments.Length == 1 && AdPrimitives.TryGet(name, out var primitive)) return Unary(primitive, Node(arguments[0]));
        throw new AdException($"{AdCodes.UnsupportedPrimitive}: {function.Name} with {arguments.Length} argument{(arguments.Length == 1 ? "" : "s")} has no differentiation rule, and no finite difference is substituted.");
    }

    private int Piecewise(PiecewiseExpression piecewise)
    {
        for (var i = 0; i < piecewise.Branches.Length; i++)
        {
            var branch = piecewise.Branches[i];
            if (!Condition(branch.Condition)) continue;
            _tape.Notes.Add($"The piecewise expression took branch {i + 1}; the derivative is that branch's.");
            return Node(branch.Value);
        }
        if (piecewise.Otherwise is null) throw new AdException("No branch of the piecewise expression holds at the point, so the function has no value there.");
        _tape.Notes.Add("The piecewise expression took its otherwise branch; the derivative is that branch's.");
        return Node(piecewise.Otherwise);
    }

    private bool Condition(ExpressionNode condition)
    {
        switch (condition)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var text }: return bool.Parse(text);
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }: return !Condition(operand);
            case BinaryExpression { Operator: "and" or "&&" } and: return Condition(and.Left) & Condition(and.Right);
            case BinaryExpression { Operator: "or" or "||" } or: return Condition(or.Left) | Condition(or.Right);
            case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "==" or "!=" } comparison:
                {
                    var (l, r) = (Node(comparison.Left), Node(comparison.Right));
                    var (a, b) = (V(l), V(r));
                    if (a == b && (D(l) || D(r)))
                        _tape.Flags.Add($"the point is on a branch boundary ({Number(a)} {comparison.Operator} {Number(b)}); the derivative is that of the branch taken and may not be the function's");
                    return comparison.Operator switch { "<" => a < b, "<=" => a <= b, ">" => a > b, ">=" => a >= b, "==" => a == b, _ => a != b };
                }
            default: throw new AdException("A piecewise condition must compare numbers with <, <=, >, >=, == or !=.");
        }
    }

    // implicitroot(F, y, y0): the root y of F = 0 (or of lhs = rhs) near y0, with F depending on the variables.
    private int Implicit(FunctionExpression call)
    {
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression { Name: var y })
            throw new AdException("implicitroot takes the equation F (or F = G), the unknown y and a start value: implicitroot(F, y, y0).");
        if (_variables.ContainsKey(y)) throw new AdException($"The unknown {y} of implicitroot is already a variable of the function.");
        var equation = call.Arguments[0] is BinaryExpression { Operator: "=" } eq ? Ex.Sub(eq.Left, eq.Right) : call.Arguments[0];
        if (!NumericalMethods.NumericalOperations.TryConstant(call.Arguments[2], out var guess))
            throw new AdException("The start value of implicitroot must be a number.");
        var names = _variables.OrderBy(static p => p.Value).Select(static p => p.Key).Append(y).ToArray();
        var point = new double[names.Length];
        for (var i = 0; i < _tape.InputCount; i++) point[i] = _tape.Values[i];
        var current = guess;
        for (var iteration = 0; iteration < 100; iteration++)
        {
            point[^1] = current;
            var inner = Trace([equation], names, point);
            var f = inner.Output(0);
            var fy = ReverseMode.Gradient(inner)[^1];
            if (fy == 0 || !double.IsFinite(fy))
                throw new AdException($"∂F/∂{y} = 0 at {y} = {Number(current)}, so the implicit-function rule gives no derivative there.");
            var step = f / fy;
            var next = current - step;
            if (Math.Abs(step) <= 4e-16 * Math.Max(1, Math.Abs(current)) || f == 0)
            {
                point[^1] = next;
                inner = Trace([equation], names, point);
                fy = ReverseMode.Gradient(inner)[^1];
                _tape.Flags.AddRange(inner.Flags);
                _tape.Notes.Add($"{y} = {Number(next)} solves F = 0 by Newton's method from {Number(guess)}; its derivative uses the implicit-function rule d{y} = −(∂F/∂x · dx)/(∂F/∂{y}), not the solver steps.");
                return Push(new AdNode(AdOp.Implicit, Implicit: new AdImplicit(inner, fy, y)), next, true);
            }
            current = next;
        }
        throw new AdException($"The root solve inside implicitroot did not converge from {y} = {Number(guess)} in 100 Newton steps.");
    }

    internal static string Number(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
