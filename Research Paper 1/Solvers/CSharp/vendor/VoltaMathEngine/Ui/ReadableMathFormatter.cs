using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

/// <summary>Converts engine expressions and values into compact, human-readable mathematics for the preview surface.</summary>
public static class ReadableMathFormatter
{
    public static string Format(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return FormatExpression(expression, 0, false);
    }

    /// <summary>
    /// Formats in the notation of a school textbook: a whole number over a whole number is a fraction (3/4), a number times a letter is written
    /// side by side (2x), small whole-number powers are superscripts (x²) and a square root is a radical (√25). The value is unchanged.
    /// </summary>
    public static string FormatSchool(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return FormatExpression(expression, 0, true);
    }

    public static string Format(NumericValue value, bool scientific = false)
    {
        ArgumentNullException.ThrowIfNull(value);
        if (scientific && value.Kind == NumericKind.Approximate)
            return value.ApproximateValue.ToString("0.####################E+0", CultureInfo.InvariantCulture);
        return value.Kind switch
        {
            NumericKind.Integer => Minus(value.IntegerValue.ToString(CultureInfo.InvariantCulture)),
            NumericKind.Rational => Minus($"{value.RationalValue.Numerator.ToString(CultureInfo.InvariantCulture)}/{value.RationalValue.Denominator.ToString(CultureInfo.InvariantCulture)}"),
            NumericKind.Approximate => Minus(value.ApproximateValue.ToString("G15", CultureInfo.InvariantCulture)),
            NumericKind.Complex => FormatComplex(value.ComplexValue),
            _ => value.ToString()
        };
    }

    private static string Minus(string text) => text.StartsWith('-') ? "−" + text[1..] : text;

    private static bool IsNegativeNumber(ExpressionNode node) => node switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal, Value: var text } => text.StartsWith('-'),
        NumericValueExpression { Value: var value } => value.Kind switch
        {
            NumericKind.Integer => value.IntegerValue.Sign < 0,
            NumericKind.Rational => value.RationalValue.Numerator.Sign < 0,
            NumericKind.Approximate => value.ApproximateValue < 0,
            _ => false
        },
        _ => false
    };

    private static string Magnitude(ExpressionNode number) => number is LiteralExpression literal ? literal.Value.TrimStart('-') : Format(((NumericValueExpression)number).Value).Replace("/", " ÷ ").TrimStart('−');

    private static bool IsMinusOne(ExpressionNode node) => node switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "-1" } => true,
        NumericValueExpression { Value: { Kind: NumericKind.Integer } value } => value.IntegerValue == BigInteger.MinusOne,
        _ => false
    };

    private static string FormatExpression(ExpressionNode expression, int parentPrecedence, bool school)
    {
        var (text, precedence) = expression switch
        {
            LiteralExpression literal => (Minus(literal.Value), IsNegativeNumber(literal) ? 4 : 5),
            NumericValueExpression { Value.Kind: NumericKind.Rational } rational => (Format(rational.Value).Replace("/", " ÷ "), 3),
            NumericValueExpression numeric => (Format(numeric.Value), IsNegativeNumber(numeric) ? 4 : 5),
            NamedConstantExpression constant => (constant.Name == "pi" ? "π" : constant.Name, 5),
            SymbolExpression symbol => (SubscriptName(symbol.Name), 5),
            UnaryExpression unary => ($"{Operator(unary.Operator)}{FormatExpression(unary.Operand, unary.Operator == "-" && IsNegativeOperand(unary.Operand) ? 6 : 4, school)}", 4),
            BinaryExpression binary => FormatBinary(binary, school),
            FunctionExpression { Name: "abs", Arguments.Length: 1 } absolute => ($"|{FormatExpression(absolute.Arguments[0], 0, school)}|", 5),
            FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when school => ("√" + (root.Arguments[0] is LiteralExpression or SymbolExpression ? FormatExpression(root.Arguments[0], 0, true) : $"({FormatExpression(root.Arguments[0], 0, true)})"), 5),
            FunctionExpression function => ($"{DisplayFunctionName(function.Name)}({string.Join(", ", function.Arguments.Select(argument => FormatExpression(argument, 0, school)))})", 5),
            CompositeExpression composite => (string.Join(", ", composite.Members.Select(member => FormatExpression(member, 0, school))), 0),
            BoundExpression { BinderKind: "integral" } bound => ($"∫{(bound.Lower is null ? "" : $"_{FormatExpression(bound.Lower, 5, school)}^{FormatExpression(bound.Upper!, 5, school)}")} {FormatExpression(bound.Body, 0, school)} d{bound.BinderName}", 2),
            BoundExpression bound => ($"{bound.BinderKind}({FormatExpression(bound.Body, 0, school)}, {bound.BinderName}, {FormatExpression(bound.Lower!, 0, school)}, {FormatExpression(bound.Upper!, 0, school)})", 5),
            MatrixExpression matrix => (FormatMatrix(matrix, school), 5),
            _ => (expression.CanonicalForm, 0)
        };
        return precedence < parentPrecedence ? $"({text})" : text;
    }

    private static string FormatMatrix(MatrixExpression matrix, bool school)
    {
        var rows = Enumerable.Range(0, matrix.Rows)
            .Select(row => string.Join(", ", Enumerable.Range(0, matrix.Columns)
                .Select(column => FormatExpression(matrix[row, column], 0, school))));
        return $"[{string.Join("; ", rows)}]";
    }

    private static (string Text, int Precedence) FormatBinary(BinaryExpression binary, bool school)
    {
        var precedence = binary.Operator switch { "=" => 1, "+" or "-" => 2, "*" or "/" or "%" => 3, "^" => 4, _ => 2 };
        if (binary.Operator is "+" or "-" && NegativeTerm(binary.Right, 3, school) is { } magnitude)
        {
            var sign = binary.Operator == "+" ? " − " : " + ";
            return ($"{FormatExpression(binary.Left, precedence, school)}{sign}{magnitude}", precedence);
        }
        if (binary.Operator == "*" && IsMinusOne(binary.Left) && binary.Right is not NumericValueExpression and not LiteralExpression)
            return ($"−{FormatExpression(binary.Right, 4, school)}", 4);
        if (binary.Operator == "*" && binary.Right is SymbolExpression { Name: "i" } && binary.Left is LiteralExpression or NumericValueExpression { Value.Kind: not NumericKind.Rational } && !IsNegativeNumber(binary.Left))
            return ($"{FormatExpression(binary.Left, 5, school)}i", 4);
        if (school && SchoolBinary(binary, precedence) is { } written) return (written, precedence);
        var left = FormatExpression(binary.Left, precedence + (binary.Operator == "^" ? 1 : 0), school);
        var right = FormatExpression(binary.Right, binary.Operator is "*" or "/" or "%" or "^" && IsNegativeOperand(binary.Right) ? 6 : precedence + (binary.Operator is "-" or "/" ? 1 : 0), school);
        var token = binary.Operator switch { "*" => " × ", "/" => " ÷ ", "%" => " % ", "^" => "^", "=" or "==" => " = ", "!=" => " ≠ ", "<=" => " ≤ ", ">=" => " ≥ ", "+" => " + ", "-" => " − ", _ => $" {binary.Operator} " };
        return ($"{left}{token}{right}", precedence);
    }

    private static bool IsWholeLiteral(ExpressionNode node) => node is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && !text.StartsWith('-');

    private const string Superscripts = "⁰¹²³⁴⁵⁶⁷⁸⁹";

    /// <summary>The school form of a fraction, a coefficient or a power, or null when the ordinary form is the school form too.</summary>
    private static string? SchoolBinary(BinaryExpression binary, int precedence)
    {
        switch (binary.Operator)
        {
            case "/" when IsWholeLiteral(binary.Left) && IsWholeLiteral(binary.Right):
                return $"{FormatExpression(binary.Left, 5, true)}/{FormatExpression(binary.Right, 5, true)}";
            case "^" when binary.Right is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var power } && IsWholeLiteral(binary.Right) && power.Length <= 2:
                return FormatExpression(binary.Left, precedence + 1, true) + string.Concat(power.Select(static digit => Superscripts[digit - '0']));
            case "*" when binary.Left is LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } && !IsNegativeNumber(binary.Left)
                && binary.Right is SymbolExpression or BinaryExpression { Operator: "^", Left: SymbolExpression }:
                return FormatExpression(binary.Left, 5, true) + FormatExpression(binary.Right, 4, true);
            default:
                return null;
        }
    }

    /// <summary>The text of a term with its leading minus sign removed, or null when the term is not negative.</summary>
    private static string? NegativeTerm(ExpressionNode node, int minimumPrecedence, bool school)
    {
        switch (node)
        {
            case UnaryExpression { Operator: "-" } unary:
                return FormatExpression(unary.Operand, minimumPrecedence, school);
            case LiteralExpression or NumericValueExpression when IsNegativeNumber(node):
                return Magnitude(node);
            case BinaryExpression { Operator: "/" } quotient when NegativeTerm(quotient.Left, 3, school) is { } top:
                return $"{top} ÷ {FormatExpression(quotient.Right, 4, school)}";
            case BinaryExpression { Operator: "*" } product when NegativeTerm(product.Left, 4, school) is { } factor:
                return factor == "1" ? FormatExpression(product.Right, minimumPrecedence, school) : $"{factor} × {FormatExpression(product.Right, 4, school)}";
            default:
                return null;
        }
    }

    /// <summary>A negative number or a negated term, which is bracketed when it follows another sign or an operator: 24 ÷ (−6), 2^(−3), −(−5).</summary>
    private static bool IsNegativeOperand(ExpressionNode node) => IsNegativeNumber(node) || node is UnaryExpression { Operator: "-" };

    /// <summary>B_t-1 would read back as B_t minus 1, so a subscript that holds an operator is written with its brackets: B_(t-1).</summary>
    private static string SubscriptName(string name)
    {
        var underscore = name.IndexOf('_');
        return underscore > 0 && name.IndexOfAny(['+', '-'], underscore) > 0 ? $"{name[..(underscore + 1)]}({name[(underscore + 1)..]})" : name;
    }

    private static string DisplayFunctionName(string name) => name switch { "nabla" => "∇", "nabla2" => "∇²", "nabladot" => "∇·", "nablacross" => "∇×", _ => SubscriptName(name) };

    private static string Operator(string token) => token == "-" ? "−" : token;

    private static string FormatComplex(Complex value)
    {
        var tolerance = 1e-12 * Math.Max(1, value.Magnitude);
        var real = Math.Abs(value.Real) < tolerance ? 0 : value.Real;
        var imaginary = Math.Abs(value.Imaginary) < tolerance ? 0 : value.Imaginary;
        static string Number(double part) => part.ToString("G15", CultureInfo.InvariantCulture);
        if (imaginary == 0) return Minus(Number(real));
        var magnitude = Math.Abs(imaginary);
        var unit = (magnitude == 1 ? "" : Number(magnitude)) + "i";
        if (real == 0) return imaginary < 0 ? "−" + unit : unit;
        return $"{Minus(Number(real))}{(imaginary < 0 ? " − " : " + ")}{unit}";
    }
}
