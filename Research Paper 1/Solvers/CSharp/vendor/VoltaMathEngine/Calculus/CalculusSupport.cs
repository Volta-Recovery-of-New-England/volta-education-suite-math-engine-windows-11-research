using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus;

/// <summary>Expression construction and inspection helpers shared by the calculus strategies. Smart constructors fold only exact constants.</summary>
internal static class Ex
{
    internal static ExpressionNode Int(long value) => value < 0 ? new UnaryExpression("-", LiteralExpression.Integer(-(BigInteger)value)) : LiteralExpression.Integer(value);
    internal static ExpressionNode Rat(Rational value) => RationalExpression.From(value);
    internal static ExpressionNode Sym(string name) => new SymbolExpression(name);

    /// <summary>The exact rational equal to a finite double that has a short decimal form, for bounds a caller typed as numbers.</summary>
    internal static ExpressionNode Literal(double value)
    {
        if (!double.IsFinite(value)) throw new ArgumentOutOfRangeException(nameof(value), "A bound must be finite.");
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Int((long)value);
        return Rat(FromDecimal(decimal.Parse(value.ToString("R", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture)));
    }
    internal static ExpressionNode Fn(string name, params ExpressionNode[] arguments) => new FunctionExpression(name, arguments);
    internal static ExpressionNode E { get; } = new NamedConstantExpression("e", Math.E.ToString("R", CultureInfo.InvariantCulture));
    internal static ExpressionNode Pi { get; } = new NamedConstantExpression("pi", Math.PI.ToString("R", CultureInfo.InvariantCulture));

    internal static bool TryRational(ExpressionNode node, out Rational value)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } when BigInteger.TryParse(text, NumberStyles.Integer, CultureInfo.InvariantCulture, out var integer):
                value = new Rational(integer, BigInteger.One); return true;
            case LiteralExpression { LiteralKind: LiteralKind.Decimal, Value: var text } when decimal.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var number):
                value = FromDecimal(number); return true;
            case NumericValueExpression { Value.Kind: NumericKind.Integer } numeric:
                value = new Rational(numeric.Value.IntegerValue, BigInteger.One); return true;
            case NumericValueExpression { Value.Kind: NumericKind.Rational } numeric:
                value = numeric.Value.RationalValue; return true;
            case UnaryExpression { Operator: "-", Operand: var operand } when TryRational(operand, out var inner):
                value = -inner; return true;
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary when TryRational(binary.Left, out var l) && TryRational(binary.Right, out var r):
                if (binary.Operator == "/" && r == Rational.Zero) { value = default; return false; }
                value = binary.Operator switch { "+" => l + r, "-" => l - r, "*" => l * r, _ => l / r }; return true;
            case BinaryExpression { Operator: "^", Left: var b, Right: var x } when TryRational(b, out var baseValue) && TryRational(x, out var exponent) && exponent.Denominator.IsOne && BigInteger.Abs(exponent.Numerator) <= 64:
                var power = (int)exponent.Numerator;
                if (power < 0 && baseValue == Rational.Zero) { value = default; return false; }
                value = IntegerPower(baseValue, power); return true;
            default:
                value = default; return false;
        }
    }

    internal static Rational IntegerPower(Rational value, int power)
    {
        var result = Rational.One;
        var baseValue = power < 0 ? Rational.One / value : value;
        for (var i = 0; i < Math.Abs(power); i++) result *= baseValue;
        return result;
    }

    private static Rational FromDecimal(decimal number)
    {
        var bits = decimal.GetBits(number);
        var scale = (bits[3] >> 16) & 0xFF;
        var mantissa = ((BigInteger)(uint)bits[2] << 64) | ((BigInteger)(uint)bits[1] << 32) | (uint)bits[0];
        if (bits[3] < 0) mantissa = -mantissa;
        return new Rational(mantissa, BigInteger.Pow(10, scale));
    }

    internal static bool IsZero(ExpressionNode node) => TryRational(node, out var value) && value == Rational.Zero;
    internal static bool IsOne(ExpressionNode node) => TryRational(node, out var value) && value == Rational.One;

    internal static ExpressionNode Neg(ExpressionNode a)
    {
        if (TryRational(a, out var value)) return Rat(-value);
        return a is UnaryExpression { Operator: "-", Operand: var inner } ? inner : new UnaryExpression("-", a);
    }

    internal static ExpressionNode Add(ExpressionNode a, ExpressionNode b)
    {
        if (IsZero(a)) return b;
        if (IsZero(b)) return a;
        if (TryRational(a, out var x) && TryRational(b, out var y)) return Rat(x + y);
        return new BinaryExpression("+", a, b);
    }

    internal static ExpressionNode Sub(ExpressionNode a, ExpressionNode b)
    {
        if (IsZero(b)) return a;
        if (IsZero(a)) return Neg(b);
        if (TryRational(a, out var x) && TryRational(b, out var y)) return Rat(x - y);
        return new BinaryExpression("-", a, b);
    }

    internal static ExpressionNode Mul(ExpressionNode a, ExpressionNode b)
    {
        if (IsZero(a) || IsZero(b)) return Int(0);
        if (IsOne(a)) return b;
        if (IsOne(b)) return a;
        if (TryRational(a, out var x) && TryRational(b, out var y)) return Rat(x * y);
        if (TryRational(a, out var minusOne) && minusOne == -Rational.One) return Neg(b);
        if (TryRational(b, out var minusOneRight) && minusOneRight == -Rational.One) return Neg(a);
        // A whole number times a fraction over a whole number cancels: 3*(x^3/3) is x^3, 6*(x/3) is 2*x.
        if (TryRational(a, out var factor) && b is BinaryExpression { Operator: "/" } quotient && TryRational(quotient.Right, out var divisor) && divisor != Rational.Zero && (factor / divisor).Denominator.IsOne)
            return Mul(Rat(factor / divisor), quotient.Left);
        if (TryRational(b, out var factorRight) && a is BinaryExpression { Operator: "/" } quotientLeft && TryRational(quotientLeft.Right, out var divisorLeft) && divisorLeft != Rational.Zero && (factorRight / divisorLeft).Denominator.IsOne)
            return Mul(Rat(factorRight / divisorLeft), quotientLeft.Left);
        return new BinaryExpression("*", a, b);
    }

    internal static ExpressionNode Div(ExpressionNode a, ExpressionNode b)
    {
        if (IsOne(b)) return a;
        if (IsZero(a) && !IsZero(b)) return Int(0);
        if (TryRational(a, out var x) && TryRational(b, out var y) && y != Rational.Zero) return Rat(x / y);
        return new BinaryExpression("/", a, b);
    }

    internal static ExpressionNode Pow(ExpressionNode a, ExpressionNode b)
    {
        if (IsOne(b)) return a;
        if (IsZero(b)) return Int(1);
        if (IsOne(a)) return Int(1);
        if (TryRational(a, out var x) && TryRational(b, out var y) && y.Denominator.IsOne && BigInteger.Abs(y.Numerator) <= 32 && !(x == Rational.Zero && y.Numerator.Sign < 0))
            return Rat(IntegerPower(x, (int)y.Numerator));
        return new BinaryExpression("^", a, b);
    }

    internal static ExpressionNode Pow(ExpressionNode a, long exponent) => Pow(a, Int(exponent));

    internal static bool Mentions(ExpressionNode node, string variable) => node.TraversePreOrder().Any(n => n is SymbolExpression s && s.Name == variable);

    internal static bool IsConstantNode(ExpressionNode node, string variable)
        => !node.TraversePreOrder().Any(n => n is SymbolExpression s && s.Name == variable) && !node.TraversePreOrder().Any(n => n is BoundExpression b && b.BinderName == variable);

    internal static bool IsEulerConstant(ExpressionNode node, string variable)
        => node is NamedConstantExpression { Name: "e" } || (node is SymbolExpression { Name: "e" } && variable != "e");

    internal static bool IsPiConstant(ExpressionNode node, string variable)
        => node is NamedConstantExpression { Name: "pi" } || (node is SymbolExpression { Name: "pi" } && variable != "pi");

    internal static ExpressionNode Substitute(ExpressionNode node, string variable, ExpressionNode replacement)
        => Symbolics.SymbolicEngine.Substitute(node, new Dictionary<string, ExpressionNode> { [variable] = replacement });

    internal static int NodeCount(ExpressionNode node) => node.TraversePreOrder().Count();

    /// <summary>The names of free symbols other than constants, in sorted order.</summary>
    internal static IReadOnlyList<string> FreeSymbols(ExpressionNode node)
        => [.. node.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).Where(static n => !SolverRequest.IsConstantName(n)).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal)];

    internal static string Text(ExpressionNode node) => node.CanonicalForm;

    /// <summary>Simplifies through the shared simplifier, keeping any validity conditions it reports. A failed simplification returns the input.</summary>
    internal static ExpressionNode SimplifyKeeping(ExpressionNode node, List<DomainCondition> conditions)
    {
        var folded = SpecialValues.Fold(node);
        var once = SimplifyOnce(folded, conditions);
        var again = SpecialValues.Fold(once);
        return Tidy(ReferenceEquals(again, once) ? once : SimplifyOnce(again, conditions));
    }

    /// <summary>
    /// Presentation-only clean-up that never changes the value: signs inside a product move to the front (a*(-b) is -(a*b)), repeated factors become powers (y*y is y^2),
    /// and a sign next to a subtraction folds into it (a-(-b) is a+b).
    /// </summary>
    internal static ExpressionNode Tidy(ExpressionNode node)
    {
        if (node.Children.IsDefaultOrEmpty) return node;
        var rebuilt = Symbolics.SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Tidy)]);
        if (rebuilt is BinaryExpression { Operator: "+" or "-" or "*" } or UnaryExpression { Operator: "-" } && TryLinearInPi(rebuilt, out var constant, out var piCoefficient))
        {
            if (piCoefficient == Rational.Zero) return Rat(constant);
            if (constant == Rational.Zero) return piCoefficient == Rational.One ? Pi : Mul(Rat(piCoefficient), Pi);
        }
        switch (rebuilt)
        {
            case UnaryExpression { Operator: "-", Operand: UnaryExpression { Operator: "-" } inner }:
                return inner.Operand;
            case BinaryExpression { Operator: "-", Right: UnaryExpression { Operator: "-" } negated } subtraction:
                return new BinaryExpression("+", subtraction.Left, negated.Operand);
            case BinaryExpression { Operator: "+", Right: UnaryExpression { Operator: "-" } negated } addition:
                return new BinaryExpression("-", addition.Left, negated.Operand);
            case BinaryExpression { Operator: "/" } quotient when TryRational(quotient.Right, out var divisor) && (divisor == Rational.One || divisor == -Rational.One):
                return divisor == Rational.One ? quotient.Left : Tidy(new UnaryExpression("-", quotient.Left));
            case BinaryExpression { Operator: "*" } product:
                return TidyProduct(product);
            // An even power of a square root is the radicand to half that power wherever the root exists, so it never needs the root.
            case BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root } power
                when TryRational(power.Right, out var exponent) && exponent.Denominator == 1 && exponent.Numerator > 0 && exponent.Numerator % 2 == 0:
                var half = (int)(exponent.Numerator / 2);
                return half == 1 ? root.Arguments[0] : new BinaryExpression("^", root.Arguments[0], Int(half));
            // An odd power of a square root of an integer is a whole power of the radicand times one root: sqrt(3)^3 is 3*sqrt(3).
            case BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "sqrt", Arguments.Length: 1 } oddRoot } oddPower
                when TryRational(oddRoot.Arguments[0], out var radicand) && radicand.Denominator == 1 && radicand.Numerator > 0
                     && TryRational(oddPower.Right, out var odd) && odd.Denominator == 1 && odd.Numerator >= 3 && odd.Numerator % 2 == 1 && odd.Numerator < 64:
                return Tidy(new BinaryExpression("*", Pow(oddRoot.Arguments[0], (long)(odd.Numerator - 1) / 2), oddRoot));
            default:
                return rebuilt;
        }
    }

    /// <summary>Reads a node that is exactly c + k*pi with rational c and k; anything else (including pi*pi) is not linear and returns false.</summary>
    private static bool TryLinearInPi(ExpressionNode node, out Rational constant, out Rational piCoefficient)
    {
        constant = Rational.Zero;
        piCoefficient = Rational.Zero;
        if (TryRational(node, out var q)) { constant = q; return true; }
        switch (node)
        {
            case NamedConstantExpression { Name: "pi" }:
                piCoefficient = Rational.One;
                return true;
            case UnaryExpression { Operator: "-" } negation when TryLinearInPi(negation.Operand, out var c, out var k):
                constant = -c;
                piCoefficient = -k;
                return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryLinearInPi(sum.Left, out var lc, out var lk) && TryLinearInPi(sum.Right, out var rc, out var rk):
                var sign = sum.Operator == "+" ? Rational.One : new Rational(-1, 1);
                constant = lc + sign * rc;
                piCoefficient = lk + sign * rk;
                return true;
            case BinaryExpression { Operator: "*" } product when TryLinearInPi(product.Left, out var ac, out var ak) && TryLinearInPi(product.Right, out var bc, out var bk):
                if (ak != Rational.Zero && bk != Rational.Zero) return false;
                constant = ac * bc;
                piCoefficient = ac * bk + ak * bc;
                return true;
            default:
                return false;
        }
    }

    private static ExpressionNode TidyProduct(BinaryExpression product)
    {
        var factors = new List<ExpressionNode>();
        var negative = false;
        void Collect(ExpressionNode factor)
        {
            while (factor is UnaryExpression { Operator: "-" } sign) { negative = !negative; factor = sign.Operand; }
            if (factor is BinaryExpression { Operator: "*" } inner) { Collect(inner.Left); Collect(inner.Right); }
            else factors.Add(factor);
        }
        Collect(product);

        // Rational factors collapse into one leading coefficient.
        var coefficient = Rational.One;
        var rationalCount = 0;
        foreach (var factor in factors)
            if (TryRational(factor, out var q)) { coefficient *= q; rationalCount++; }
        if (rationalCount > 1)
        {
            if (coefficient == Rational.Zero) return Int(0);
            var others = factors.Where(f => !TryRational(f, out _)).ToList();
            factors.Clear();
            if (coefficient != Rational.One || others.Count == 0) factors.Add(Rat(coefficient));
            factors.AddRange(others);
        }

        (ExpressionNode Base, int Power) Split(ExpressionNode factor)
            => factor is BinaryExpression { Operator: "^" } power && Ex.TryRational(power.Right, out var exponent) && exponent.Denominator == System.Numerics.BigInteger.One && exponent.Numerator > 0 && exponent.Numerator < 64
                ? (power.Left, (int)exponent.Numerator) : (factor, 1);

        var merged = new List<ExpressionNode>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var factor in factors)
        {
            var (factorBase, _) = Split(factor);
            if (Ex.TryRational(factorBase, out _) || !seen.Add(factorBase.CanonicalForm)) { if (Ex.TryRational(factorBase, out _)) merged.Add(factor); continue; }
            var total = factors.Where(f => Split(f).Base.CanonicalForm == factorBase.CanonicalForm).Sum(f => Split(f).Power);
            merged.Add(total == 1 ? factorBase : new BinaryExpression("^", factorBase, Ex.Int(total)));
        }
        ExpressionNode result = merged[0];
        for (var i = 1; i < merged.Count; i++) result = new BinaryExpression("*", result, merged[i]);
        return negative ? new UnaryExpression("-", result) : result;
    }

    private static ExpressionNode SimplifyOnce(ExpressionNode node, List<DomainCondition> conditions)
    {
        try
        {
            var result = Symbolics.SymbolicEngine.Simplify(node, new Symbolics.SymbolicContext(Symbolics.AssumptionContext.Empty));
            if (result.Expression is null || result.Status is Symbolics.SymbolicResultStatus.Failed or Symbolics.SymbolicResultStatus.Incomplete) return node;
            foreach (var condition in result.ValidityConditions)
                if (!conditions.Any(c => c.Subject.Equals(condition))) conditions.Add(new(condition, DomainRelation.Holds, "Introduced by simplification."));
            return result.Expression;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return node;
        }
    }

    internal static ExpressionNode RawSimplify(ExpressionNode node) => SimplifyOnce(node, []);
}

/// <summary>
/// Exact values of elementary functions at the arguments the shared simplifier leaves alone: zero, one, and multiples of 15 degrees that have
/// closed forms. Only arguments that are provably those constants are rewritten; anything else is returned untouched.
/// </summary>
internal static class SpecialValues
{
    internal static ExpressionNode Fold(ExpressionNode node)
    {
        switch (node)
        {
            case UnaryExpression unary:
                {
                    var operand = Fold(unary.Operand);
                    return ReferenceEquals(operand, unary.Operand) ? node : new UnaryExpression(unary.Operator, operand);
                }
            case BinaryExpression binary:
                {
                    var left = Fold(binary.Left);
                    var right = Fold(binary.Right);
                    // b^0 is 1 for any nonzero base, including a named constant; 0^0 is left alone.
                    if (binary.Operator == "^" && Ex.IsZero(right) && !Ex.IsZero(left) && (left is NamedConstantExpression || Ex.TryRational(left, out _))) return Ex.Int(1);
                    var rebuiltBinary = ReferenceEquals(left, binary.Left) && ReferenceEquals(right, binary.Right) ? node : new BinaryExpression(binary.Operator, left, right);
                    return binary.Operator == "*" ? ReduceImaginaryFactors(rebuiltBinary) : rebuiltBinary;
                }
            case FunctionExpression function:
                {
                    var changed = false;
                    var args = new ExpressionNode[function.Arguments.Length];
                    for (var i = 0; i < args.Length; i++)
                    {
                        args[i] = Fold(function.Arguments[i]);
                        changed |= !ReferenceEquals(args[i], function.Arguments[i]);
                    }
                    var rebuilt = changed ? new FunctionExpression(function.Name, args) : function;
                    return args.Length == 1 && Evaluate(function.Name.ToLowerInvariant(), args[0]) is { } value ? value : rebuilt;
                }
            default:
                return node;
        }
    }

    private static ExpressionNode? Evaluate(string name, ExpressionNode argument)
    {
        var zero = IsExactly(argument, 0);
        var one = IsExactly(argument, 1);
        switch (name)
        {
            case "exp" when zero: return Ex.Int(1);
            case "ln" or "log" when one: return Ex.Int(0);
            case "ln" when argument is NamedConstantExpression { Name: "e" }: return Ex.Int(1);
            case "ln" when argument is SymbolExpression { Name: "i" }: return PrincipalLogOfUnit(Rational.One, new Rational(1, 2));
            case "ln" when argument is UnaryExpression { Operator: "-", Operand: SymbolExpression { Name: "i" } }: return PrincipalLogOfUnit(Rational.One, new Rational(-1, 2));
            case "ln" when Ex.TryRational(argument, out var negativeOne) && negativeOne == new Rational(-1, 1): return PrincipalLogOfUnit(Rational.One, Rational.One);
            case "atan" or "tanh" or "sinh" or "asinh" or "asin" or "atanh" when zero: return Ex.Int(0);
            case "cosh" when zero: return Ex.Int(1);
            case "sqrt" when Ex.TryRational(argument, out var radicand) && SquareRoot(radicand) is { } root: return Ex.Rat(root);
            case "acos" or "acosh" when one: return Ex.Int(0);
            case "asin" when one: return PiMultiple(new Rational(1, 2));
            case "asin" when IsExactly(argument, -1): return PiMultiple(new Rational(-1, 2));
            case "acos" when zero: return PiMultiple(new Rational(1, 2));
            case "acos" when IsExactly(argument, -1): return PiMultiple(Rational.One);
            case "asin" when IsHalf(argument, 1): return PiMultiple(new Rational(1, 6));
            case "asin" when IsHalf(argument, -1): return PiMultiple(new Rational(-1, 6));
            case "acos" when IsHalf(argument, 1): return PiMultiple(new Rational(1, 3));
            case "acos" when IsHalf(argument, -1): return PiMultiple(new Rational(2, 3));
            case "atan" when one: return PiMultiple(new Rational(1, 4));
            case "atan" when IsExactly(argument, -1): return PiMultiple(new Rational(-1, 4));
            case "abs" when Ex.TryRational(argument, out var magnitude): return Ex.Rat(magnitude < Rational.Zero ? -magnitude : magnitude);
            case "sin" or "cos" or "tan" or "cot" or "sec" or "csc":
                return Trigonometric(name, argument);
            default: return null;
        }
    }

    /// <summary>
    /// Repeated bare factors of the imaginary unit in one product collapse by i^2 = -1, so i*i*i becomes -i. Only the factor i itself is
    /// counted; i inside a power or function argument is left to the owner of that form.
    /// </summary>
    private static ExpressionNode ReduceImaginaryFactors(ExpressionNode product)
    {
        var factors = new List<ExpressionNode>();
        Flatten(product, factors);
        var count = factors.Count(static f => f is SymbolExpression { Name: "i" });
        if (count < 2) return product;
        var rest = factors.Where(static f => f is not SymbolExpression { Name: "i" }).ToList();
        var negative = count % 4 >= 2;
        if (count % 2 == 1) rest.Add(new SymbolExpression("i"));
        ExpressionNode result = rest.Count == 0 ? Ex.Int(1) : rest.Aggregate(Ex.Mul);
        return negative ? Ex.Neg(result) : result;
    }

    private static void Flatten(ExpressionNode node, List<ExpressionNode> factors)
    {
        if (node is BinaryExpression { Operator: "*" } product)
        {
            Flatten(product.Left, factors);
            Flatten(product.Right, factors);
        }
        else factors.Add(node);
    }

    /// <summary>Ln of a unit-modulus value is i times its principal argument, here given as a rational multiple of pi (the branch is (-pi, pi]).</summary>
    private static ExpressionNode PrincipalLogOfUnit(Rational modulusLog, Rational piMultiple)
        => Ex.Mul(Ex.Mul(Ex.Rat(piMultiple), Ex.Pi), new SymbolExpression("i"));

    private static ExpressionNode PiMultiple(Rational multiple) => Ex.Mul(Ex.Rat(multiple), Ex.Pi);

    private static bool IsExactly(ExpressionNode node, int value)
        => Ex.TryRational(node, out var q) && q == new Rational(value, 1);

    /// <summary>True when the node is exactly sign/2, the argument at which asin and acos take the values ±π/6, π/3 and 2π/3.</summary>
    private static bool IsHalf(ExpressionNode node, int sign)
        => Ex.TryRational(node, out var q) && q == new Rational(sign, 2);

    private static ExpressionNode? Trigonometric(string name, ExpressionNode argument)
    {
        int degrees;
        if (IsExactly(argument, 0)) degrees = 0;
        else
        {
            if (PiMultiple(argument) is not { } turns) return null;
            var twelfths = turns * new Rational(12, 1);
            if (!twelfths.Denominator.IsOne) return null;
            var n = (int)(((twelfths.Numerator % 24) + 24) % 24);
            degrees = n * 15;
        }
        var folded = degrees % 180;
        var reference = folded > 90 ? 180 - folded : folded;
        if (reference is not (0 or 30 or 45 or 60 or 90)) return null;
        var sin = Magnitude(reference);
        var cos = Magnitude(90 - reference);
        if (sin is null || cos is null) return null;
        if (degrees > 180) sin = Ex.Neg(sin);
        if (degrees is > 90 and < 270) cos = Ex.Neg(cos);
        var sinZero = degrees % 180 == 0;
        var cosZero = degrees % 180 == 90;
        switch (name)
        {
            case "sin": return sin;
            case "cos": return cos;
            case "tan": return cosZero ? null : Ex.Div(sin, cos);
            case "cot": return sinZero ? null : Ex.Div(cos, sin);
            case "sec": return cosZero ? null : Ex.Div(Ex.Int(1), cos);
            case "csc": return sinZero ? null : Ex.Div(Ex.Int(1), sin);
        }
        return null;
    }

    private static Rational? SquareRoot(Rational value)
    {
        if (value < Rational.Zero) return null;
        var n = ExactRoot(value.Numerator);
        var d = ExactRoot(value.Denominator);
        return n is { } a && d is { } b ? new Rational(a, b) : null;
    }

    private static System.Numerics.BigInteger? ExactRoot(System.Numerics.BigInteger value)
    {
        if (value.Sign < 0) return null;
        var guess = (System.Numerics.BigInteger)Math.Sqrt((double)value);
        for (var candidate = guess - 2; candidate <= guess + 2; candidate++)
            if (candidate.Sign >= 0 && candidate * candidate == value) return candidate;
        return null;
    }

    /// <summary>The rational r when the node is exactly r times pi, built only from pi, rational numbers, sums, differences, negation, products and quotients by rationals.</summary>
    internal static Rational? PiMultiple(ExpressionNode node)
    {
        if (Ex.TryRational(node, out var plain)) return plain == Rational.Zero ? Rational.Zero : null;
        switch (node)
        {
            case NamedConstantExpression { Name: "pi" }: return Rational.One;
            case UnaryExpression { Operator: "-", Operand: var operand }: return PiMultiple(operand) is { } v ? Rational.Zero - v : null;
            case UnaryExpression { Operator: "+", Operand: var operand }: return PiMultiple(operand);
            case BinaryExpression { Operator: "+" or "-" } sum:
                {
                    if (PiMultiple(sum.Left) is not { } l || PiMultiple(sum.Right) is not { } r) return null;
                    return sum.Operator == "+" ? l + r : l - r;
                }
            case BinaryExpression { Operator: "*" } product:
                {
                    if (Ex.TryRational(product.Left, out var k) && PiMultiple(product.Right) is { } r1) return k * r1;
                    if (Ex.TryRational(product.Right, out var k2) && PiMultiple(product.Left) is { } r2) return k2 * r2;
                    return null;
                }
            case BinaryExpression { Operator: "/" } quotient when Ex.TryRational(quotient.Right, out var divisor) && divisor != Rational.Zero:
                return PiMultiple(quotient.Left) is { } numerator ? numerator / divisor : null;
            default: return null;
        }
    }

    private static ExpressionNode? Magnitude(int degrees) => degrees switch
    {
        0 => Ex.Int(0),
        30 => Ex.Rat(new Rational(1, 2)),
        45 => Ex.Div(Ex.Fn("sqrt", Ex.Int(2)), Ex.Int(2)),
        60 => Ex.Div(Ex.Fn("sqrt", Ex.Int(3)), Ex.Int(2)),
        90 => Ex.Int(1),
        _ => null
    };
}

/// <summary>Compiles an expression of one variable into a double-precision function. Undefined points evaluate to NaN; nothing here is exact.</summary>
internal static class DoubleFunction
{
    internal static bool TryCompile(ExpressionNode expression, string variable, out Func<double, double> function, out string diagnostic)
    {
        try
        {
            var compiled = Build(expression, variable);
            function = compiled;
            diagnostic = "";
            return true;
        }
        catch (NotSupportedException exception)
        {
            function = static _ => double.NaN;
            diagnostic = exception.Message;
            return false;
        }
    }

    internal static Func<double, double> Compile(ExpressionNode expression, string variable)
        => TryCompile(expression, variable, out var function, out var diagnostic) ? function : throw new NotSupportedException(diagnostic);

    [ThreadStatic] private static string? _secondName;
    [ThreadStatic] private static double[]? _secondCell;

    /// <summary>Compiles an expression of two variables. The second variable is read from a cell each call, so the returned function is not safe to share between threads.</summary>
    internal static bool TryCompile2(ExpressionNode expression, string first, string second, out Func<double, double, double> function)
    {
        var cell = new double[1];
        _secondName = second;
        _secondCell = cell;
        try
        {
            var compiled = Build(expression, first);
            function = (x, y) => { cell[0] = y; return compiled(x); };
            return true;
        }
        catch (NotSupportedException)
        {
            function = static (_, _) => double.NaN;
            return false;
        }
        finally
        {
            _secondName = null;
            _secondCell = null;
        }
    }

    [ThreadStatic] private static Dictionary<string, double[]>? _extraCells;

    /// <summary>Compiles an expression of several variables. The function reads its values positionally in the order of <paramref name="names"/>; it is not safe to share between threads.</summary>
    internal static bool TryCompileN(ExpressionNode expression, IReadOnlyList<string> names, out Func<double[], double> function)
    {
        if (names.Count == 0) { function = static _ => double.NaN; return false; }
        var cells = new double[names.Count];
        var extra = new Dictionary<string, double[]>(StringComparer.Ordinal);
        var holders = new double[names.Count][];
        for (var i = 1; i < names.Count; i++) { holders[i] = new double[1]; extra[names[i]] = holders[i]; }
        _extraCells = extra;
        try
        {
            var compiled = Build(expression, names[0]);
            function = values =>
            {
                for (var i = 1; i < holders.Length; i++) holders[i][0] = values[i];
                return compiled(values[0]);
            };
            return true;
        }
        catch (NotSupportedException)
        {
            function = static _ => double.NaN;
            return false;
        }
        finally
        {
            _extraCells = null;
        }
    }

    private static Func<double, double> Build(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal:
                {
                    var value = double.Parse(literal.Value, CultureInfo.InvariantCulture);
                    return _ => value;
                }
            case NumericValueExpression numeric:
                {
                    var value = numeric.Value.ToDouble();
                    return _ => value;
                }
            case NamedConstantExpression { Name: "pi" }: return _ => Math.PI;
            case NamedConstantExpression { Name: "e" }: return _ => Math.E;
            case SymbolExpression { Name: var name } when name == variable: return x => x;
            case SymbolExpression { Name: var name } when _secondName is not null && name == _secondName && _secondCell is { } cell: return _ => cell[0];
            case SymbolExpression { Name: var extraName } when _extraCells is not null && _extraCells.TryGetValue(extraName, out var extraCell): return _ => extraCell[0];
            case SymbolExpression { Name: "pi" }: return _ => Math.PI;
            case SymbolExpression { Name: "e" }: return _ => Math.E;
            case SymbolExpression symbol: throw new NotSupportedException("The symbol '" + symbol.Name + "' has no value.");
            case UnaryExpression { Operator: "-", Operand: var operand }:
                {
                    var inner = Build(operand, variable);
                    return x => -inner(x);
                }
            case BinaryExpression { Operator: "+" } sum:
                {
                    var (l, r) = (Build(sum.Left, variable), Build(sum.Right, variable));
                    return x => l(x) + r(x);
                }
            case BinaryExpression { Operator: "-" } difference:
                {
                    var (l, r) = (Build(difference.Left, variable), Build(difference.Right, variable));
                    return x => l(x) - r(x);
                }
            case BinaryExpression { Operator: "*" } product:
                {
                    var (l, r) = (Build(product.Left, variable), Build(product.Right, variable));
                    return x => l(x) * r(x);
                }
            case BinaryExpression { Operator: "/" } quotient:
                {
                    var (l, r) = (Build(quotient.Left, variable), Build(quotient.Right, variable));
                    return x => { var d = r(x); return d == 0 ? double.NaN : l(x) / d; };
                }
            case BinaryExpression { Operator: "^" } power:
                {
                    var (l, r) = (Build(power.Left, variable), Build(power.Right, variable));
                    return x => RealPower(l(x), r(x));
                }
            case FunctionExpression function: return BuildFunction(function, variable);
            case PiecewiseExpression piecewise: return BuildPiecewise(piecewise, variable);
            default: throw new NotSupportedException("The expression form '" + node.GetType().Name + "' cannot be evaluated numerically.");
        }
    }

    internal static double RealPower(double b, double e)
    {
        if (double.IsNaN(b) || double.IsNaN(e)) return double.NaN;
        if (b == 0 && e < 0) return double.NaN;
        if (b == 0 && e == 0) return double.NaN;
        if (b < 0 && Math.Abs(e - Math.Round(e)) > 1e-12) return double.NaN;
        return b < 0 ? Math.Pow(b, Math.Round(e)) : Math.Pow(b, e);
    }

    private static Func<double, double> BuildFunction(FunctionExpression function, string variable)
    {
        var name = function.Name.ToLowerInvariant();
        if (name == "root" && function.Arguments.Length == 2)
        {
            var (n, radicand) = (Build(function.Arguments[0], variable), Build(function.Arguments[1], variable));
            return x =>
            {
                var index = n(x); var value = radicand(x);
                if (index < 1 || Math.Abs(index - Math.Round(index)) > 1e-12) return double.NaN;
                var k = (long)Math.Round(index);
                if (value >= 0) return Math.Pow(value, 1.0 / k);
                return k % 2 == 1 ? -Math.Pow(-value, 1.0 / k) : double.NaN;
            };
        }
        if (name == "log" && function.Arguments.Length == 2)
        {
            var (b, a) = (Build(function.Arguments[0], variable), Build(function.Arguments[1], variable));
            return x => { var bx = b(x); var ax = a(x); return bx <= 0 || bx == 1 || ax <= 0 ? double.NaN : Math.Log(ax) / Math.Log(bx); };
        }
        if (name == "spml" && function.Arguments.Length == 3)
        {
            var (alpha, beta, z) = (Build(function.Arguments[0], variable), Build(function.Arguments[1], variable), Build(function.Arguments[2], variable));
            // Only a value the Mittag-Leffler provider labels exact or numerical is passed on; an estimate or a refusal is NaN, so a caller that
            // labels its own result numerical never builds it on a weaker value. With real α, β and z the value is real, and the provider's
            // imaginary part is rounding left by its complex arithmetic.
            return x =>
            {
                var value = SpecialFunctions.Named.MittagLefflerFunction.Value(alpha(x), beta(x), z(x));
                return value.IsRefusal || value.Status > NumericalMethods.Approximation.ApproximationStatus.Numerical ? double.NaN : value.Real;
            };
        }
        if (function.Arguments.Length != 1) throw new NotSupportedException("The function '" + function.Name + "' with " + function.Arguments.Length + " arguments cannot be evaluated numerically.");
        var f = Build(function.Arguments[0], variable);
        return name switch
        {
            "sin" => x => Math.Sin(f(x)),
            "cos" => x => Math.Cos(f(x)),
            "tan" => x => Math.Tan(f(x)),
            "sec" => x => Reciprocal(Math.Cos(f(x))),
            "csc" => x => Reciprocal(Math.Sin(f(x))),
            "cot" => x => { var t = Math.Tan(f(x)); return Reciprocal(t); },
            "asin" or "arcsin" => x => { var v = f(x); return Math.Abs(v) > 1 ? double.NaN : Math.Asin(v); },
            "acos" or "arccos" => x => { var v = f(x); return Math.Abs(v) > 1 ? double.NaN : Math.Acos(v); },
            "atan" or "arctan" => x => Math.Atan(f(x)),
            "sinh" => x => Math.Sinh(f(x)),
            "cosh" => x => Math.Cosh(f(x)),
            "tanh" => x => Math.Tanh(f(x)),
            "sech" => x => 1 / Math.Cosh(f(x)),
            "csch" => x => Reciprocal(Math.Sinh(f(x))),
            "coth" => x => Reciprocal(Math.Tanh(f(x))),
            "asinh" or "arsinh" or "arcsinh" => x => Math.Asinh(f(x)),
            "acosh" or "arcosh" or "arccosh" => x => { var v = f(x); return v < 1 ? double.NaN : Math.Acosh(v); },
            "atanh" or "artanh" or "arctanh" => x => { var v = f(x); return Math.Abs(v) >= 1 ? double.NaN : Math.Atanh(v); },
            "exp" => x => Math.Exp(f(x)),
            "ln" or "log" => x => { var v = f(x); return v <= 0 ? double.NaN : Math.Log(v); },
            "sqrt" => x => { var v = f(x); return v < 0 ? double.NaN : Math.Sqrt(v); },
            "gamma" or "spgamma" => x => SpecialFunctions.RealSpecialFunctions.Gamma(f(x)),
            "erf" or "sperf" => x => SpecialFunctions.RealSpecialFunctions.Erf(f(x)),
            "erfc" or "sperfc" => x => SpecialFunctions.RealSpecialFunctions.Erfc(f(x)),
            "erfinv" or "sperfinv" => x => SpecialFunctions.RealSpecialFunctions.ErfInv(f(x)),
            "erfcinv" or "sperfcinv" => x => SpecialFunctions.RealSpecialFunctions.ErfcInv(f(x)),
            "abs" => x => Math.Abs(f(x)),
            "sign" => x => { var v = f(x); return double.IsNaN(v) ? double.NaN : Math.Sign(v); },
            _ => throw new NotSupportedException("The function '" + function.Name + "' cannot be evaluated numerically.")
        };
    }

    private static double Reciprocal(double value) => value == 0 ? double.NaN : 1 / value;

    private static Func<double, double> BuildPiecewise(PiecewiseExpression piecewise, string variable)
    {
        var branches = new List<(Func<double, bool> Condition, Func<double, double> Value)>();
        foreach (var branch in piecewise.Branches) branches.Add((BuildCondition(branch.Condition, variable), Build(branch.Value, variable)));
        var otherwise = piecewise.Otherwise is null ? null : Build(piecewise.Otherwise, variable);
        return x =>
        {
            foreach (var (condition, value) in branches)
                if (condition(x)) return value(x);
            return otherwise is null ? double.NaN : otherwise(x);
        };
    }

    private static Func<double, bool> BuildCondition(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var text }: { var b = bool.Parse(text); return _ => b; }
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }: { var inner = BuildCondition(operand, variable); return x => !inner(x); }
            case BinaryExpression { Operator: "and" or "&&" } and: { var (l, r) = (BuildCondition(and.Left, variable), BuildCondition(and.Right, variable)); return x => l(x) && r(x); }
            case BinaryExpression { Operator: "or" or "||" } or: { var (l, r) = (BuildCondition(or.Left, variable), BuildCondition(or.Right, variable)); return x => l(x) || r(x); }
            case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "==" or "!=" } comparison:
                {
                    var (l, r) = (Build(comparison.Left, variable), Build(comparison.Right, variable));
                    var op = comparison.Operator;
                    return x =>
                    {
                        var (a, b) = (l(x), r(x));
                        if (double.IsNaN(a) || double.IsNaN(b)) return false;
                        return op switch { "<" => a < b, "<=" => a <= b, ">" => a > b, ">=" => a >= b, "==" => a == b, _ => a != b };
                    };
                }
            default: throw new NotSupportedException("The piecewise condition cannot be evaluated numerically.");
        }
    }

    internal static IntervalSet? ConditionSet(ExpressionNode condition, string variable)
        => ConditionIntervals.TryToIntervalSet(condition, variable).Set;
}
