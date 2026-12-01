using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Proves that an expression of one variable keeps one strict sign on an open interval, which may be unbounded, so that it has no root there.
/// A product or quotient has the product of the signs of its factors, log u the sign of u − 1, and exp u, √u and even powers are positive where
/// they are defined and nonzero, so these are reduced first; what remains is proven directly. The interval is cut into a part at each end and a
/// closed bounded middle, and each part is settled by one of four arguments:
/// <list type="bullet">
/// <item>an outward-rounded enclosure of its values on the part;</item>
/// <item>on an unbounded part, the same for the expression divided by one of its summands whose own sign is proven, with common factors cancelled,
/// so that x² + x·cos x is read as x² times 1 + cos x / x;</item>
/// <item>on the middle, certified rational enclosures with bisection (<see cref="BoxSign"/>);</item>
/// <item>on an end part, a derivative of one sign, so the expression is monotone there and lies between its value at the inner point and its limit
/// at the end.</item>
/// </list>
/// The enclosures read the closure of the part in the extended reals: a logarithm or square root whose argument reaches 0 only as a bound gives
/// −∞ or 0 there, and a corner 0·∞ of a product counts as 0, since every product of two real numbers from the two ranges lies between the other
/// corners. A divisor that may be 0, or anything not listed, gives no enclosure, so a sign is either proven or not claimed. Constants, the ends
/// and limits come from certified rational enclosures, and library functions are widened by a few units in the last place.
/// </summary>
internal static class IntervalSign
{
    private const int MaximumBoxes = 2048;

    private readonly record struct Span(double Lo, double Hi);

    /// <summary>
    /// True when the expression is proven to have one strict sign on the open interval (lo, hi): positive when <paramref name="positiveOnly"/> is
    /// set, otherwise either sign. The ends are constants or null for an infinite end.
    /// </summary>
    internal static bool Proves(ExpressionNode subject, string variable, ExpressionNode? lower, ExpressionNode? upper, bool positiveOnly)
    {
        if (End(lower, -1) is not { } lo || End(upper, 1) is not { } hi || !(lo < hi)) return false;
        var sign = StrictSign(subject, variable, lower, upper, lo, hi, positiveOnly ? 1 : 0);
        return positiveOnly ? sign > 0 : sign != 0;
    }

    /// <summary>
    /// The proven strict sign of the expression on the interval, or 0. A wanted sign of 1 tries only a positive proof; 0 tries either. A
    /// factor whose sign is proven contributes it to a product or quotient; otherwise the expression is settled directly.
    /// </summary>
    private static int StrictSign(ExpressionNode node, string variable, ExpressionNode? lower, ExpressionNode? upper, double lo, double hi, int wanted)
    {
        int Of(ExpressionNode part) => StrictSign(part, variable, lower, upper, lo, hi, 0);
        int Wanted(int sign) => wanted == 0 || sign == wanted ? sign : 0;
        switch (node)
        {
            case UnaryExpression { Operator: "-" } negation when Of(negation.Operand) is var s && s != 0:
                return Wanted(-s);
            case BinaryExpression { Operator: "*" or "/" } binary when Ex.Mentions(binary.Left, variable) || Ex.Mentions(binary.Right, variable):
            {
                var left = Of(binary.Left);
                var right = left == 0 ? 0 : Of(binary.Right);
                if (left * right != 0) return Wanted(left * right);
                break;
            }
            case BinaryExpression { Operator: "^" } power when power.Left is not NamedConstantExpression { Name: "e" } && Ex.TryRational(power.Right, out var exponent):
            {
                // An integer power has the sign of its base when odd and is positive when even and the base is not 0; any other rational power is
                // defined here only for a base that is not negative, and is positive where the base is.
                var odd = exponent.Denominator.IsOne && !exponent.Numerator.IsEven;
                var even = exponent.Denominator.IsOne && exponent.Numerator.IsEven && !exponent.Numerator.IsZero;
                var b = Of(power.Left);
                if (odd && b != 0) return Wanted(b);
                if ((even && b != 0) || (!exponent.Denominator.IsOne && b > 0)) return Wanted(1);
                break;
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 }:
                return Wanted(1);
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } }:
                return Wanted(1);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when Of(root.Arguments[0]) > 0:
                return Wanted(1);
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } log when StrictSign(LessOne(log.Arguments[0]), variable, lower, upper, lo, hi, wanted) is var s && s != 0:
                return s;
        }
        foreach (var sign in wanted == 0 ? new[] { 1, -1 } : new[] { wanted })
        {
            if (Settles(node, variable, new Span(lo, hi), sign)) return sign;
            if (Split(node, variable, lower, upper, lo, hi, sign)) return sign;
        }
        return 0;
    }

    /// <summary>u − 1 with the constant summands of u combined, so that log(1 + v) has the sign of v.</summary>
    private static ExpressionNode LessOne(ExpressionNode u)
    {
        var constant = Rational.Zero;
        ExpressionNode? rest = null;
        foreach (var summand in Summands(u))
        {
            if (Ex.TryRational(summand, out var c)) constant += c;
            else rest = rest is null ? summand : Ex.Add(rest, summand);
        }
        constant -= Rational.One;
        if (rest is null) return Ex.Rat(constant);
        return constant == Rational.Zero ? rest : Ex.Add(rest, Ex.Rat(constant));
    }

    /// <summary>The end of the interval as a double on the outer side of its certified enclosure, so the interval used contains the true one.</summary>
    private static double? End(ExpressionNode? node, int side)
    {
        if (node is null) return side < 0 ? double.NegativeInfinity : double.PositiveInfinity;
        if (Certified(node) is not { } enclosure) return null;
        var value = side < 0 ? Down(enclosure.Lower) : Up(enclosure.Upper);
        return double.IsFinite(value) ? value : null;
    }

    /// <summary>The certified rational enclosure of a constant, or null; double evaluation can lose a constant such as e^(10⁻²⁰) − 1 entirely.</summary>
    private static CertifiedEnclosure? Certified(ExpressionNode constant)
    {
        try { return BoxEnclosure.Of(NaturalLogarithms(constant), new RationalBox(new Dictionary<string, CertifiedEnclosure>(StringComparer.Ordinal))); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or OverflowException) { return null; }
    }

    /// <summary>The largest double not above the rational, or −∞.</summary>
    private static double Down(Rational value)
    {
        var approximation = Approximate(value);
        if (double.IsNaN(approximation)) return double.NegativeInfinity;
        if (double.IsPositiveInfinity(approximation)) approximation = double.MaxValue;
        if (double.IsNegativeInfinity(approximation)) return approximation;
        for (var i = 0; i < 16 && double.IsFinite(approximation) && Exactly(approximation) > value; i++) approximation = Math.BitDecrement(approximation);
        return double.IsFinite(approximation) && Exactly(approximation) <= value ? approximation : double.NegativeInfinity;
    }

    /// <summary>The smallest double not below the rational, or +∞.</summary>
    private static double Up(Rational value) => -Down(-value);

    private static double Approximate(Rational value)
    {
        BigInteger numerator = value.Numerator, denominator = value.Denominator;
        var shift = (int)Math.Max(0, Math.Max(numerator.GetBitLength(), denominator.GetBitLength()) - 1000);
        if (shift > 0)
        {
            numerator >>= shift;
            denominator >>= shift;
            if (denominator.IsZero) return numerator.Sign > 0 ? double.PositiveInfinity : double.NegativeInfinity;
        }
        return (double)numerator / (double)denominator;
    }

    private static double Outward(double value, int side, int units)
    {
        if (!double.IsFinite(value)) return value;
        for (var i = 0; i < units; i++) value = side < 0 ? Math.BitDecrement(value) : Math.BitIncrement(value);
        return value;
    }

    /// <summary>The exact rational value of a finite double.</summary>
    private static Rational Exactly(double value)
    {
        if (value == 0) return Rational.Zero;
        var bits = BitConverter.DoubleToInt64Bits(value);
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        exponent -= 1075;
        var numerator = new BigInteger(mantissa) * (value < 0 ? -1 : 1);
        return exponent >= 0 ? new Rational(numerator * BigInteger.Pow(2, exponent), BigInteger.One) : new Rational(numerator, BigInteger.Pow(2, -exponent));
    }

    /// <summary>The whole part settled by an enclosure, or on an unbounded part by an enclosure of the expression over one of its summands.</summary>
    private static bool Settles(ExpressionNode subject, string variable, Span part, int sign)
    {
        if (Holds(Enclose(subject, variable, part), sign)) return true;
        if (double.IsFinite(part.Lo) && double.IsFinite(part.Hi)) return false;
        var summands = Summands(subject).ToList();
        if (summands.Count < 2) return false;
        foreach (var leader in summands)
        {
            // The leader's own sign times the sign of the quotient gives the sign of the whole.
            var leaderSign = Holds(Enclose(leader, variable, part), 1) ? 1 : Holds(Enclose(leader, variable, part), -1) ? -1 : 0;
            if (leaderSign == 0) continue;
            ExpressionNode? quotient = null;
            foreach (var summand in summands)
            {
                var term = ReferenceEquals(summand, leader) ? Ex.Int(1) : Cancel(summand, leader);
                quotient = quotient is null ? term : Ex.Add(quotient, term);
            }
            if (quotient is not null && Holds(Enclose(quotient, variable, part), sign * leaderSign)) return true;
        }
        return false;
    }

    /// <summary>
    /// The quotient of two products with the factors they share cancelled, each factor a base raised to an integer power, so that x·cos x / x² is
    /// read as cos x / x and its enclosure is not lost to ∞ / ∞.
    /// </summary>
    private static ExpressionNode Cancel(ExpressionNode numerator, ExpressionNode denominator)
    {
        var powers = new Dictionary<string, (ExpressionNode Base, BigInteger Power)>(StringComparer.Ordinal);
        void Collect(ExpressionNode node, BigInteger power)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "*" } product:
                    Collect(product.Left, power);
                    Collect(product.Right, power);
                    return;
                case BinaryExpression { Operator: "/" } quotient:
                    Collect(quotient.Left, power);
                    Collect(quotient.Right, -power);
                    return;
                case BinaryExpression { Operator: "^" } raised when Ex.TryRational(raised.Right, out var n) && n.Denominator.IsOne && raised.Left is not NamedConstantExpression { Name: "e" }:
                    Collect(raised.Left, power * n.Numerator);
                    return;
                default:
                    var key = node.CanonicalForm;
                    powers[key] = powers.TryGetValue(key, out var known) ? (known.Base, known.Power + power) : (node, power);
                    return;
            }
        }
        Collect(numerator, BigInteger.One);
        Collect(denominator, BigInteger.MinusOne);
        ExpressionNode top = Ex.Int(1), bottom = Ex.Int(1);
        foreach (var (factor, power) in powers.Values)
        {
            if (power.IsZero) continue;
            var magnitude = BigInteger.Abs(power);
            var term = magnitude.IsOne ? factor : Ex.Pow(factor, Ex.Rat(new Rational(magnitude, BigInteger.One)));
            if (power > 0) top = Ex.Mul(top, term); else bottom = Ex.Mul(bottom, term);
        }
        return Ex.Div(top, bottom);
    }

    /// <summary>The interval cut into end parts and a closed middle, each of which must be settled.</summary>
    private static bool Split(ExpressionNode subject, string variable, ExpressionNode? lower, ExpressionNode? upper, double lo, double hi, int sign)
    {
        var finiteLo = double.IsFinite(lo);
        var finiteHi = double.IsFinite(hi);
        if (!finiteLo && !finiteHi) return false;
        // A finite end is first taken into the closed middle itself, which suffices when the expression is defined there; otherwise a part at the
        // end is cut off, shorter each time, and settled on its own.
        double[] fractions = [0, 1.0 / 16, 1.0 / 1024, 1.0 / 1048576];
        double[] reaches = [16, 16, 1024, 1048576];
        foreach (var k in Enumerable.Range(0, fractions.Length))
        {
            var a = finiteLo ? (finiteHi ? lo + (hi - lo) * fractions[k] : lo + Math.Max(1, Math.Abs(lo)) * fractions[k]) : -Math.Max(1, Math.Abs(hi)) * reaches[k];
            var b = finiteHi ? (finiteLo ? hi - (hi - lo) * fractions[k] : hi - Math.Max(1, Math.Abs(hi)) * fractions[k]) : Math.Max(1, Math.Abs(lo)) * reaches[k];
            if (!(lo <= a && a < b && b <= hi)) continue;
            if (!Middle(subject, variable, a, b, sign)) continue;
            if ((a == lo || EndPart(subject, variable, new Span(lo, a), lower, true, sign)) && (b == hi || EndPart(subject, variable, new Span(b, hi), upper, false, sign))) return true;
        }
        return false;
    }

    /// <summary>The closed middle [a, b] settled by certified rational enclosures and bisection.</summary>
    private static bool Middle(ExpressionNode subject, string variable, double a, double b, int sign)
    {
        if (Holds(Enclose(subject, variable, new Span(a, b)), sign)) return true;
        var box = new RationalBox(new Dictionary<string, CertifiedEnclosure>(StringComparer.Ordinal) { [variable] = new(Exactly(a), Exactly(b)) });
        var target = sign > 0 ? SignTarget.Positive : SignTarget.Negative;
        try { return BoxSign.Prove(NaturalLogarithms(subject), box, target, MaximumBoxes).Outcome == BoxSignOutcome.Proven; }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or OverflowException) { return false; }
    }

    /// <summary>
    /// An end part settled by an enclosure, or by a derivative of one sign: the expression is then monotone on the part and lies between its value
    /// at the inner point and its limit at the end, so it suffices that the inner value has the sign when the expression moves away from 0 toward the
    /// end, and otherwise that the limit has the sign too (or is 0, which a strictly monotone expression does not reach).
    /// </summary>
    private static bool EndPart(ExpressionNode subject, string variable, Span part, ExpressionNode? end, bool lowerEnd, int sign)
    {
        if (Settles(subject, variable, part, sign)) return true;
        var derivative = new CalculusDifferentiator().Differentiate(subject, variable);
        if (derivative.Status != CalculusStatus.Exact || derivative.Expression is not { } raw) return false;
        // Each summand of the slope has its common factors cancelled, so x·(1/x) from the product rule is read as 1 on the open part.
        var slope = Summands(Ex.SimplifyKeeping(raw, [])).Select(summand => Cancel(summand, Ex.Int(1))).Aggregate(Ex.Add);
        var slopeSign = Holds(Enclose(slope, variable, part), 1) ? 1 : Holds(Enclose(slope, variable, part), -1) ? -1 : 0;
        if (slopeSign == 0) return false;
        var inner = lowerEnd ? part.Hi : part.Lo;
        if (!Holds(Enclose(subject, variable, new Span(inner, inner)), sign)) return false;
        // Moving from the inner point toward the end, the expression changes in the direction −slopeSign at a lower end and slopeSign at an upper end.
        var towardEnd = lowerEnd ? -slopeSign : slopeSign;
        if (towardEnd == sign) return true;
        var request = end is null ? LimitRequest.AtInfinity(subject, variable, lowerEnd ? -1 : 1)
            : LimitRequest.At(subject, variable, end, lowerEnd ? LimitDirection.FromRight : LimitDirection.FromLeft);
        LimitResult limit;
        try { limit = CalculusLimits.Evaluate(request); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return false; }
        if (!limit.IsExact) return false;
        return limit.Outcome switch
        {
            LimitOutcome.PositiveInfinity => sign > 0,
            LimitOutcome.NegativeInfinity => sign < 0,
            LimitOutcome.Finite when limit.Value is { } value && Certified(value) is { } v => sign > 0 ? v.Lower >= Rational.Zero : v.Upper <= Rational.Zero,
            _ => false,
        };
    }

    private static bool Holds(Span? span, int sign) => span is { } s && (sign > 0 ? s.Lo > 0 : s.Hi < 0);

    private static IEnumerable<ExpressionNode> Summands(ExpressionNode node)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum:
                foreach (var s in Summands(sum.Left)) yield return s;
                foreach (var s in Summands(sum.Right)) yield return s;
                break;
            case BinaryExpression { Operator: "-" } difference:
                foreach (var s in Summands(difference.Left)) yield return s;
                foreach (var s in Summands(difference.Right)) yield return Ex.Neg(s);
                break;
            default:
                yield return node;
                break;
        }
    }

    /// <summary>log read as the natural logarithm ln, the only meaning it has in the engine, so that the rational enclosures accept it.</summary>
    private static ExpressionNode NaturalLogarithms(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "log", Arguments.Length: 1 } log => Ex.Fn("ln", NaturalLogarithms(log.Arguments[0])),
        FunctionExpression function => Ex.Fn(function.Name, [.. function.Arguments.Select(NaturalLogarithms)]),
        BinaryExpression binary => new BinaryExpression(binary.Operator, NaturalLogarithms(binary.Left), NaturalLogarithms(binary.Right)),
        UnaryExpression unary => new UnaryExpression(unary.Operator, NaturalLogarithms(unary.Operand)),
        _ => node,
    };

    private static Span? Make(double lo, double hi, int units = 1)
    {
        if (double.IsNaN(lo) || double.IsNaN(hi) || lo > hi) return null;
        return new Span(Outward(lo, -1, units), Outward(hi, 1, units));
    }

    /// <summary>An outward-rounded enclosure of the values on the closure of the part, or null.</summary>
    private static Span? Enclose(ExpressionNode node, string x, Span part)
    {
        if (!Ex.Mentions(node, x))
            return Certified(node) is { } constant && Down(constant.Lower) is var lower && Up(constant.Upper) is var upper && lower <= upper ? new Span(lower, upper) : null;
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name == x:
                return part;
            case UnaryExpression { Operator: "-" } negation:
                return Enclose(negation.Operand, x, part) is { } n ? new Span(-n.Hi, -n.Lo) : null;
            case UnaryExpression { Operator: "+" } plus:
                return Enclose(plus.Operand, x, part);
            case BinaryExpression { Operator: "^" } power:
                return Power(power, x, part);
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary:
            {
                if (Enclose(binary.Left, x, part) is not { } a || Enclose(binary.Right, x, part) is not { } b) return null;
                switch (binary.Operator)
                {
                    case "+": return Make(a.Lo + b.Lo, a.Hi + b.Hi);
                    case "-": return Make(a.Lo - b.Hi, a.Hi - b.Lo);
                    case "*": return Product(a, b);
                    default:
                        return Reciprocal(b) is { } reciprocal ? Product(a, reciprocal) : null;
                }
            }
            case FunctionExpression { Arguments.Length: 1 } function:
            {
                if (Enclose(function.Arguments[0], x, part) is not { } a) return null;
                switch (function.Name)
                {
                    case "exp": return Make(Math.Exp(a.Lo), Math.Exp(a.Hi), 4);
                    case "log" or "ln":
                        if (a.Lo < 0) return null;
                        return Make(a.Lo == 0 ? double.NegativeInfinity : Math.Log(a.Lo), Math.Log(a.Hi), 4);
                    case "sqrt":
                        if (a.Lo < 0) return null;
                        return Make(Math.Sqrt(a.Lo), Math.Sqrt(a.Hi), 4);
                    case "abs":
                        return a.Lo >= 0 ? a : a.Hi <= 0 ? new Span(-a.Hi, -a.Lo) : new Span(0, Math.Max(-a.Lo, a.Hi));
                    case "sin" or "cos": return Trigonometric(function.Name, a);
                    case "tanh": return Make(Math.Tanh(a.Lo), Math.Tanh(a.Hi), 4) is { } t ? new Span(Math.Max(-1, t.Lo), Math.Min(1, t.Hi)) : null;
                    case "atan" or "arctan": return Make(Math.Atan(a.Lo), Math.Atan(a.Hi), 4);
                    default: return null;
                }
            }
            default:
                return null;
        }
    }

    /// <summary>
    /// 1/q for a span that excludes 0, rounded outward; an infinite bound gives exactly 0, which is a true bound and keeps 0·∞ corners at 0.
    /// </summary>
    private static Span? Reciprocal(Span q)
    {
        if (!(q.Lo > 0 || q.Hi < 0)) return null;
        var lo = double.IsInfinity(q.Hi) ? 0 : Outward(1 / q.Hi, -1, 1);
        var hi = double.IsInfinity(q.Lo) ? 0 : Outward(1 / q.Lo, 1, 1);
        return lo <= hi ? new Span(lo, hi) : null;
    }

    private static Span? Product(Span a, Span b)
        => Corners(Times(a.Lo, b.Lo), Times(a.Lo, b.Hi), Times(a.Hi, b.Lo), Times(a.Hi, b.Hi));

    private static double Times(double u, double v) => u == 0 || v == 0 ? 0 : u * v;

    /// <summary>sin or cos on a finite part shorter than a period, from its values at the ends and at any extreme point inside.</summary>
    private static Span Trigonometric(string name, Span a)
    {
        const double margin = 1e-12;
        if (!double.IsFinite(a.Lo) || !double.IsFinite(a.Hi) || a.Hi - a.Lo >= 2 * Math.PI || Math.Max(Math.Abs(a.Lo), Math.Abs(a.Hi)) > 1e6) return new(-1, 1);
        Func<double, double> f = name == "sin" ? Math.Sin : Math.Cos;
        // The maxima of sin are at π/2 + 2kπ and its minima at −π/2 + 2kπ; those of cos are a quarter period earlier.
        var peak = name == "sin" ? Math.PI / 2 : 0;
        bool Inside(double point)
        {
            var k = Math.Ceiling((a.Lo - point - margin) / (2 * Math.PI));
            return point + 2 * Math.PI * k <= a.Hi + margin;
        }
        var lo = Math.Min(f(a.Lo), f(a.Hi)) - margin;
        var hi = Math.Max(f(a.Lo), f(a.Hi)) + margin;
        if (Inside(peak)) hi = 1;
        if (Inside(peak + Math.PI)) lo = -1;
        return new(Math.Max(-1, lo), Math.Min(1, hi));
    }

    private static Span? Corners(double p, double q, double r, double s)
    {
        if (double.IsNaN(p) || double.IsNaN(q) || double.IsNaN(r) || double.IsNaN(s)) return null;
        return Make(Math.Min(Math.Min(p, q), Math.Min(r, s)), Math.Max(Math.Max(p, q), Math.Max(r, s)));
    }

    private static Span? Power(BinaryExpression power, string x, Span part)
    {
        if (power.Left is NamedConstantExpression { Name: "e" })
            return Enclose(power.Right, x, part) is { } exponent ? Make(Math.Exp(exponent.Lo), Math.Exp(exponent.Hi), 4) : null;
        if (Enclose(power.Left, x, part) is not { } b) return null;
        if (Ex.TryRational(power.Right, out var p))
        {
            if (p.Denominator.IsOne && BigInteger.Abs(p.Numerator) <= 64)
            {
                var n = (int)p.Numerator;
                if (n == 0) return new Span(1, 1);
                var m = Math.Abs(n);
                double lo = Math.Pow(b.Lo, m), hi = Math.Pow(b.Hi, m);
                // An odd power is increasing; an even one decreases to 0 and increases after it, and its exact lower bound 0 is kept.
                Span? positive;
                if (m % 2 == 1 || b.Lo >= 0) positive = Make(lo, hi, 4);
                else if (b.Hi <= 0) positive = Make(hi, lo, 4);
                else positive = Make(0, Math.Max(lo, hi), 4) is { } z ? new Span(0, z.Hi) : null;
                if (positive is not { } q) return null;
                if (n > 0) return q;
                return Reciprocal(q);
            }
            if (b.Lo < 0) return null;
            var exponent = p.ToDouble();
            if (exponent > 0) return Make(Math.Pow(b.Lo, exponent), Math.Pow(b.Hi, exponent), 4);
            if (!(b.Lo > 0)) return null;
            return Make(Math.Pow(b.Hi, exponent), Math.Pow(b.Lo, exponent), 4);
        }
        // b^y = exp(y ln b) for a base bounded away from zero.
        if (!(b.Lo > 0) || Enclose(power.Right, x, part) is not { } y) return null;
        var log = Make(Math.Log(b.Lo), Math.Log(b.Hi), 4)!.Value;
        return Product(y, log) is { } product ? Make(Math.Exp(product.Lo), Math.Exp(product.Hi), 4) : null;
    }
}
