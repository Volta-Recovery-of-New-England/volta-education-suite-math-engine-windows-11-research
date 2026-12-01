using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>An exact Gaussian rational a + b·i with a and b rational.</summary>
internal readonly record struct Qi(Rational Re, Rational Im)
{
    internal static Qi Zero => new(Rational.Zero, Rational.Zero);
    internal static Qi One => new(Rational.One, Rational.Zero);
    internal static Qi I => new(Rational.Zero, Rational.One);
    internal static Qi Of(Rational value) => new(value, Rational.Zero);
    internal static Qi Of(long value) => new(new Rational(value, 1), Rational.Zero);
    internal bool IsZero => Re.Numerator.IsZero && Im.Numerator.IsZero;
    internal Qi Conjugate => new(Re, -Im);
    internal Rational NormSquared => Re * Re + Im * Im;
    internal Complex ToComplex() => new(Re.ToDouble(), Im.ToDouble());
    public static Qi operator +(Qi a, Qi b) => new(a.Re + b.Re, a.Im + b.Im);
    public static Qi operator -(Qi a, Qi b) => new(a.Re - b.Re, a.Im - b.Im);
    public static Qi operator -(Qi a) => new(-a.Re, -a.Im);
    public static Qi operator *(Qi a, Qi b) => new(a.Re * b.Re - a.Im * b.Im, a.Re * b.Im + a.Im * b.Re);
    public static Qi operator /(Qi a, Qi b)
    {
        var n = b.NormSquared;
        if (n.Numerator.IsZero) throw new DivideByZeroException("Division by zero.");
        var p = a * b.Conjugate;
        return new(p.Re / n, p.Im / n);
    }

    public override string ToString()
    {
        if (Im.Numerator.IsZero) return Re.ToString();
        var im = Im == Rational.One ? "i" : Im == -Rational.One ? "-i" : $"{Im}*i";
        if (Re.Numerator.IsZero) return im;
        return Im.Numerator.Sign < 0 ? $"{Re} - {(Im == -Rational.One ? "i" : $"{-Im}*i")}" : $"{Re} + {im}";
    }
}

/// <summary>A polynomial in one variable with Gaussian rational coefficients, stored from the constant term up with no trailing zeros.</summary>
internal sealed class QPoly
{
    private readonly Qi[] c;

    internal QPoly(IEnumerable<Qi> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        c = [.. list];
    }

    internal static QPoly Zero { get; } = new([]);
    internal static QPoly One { get; } = new([Qi.One]);
    internal static QPoly X { get; } = new([Qi.Zero, Qi.One]);
    internal static QPoly Constant(Qi value) => new([value]);

    internal int Degree => c.Length - 1;
    internal bool IsZero => c.Length == 0;
    internal Qi this[int k] => k >= 0 && k < c.Length ? c[k] : Qi.Zero;
    internal Qi Leading => IsZero ? Qi.Zero : c[^1];
    internal IReadOnlyList<Qi> Coefficients => c;

    /// <summary>The order of vanishing at z = 0.</summary>
    internal int LowOrder { get { for (var k = 0; k < c.Length; k++) if (!c[k].IsZero) return k; return int.MaxValue; } }

    public static QPoly operator +(QPoly a, QPoly b) => new(Enumerable.Range(0, Math.Max(a.c.Length, b.c.Length)).Select(k => a[k] + b[k]));
    public static QPoly operator -(QPoly a, QPoly b) => new(Enumerable.Range(0, Math.Max(a.c.Length, b.c.Length)).Select(k => a[k] - b[k]));
    public static QPoly operator -(QPoly a) => new(a.c.Select(x => -x));

    public static QPoly operator *(QPoly a, QPoly b)
    {
        if (a.IsZero || b.IsZero) return Zero;
        var r = new Qi[a.c.Length + b.c.Length - 1];
        for (var i = 0; i < r.Length; i++) r[i] = Qi.Zero;
        for (var i = 0; i < a.c.Length; i++)
        {
            if (a.c[i].IsZero) continue;
            for (var j = 0; j < b.c.Length; j++) r[i + j] += a.c[i] * b.c[j];
        }
        return new(r);
    }

    internal QPoly Scale(Qi s) => new(c.Select(x => x * s));

    internal (QPoly Quotient, QPoly Remainder) DivRem(QPoly d)
    {
        if (d.IsZero) throw new DivideByZeroException("Polynomial division by zero.");
        var rem = c.ToArray();
        var q = new Qi[Math.Max(0, c.Length - d.c.Length + 1)];
        for (var i = 0; i < q.Length; i++) q[i] = Qi.Zero;
        for (var k = c.Length - d.c.Length; k >= 0; k--)
        {
            var factor = rem[k + d.c.Length - 1] / d.Leading;
            q[k] = factor;
            if (factor.IsZero) continue;
            for (var j = 0; j < d.c.Length; j++) rem[k + j] -= factor * d.c[j];
        }
        return (new QPoly(q), new QPoly(rem));
    }

    internal QPoly Monic() => IsZero ? this : Scale(Qi.One / Leading);

    internal static QPoly Gcd(QPoly a, QPoly b)
    {
        while (!b.IsZero) (a, b) = (b, a.DivRem(b).Remainder);
        return a.IsZero ? Zero : a.Monic();
    }

    internal static QPoly Lcm(QPoly a, QPoly b) => a.IsZero || b.IsZero ? Zero : (a * b).DivRem(Gcd(a, b)).Quotient.Monic();

    internal QPoly Derivative() => new(Enumerable.Range(1, Math.Max(0, c.Length - 1)).Select(k => c[k] * Qi.Of(k)));

    internal Qi Evaluate(Qi z) { var r = Qi.Zero; for (var k = c.Length - 1; k >= 0; k--) r = r * z + c[k]; return r; }

    internal Complex Evaluate(Complex z) { var r = Complex.Zero; for (var k = c.Length - 1; k >= 0; k--) r = r * z + Cached[k]; return r; }

    private Complex[]? cached;
    private Complex[] Cached => cached ??= [.. c.Select(x => x.ToComplex())];

    /// <summary>The square-free part p / gcd(p, p').</summary>
    internal QPoly SquareFree() => Degree < 1 ? One : DivRem(Gcd(this, Derivative())).Quotient.Monic();

    /// <summary>This polynomial with every root of <paramref name="other"/> removed (repeatedly dividing out the common factor).</summary>
    internal QPoly Without(QPoly other)
    {
        if (other.IsZero) return One;
        var p = Monic();
        for (var guard = 0; guard < 200; guard++)
        {
            var g = Gcd(p, other);
            if (g.Degree < 1) return p;
            p = p.DivRem(g).Quotient.Monic();
        }
        return p;
    }

    /// <summary>The coefficients reversed relative to a stated length n + 1: zⁿ p(1/z).</summary>
    internal QPoly Reversed(int n) => new(Enumerable.Range(0, n + 1).Select(k => this[n - k]));

    /// <summary>The multiplicity of the exact root a.</summary>
    internal int Multiplicity(Qi a)
    {
        if (IsZero) return int.MaxValue;
        var p = this; var m = 0; var linear = new QPoly([-a, Qi.One]);
        while (p.Degree >= 1)
        {
            var (q, r) = p.DivRem(linear);
            if (!r.IsZero) break;
            p = q; m++;
        }
        return m;
    }

    /// <summary>All complex roots, by Aberth–Ehrlich iteration on the double coefficients, polished by Newton.</summary>
    internal Complex[] Roots()
    {
        if (Degree < 1) return [];
        if (Degree == 1) return [(-(c[0] / c[1])).ToComplex()];
        var n = Degree;
        var a = Cached.Select(x => x / Cached[n]).ToArray();
        var radius = 1 + a.Take(n).Max(x => x.Magnitude);
        var z = Enumerable.Range(0, n).Select(k => Complex.FromPolarCoordinates(0.5 * radius, 2 * Math.PI * k / n + 0.4)).ToArray();
        Complex P(Complex x) { var r = Complex.Zero; for (var k = n; k >= 0; k--) r = r * x + a[k]; return r; }
        Complex D(Complex x) { var r = Complex.Zero; for (var k = n; k >= 1; k--) r = r * x + k * a[k]; return r; }
        for (var iteration = 0; iteration < 500; iteration++)
        {
            var moved = 0.0;
            for (var i = 0; i < n; i++)
            {
                var ratio = P(z[i]) / D(z[i]);
                if (!double.IsFinite(ratio.Real) || !double.IsFinite(ratio.Imaginary)) { z[i] += new Complex(1e-8, 1e-8); continue; }
                var sum = Complex.Zero;
                for (var j = 0; j < n; j++) if (j != i) sum += 1 / (z[i] - z[j]);
                var step = ratio / (1 - ratio * sum);
                z[i] -= step;
                moved = Math.Max(moved, step.Magnitude / Math.Max(1, z[i].Magnitude));
            }
            if (moved < 1e-15) break;
        }
        return z;
    }

    internal ExpressionNode ToExpression(string variable)
    {
        ExpressionNode? sum = null;
        for (var k = c.Length - 1; k >= 0; k--)
        {
            if (c[k].IsZero) continue;
            var power = k == 0 ? null : k == 1 ? Ex.Sym(variable) : Ex.Pow(Ex.Sym(variable), k);
            var coefficient = QiExpression(c[k]);
            var term = power is null ? coefficient : c[k] == Qi.One ? power : Ex.Mul(coefficient, power);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    internal static ExpressionNode QiExpression(Qi value)
    {
        if (value.Im.Numerator.IsZero) return Ex.Rat(value.Re);
        var im = value.Im == Rational.One ? Ex.Sym("i") : Ex.Mul(Ex.Rat(value.Im), Ex.Sym("i"));
        return value.Re.Numerator.IsZero ? im : Ex.Add(Ex.Rat(value.Re), im);
    }

    public override string ToString() => ToText("z");

    internal string ToText(string variable)
    {
        if (IsZero) return "0";
        var parts = new List<string>();
        for (var k = c.Length - 1; k >= 0; k--)
        {
            if (c[k].IsZero) continue;
            var coefficient = c[k].ToString();
            var needsBrackets = !c[k].Im.Numerator.IsZero && !c[k].Re.Numerator.IsZero;
            if (needsBrackets) coefficient = $"({coefficient})";
            var power = k == 0 ? "" : k == 1 ? variable : $"{variable}^{k}";
            parts.Add(k == 0 ? coefficient : coefficient == "1" ? power : coefficient == "-1" ? "-" + power : $"{coefficient}*{power}");
        }
        return string.Join(" + ", parts).Replace("+ -", "- ", StringComparison.Ordinal);
    }
}

/// <summary>A reduced quotient of Gaussian rational polynomials with a monic denominator.</summary>
internal sealed class QFrac
{
    internal QFrac(QPoly numerator, QPoly denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException("A rational function has a zero denominator.");
        if (numerator.IsZero) { Num = QPoly.Zero; Den = QPoly.One; return; }
        var g = QPoly.Gcd(numerator, denominator);
        var n = numerator.DivRem(g).Quotient;
        var d = denominator.DivRem(g).Quotient;
        var lead = d.Leading;
        Num = n.Scale(Qi.One / lead);
        Den = d.Scale(Qi.One / lead);
    }

    internal QPoly Num { get; }
    internal QPoly Den { get; }
    internal static QFrac Of(QPoly p) => new(p, QPoly.One);
    internal static QFrac Of(Qi value) => Of(QPoly.Constant(value));
    internal bool IsZero => Num.IsZero;
    internal bool IsConstant => Num.Degree <= 0 && Den.Degree == 0;
    internal int Degree => Math.Max(Num.Degree, Den.Degree);

    public static QFrac operator +(QFrac a, QFrac b) => new(a.Num * b.Den + b.Num * a.Den, a.Den * b.Den);
    public static QFrac operator -(QFrac a, QFrac b) => new(a.Num * b.Den - b.Num * a.Den, a.Den * b.Den);
    public static QFrac operator -(QFrac a) => new(-a.Num, a.Den);
    public static QFrac operator *(QFrac a, QFrac b) => new(a.Num * b.Num, a.Den * b.Den);
    public static QFrac operator /(QFrac a, QFrac b) => b.IsZero ? throw new DivideByZeroException("Division by the zero function.") : new(a.Num * b.Den, a.Den * b.Num);

    internal QFrac Power(int k)
    {
        if (k < 0) return Of(Qi.One) / Power(-k);
        var r = Of(Qi.One); var b = this;
        while (k > 0) { if ((k & 1) == 1) r *= b; b *= b; k >>= 1; }
        return r;
    }

    internal QFrac Derivative() => new(Num.Derivative() * Den - Num * Den.Derivative(), Den * Den);

    internal Complex Evaluate(Complex z) => Num.Evaluate(z) / Den.Evaluate(z);

    /// <summary>The order at the exact point a: positive for a zero, negative for a pole.</summary>
    internal int OrderAt(Qi a) => IsZero ? int.MaxValue : Num.Multiplicity(a) - Den.Multiplicity(a);

    /// <summary>The order at infinity of this function as a function: deg Den − deg Num.</summary>
    internal int OrderAtInfinity => IsZero ? int.MaxValue : Den.Degree - Num.Degree;

    /// <summary>The order at infinity of the differential f dz, using w = 1/z and dz = −dw/w².</summary>
    internal int FormOrderAtInfinity => IsZero ? int.MaxValue : Den.Degree - Num.Degree - 2;

    /// <summary>The exact residue at the exact point a (the coefficient of 1/(z − a) in the Laurent expansion).</summary>
    internal Qi Residue(Qi a)
    {
        var m = Den.Multiplicity(a);
        if (m == 0 || m == int.MaxValue) return Qi.Zero;
        var linear = new QPoly([-a, Qi.One]);
        var rest = Den;
        for (var k = 0; k < m; k++) rest = rest.DivRem(linear).Quotient;
        var h = new QFrac(Num, rest);
        Rational factorial = Rational.One;
        for (var k = 1; k < m; k++) { h = h.Derivative(); factorial *= new Rational(k, 1); }
        var value = h.Num.Evaluate(a) / h.Den.Evaluate(a);
        return value / Qi.Of(factorial);
    }

    internal ExpressionNode ToExpression(string variable)
        => Den.Degree == 0 && Den[0] == Qi.One ? Num.ToExpression(variable) : Ex.Div(Num.ToExpression(variable), Den.ToExpression(variable));

    public override string ToString() => Den.Degree == 0 && Den[0] == Qi.One ? Num.ToText("z") : $"({Num.ToText("z")})/({Den.ToText("z")})";
}

/// <summary>Reads calculator expressions as exact rational functions of one variable, or as complex numbers.</summary>
internal static class QExpression
{
    internal const int DegreeCap = 64;

    private static readonly HashSet<string> Conjugates = new(StringComparer.Ordinal) { "conj", "conjugate", "re", "im", "real", "imag", "abs", "arg" };

    internal static bool IsImaginaryUnit(ExpressionNode node) => node is SymbolExpression { Name: "i" } or NamedConstantExpression { Name: "i" };

    /// <summary>Reads an exact rational function of <paramref name="variable"/>, or throws the refusal that explains why it is not one.</summary>
    internal static QFrac Parse(ExpressionNode node, string variable, string what, int cap = DegreeCap)
    {
        var mentionsConjugate = node.TraversePreOrder().Any(n => n is FunctionExpression f && Conjugates.Contains(f.Name)
            || n is SymbolExpression s && (s.Name is "zbar" or "conjz" || s.Name == variable + "bar"));
        if (mentionsConjugate)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonholomorphicData, $"The {what} depends on the conjugate of {variable}, so it is not holomorphic and cannot be Weierstrass data.");
        var result = Read(node, variable, what);
        if (result.Degree > cap)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonRationalData, $"The {what} has degree {result.Degree}; at most {cap} is accepted.");
        return result;
    }

    private static QFrac Read(ExpressionNode node, string variable, string what)
    {
        if (TryExactNumber(node, out var number)) return QFrac.Of(number);
        switch (node)
        {
            case SymbolExpression s when s.Name == variable: return QFrac.Of(QPoly.X);
            case UnaryExpression { Operator: "-" } u: return -Read(u.Operand, variable, what);
            case UnaryExpression { Operator: "+" } u: return Read(u.Operand, variable, what);
            case BinaryExpression b:
                switch (b.Operator)
                {
                    case "+": return Read(b.Left, variable, what) + Read(b.Right, variable, what);
                    case "-": return Read(b.Left, variable, what) - Read(b.Right, variable, what);
                    case "*" or "·" or "×": return Read(b.Left, variable, what) * Read(b.Right, variable, what);
                    case "/":
                        var denominator = Read(b.Right, variable, what);
                        if (denominator.IsZero) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} divides by zero.");
                        return Read(b.Left, variable, what) / denominator;
                    case "^":
                        if (Ex.TryRational(b.Right, out var exponent) && exponent.Denominator.IsOne && BigInteger.Abs(exponent.Numerator) <= DegreeCap)
                        {
                            var bas = Read(b.Left, variable, what);
                            if (exponent.Numerator.Sign < 0 && bas.IsZero) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"The {what} divides by zero.");
                            return bas.Power((int)exponent.Numerator);
                        }
                        break;
                }
                break;
            case FunctionExpression { Name: "sqr", Arguments.Length: 1 } f: return Read(f.Arguments[0], variable, what).Power(2);
        }
        throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonRationalData,
            $"The {what} is not a rational function of {variable} with exact (Gaussian) rational coefficients: {Describe(node)} cannot be read exactly.");
    }

    private static string Describe(ExpressionNode node) => node switch
    {
        FunctionExpression f => $"the function {f.Name}",
        SymbolExpression s => $"the symbol {s.Name}",
        _ => "a part of it",
    };

    /// <summary>An exact Gaussian rational: an integer, a fraction, a terminating decimal, i, or sums and products of them.</summary>
    internal static bool TryExactNumber(ExpressionNode node, out Qi value)
    {
        value = Qi.Zero;
        if (IsImaginaryUnit(node)) { value = Qi.I; return true; }
        if (Ex.TryRational(node, out var r)) { value = Qi.Of(r); return true; }
        if (node is LiteralExpression { LiteralKind: LiteralKind.Decimal } literal
            && decimal.TryParse(literal.Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var d))
        {
            value = Qi.Of(DecimalToRational(d));
            return true;
        }
        if (node.TraversePreOrder().Any(n => n is SymbolExpression s && !IsImaginaryUnit(s) || n is FunctionExpression)) return false;
        switch (node)
        {
            case UnaryExpression { Operator: "-" } u when TryExactNumber(u.Operand, out var a): value = -a; return true;
            case BinaryExpression b when TryExactNumber(b.Left, out var x) && TryExactNumber(b.Right, out var y):
                switch (b.Operator)
                {
                    case "+": value = x + y; return true;
                    case "-": value = x - y; return true;
                    case "*" or "·" or "×": value = x * y; return true;
                    case "/" when !y.IsZero: value = x / y; return true;
                    case "^" when y.Im.Numerator.IsZero && y.Re.Denominator.IsOne && BigInteger.Abs(y.Re.Numerator) <= 64 && !(x.IsZero && y.Re.Numerator.Sign < 0):
                        var k = (int)y.Re.Numerator; var p = Qi.One;
                        for (var j = 0; j < Math.Abs(k); j++) p *= x;
                        value = k < 0 ? Qi.One / p : p; return true;
                }
                break;
        }
        return false;
    }

    private static Rational DecimalToRational(decimal d)
    {
        var bits = decimal.GetBits(d);
        var scale = (bits[3] >> 16) & 0xFF;
        var mantissa = ((BigInteger)(uint)bits[2] << 64) | ((BigInteger)(uint)bits[1] << 32) | (uint)bits[0];
        if (bits[3] < 0) mantissa = -mantissa;
        return new Rational(mantissa, BigInteger.Pow(10, scale));
    }

    /// <summary>Evaluates a constant expression to a complex double: numbers, i, π, e, + − × ÷ ^ and the elementary functions.</summary>
    internal static bool TryComplex(ExpressionNode node, out Complex value)
    {
        value = Complex.Zero;
        try { value = Eval(node, null, default); return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or DivideByZeroException) { return false; }
    }

    /// <summary>Compiles an expression in one complex variable to a delegate.</summary>
    internal static bool TryCompileComplex(ExpressionNode node, string variable, out Func<Complex, Complex> function)
    {
        function = z => Eval(node, variable, z);
        try { _ = Eval(node, variable, new Complex(0.3123, 0.2177)); return true; }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException) { return false; }
        catch (DivideByZeroException) { return true; }
    }

    private static Complex Eval(ExpressionNode node, string? variable, Complex z)
    {
        if (IsImaginaryUnit(node)) return Complex.ImaginaryOne;
        if (Ex.TryRational(node, out var r)) return r.ToDouble();
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Decimal or LiteralKind.Integer } l:
                return double.Parse(l.Value, System.Globalization.CultureInfo.InvariantCulture);
            case NumericValueExpression when NumericalOperationsBridge.TryConstant(node, out var nv): return nv;
            case SymbolExpression s when variable is not null && s.Name == variable: return z;
            case SymbolExpression { Name: "pi" or "π" }: return Math.PI;
            case NamedConstantExpression { Name: "pi" or "π" }: return Math.PI;
            case SymbolExpression { Name: "e" }: return Math.E;
            case NamedConstantExpression { Name: "e" }: return Math.E;
            case UnaryExpression { Operator: "-" } u: return -Eval(u.Operand, variable, z);
            case UnaryExpression { Operator: "+" } u: return Eval(u.Operand, variable, z);
            case BinaryExpression b:
                var x = Eval(b.Left, variable, z);
                var y = Eval(b.Right, variable, z);
                return b.Operator switch
                {
                    "+" => x + y,
                    "-" => x - y,
                    "*" or "·" or "×" => x * y,
                    "/" => y == Complex.Zero ? throw new DivideByZeroException() : x / y,
                    "^" => y.Imaginary == 0 && y.Real == Math.Round(y.Real) && Math.Abs(y.Real) <= 64 ? IntegerPower(x, (int)y.Real) : Complex.Pow(x, y),
                    _ => throw new ArgumentException($"The operator {b.Operator} is not understood here."),
                };
            case FunctionExpression { Arguments.Length: 1 } f:
                var a = Eval(f.Arguments[0], variable, z);
                return f.Name switch
                {
                    "exp" => Complex.Exp(a),
                    "ln" or "log" => Complex.Log(a),
                    "sqrt" => Complex.Sqrt(a),
                    "sin" => Complex.Sin(a),
                    "cos" => Complex.Cos(a),
                    "tan" => Complex.Tan(a),
                    "sinh" => Complex.Sinh(a),
                    "cosh" => Complex.Cosh(a),
                    "tanh" => Complex.Tanh(a),
                    "arctan" or "atan" => Complex.Atan(a),
                    _ => throw new ArgumentException($"The function {f.Name} is not understood here."),
                };
        }
        if (NumericalOperationsBridge.TryConstant(node, out var real)) return real;
        throw new ArgumentException("The expression is not a number.");
    }

    private static Complex IntegerPower(Complex x, int k)
    {
        var r = Complex.One; var b = k < 0 ? 1 / x : x;
        for (var j = 0; j < Math.Abs(k); j++) r *= b;
        return r;
    }
}

/// <summary>A thin bridge to the engine's real constant evaluator.</summary>
internal static class NumericalOperationsBridge
{
    internal static bool TryConstant(ExpressionNode node, out double value)
        => NumericalMethods.NumericalOperations.TryConstant(node, out value) && double.IsFinite(value);
}
