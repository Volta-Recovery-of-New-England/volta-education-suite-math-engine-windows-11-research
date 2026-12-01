using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms;

/// <summary>
/// The poles of one irreducible quadratic factor z^2 + b z + c of X(z)/z, with their multiplicity m, inverted as a quasi-polynomial.
/// The causal sequence of z * N(z) / (z^2 + b z + c)^m is read off exactly by long division, and fitted to sum_k n^k (alpha_k a_n + beta_k d_n)
/// where a_n and d_n are the rational sequences a_0 = 1, a_1 = -b/2, d_0 = 0, d_1 = 1 under the recurrence u_(n+2) = -b u_(n+1) - c u_n.
/// Complex poles give rho^n (alpha cos(n theta) + beta' sin(n theta)); irrational real poles give a pair of terms p^n, each assigned to its own side of the circle.
/// </summary>
internal sealed class QuadraticZGroup
{
    private readonly Rational[] _alpha;
    private readonly Rational[] _beta;

    private QuadraticZGroup(Rational b, Rational c, int order, Rational[] alpha, Rational[] beta)
    {
        B = b; C = c; Order = order; _alpha = alpha; _beta = beta;
        Discriminant = b * b - new Rational(4, 1) * c;
    }

    internal Rational B { get; }
    internal Rational C { get; }
    internal int Order { get; }
    internal Rational Discriminant { get; }
    internal bool IsComplex => Discriminant < Rational.Zero;

    /// <summary>Whether the plus pole (for real poles) or the conjugate pair (for complex poles) lies inside the circle, and likewise for the minus pole. Set by Resolve.</summary>
    private bool _plusCausal, _minusCausal;

    internal ExpressionNode? Causal { get; private set; }
    internal ExpressionNode? Anti { get; private set; }
    internal List<ExpressionNode> CausalConditions { get; } = [];
    internal List<ExpressionNode> AntiConditions { get; } = [];

    internal static bool TryBuild(RPoly factor, IReadOnlyList<(RPoly Numerator, int Power)> parts, out QuadraticZGroup group, out string reason)
    {
        group = null!;
        reason = "";
        var f = factor.Monic();
        var b = f[1];
        var c = f[0];
        var m = parts.Max(p => p.Power);
        var q = f.Pow(m);
        var p = RPoly.Zero;
        foreach (var (numerator, power) in parts) p = p.Add(numerator.Mul(f.Pow(m - power)));
        p = p.Mul(RPoly.X);
        var d = q.Degree;
        var count = 2 * m + 4;
        var t = new Rational[count];
        for (var s = 0; s < count; s++)
        {
            var acc = p[d - s];
            for (var n = 0; n < s; n++) acc -= q[d - s + n] * t[n];
            t[s] = acc / q[d];
        }

        var a = new Rational[count];
        var dn = new Rational[count];
        a[0] = Rational.One; a[1] = -b / new Rational(2, 1);
        dn[0] = Rational.Zero; dn[1] = Rational.One;
        for (var n = 2; n < count; n++)
        {
            a[n] = -b * a[n - 1] - c * a[n - 2];
            dn[n] = -b * dn[n - 1] - c * dn[n - 2];
        }

        var size = 2 * m;
        var matrix = new Rational[size, size];
        var rhs = new Rational[size];
        for (var row = 0; row < size; row++)
        {
            Rational pow = Rational.One;
            for (var k = 0; k < m; k++)
            {
                matrix[row, k] = pow * a[row];
                matrix[row, m + k] = pow * dn[row];
                pow *= new Rational(row, 1);
            }
            rhs[row] = t[row];
        }
        if (!RationalLinearSystem.TrySolve(matrix, rhs, out var solution))
        {
            reason = "The quadratic factor's sequence could not be fitted.";
            return false;
        }
        var alpha = solution[..m];
        var beta = solution[m..];
        for (var row = size; row < count; row++)
        {
            var sum = Rational.Zero;
            var pow = Rational.One;
            for (var k = 0; k < m; k++)
            {
                sum += pow * (alpha[k] * a[row] + beta[k] * dn[row]);
                pow *= new Rational(row, 1);
            }
            if (sum != t[row])
            {
                reason = "The fitted closed form for a quadratic factor did not reproduce the series, so it is not returned.";
                return false;
            }
        }
        group = new QuadraticZGroup(b, c, m, alpha, beta);
        return true;
    }

    private (Rational A, Rational D) Sequence(int n)
    {
        var (a0, a1) = (Rational.One, -B / new Rational(2, 1));
        var (d0, d1) = (Rational.Zero, Rational.One);
        if (n >= 0)
        {
            for (var i = 0; i < n; i++)
            {
                (a0, a1) = (a1, -B * a1 - C * a0);
                (d0, d1) = (d1, -B * d1 - C * d0);
            }
            return (a0, d0);
        }
        for (var i = 0; i < -n; i++)
        {
            (a0, a1) = ((-a1 - B * a0) / C, a0);
            (d0, d1) = ((-d1 - B * d0) / C, d0);
        }
        return (a0, d0);
    }

    private static double ToDouble(Rational r) => r.ToDouble();

    /// <summary>Assigns each pole to the causal or the anticausal side for the circle |z| = radius (everything causal when null), and builds the closed forms. Returns a reason on refusal.</summary>
    internal string? Resolve(Rational? radius, ExpressionNode n, ExpressionNode z)
    {
        if (IsComplex)
        {
            var side = radius is null || C < radius.Value * radius.Value;
            if (radius is { } r && C == r * r) return "A pole lies on the circle |z| = r, and a region of convergence cannot contain a pole.";
            _plusCausal = _minusCausal = side;
            var rho = RhoExpression();
            var body = ComplexBody(n, rho);
            if (side) { Causal = body; CausalConditions.Add(new BinaryExpression(">", Ex.Fn("abs", z), rho)); }
            else { Anti = Ex.Neg(body); AntiConditions.Add(new BinaryExpression("<", Ex.Fn("abs", z), rho)); }
            return null;
        }
        var root = Math.Sqrt(ToDouble(Discriminant));
        var plus = (-ToDouble(B) + root) / 2;
        var minus = (-ToDouble(B) - root) / 2;
        if (radius is { } rr)
        {
            var rd = ToDouble(rr);
            if (Math.Abs(Math.Abs(plus) - rd) < 1e-12 || Math.Abs(Math.Abs(minus) - rd) < 1e-12)
                return "A pole lies on, or too close to decide against, the circle |z| = r, and a region of convergence cannot contain a pole.";
            _plusCausal = Math.Abs(plus) < rd;
            _minusCausal = Math.Abs(minus) < rd;
        }
        else _plusCausal = _minusCausal = true;
        var sqrtD = Ex.Fn("sqrt", Ex.Rat(Discriminant));
        var plusPole = Ex.Div(Ex.Add(Ex.Rat(-B), sqrtD), Ex.Int(2));
        var minusPole = Ex.Div(Ex.Sub(Ex.Rat(-B), sqrtD), Ex.Int(2));
        var causalParts = new List<ExpressionNode>();
        var antiParts = new List<ExpressionNode>();
        var half = new Rational(1, 2);
        for (var sign = 1; sign >= -1; sign -= 2)
        {
            var isPlus = sign == 1;
            var causalSide = isPlus ? _plusCausal : _minusCausal;
            var pole = isPlus ? plusPole : minusPole;
            ExpressionNode? poly = null;
            for (var k = 0; k < Order; k++)
            {
                var u = _alpha[k] * half;
                var v = _beta[k] / Discriminant * new Rational(sign, 1);
                ExpressionNode coefficient = v == Rational.Zero ? Ex.Rat(u) : u == Rational.Zero ? Ex.Mul(Ex.Rat(v), sqrtD) : Ex.Add(Ex.Rat(u), Ex.Mul(Ex.Rat(v), sqrtD));
                if (u == Rational.Zero && v == Rational.Zero) continue;
                var term = k == 0 ? coefficient : Ex.Mul(coefficient, NPower(n, k));
                poly = poly is null ? term : Ex.Add(poly, term);
            }
            if (poly is null) continue;
            var piece = Ex.Mul(poly, Ex.Pow(pole, n));
            (causalSide ? causalParts : antiParts).Add(causalSide ? piece : Ex.Neg(piece));
            var bound = new BinaryExpression(causalSide ? ">" : "<", Ex.Fn("abs", z), Ex.Fn("abs", pole));
            (causalSide ? CausalConditions : AntiConditions).Add(bound);
        }
        Causal = Sum(causalParts);
        Anti = Sum(antiParts);
        return null;
    }

    private static ExpressionNode? Sum(List<ExpressionNode> parts)
    {
        ExpressionNode? total = null;
        foreach (var part in parts) total = total is null ? part : Ex.Add(total, part);
        return total;
    }

    private static ExpressionNode NPower(ExpressionNode n, int k) => k == 1 ? n : Ex.Pow(n, k);

    private ExpressionNode RhoExpression()
        => PolynomialFactoring.TryRationalSquareRoot(C, out var root) ? Ex.Rat(root) : Ex.Fn("sqrt", Ex.Rat(C));

    private ExpressionNode ComplexBody(ExpressionNode n, ExpressionNode rho)
    {
        var theta = Theta();
        var angle = Ex.Mul(n, theta);
        var w = new Rational(4, 1) * C - B * B;
        var sinScale = PolynomialFactoring.TryRationalSquareRoot(w, out var wr) ? null : Ex.Fn("sqrt", Ex.Rat(w));
        ExpressionNode? poly = null;
        for (var k = 0; k < Order; k++)
        {
            ExpressionNode? inner = null;
            if (_alpha[k] != Rational.Zero) inner = Ex.Mul(Ex.Rat(_alpha[k]), Ex.Fn("cos", angle));
            if (_beta[k] != Rational.Zero)
            {
                var sinPart = sinScale is null
                    ? Ex.Mul(Ex.Rat(new Rational(2, 1) * _beta[k] / wr), Ex.Fn("sin", angle))
                    : Ex.Mul(Ex.Div(Ex.Rat(new Rational(2, 1) * _beta[k]), sinScale), Ex.Fn("sin", angle));
                inner = inner is null ? sinPart : Ex.Add(inner, sinPart);
            }
            if (inner is null) continue;
            var term = k == 0 ? inner : Ex.Mul(NPower(n, k), inner);
            poly = poly is null ? term : Ex.Add(poly, term);
        }
        poly ??= Ex.Int(0);
        return Ex.Mul(Ex.Pow(rho, n), poly);
    }

    /// <summary>The angle of the pole b/2-form: cos(theta) = -b / (2 sqrt c). Recognizes the multiples of pi/12 that come from cos^2 in {0, 1/4, 1/2, 3/4}.</summary>
    private ExpressionNode Theta()
    {
        var cosSquared = B * B / (new Rational(4, 1) * C);
        var negative = B > Rational.Zero;      // cos(theta) = -b/(2 rho) < 0
        (int Numerator, int Denominator)? multiple = null;
        if (cosSquared == Rational.Zero) multiple = (1, 2);
        else if (cosSquared == new Rational(1, 4)) multiple = negative ? (2, 3) : (1, 3);
        else if (cosSquared == new Rational(1, 2)) multiple = negative ? (3, 4) : (1, 4);
        else if (cosSquared == new Rational(3, 4)) multiple = negative ? (5, 6) : (1, 6);
        if (multiple is { } m) return Ex.Mul(Ex.Rat(new Rational(m.Numerator, m.Denominator)), Ex.Pi);
        var denominator = Ex.Mul(Ex.Int(2), RhoExpression());
        return Ex.Fn("acos", Ex.Div(Ex.Rat(-B), denominator));
    }

    /// <summary>The group's contribution at an integer index as U + V sqrt(discriminant); causal poles count for index &gt;= 0 and anticausal ones (negated) for index &lt;= -1.</summary>
    internal (Rational U, Rational V) ValueAt(int index)
    {
        var (a, d) = Sequence(index);
        Rational total = Rational.Zero, rational = Rational.Zero, radical = Rational.Zero;
        var power = Rational.One;
        for (var k = 0; k < Order; k++)
        {
            var w = power;
            if (IsComplex)
            {
                if (_plusCausal == (index >= 0)) total += w * (_alpha[k] * a + _beta[k] * d);
            }
            else
            {
                var u = w * (_alpha[k] * a / new Rational(2, 1) + _beta[k] * d / new Rational(2, 1));
                var v = w * (_alpha[k] * d / new Rational(4, 1) + _beta[k] * a / Discriminant);
                if (_plusCausal == (index >= 0)) { rational += u; radical += v; }
                if (_minusCausal == (index >= 0)) { rational += u; radical -= v; }
            }
            power *= new Rational(index, 1);
        }
        if (IsComplex) return (index >= 0 ? total : -total, Rational.Zero);
        return index >= 0 ? (rational, radical) : (-rational, -radical);
    }
}
