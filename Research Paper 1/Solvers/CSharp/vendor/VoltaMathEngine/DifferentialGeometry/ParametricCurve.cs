using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// A plane or space curve r(t) with its exact derivatives and the exact scalars every Frenet quantity is built from: |r′|², the signed planar cross
/// product x′y″ − y′x″ (or r′ × r″ and |r′ × r″|² in space) and the triple product (r′ × r″)·r‴. Each is simplified with sin² + cos² = 1, so a helix
/// or an involute of a circle reduces to the constants and monomials a person would write. Numerical values come from compiling the same expressions.
/// </summary>
internal sealed class ParametricCurve
{
    private readonly Lazy<ExpressionNode[]> _third;
    private readonly Lazy<ExpressionNode> _triple;

    private ParametricCurve(string parameter, ExpressionNode[] components)
    {
        Parameter = parameter;
        R = components;
        D1 = [.. R.Select(c => Derivative(c, parameter))];
        D2 = [.. D1.Select(c => Derivative(c, parameter))];
        Speed2 = Clean(Dot(D1, D1));
        if (Planar)
        {
            Cross = Clean(Ex.Sub(Ex.Mul(D1[0], D2[1]), Ex.Mul(D1[1], D2[0])));
            CrossVector = [];
            Cross2 = Clean(Ex.Pow(Cross, 2));
        }
        else
        {
            CrossVector = [.. CrossOf(D1, D2).Select(Clean)];
            Cross = Ex.Int(0);
            Cross2 = Clean(Dot(CrossVector, CrossVector));
        }
        _third = new(() => [.. D2.Select(c => Derivative(c, parameter))]);
        _triple = new(() => Planar ? Ex.Int(0) : Clean(Dot(CrossVector, D3)));
    }

    public string Parameter { get; }
    public ExpressionNode[] R { get; }
    public ExpressionNode[] D1 { get; }
    public ExpressionNode[] D2 { get; }
    public ExpressionNode[] D3 => _third.Value;
    public bool Planar => R.Length == 2;

    /// <summary>|r′|².</summary>
    public ExpressionNode Speed2 { get; }

    /// <summary>For a plane curve, x′y″ − y′x″ (its sign is the sign of κ); zero for a space curve.</summary>
    public ExpressionNode Cross { get; }

    /// <summary>For a space curve, r′ × r″; empty for a plane curve.</summary>
    public ExpressionNode[] CrossVector { get; }

    /// <summary>|r′ × r″|², which is zero exactly where κ = 0 (for a plane curve, (x′y″ − y′x″)²).</summary>
    public ExpressionNode Cross2 { get; }

    /// <summary>(r′ × r″)·r‴ for a space curve; zero for a plane curve.</summary>
    public ExpressionNode Triple => _triple.Value;

    /// <summary>
    /// Reads vector(x(t), y(t)) or vector(x(t), y(t), z(t)) with its parameter. A single expression f(x) is the graph (x, f(x)). The curve may depend
    /// only on the parameter.
    /// </summary>
    public static ParametricCurve Parse(ExpressionNode curve, ExpressionNode parameter)
    {
        var t = (parameter as SymbolExpression)?.Name ?? throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The second argument must be the curve's parameter, such as t.");
        ExpressionNode[] components = curve is FunctionExpression { Name: "vector" } v
            ? v.Arguments.Length is 2 or 3 ? [.. v.Arguments] : throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Give the curve as vector(x(t), y(t)) or vector(x(t), y(t), z(t)).")
            : [Ex.Sym(t), curve];
        var extra = components.SelectMany(Ex.FreeSymbols).Distinct().Where(n => n != t).ToList();
        if (extra.Count > 0) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"The curve depends on {string.Join(", ", extra)} besides the parameter {t}.");
        return new ParametricCurve(t, components);
    }

    internal static ExpressionNode Derivative(ExpressionNode expression, string variable)
    {
        try { return Clean(VariationalAlgebra.D(expression, variable)); }
        catch (VariationsStop stop) { throw new CurveGeometryRefusal(CurveGeometryCodes.NoExactDerivative, $"No exact derivative is available: {stop.Message}."); }
    }

    /// <summary>The smallest of the simplified form and the form with sin² + cos² = 1 applied; every form is equal to the input where it is defined.</summary>
    internal static ExpressionNode Clean(ExpressionNode expression)
    {
        var simplified = VariationalAlgebra.Simplify(Ex.Tidy(expression));
        var reduced = VariationalAlgebra.Simplify(TrigReduction.Reduce(simplified));
        var best = Ex.NodeCount(reduced) < Ex.NodeCount(simplified) ? reduced : simplified;
        var smaller = VariationalAlgebra.Smaller(best);
        return Ex.NodeCount(smaller) < Ex.NodeCount(best) ? smaller : best;
    }

    internal static ExpressionNode Dot(ExpressionNode[] a, ExpressionNode[] b)
    {
        var sum = Ex.Mul(a[0], b[0]);
        for (var i = 1; i < a.Length; i++) sum = Ex.Add(sum, Ex.Mul(a[i], b[i]));
        return sum;
    }

    internal static ExpressionNode[] CrossOf(ExpressionNode[] a, ExpressionNode[] b) =>
    [
        Ex.Sub(Ex.Mul(a[1], b[2]), Ex.Mul(a[2], b[1])),
        Ex.Sub(Ex.Mul(a[2], b[0]), Ex.Mul(a[0], b[2])),
        Ex.Sub(Ex.Mul(a[0], b[1]), Ex.Mul(a[1], b[0])),
    ];

    /// <summary>√e, written exactly as a rational when e is a rational perfect square.</summary>
    internal static ExpressionNode Sqrt(ExpressionNode e)
    {
        if (Ex.TryRational(e, out var r) && r >= Rational.Zero && SquareRoot(r) is { } root) return Ex.Rat(root);
        return Ex.Fn("sqrt", e);
    }

    /// <summary>e^(3/2), written as a rational, or as e·√e.</summary>
    internal static ExpressionNode ThreeHalves(ExpressionNode e)
    {
        if (Ex.TryRational(e, out var r) && r >= Rational.Zero && SquareRoot(r) is { } root) return Ex.Rat(root * r);
        return Ex.Mul(e, Ex.Fn("sqrt", e));
    }

    internal static Rational? SquareRoot(Rational value)
    {
        if (value < Rational.Zero) return null;
        var n = IntegerRoot(value.Numerator);
        var d = IntegerRoot(value.Denominator);
        return n is { } a && d is { } b ? new Rational(a, b) : null;
    }

    private static BigInteger? IntegerRoot(BigInteger n)
    {
        if (n.Sign < 0) return null;
        if (n.IsZero) return BigInteger.Zero;
        var x = (BigInteger)Math.Sqrt((double)n);
        while (x * x > n) x--;
        while ((x + 1) * (x + 1) <= n) x++;
        return x * x == n ? x : null;
    }

    // ---- evaluation at a point

    /// <summary>The expression with the parameter replaced by the point, simplified.</summary>
    public ExpressionNode At(ExpressionNode expression, ExpressionNode point) => Clean(Ex.Substitute(expression, Parameter, point));

    /// <summary>True when the node is a closed exact constant: no free symbols and no decimal literal.</summary>
    internal static bool IsExactConstant(ExpressionNode node)
        => Ex.FreeSymbols(node).Count == 0
           && !node.TraversePreOrder().OfType<LiteralExpression>().Any(static l => l.LiteralKind == LiteralKind.Decimal);

    public double Evaluate(ExpressionNode expression, double t)
        => DoubleFunction.TryCompileN(expression, [Parameter], out var f) ? f([t]) : throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"{ReadableMathFormatter.Format(expression)} cannot be evaluated numerically.");

    public Func<double, double> Compile(ExpressionNode expression)
        => DoubleFunction.TryCompileN(expression, [Parameter], out var f) ? x => f([x]) : throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"{ReadableMathFormatter.Format(expression)} cannot be evaluated numerically.");

    /// <summary>Numerical r, r′, r″ (and r‴ when asked) at t, compiled once.</summary>
    public NumericCurve Numeric(bool third = false) => new(this, third);

    // ---- exact curvature and torsion as expressions

    /// <summary>κ: signed (x′y″ − y′x″)/|r′|³ for a plane curve, |r′ × r″|/|r′|³ in space.</summary>
    public ExpressionNode Kappa()
    {
        if (Ex.TryRational(Speed2, out var s) && Ex.TryRational(Cross2, out var c) && s > Rational.Zero)
        {
            var k2 = c / (s * s * s);
            var magnitude = Sqrt(Ex.Rat(k2));
            if (!Planar) return magnitude;
            return Ex.TryRational(Cross, out var sign) && sign < Rational.Zero ? Ex.Neg(magnitude) : magnitude;
        }
        var numerator = Planar ? Cross : Sqrt(Cross2);
        return Display(Ex.Div(numerator, ThreeHalves(Speed2)));
    }

    /// <summary>τ = (r′ × r″)·r‴ / |r′ × r″|², defined only where κ ≠ 0; zero for a plane curve.</summary>
    public ExpressionNode Tau() => Planar ? Ex.Int(0) : Display(Ex.Div(Triple, Cross2));

    internal static ExpressionNode Display(ExpressionNode expression)
    {
        var shown = VariationalAlgebra.Display(expression);
        var clean = Clean(expression);
        return Ex.NodeCount(clean) < Ex.NodeCount(shown) ? clean : shown;
    }

    // ---- zero sets

    /// <summary>
    /// The real parameters where the expression vanishes: exactly when it is a rational function of the parameter whose roots can be named, the empty
    /// set when it is a nonzero constant, and otherwise a description of the condition.
    /// </summary>
    public ZeroSet Zeros(ExpressionNode expression)
    {
        var simplified = Clean(expression);
        if (Ex.TryRational(simplified, out var r)) return r == Rational.Zero ? new(ZeroKind.Everywhere, [], null) : new(ZeroKind.Exact, [], null);
        if (VariationalAlgebra.IsIdenticallyZero(simplified) == true) return new(ZeroKind.Everywhere, [], null);
        if (OdeSupport.TryRealRoots(simplified, Parameter, out var roots, out _)) return new(ZeroKind.Exact, roots, null);
        return new(ZeroKind.Described, [], $"the {Parameter} where {ReadableMathFormatter.Format(Display(simplified))} = 0");
    }

    internal static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}

internal enum ZeroKind { Exact, Everywhere, Described }

/// <summary>A zero set: the exact roots (none for a nonzero constant), every parameter, or a condition that was not solved.</summary>
internal sealed record ZeroSet(ZeroKind Kind, IReadOnlyList<ExpressionNode> Roots, string? Condition)
{
    public string Text(string parameter) => Kind switch
    {
        ZeroKind.Everywhere => $"every {parameter}",
        ZeroKind.Exact when Roots.Count == 0 => "no real point",
        ZeroKind.Exact => $"{parameter} = {string.Join(", ", Roots.Select(ReadableMathFormatter.Format))}",
        _ => Condition!,
    };
}

/// <summary>r and its first three derivatives compiled for floating-point evaluation.</summary>
internal sealed class NumericCurve
{
    private readonly Func<double, double>[] _r, _d1, _d2, _d3;

    public NumericCurve(ParametricCurve curve, bool third)
    {
        _r = [.. curve.R.Select(curve.Compile)];
        _d1 = [.. curve.D1.Select(curve.Compile)];
        _d2 = [.. curve.D2.Select(curve.Compile)];
        _d3 = third ? [.. curve.D3.Select(curve.Compile)] : [];
        Dimension = curve.R.Length;
    }

    public int Dimension { get; }
    public double[] R(double t) => [.. _r.Select(f => f(t))];
    public double[] D1(double t) => [.. _d1.Select(f => f(t))];
    public double[] D2(double t) => [.. _d2.Select(f => f(t))];
    public double[] D3(double t) => [.. _d3.Select(f => f(t))];

    /// <summary>The Frenet data at t in floating point: speed, signed planar κ (|κ| in space), τ (space only), T, N and, in space, B.</summary>
    public FrenetPoint Frame(double t)
    {
        var d1 = D1(t);
        var d2 = D2(t);
        var speed = Math.Sqrt(VectorMath.Dot(d1, d1));
        if (Dimension == 2)
        {
            var cross = d1[0] * d2[1] - d1[1] * d2[0];
            double[] tangent = [d1[0] / speed, d1[1] / speed];
            double[] normal = [-tangent[1], tangent[0]];
            return new(speed, cross / (speed * speed * speed), 0, tangent, normal, null);
        }
        var c = VectorMath.Cross(d1, d2);
        var cn = Math.Sqrt(VectorMath.Dot(c, c));
        double[] T = [d1[0] / speed, d1[1] / speed, d1[2] / speed];
        double[] B = [c[0] / cn, c[1] / cn, c[2] / cn];
        var N = VectorMath.Cross(B, T);
        var tau = _d3.Length == 0 ? double.NaN : VectorMath.Dot(c, D3(t)) / (cn * cn);
        return new(speed, cn / (speed * speed * speed), tau, T, N, B);
    }
}

internal sealed record FrenetPoint(double Speed, double Kappa, double Tau, double[] T, double[] N, double[]? B);

internal static class VectorMath
{
    public static double Dot(double[] a, double[] b) { var s = 0.0; for (var i = 0; i < a.Length; i++) s += a[i] * b[i]; return s; }
    public static double[] Cross(double[] a, double[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    public static double Norm(double[] a) => Math.Sqrt(Dot(a, a));
}
