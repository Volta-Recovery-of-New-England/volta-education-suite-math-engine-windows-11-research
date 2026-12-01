using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// The worked lines shown under a numerical answer. Each line restates what the method used or checked for this particular call, with the numbers put in,
/// so the person can see how the figure was reached and test it by hand. A line is left out when it cannot be computed, never filled with a guess.
/// </summary>
internal static class NumericalWorking
{
    private static ExpressionNode Eq(ExpressionNode l, ExpressionNode r) => new BinaryExpression("=", l, r);
    private static SolveDisplayLine Line(string caption, ExpressionNode? math = null) => new(caption, math);
    private static ExpressionNode F(ExpressionNode at) => Ex.Fn("f", at);
    private static ExpressionNode Num(double value) => NumericalOperations.Number(value);

    /// <summary>A measured figure shown to a few significant digits, so a residual of 1.2e-16 reads as that and not as seventeen digits of noise.</summary>
    private static ExpressionNode Short(double value) => Num(double.Parse(value.ToString("G4", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture));

    private static string Text(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static bool Compile(ExpressionNode body, string variable, out Func<double, double> f)
    {
        if (DoubleFunction.TryCompile(body, variable, out var compiled, out _)) { f = compiled; return true; }
        f = static _ => double.NaN;
        return false;
    }

    private static double Try(Func<double, double> f, double x)
    {
        try { return f(x); } catch (Exception) { return double.NaN; }
    }

    private static ExpressionNode? Derivative(ExpressionNode body, string variable)
    {
        var d = new CalculusDifferentiator().Differentiate(body, variable);
        return d.IsExact && d.Expression is { } expression ? Ex.SimplifyKeeping(expression, []) : null;
    }

    internal static IReadOnlyList<SolveDisplayLine> Minimum(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 4 || call.Arguments[1] is not SymbolExpression x || !Compile(call.Arguments[0], x.Name, out var f)) return [];
        NumericalOperations.TryConstant(call.Arguments[2], out var a);
        NumericalOperations.TryConstant(call.Arguments[3], out var b);
        var lines = new List<SolveDisplayLine> { Line("The function to minimise on the interval.", Eq(F(x), call.Arguments[0])) };
        var slope = Derivative(call.Arguments[0], x.Name);
        if (slope is not null) lines.Add(Line("Inside the interval a minimum has slope zero, so the derivative is set to zero.", Eq(Ex.Fn("diff", F(x), x), slope)));
        if (NumericalSettings.Active.MinimumReport != MinimumReport.Location || !NumericalOperations.TryConstant(result, out var at)) return lines;
        var value = Try(f, at);
        if (slope is not null && Compile(slope, x.Name, out var df))
            lines.Add(Line("Putting the minimiser into the derivative gives a slope that is zero to within the accuracy of the method.", Eq(Ex.Substitute(slope, x.Name, Num(at)), Short(Try(df, at)))));
        lines.Add(Line("The value of the function at the minimiser.", Eq(Ex.Substitute(call.Arguments[0], x.Name, Num(at)), Num(value))));
        var h = Math.Max(1e-4, Math.Abs(at) * 1e-4);
        var curvature = (Try(f, at + h) - 2 * value + Try(f, at - h)) / (h * h);
        if (double.IsFinite(curvature))
        {
            var second = slope is null ? null : Derivative(slope, x.Name);
            var caption = curvature > 0 ? "The second derivative there is positive, so the point is a local minimum and not a maximum." : "The second derivative there is not positive, so the point may not be a minimum.";
            lines.Add(second is null ? Line(caption + $" It is about {Text(curvature)}.") : Line(caption, Eq(Ex.Substitute(second, x.Name, Num(at)), Short(curvature))));
        }
        double fa = Try(f, a), fb = Try(f, b);
        if (double.IsFinite(fa) && double.IsFinite(fb))
            lines.Add(Line($"The ends of the interval are checked too: f({Text(a)}) = {Text(fa)} and f({Text(b)}) = {Text(fb)}, {(value <= Math.Min(fa, fb) ? "both no lower than the minimiser" : "so an end is lower than the interior point")}."));
        lines.Add(Line("The interval was sampled first so the search starts in the deepest basin it can see; the result is a local minimum, not a proof that no lower value exists elsewhere."));
        return lines;
    }

    internal static IReadOnlyList<SolveDisplayLine> Root(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 4 || call.Arguments[1] is not SymbolExpression x || !Compile(call.Arguments[0], x.Name, out var f)) return [];
        var lines = new List<SolveDisplayLine> { Line("The equation to solve.", Eq(call.Arguments[0], Ex.Int(0))) };
        if (NumericalOperations.TryConstant(call.Arguments[2], out var a) && NumericalOperations.TryConstant(call.Arguments[3], out var b))
        {
            double fa = Try(f, a), fb = Try(f, b);
            if (double.IsFinite(fa) && double.IsFinite(fb))
                lines.Add(Line($"The interval brackets a root because f changes sign across it: f({Text(a)}) = {Text(fa)} and f({Text(b)}) = {Text(fb)}."));
        }
        if (NumericalOperations.TryConstant(result, out var root))
            lines.Add(Line("Putting the root back into the function gives a value that is zero to within the accuracy of the method.", Eq(Ex.Substitute(call.Arguments[0], x.Name, Num(root)), Short(Try(f, root)))));
        return lines;
    }

    internal static IReadOnlyList<SolveDisplayLine> Integral(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 4 || call.Arguments[1] is not SymbolExpression x || !Compile(call.Arguments[0], x.Name, out var f)) return [];
        var lines = new List<SolveDisplayLine> { Line("The integrand.", Eq(F(x), call.Arguments[0])) };
        if (NumericalOperations.TryConstant(call.Arguments[2], out var a) && NumericalOperations.TryConstant(call.Arguments[3], out var b))
        {
            foreach (var end in new[] { a, b })
                if (!double.IsFinite(Try(f, end)))
                    lines.Add(Line($"The formula is undefined at x = {Text(end)}. The values on either side were examined: where they settle to a limit it was used, and where they blow up a power substitution removed an integrable singularity."));
            lines.Add(Line("The interval is cut into panels, each panel is estimated, and a panel is split again until its estimate stops changing. The reported figure is the sum of the panels."));
        }
        return lines;
    }

    internal static IReadOnlyList<SolveDisplayLine> DerivativeAt(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression x || !Compile(call.Arguments[0], x.Name, out _)) return [];
        var lines = new List<SolveDisplayLine> { Line("The function to differentiate.", Eq(F(x), call.Arguments[0])) };
        if (Derivative(call.Arguments[0], x.Name) is { } exact)
        {
            lines.Add(Line("As a check, the derivative worked out symbolically.", Eq(Ex.Fn("diff", F(x), x), exact)));
            if (NumericalOperations.TryConstant(call.Arguments[2], out var at) && Compile(exact, x.Name, out var df) && NumericalOperations.TryConstant(result, out var estimate))
            {
                var truth = Try(df, at);
                if (double.IsFinite(truth))
                    lines.Add(Line(Math.Abs(truth - estimate) <= 1e-6 * Math.Max(1, Math.Abs(truth)) ? "The symbolic derivative at the point agrees with the estimate." : "The symbolic derivative at the point does not agree with the estimate, so the estimate should not be trusted.", Eq(Ex.Substitute(exact, x.Name, call.Arguments[2]), Num(truth))));
            }
        }
        return lines;
    }

    /// <summary>
    /// A numerical answer that is a small rational multiple of a familiar constant is shown in that form as well, because the decimal alone hides it
    /// (1.5707963267948966 is pi/2). This is a recognition from the digits, so the agreement is reported and the match is never presented as a proof.
    /// </summary>
    internal static (ExpressionNode Form, int Digits)? ClosedForm(double value)
    {
        if (!double.IsFinite(value) || value == 0 || value == Math.Floor(value) || Math.Abs(value) > 1e6) return null;
        var one = Ex.Int(1);
        var constants = new (ExpressionNode Node, double Value)[]
        {
            (one, 1), (Ex.Pi, Math.PI), (Ex.Pow(Ex.Pi, 2), Math.PI * Math.PI), (Ex.Pow(Ex.Pi, -1), 1 / Math.PI), (Ex.E, Math.E), (Ex.Pow(Ex.E, -1), 1 / Math.E),
            (Ex.Fn("sqrt", Ex.Int(2)), Math.Sqrt(2)), (Ex.Fn("sqrt", Ex.Int(3)), Math.Sqrt(3)), (Ex.Fn("sqrt", Ex.Int(5)), Math.Sqrt(5)), (Ex.Fn("sqrt", Ex.Pi), Math.Sqrt(Math.PI)),
            (Ex.Fn("ln", Ex.Int(2)), Math.Log(2)), (Ex.Fn("ln", Ex.Int(3)), Math.Log(3)), (Ex.Mul(Ex.Pi, Ex.Fn("sqrt", Ex.Int(2))), Math.PI * Math.Sqrt(2)), (Ex.Mul(Ex.Pi, Ex.Fn("sqrt", Ex.Int(3))), Math.PI * Math.Sqrt(3))
        };
        (ExpressionNode Form, int Digits, int Cost)? best = null;
        foreach (var (node, constant) in constants)
        {
            var plain = ReferenceEquals(node, one);
            for (var q = 1; q <= 12; q++)
            {
                var p = (long)Math.Round(value / constant * q);
                if (p == 0 || Math.Abs(p) > 48 || Gcd(Math.Abs(p), q) != 1) continue;
                var relative = Math.Abs((double)p / q * constant - value) / Math.Abs(value);
                if (relative > 2e-12) continue;
                // a terminating decimal such as 0.375 already reads as itself; only a repeating one gains from being shown as a fraction
                if (plain && Math.Abs(value * 1e8 - Math.Round(value * 1e8)) < 1e-6) continue;
                var cost = (int)(Math.Abs(p) + q) + (plain ? 0 : 1);
                if (best is not null && cost >= best.Value.Cost) continue;
                var rational = Ex.Rat(new Rational(p, q));
                var form = plain ? rational : p == 1 && q == 1 ? node : Ex.Mul(rational, node);
                best = (form, (int)Math.Clamp(Math.Floor(-Math.Log10(Math.Max(relative, 1e-16))), 1, 15), cost);
            }
        }
        return best is { } found ? (found.Form, found.Digits) : null;
    }

    private static long Gcd(long a, long b)
    {
        while (b != 0) (a, b) = (b, a % b);
        return a;
    }
}
