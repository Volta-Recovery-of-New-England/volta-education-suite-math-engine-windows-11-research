using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>An interval of the real line with exact ends; a null end is infinite.</summary>
internal sealed record RealInterval(ExactPoint? Lower, bool LowerClosed, ExactPoint? Upper, bool UpperClosed)
{
    internal string Text
    {
        get
        {
            if (Lower is not null && Upper is not null && Lower.Same(Upper)) return "{" + Lower.Text + "}";
            var left = Lower is null ? "(−∞" : (LowerClosed ? "[" : "(") + Lower.Text;
            var right = Upper is null ? "∞)" : Upper.Text + (UpperClosed ? "]" : ")");
            return left + ", " + right;
        }
    }

    internal double LowerValue => Lower?.Approximate() ?? double.NegativeInfinity;
    internal double UpperValue => Upper?.Approximate() ?? double.PositiveInfinity;
}

/// <summary>
/// One branch of a component written as a graph: <see cref="Solved"/> = expression in <see cref="Over"/>, defined on <see cref="Domain"/>, with the
/// points removed from it listed in <see cref="Excluded"/>.
/// </summary>
internal sealed record ExplicitBranch(string Over, string Solved, ExpressionNode Expression, IReadOnlyList<RealInterval> Domain, IReadOnlyList<ExactPoint> Excluded,
    Func<double, double> Evaluate, string? Remark)
{
    internal string Text => $"{Solved} = {PlanarAlgebra.Display(Expression)} for {Over} ∈ {ExplicitGraphs.DomainText(Domain, Excluded)}";
}

/// <summary>A sampled polyline of a branch inside a window, with a chord-deviation error estimate (an estimate, not a bound).</summary>
internal sealed record SampledBranch(IReadOnlyList<IReadOnlyList<(double X, double Y)>> Pieces, double ErrorEstimate)
{
    internal int Count => Pieces.Sum(static p => p.Count);
}

/// <summary>
/// Explicit graphs y = φ(x) or x = ψ(y) of a component: degree one in a variable gives one branch defined off the zeros of its coefficient, degree two
/// gives the two branches (−b ± √D)/(2a) defined where D ≥ 0 and a ≠ 0. A vertical line x = c is a graph over y. Anything else is not explicit.
/// </summary>
internal static class ExplicitGraphs
{
    internal static IReadOnlyList<ExplicitBranch>? Branches(PlaneComponent component, string x, string y)
    {
        switch (component.Shape)
        {
            case ComponentShape.VerticalLine:
                return [Constant(y, x, component.Constant!)];
            case ComponentShape.HorizontalLine:
                return [Constant(x, y, component.Constant!)];
        }
        var p = component.Polynomial;
        foreach (var (solved, over) in new[] { (y, x), (x, y) })
            if (p.DegreeIn(solved) == 1) return Linear(PlanarAlgebra.ToBi(p, solved, over), over, solved);
        foreach (var (solved, over) in new[] { (y, x), (x, y) })
            if (p.DegreeIn(solved) == 2) return Quadratic(PlanarAlgebra.ToBi(p, solved, over), over, solved);
        return null;
    }

    private static ExplicitBranch Constant(string over, string solved, ExactPoint value)
    {
        var v = value.Approximate();
        return new(over, solved, value.ToExpression(), [new RealInterval(null, false, null, false)], [], _ => v, null);
    }

    private static IReadOnlyList<ExplicitBranch> Linear(Calculus.Amp.BiPoly b, string over, string solved)
    {
        var a1 = b[1];
        var a0 = b[0];
        ExpressionNode expression = a1.IsConstant
            ? a0.Scale(-Rational.One / a1.Lead).ToExpression(over)
            : Ex.Div(a0.Neg().ToExpression(over), a1.ToExpression(over));
        var excluded = PlanarAlgebra.RealRoots(a1).Select(static r => r.Point).ToList();
        return [new(over, solved, expression, [new RealInterval(null, false, null, false)], excluded, Compile(expression, over), null)];
    }

    private static IReadOnlyList<ExplicitBranch> Quadratic(Calculus.Amp.BiPoly p, string over, string solved)
    {
        var a = p[2];
        var b = p[1];
        var c = p[0];
        var discriminant = b.Mul(b).Sub(a.Mul(c).Scale(new Rational(4, 1)));
        var domain = NonNegativeSet(discriminant);
        var excluded = PlanarAlgebra.RealRoots(a).Select(static r => r.Point).ToList();
        var remark = excluded.Count == 0 ? null
            : $"where {PlanarAlgebra.Display(a.ToExpression(over))} = 0 the leading coefficient vanishes: one branch leaves to infinity and the other extends continuously with the value −c/b = {PlanarAlgebra.Display(Ex.Div(c.Neg().ToExpression(over), b.ToExpression(over)))}";
        var sqrt = Ex.Fn("sqrt", discriminant.ToExpression(over));
        var twoA = a.Scale(new Rational(2, 1)).ToExpression(over);
        var minusB = b.Neg().ToExpression(over);
        var branches = new List<ExplicitBranch>();
        foreach (var sign in new[] { 1, -1 })
        {
            var expression = Ex.Div(sign > 0 ? Ex.Add(minusB, sqrt) : Ex.Sub(minusB, sqrt), twoA);
            branches.Add(new(over, solved, expression, domain, excluded, Compile(expression, over), remark));
        }
        return branches;
    }

    private static Func<double, double> Compile(ExpressionNode expression, string variable)
        => DoubleFunction.TryCompile(expression, variable, out var f, out _) ? f : static _ => double.NaN;

    /// <summary>The set where a univariate polynomial is ≥ 0, as closed intervals with exact ends.</summary>
    internal static IReadOnlyList<RealInterval> NonNegativeSet(RPoly p)
    {
        if (p.IsConstant) return p.Lead.Numerator.Sign >= 0 || p.IsZero ? [new RealInterval(null, false, null, false)] : [];
        var roots = PlanarAlgebra.RealRoots(p).Select(static r => r.Point).ToList();
        // Without real roots p keeps one sign, which its value at 0 gives.
        if (roots.Count == 0) return p.Evaluate(Rational.Zero).Numerator.Sign > 0 ? [new RealInterval(null, false, null, false)] : [];
        // Elements in order: I0, r1, I1, ..., rk, Ik; the roots are always included, an open interval when p > 0 on it.
        var included = new List<(bool In, ExactPoint? Point)>();
        for (var i = 0; i <= roots.Count; i++)
        {
            var lo = i == 0 ? null : roots[i - 1];
            var hi = i == roots.Count ? null : roots[i];
            var sample = lo is null ? hi!.Below() : hi is null ? lo.Above() : ExactPoint.Between(lo, hi);
            included.Add((p.Evaluate(sample).Numerator.Sign > 0, null));
            if (hi is not null) included.Add((true, hi));
        }
        var result = new List<RealInterval>();
        var k = 0;
        while (k < included.Count)
        {
            if (!included[k].In) { k++; continue; }
            var first = k;
            while (k + 1 < included.Count && included[k + 1].In) k++;
            var lower = included[first].Point;
            var upper = included[k].Point;
            result.Add(new RealInterval(first == 0 ? null : lower, first != 0, k == included.Count - 1 ? null : upper, k != included.Count - 1));
            k++;
        }
        return result;
    }

    internal static string DomainText(IReadOnlyList<RealInterval> domain, IReadOnlyList<ExactPoint> excluded)
    {
        if (domain.Count == 0) return "∅";
        var set = domain.Count == 1 && domain[0].Lower is null && domain[0].Upper is null ? "ℝ" : string.Join(" ∪ ", domain.Select(static d => d.Text));
        return excluded.Count == 0 ? set : set + " without " + string.Join(", ", excluded.Select(static e => e.Text));
    }

    /// <summary>
    /// Samples a branch over the part of its domain inside [lo, hi] and keeps the points whose solved coordinate lies in [solvedLo, solvedHi]. Segments
    /// are bisected while the curve leaves the chord by more than the tolerance; the largest remaining deviation is the error estimate.
    /// </summary>
    internal static SampledBranch Sample(ExplicitBranch branch, double lo, double hi, double solvedLo, double solvedHi, int initial = 32, int depth = 10)
    {
        var tolerance = 1e-3 * Math.Max(hi - lo, solvedHi - solvedLo);
        var pieces = new List<IReadOnlyList<(double, double)>>();
        var worst = 0.0;
        foreach (var interval in branch.Domain)
        {
            var a = Math.Max(lo, interval.LowerValue);
            var b = Math.Min(hi, interval.UpperValue);
            if (!(b > a)) continue;
            var cuts = new List<double> { a };
            cuts.AddRange(branch.Excluded.Select(static e => e.Approximate()).Where(e => e > a && e < b).OrderBy(static e => e));
            cuts.Add(b);
            for (var k = 0; k + 1 < cuts.Count; k++)
            {
                var (s, e) = (cuts[k], cuts[k + 1]);
                var inset = branch.Excluded.Count > 0 ? 1e-9 * Math.Max(1, e - s) : 0;
                if (k > 0) s += inset;
                if (k + 2 < cuts.Count) e -= inset;
                var xs = new List<double>();
                for (var i = 0; i <= initial; i++) xs.Add(s + (e - s) * i / initial);
                var refined = new List<double> { xs[0] };
                for (var i = 0; i + 1 < xs.Count; i++) Refine(branch.Evaluate, xs[i], xs[i + 1], depth, tolerance, refined, ref worst);
                var current = new List<(double, double)>();
                foreach (var t in refined)
                {
                    var v = branch.Evaluate(t);
                    if (double.IsFinite(v) && v >= solvedLo && v <= solvedHi) current.Add((t, v));
                    else if (current.Count > 0) { pieces.Add(current); current = []; }
                }
                if (current.Count > 0) pieces.Add(current);
            }
        }
        return new(pieces, worst);
    }

    private static void Refine(Func<double, double> f, double a, double b, int depth, double tolerance, List<double> output, ref double worst)
    {
        var fa = f(a);
        var fb = f(b);
        var m = 0.5 * (a + b);
        var fm = f(m);
        var deviation = double.IsFinite(fa) && double.IsFinite(fb) && double.IsFinite(fm) ? Math.Abs(fm - 0.5 * (fa + fb)) : 0;
        if (deviation > tolerance && depth > 0)
        {
            Refine(f, a, m, depth - 1, tolerance, output, ref worst);
            Refine(f, m, b, depth - 1, tolerance, output, ref worst);
            return;
        }
        worst = Math.Max(worst, deviation);
        output.Add(b);
    }

    internal static string Number(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    internal static string Summary(SampledBranch sample)
    {
        if (sample.Count == 0) return "no sampled point lies in the window";
        var first = sample.Pieces[0][0];
        var last = sample.Pieces[^1][^1];
        return $"{sample.Count} sampled points in {sample.Pieces.Count} piece(s) from ({Number(first.X)}, {Number(first.Y)}) to ({Number(last.X)}, {Number(last.Y)}), chord error estimate {Number(sample.ErrorEstimate)}";
    }
}
