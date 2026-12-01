using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Pictures of three basic numerical methods, drawn as one connected line over the x axis. <c>riemann(f(x), a, b, n)</c> is the midpoint rule with n rectangles,
/// <c>trapezoid(f(x), a, b, n)</c> is the trapezoid rule with n strips, and <c>newton(f(x), x0, steps)</c> is Newton's method, each step dropping to the axis
/// and rising to the curve again. The note carries the number the method arrives at.
/// </summary>
public static class NumericalVisual2D
{
    public const int MaximumPieces = 2000;
    public const string Shape = "Write it as riemann(f(x), a, b, n), trapezoid(f(x), a, b, n) or newton(f(x), x0, steps), for example riemann(sin(x), 0, 3, 12).";

    public static bool IsVisual(string? text)
    {
        var start = text?.TrimStart();
        return start is not null && (start.StartsWith("riemann(", StringComparison.OrdinalIgnoreCase) && !AnalysisRoutes2D.IsRiemannProblem(start) || start.StartsWith("trapezoid(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("newton(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("sequence(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("partialsums(", StringComparison.OrdinalIgnoreCase));
    }

    public static OdeCurveResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return new(null, Shape, null);
        var name = call.Name.ToLowerInvariant();
        if (name is "sequence" or "partialsums") return Series(call, name == "partialsums");
        var wanted = name == "newton" ? 3 : 4;
        if (call.Arguments.Length != wanted) return new(null, Shape, null);
        var evaluator = new NumericalEvaluator();
        var numbers = new List<double>();
        foreach (var argument in call.Arguments.Skip(1))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, "The limits, count and starting point must be real numbers. " + Shape, null);
            numbers.Add(value);
        }
        var f = Function(call.Arguments[0], evaluator);
        return name == "newton" ? Newton(f, numbers[0], numbers[1]) : Rule(name == "trapezoid", f, numbers[0], numbers[1], numbers[2]);
    }

    private static Func<double, double> Function(ExpressionNode body, NumericalEvaluator evaluator, string variable = "x")
    {
        var compiled = Graph3DFastEvaluator.Compile(body, variable);
        return x =>
        {
            if (compiled is not null && compiled([x]) is var fast && double.IsFinite(fast)) return fast;
            var substituted = SubstitutionService.Apply(body, [new(variable, OdeTrajectory.Number(x))]);
            if (substituted.Expression is null) return double.NaN;
            var value = evaluator.Evaluate(substituted.Expression);
            return value.IsSuccess && value.Value!.Kind != NumericKind.Complex ? value.Value.ToDouble() : double.NaN;
        };
    }

    private static OdeCurveResult Rule(bool trapezoid, Func<double, double> f, double a, double b, double count)
    {
        if (count < 1 || count != Math.Floor(count) || count > MaximumPieces) return new(null, $"The number of pieces must be a whole number from 1 to {MaximumPieces}. " + Shape, null);
        if (a == b) return new(null, "The two limits must differ.", null);
        var n = (int)count;
        var width = (b - a) / n;
        var points = new List<GraphPathSample>();
        void Add(double x, double y) => points.Add(new(points.Count, new GraphCoordinate(x, y)));
        var total = 0d;
        var previous = trapezoid ? f(a) : 0;
        if (trapezoid && !double.IsFinite(previous)) return new(null, "The function is undefined at the first limit.", null);
        for (var i = 0; i < n; i++)
        {
            var left = a + i * width;
            var right = left + width;
            if (trapezoid)
            {
                var next = f(right);
                if (!double.IsFinite(next)) return new(null, $"The function is undefined at x = {right:0.######}.", null);
                total += (previous + next) / 2 * width;
                Add(left, 0); Add(left, previous); Add(right, next); Add(right, 0);
                previous = next;
            }
            else
            {
                var height = f(left + width / 2);
                if (!double.IsFinite(height)) return new(null, $"The function is undefined at x = {left + width / 2:0.######}.", null);
                total += height * width;
                Add(left, 0); Add(left, height); Add(right, height); Add(right, 0);
            }
        }
        return new(points, null, $"{(trapezoid ? "Trapezoid" : "Midpoint")} rule with {n} piece{(n == 1 ? string.Empty : "s")}: area {total:0.########}.");
    }

    public const string SeriesShape = "Write it as sequence(a(n), n, first, last) or partialsums(a(n), n, first, last), for example partialsums(1/n^2, n, 1, 20).";

    /// <summary>The terms of a sequence, or its running totals, as vertical stems standing on the axis at each index.</summary>
    private static OdeCurveResult Series(FunctionExpression call, bool running)
    {
        if (call.Arguments.Length != 4 || call.Arguments[1] is not SymbolExpression index) return new(null, SeriesShape, null);
        var evaluator = new NumericalEvaluator();
        var limits = new List<double>();
        foreach (var argument in call.Arguments.Skip(2))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value) || value != Math.Floor(value)) return new(null, "The first and last index must be whole numbers. " + SeriesShape, null);
            limits.Add(value);
        }
        var (first, last) = ((long)limits[0], (long)limits[1]);
        if (last < first) return new(null, "The last index must not be below the first.", null);
        if (last - first + 1 > MaximumPieces) return new(null, $"A sequence picture can show at most {MaximumPieces} terms.", null);
        var term = Function(call.Arguments[0], evaluator, index.Name);
        var points = new List<GraphPathSample>();
        void Add(double x, double y) => points.Add(new(points.Count, new GraphCoordinate(x, y)));
        double total = 0, final = 0;
        for (var k = first; k <= last; k++)
        {
            var value = term(k);
            if (!double.IsFinite(value)) return new(null, $"The term is undefined at {index.Name} = {k}.", null);
            total += value;
            final = running ? total : value;
            Add(k, 0); Add(k, final); Add(k, 0);
        }
        var note = $"{(running ? "Partial sums" : "Terms")} from {index.Name} = {first} to {last}: the last {(running ? "partial sum" : "term")} is {final:0.########}.";
        if (running)
        {
            var infinite = evaluator.Evaluate(new BoundExpression("summation", index.Name, call.Arguments[0], call.Arguments[2], new SymbolExpression("infinity")));
            note += infinite.IsSuccess ? $" Carried on without end, the series settles at {infinite.Value!.ToDouble():0.########}." : " Carried on without end, the series does not settle.";
        }
        return new(points, null, note);
    }

    private static OdeCurveResult Newton(Func<double, double> f, double start, double steps)
    {
        if (steps < 1 || steps != Math.Floor(steps) || steps > 100) return new(null, "The number of steps must be a whole number from 1 to 100. " + Shape, null);
        var points = new List<GraphPathSample>();
        void Add(double x, double y) => points.Add(new(points.Count, new GraphCoordinate(x, y)));
        var x = start;
        string? note = null;
        Add(x, 0);
        for (var step = 0; step < (int)steps; step++)
        {
            var y = f(x);
            if (!double.IsFinite(y)) { note = $"Stopped at x = {x:0.######}: the function is undefined there."; break; }
            Add(x, y);
            var h = 1e-6 * Math.Max(1, Math.Abs(x));
            var slope = (f(x + h) - f(x - h)) / (2 * h);
            if (!double.IsFinite(slope) || Math.Abs(slope) < 1e-14) { note = $"Stopped at x = {x:0.######}: the tangent is flat, so Newton's method cannot continue."; break; }
            var next = x - y / slope;
            if (!double.IsFinite(next) || Math.Abs(next) > 1e12) { note = "Stopped: the next guess left every reasonable range."; break; }
            x = next;
            Add(x, 0);
            if (Math.Abs(f(x)) < 1e-13) { note = $"Converged to x = {x:0.##########} after {step + 1} step{(step == 0 ? string.Empty : "s")}."; break; }
        }
        if (points.Count < 2) return new(null, note ?? "The method produced nothing to draw.", null);
        return new(points, null, note ?? $"After {(int)steps} steps the guess is x = {x:0.##########}.");
    }
}
