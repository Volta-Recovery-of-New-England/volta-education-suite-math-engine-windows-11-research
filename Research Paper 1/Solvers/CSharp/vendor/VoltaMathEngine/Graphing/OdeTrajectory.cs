using System.Collections.Immutable;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed record OdeTrajectoryResult(Graph3DPolyline? Curve, string? Error, string? Note);

/// <summary>
/// The path of a system x' = f1, y' = f2, z' = f3 from a starting point, drawn as a 3D curve. Written trajectory(vector(f1, f2, f3), vector(x0, y0, z0), T):
/// the right-hand sides may use x, y, z and t, and the path is followed from t = 0 to t = T. Two components give a planar system drawn at z = 0.
/// It is a numerical solution (adaptive Dormand-Prince 5(4)), not a symbolic one.
/// </summary>
public static class OdeTrajectory
{
    private const int DefaultSampleCount = 2400;

    public static bool IsTrajectory(string? text) => text is not null && text.TrimStart().StartsWith("trajectory(", StringComparison.OrdinalIgnoreCase);

    /// <summary>The path is drawn with <paramref name="sampleCount"/> points, which the 3D detail level sets; without one it uses a default.</summary>
    public static OdeTrajectoryResult TryBuild(string text, int? sampleCount = null)
    {
        var samples = Math.Max(2, sampleCount ?? DefaultSampleCount);
        const string Shape = "Write it as trajectory(vector(f1, f2, f3), vector(x0, y0, z0), T), for example trajectory(vector(10*(y-x), x*(28-z)-y, x*y-8/3*z), vector(1, 1, 1), 30).";
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 3 } call
            || call.Arguments[0] is not FunctionExpression { Name: "vector" } rates || call.Arguments[1] is not FunctionExpression { Name: "vector" } start)
            return new(null, Shape, null);
        var n = rates.Arguments.Length;
        if (n is < 2 or > 3 || start.Arguments.Length != n) return new(null, $"The system needs two or three equations and a starting point of the same length. {Shape}", null);

        var evaluator = new NumericalEvaluator();
        if (!Real(evaluator, call.Arguments[2], out var end) || end <= 0) return new(null, "The end time T must be a positive number.", null);
        var y0 = new double[n];
        for (var i = 0; i < n; i++)
            if (!Real(evaluator, start.Arguments[i], out y0[i])) return new(null, "The starting point must be numbers.", null);
        return BuildFrom([.. rates.Arguments], y0, end, samples);
    }

    /// <summary>Integrates x' = rates from <paramref name="y0"/> over [0, end]. <paramref name="direction"/> of -1 reverses every rate, which follows the system backward in its own variable.</summary>
    public static OdeTrajectoryResult BuildFrom(ExpressionNode[] rateExpressions, double[] y0, double end, int samples, double direction = 1)
    {
        var n = rateExpressions.Length;
        var evaluator = new NumericalEvaluator();

        var names = new[] { "x", "y", "z" };
        string? failure = null;
        var compileNames = new List<string> { "t" }; compileNames.AddRange(names);
        var compiledRates = Enumerable.Range(0, n).Select(i => Graph3DFastEvaluator.Compile(rateExpressions[i], [.. compileNames])).ToArray();
        var allCompiled = compiledRates.All(static rate => rate is not null);
        double[] Rhs(double t, double[] state)
        {
            if (allCompiled)
            {
                var inputs = new double[compileNames.Count]; inputs[0] = t;
                for (var i = 0; i < n; i++) inputs[i + 1] = state[i];
                var fast = new double[n]; var allFinite = true;
                for (var i = 0; i < n; i++) { fast[i] = compiledRates[i]!(inputs); if (!double.IsFinite(fast[i])) { allFinite = false; break; } }
                if (allFinite) { if (direction != 1) for (var i = 0; i < n; i++) fast[i] *= direction; return fast; }
            }
            var map = new List<KeyValuePair<string, ExpressionNode>> { new("t", Number(t)) };
            for (var i = 0; i < n; i++) map.Add(new(names[i], Number(state[i])));
            if (n == 2) map.Add(new("z", Number(0)));
            var result = new double[n];
            for (var i = 0; i < n; i++)
            {
                var substituted = SubstitutionService.Apply(rateExpressions[i], map);
                if (substituted.Expression is null) { failure ??= substituted.Diagnostic; result[i] = double.NaN; continue; }
                var value = evaluator.Evaluate(substituted.Expression);
                if (!value.IsSuccess || value.Value!.Kind == NumericKind.Complex) { failure ??= value.Diagnostic ?? "The right-hand side is not real along the path."; result[i] = double.NaN; continue; }
                result[i] = value.Value.ToDouble() * direction;
            }
            return result;
        }

        var solution = OdeSolver.Solve(Rhs, 0, y0, end, OdeMethod.AdaptiveRk45, new OdeOptions(new NumericalTolerance(1e-8, 1e-8), MaximumSteps: 20_000));
        if (solution.States.Length == 0) return new(null, solution.Diagnostic ?? failure ?? "The system could not be integrated.", null);

        var vertices = new List<Graph3DMeshVertex>();
        var last = solution.FinalTime;
        for (var k = 0; k < samples; k++)
        {
            var t = last * k / (samples - 1);
            if (!solution.TryEvaluate(t, out var state)) continue;
            vertices.Add(new Graph3DMeshVertex(new Graph3DPoint(state[0], state[1], n == 3 ? state[2] : 0), Parameter: t, SourceId: "demo-trajectory"));
        }
        if (vertices.Count < 2) return new(null, failure ?? solution.Diagnostic ?? "The path is too short to draw.", null);
        var note = solution.Complete ? null : $"The path was followed only to t = {last:0.###} of {end:0.###}: {failure ?? solution.Diagnostic ?? solution.Termination.ToString()}.";
        return new(new Graph3DPolyline(vertices, [], 0), null, note);
    }

    public static ExpressionNode Number(double value) => new NumericValueExpression(NumericValue.Approximate(value));

    private static bool Real(NumericalEvaluator evaluator, ExpressionNode node, out double value)
    {
        var result = evaluator.Evaluate(node);
        value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
        return double.IsFinite(value);
    }
}
