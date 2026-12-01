using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.AutoDiff;

/// <summary>
/// Calculator calls for automatic differentiation: derivatives of the program as it is evaluated, labelled ad.forward, ad.reverse or ad.taylor and
/// never symbolic. A primitive without a rule is refused with unsupported:ad-primitive; no finite difference is substituted.
/// </summary>
internal static class AutoDiffOperations
{
    internal const string ForwardDerivative = "ad-forward-derivative";
    internal const string ForwardJacobian = "ad-forward-jacobian";
    internal const string ReverseGradient = "ad-reverse-gradient";
    internal const string HessianVector = "ad-hessian-vector";
    internal const string TaylorCoefficients = "ad-taylor-coefficients";
    internal const string TaylorOde = "ad-taylor-ode";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicResult> Handler)> All =>
    [
        (ForwardDerivative, "Forward-mode automatic derivative: adderiv(f, x, a) or the directional derivative adderiv(f, vector(x, y), vector(a, b), vector(d1, d2))", e => Guard(e, ForwardDerivative, Derivative)),
        (ForwardJacobian, "Forward-mode automatic Jacobian in one sweep with a tangent per input: adjac(vector(f1, f2), vector(x, y), vector(a, b))", e => Guard(e, ForwardJacobian, Jacobian)),
        (ReverseGradient, "Reverse-mode automatic gradient from one backward sweep over the tape: adgrad(f, vector(x, y), vector(a, b))", e => Guard(e, ReverseGradient, Gradient)),
        (HessianVector, "Hessian-vector product by forward-over-reverse automatic differentiation: adhvp(f, vector(x, y), vector(a, b), vector(v1, v2))", e => Guard(e, HessianVector, Hvp)),
        (TaylorCoefficients, "Taylor coefficients f⁽ᵏ⁾/k! by Taylor-mode arithmetic: taylorcoeffs(f, x, a, d) or taylorcoeffs(f, vector(x, y), vector(a, b), vector(v1, v2), d)", e => Guard(e, TaylorCoefficients, Coefficients)),
        (TaylorOde, "Taylor-series integration of y′ = F(t, y): taylorode(F, t, y, t0, y0, t1) or with a last argument for the degree", e => Guard(e, TaylorOde, Ode)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<FunctionExpression, SymbolicResult> handler)
    {
        var (name, minimum, maximum) = operation switch
        {
            ForwardDerivative => ("adderiv", 3, 4),
            ForwardJacobian => ("adjac", 3, 3),
            ReverseGradient => ("adgrad", 3, 3),
            HessianVector => ("adhvp", 4, 4),
            TaylorCoefficients => ("taylorcoeffs", 4, 5),
            _ => ("taylorode", 6, 7),
        };
        if (expression is not FunctionExpression call || call.Name != name || call.Arguments.Length < minimum || call.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(call); }
        catch (AdException ex) { return SymbolicResult.Failed(ex.Message, operation); }
    }

    // ---- argument parsing -------------------------------------------------------------------------------------------------------------------

    internal static IReadOnlyList<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];

    internal static string[] Names(ExpressionNode node, string what)
    {
        var names = new List<string>();
        foreach (var item in Items(node))
        {
            if (item is not SymbolExpression { Name: var name }) throw new AdException($"The {what} must be names, written as vector(x, y).");
            names.Add(name);
        }
        if (names.Count == 0 || names.Distinct(StringComparer.Ordinal).Count() != names.Count) throw new AdException($"List each of the {what} once.");
        return [.. names];
    }

    internal static double[] Numbers(ExpressionNode node, string what, int count)
    {
        var items = Items(node);
        if (items.Count != count) throw new AdException($"The {what} needs {count} number{(count == 1 ? "" : "s")}, one for each variable.");
        var values = new double[count];
        for (var i = 0; i < count; i++)
            if (!NumericalOperations.TryConstant(items[i], out values[i])) throw new AdException($"Each entry of the {what} must be a number.");
        return values;
    }

    private static int Degree(ExpressionNode node)
    {
        if (!Ex.TryRational(node, out var value) || !value.Denominator.IsOne || value.Numerator < 0 || value.Numerator > TaylorMode.MaximumDegree)
            throw new AdException($"The degree must be a whole number from 0 to {TaylorMode.MaximumDegree}.");
        return (int)value.Numerator;
    }

    // ---- results ----------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Number(double value) => NumericalOperations.Number(value);

    private static ExpressionNode VectorOf(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(Number)]);

    /// <summary>
    /// A finished derivative: evaluated, or conditional when the program passed a kink, jump, tie or branch boundary, since there the derivative is the
    /// stated convention's and not necessarily the function's. A derivative that is not finite is refused.
    /// </summary>
    private static SymbolicResult Finish(string operation, Func<ExpressionNode> build, IEnumerable<double> numbers, AdTape tape, string label, IEnumerable<string> lines)
    {
        if (numbers.Any(static v => !double.IsFinite(v)))
            return SymbolicResult.Failed("The derivative is unbounded at the point, so the function is not differentiable there.", operation);
        var answer = build();
        var notes = new List<string>
        {
            $"Label: {label}. Automatic differentiation of the program as it was evaluated, to working precision; this is not a symbolic derivative.",
        };
        notes.AddRange(lines);
        notes.AddRange(tape.Notes);
        if (tape.Flags.Count == 0) return SymbolicResult.Evaluated(answer, operation) with { Notes = notes, Rules = [label] };
        var flags = tape.Flags.Distinct().ToList();
        notes.Insert(0, $"Conditional: not differentiable at the point in the usual sense: {string.Join("; ", flags)}.");
        return SymbolicResult.Conditional(answer, new Dictionary<string, string> { ["non-differentiable"] = string.Join("; ", flags) }, operation) with { Notes = notes, Rules = [label] };
    }

    // ---- calls ------------------------------------------------------------------------------------------------------------------------------

    // adderiv(f, x, a) or adderiv(f, vector(x...), vector(a...), vector(d...)); f may be a vector, giving J·d.
    private static SymbolicResult Derivative(FunctionExpression call)
    {
        var outputs = Items(call.Arguments[0]);
        var names = Names(call.Arguments[1], "variables");
        var point = Numbers(call.Arguments[2], "point", names.Length);
        double[] direction;
        if (call.Arguments.Length == 4) direction = Numbers(call.Arguments[3], "direction", names.Length);
        else if (names.Length == 1) direction = [1];
        else throw new AdException("With several variables, give the direction as a fourth argument: adderiv(f, vector(x, y), vector(a, b), vector(d1, d2)).");
        var tape = AdTracer.Trace(outputs, names, point);
        var jvp = ForwardMode.Jvp(tape, [.. direction.Select(static d => new[] { d })]).Select(static row => row[0]).ToArray();
        var scalar = jvp.Length == 1 && call.Arguments[0] is not FunctionExpression { Name: "vector" };
        return Finish(ForwardDerivative, () => scalar ? Number(jvp[0]) : VectorOf(jvp), jvp, tape, AdCodes.Forward,
            [$"f = {Values(tape)} at the point; one forward sweep carried the seed direction ({string.Join(", ", direction.Select(AdTracer.Number))})."]);
    }

    // adjac(vector(f...), vector(x...), vector(a...)): one forward sweep with n tangents.
    private static SymbolicResult Jacobian(FunctionExpression call)
    {
        var outputs = Items(call.Arguments[0]);
        var names = Names(call.Arguments[1], "variables");
        var point = Numbers(call.Arguments[2], "point", names.Length);
        var tape = AdTracer.Trace(outputs, names, point);
        var rows = ForwardMode.Jvp(tape, ForwardMode.Identity(names.Length));
        return Finish(ForwardJacobian, () => new MatrixExpression(rows.Length, names.Length, [.. rows.SelectMany(static r => r.Select(Number))]), rows.SelectMany(static r => r), tape, AdCodes.Forward,
            [$"One forward sweep carried {names.Length} tangent{(names.Length == 1 ? "" : "s")}, one per input; rows are outputs and columns are inputs."]);
    }

    // adgrad(f, vector(x...), vector(a...)): one backward sweep, checked against forward mode.
    private static SymbolicResult Gradient(FunctionExpression call)
    {
        if (call.Arguments[0] is FunctionExpression { Name: "vector" }) throw new AdException("adgrad takes a single function; for several, adjac gives the Jacobian.");
        var names = Names(call.Arguments[1], "variables");
        var point = Numbers(call.Arguments[2], "point", names.Length);
        var tape = AdTracer.Trace([call.Arguments[0]], names, point);
        var gradient = ReverseMode.Gradient(tape);
        var forward = ForwardMode.Jvp(tape, ForwardMode.Identity(names.Length))[0];
        var gap = gradient.Zip(forward, static (r, f) => Math.Abs(r - f) / Math.Max(1, Math.Abs(f))).DefaultIfEmpty(0).Max();
        var check = gap <= 1e-12
            ? "Forward mode on the same tape gives the same gradient."
            : $"Forward mode on the same tape differs by a relative {AdTracer.Number(gap)}, so the gradient is not reported.";
        if (gap > 1e-12) return SymbolicResult.Failed(check, ReverseGradient);
        return Finish(ReverseGradient, () => VectorOf(gradient), gradient, tape, AdCodes.Reverse,
            [$"f = {Values(tape)} at the point; one backward sweep over a tape of {tape.Nodes.Count} operations gave all {names.Length} partials.", check]);
    }

    // adhvp(f, vector(x...), vector(a...), vector(v...)): forward-over-reverse.
    private static SymbolicResult Hvp(FunctionExpression call)
    {
        var names = Names(call.Arguments[1], "variables");
        var point = Numbers(call.Arguments[2], "point", names.Length);
        var direction = Numbers(call.Arguments[3], "direction", names.Length);
        var tape = AdTracer.Trace([call.Arguments[0]], names, point);
        var product = ReverseMode.HessianVector(tape, direction);
        return Finish(HessianVector, () => VectorOf(product), product, tape, AdCodes.Reverse,
            ["H v by forward-over-reverse: the backward sweep ran in dual numbers carrying the direction v, which costs a small multiple of one gradient."]);
    }

    // taylorcoeffs(f, x, a, d) or taylorcoeffs(f, vector(x...), vector(a...), vector(v...), d)
    private static SymbolicResult Coefficients(FunctionExpression call)
    {
        var names = Names(call.Arguments[1], "variables");
        var point = Numbers(call.Arguments[2], "point", names.Length);
        double[] direction;
        if (call.Arguments.Length == 5) direction = Numbers(call.Arguments[3], "direction", names.Length);
        else if (names.Length == 1) direction = [1];
        else throw new AdException("With several variables, give the direction before the degree: taylorcoeffs(f, vector(x, y), vector(a, b), vector(v1, v2), d).");
        var degree = Degree(call.Arguments[^1]);
        var tape = AdTracer.Trace([call.Arguments[0]], names, point);
        var coefficients = TaylorMode.Directional(tape, point, direction, degree)[0];
        return Finish(TaylorCoefficients, () => VectorOf(coefficients), coefficients, tape, AdCodes.Taylor,
        [
            $"The coefficients c₀ to c_{degree} of t ↦ f(a + t v) are normalized, c_k = f⁽ᵏ⁾/k!; terms above degree {degree} are truncated.",
            "Each operation propagated a truncated series by its coefficient recurrence, at O(d²) cost per operation.",
        ]);
    }

    // taylorode(F, t, y, t0, y0, t1) or taylorode(F, t, y, t0, y0, t1, d); F, y and y0 may be vectors.
    private static SymbolicResult Ode(FunctionExpression call)
    {
        var f = Items(call.Arguments[0]);
        if (call.Arguments[1] is not SymbolExpression { Name: var t }) throw new AdException("The second argument names the independent variable.");
        var y = Names(call.Arguments[2], "unknowns");
        if (f.Count != y.Length) throw new AdException("Give one right-hand side for each unknown.");
        if (y.Contains(t, StringComparer.Ordinal)) throw new AdException("The independent variable cannot also be an unknown.");
        var t0 = Numbers(call.Arguments[3], "start time", 1)[0];
        var y0 = Numbers(call.Arguments[4], "start value", y.Length);
        var t1 = Numbers(call.Arguments[5], "end time", 1)[0];
        var degree = call.Arguments.Length == 7 ? Degree(call.Arguments[6]) : 20;
        if (degree < 2) throw new AdException("The Taylor-series method needs degree 2 or more.");
        const double tolerance = 1e-12;
        var run = TaylorSeriesOde.Integrate(f, t, y, t0, y0, t1, degree, tolerance);
        if (run.Failure is not null) return SymbolicResult.Failed(run.Failure, TaylorOde);
        var answer = call.Arguments[2] is FunctionExpression { Name: "vector" } ? VectorOf(run.State) : Number(run.State[0]);
        return SymbolicResult.Evaluated(answer, TaylorOde) with
        {
            Notes =
            [
                $"Label: {AdCodes.Taylor}. Status: estimate. The local error estimates are estimates, not bounds; rigorous Taylor-model enclosures are not offered ({AdCodes.TaylorModelEnclosure}).",
                $"Taylor-series method of degree {degree} with {run.Steps} step{(run.Steps == 1 ? "" : "s")} from t = {AdTracer.Number(t0)} to {AdTracer.Number(t1)}; the step rule targets a local error of {AdTracer.Number(tolerance)}.",
                $"Largest local error estimate (the size of the last two retained terms): {AdTracer.Number(run.ErrorEstimate)}.",
                $"Estimated radius of convergence at the start: {(double.IsInfinity(run.InitialRadius) ? "unbounded (the series terminated)" : AdTracer.Number(run.InitialRadius))}.",
            ],
            Rules = [AdCodes.Taylor],
        };
    }

    private static string Values(AdTape tape) =>
        tape.Outputs.Count == 1 ? AdTracer.Number(tape.Output(0)) : "(" + string.Join(", ", Enumerable.Range(0, tape.Outputs.Count).Select(i => AdTracer.Number(tape.Output(i)))) + ")";
}
