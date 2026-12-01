using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>The accuracy and method choices behind the numerical ODE operation.</summary>
public sealed record OdeSettings(OdeMethod Method, NumericalTolerance Tolerance, double FixedStep = 0, int MaximumSteps = 200_000)
{
    public static OdeSettings Default { get; } = new(OdeMethod.AdaptiveRk45, new(1e-13, 1e-13));

    private static OdeSettings _active = Default;

    public static OdeSettings Active
    {
        get => Volatile.Read(ref _active);
        set
        {
            ArgumentNullException.ThrowIfNull(value);
            if (!value.Tolerance.IsValid) throw new ArgumentException("The tolerance must be finite, non-negative and not zero.", nameof(value));
            if (value.FixedStep < 0 || !double.IsFinite(value.FixedStep)) throw new ArgumentException("The fixed step must be zero (automatic) or a positive finite number.", nameof(value));
            if (value.MaximumSteps <= 0) throw new ArgumentException("The step limit must be positive.", nameof(value));
            Volatile.Write(ref _active, value);
        }
    }
}

/// <summary>
/// Calculator-facing differential equation operations. Closed forms are checked by substitution before they are returned, a closed form that
/// cannot be found is refused with the integral that blocked it, and numerical runs that did not finish are refused rather than shown as a value.
/// </summary>
public static class OdeOperations
{
    public const string Solve = "ode-solve";
    public const string Classify = "ode-classify";
    public const string Linear = "ode-linear";
    public const string Separable = "ode-separable";
    public const string ConstantCoefficient = "ode-constant-coefficient";
    public const string LinearStability = "ode-linear-stability";
    public const string Wronskian = "ode-wronskian";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Solve, "Numerical value of an initial value problem at a later time, scalar or system (adaptive Runge-Kutta by default)", (e, _) => EvaluateSolve(e)),
        (Classify, "Autonomy, linearity, homogeneity and separability of y' = F(x, y)", (e, _) => EvaluateClassify(e)),
        (Linear, "Closed form of y' + P(x) y = Q(x) by the integrating factor, with an optional initial value", (e, _) => EvaluateLinear(e)),
        (Separable, "Separated form of y' = g(x) h(y): the integral of 1/h in y equals the integral of g in x plus a constant", (e, _) => EvaluateSeparable(e)),
        (ConstantCoefficient, "Closed form of a y'' + b y' + c y = 0 with constant coefficients, with optional initial values", (e, _) => EvaluateConstantCoefficient(e)),
        (LinearStability, "Type and stability of the origin for y' = A y with A a 2 by 2 matrix of rationals", (e, _) => EvaluateLinearStability(e)),
        (Wronskian, "Wronskian of a list of functions, or zero when it is identically zero", (e, _) => EvaluateWronskian(e)),
        .. FirstOrderSolvers.All,
        .. HigherOrderSolvers.All,
        .. MatrixSystems.All
    ];

    public static bool IsOdeCall(string name)
        => name.ToLowerInvariant() is "odesolve" or "odeclassify" or "odelinear" or "odeseparable" or "odeconst" or "odelinstab" or "wronskian"
            or "odesepsolve" or "odeequilibria" or "odestability" or "odephaseline" or "odelogistic" or "odeexact" or "odeintfactor" or "odebernoulli" or "odehomog"
            or "odeorder" or "odereduce" or "odeundet" or "odeeuler" or "odecharroots" or "odecondcheck" or "odebvp" or "odematexp" or "odesystem" or "odephase" or "odeconstn";

    private static readonly Dictionary<string, string> OperationByCall = new(StringComparer.OrdinalIgnoreCase)
    {
        ["odesolve"] = Solve, ["odeclassify"] = Classify, ["odelinear"] = Linear, ["odeseparable"] = Separable, ["odeconst"] = ConstantCoefficient,
        ["odelinstab"] = LinearStability, ["wronskian"] = Wronskian, ["odesepsolve"] = FirstOrderSolvers.SeparableSolve, ["odeequilibria"] = FirstOrderSolvers.Equilibria,
        ["odestability"] = FirstOrderSolvers.Stability, ["odephaseline"] = FirstOrderSolvers.PhaseLine, ["odelogistic"] = FirstOrderSolvers.Logistic,
        ["odeexact"] = FirstOrderSolvers.Exact, ["odeintfactor"] = FirstOrderSolvers.IntegratingFactorOperation, ["odebernoulli"] = FirstOrderSolvers.Bernoulli,
        ["odehomog"] = FirstOrderSolvers.Homogeneous, ["odeorder"] = HigherOrderSolvers.OrderDegree, ["odereduce"] = HigherOrderSolvers.Reduce,
        ["odeundet"] = HigherOrderSolvers.Undetermined, ["odeeuler"] = HigherOrderSolvers.EulerCauchy, ["odecharroots"] = HigherOrderSolvers.CharacteristicRoots,
        ["odecondcheck"] = HigherOrderSolvers.ConditionCheck, ["odebvp"] = HigherOrderSolvers.BoundaryValue, ["odematexp"] = MatrixSystems.MatrixExponential,
        ["odesystem"] = MatrixSystems.LinearSystem, ["odephase"] = MatrixSystems.PhasePortrait, ["odeconstn"] = HigherOrderSolvers.NthOrder
    };

    /// <summary>Runs a typed ode call such as odelinear(2, exp(-x), x, 0, 1) through the registered handler; null when the expression is not an ode call.</summary>
    public static SymbolicResult? TryEvaluate(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression call || !OperationByCall.TryGetValue(call.Name, out var operation)) return null;
        foreach (var (name, _, handler) in All) if (name == operation) return handler(expression, context);
        return null;
    }

    internal static bool TryCall(ExpressionNode e, string name, string operation, int min, int max, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (e is FunctionExpression f && f.Name == name && f.Arguments.Length >= min && f.Arguments.Length <= max) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {(min == max ? min.ToString() : min + " to " + max)} arguments.", operation);
        return false;
    }

    internal static bool TryNumber(ExpressionNode node, out double value)
    {
        value = double.NaN;
        if (!DoubleFunction.TryCompile(node, "\u0001", out var f, out _)) return false;
        try { value = f(0); } catch (Exception) { return false; }
        return double.IsFinite(value);
    }

    internal static ExpressionNode? Diff(ExpressionNode expression, string variable)
    {
        var d = new CalculusDifferentiator().Differentiate(expression, variable);
        return d.IsExact ? d.Expression : null;
    }

    internal static ExpressionNode Simplify(ExpressionNode node) => Ex.SimplifyKeeping(node, []);

    // ---- numerical IVP -------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateSolve(ExpressionNode expression)
    {
        if (!TryCall(expression, "odesolve", Solve, 6, 6, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args[1] is not SymbolExpression time) return SymbolicResult.Failed("The second argument must be the time variable name.", Solve);
        var scalar = args[2] is SymbolExpression;
        ImmutableArray<ExpressionNode> rhs;
        List<string> names = [time.Name];
        double[] initial;
        if (scalar)
        {
            names.Add(((SymbolExpression)args[2]).Name);
            rhs = [args[0]];
            if (!TryNumber(args[4], out var y0)) return SymbolicResult.Failed("The initial value must be a finite number.", Solve);
            initial = [y0];
        }
        else
        {
            if (args[0] is not FunctionExpression { Name: "vector" } fv || args[2] is not FunctionExpression { Name: "vector" } states || args[4] is not FunctionExpression { Name: "vector" } values)
                return SymbolicResult.Failed("A system needs vector(f1,...), vector(y1,...) and vector(initial values) of the same length.", Solve);
            if (fv.Arguments.Length != states.Arguments.Length || states.Arguments.Length != values.Arguments.Length || fv.Arguments.Length == 0)
                return SymbolicResult.Failed("The equations, state names and initial values must have the same length.", Solve);
            rhs = fv.Arguments;
            initial = new double[values.Arguments.Length];
            foreach (var s in states.Arguments)
            {
                if (s is not SymbolExpression sym) return SymbolicResult.Failed("Each state must be a plain name.", Solve);
                names.Add(sym.Name);
            }
            for (var i = 0; i < initial.Length; i++)
                if (!TryNumber(values.Arguments[i], out initial[i])) return SymbolicResult.Failed("Every initial value must be a finite number.", Solve);
        }
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Count) return SymbolicResult.Failed("The time and state names must be distinct.", Solve);
        var compiled = new Func<double[], double>[rhs.Length];
        for (var i = 0; i < compiled.Length; i++)
            if (!DoubleFunction.TryCompileN(rhs[i], names, out compiled[i])) return SymbolicResult.Failed("An equation uses a function or symbol the numerical solver cannot evaluate.", Solve);
        if (!TryNumber(args[3], out var t0) || !TryNumber(args[5], out var t1)) return SymbolicResult.Failed("The start and end times must be finite numbers.", Solve);

        var settings = OdeSettings.Active;
        var buffer = new double[names.Count];
        OdeSolver.Rhs f = (t, y) =>
        {
            buffer[0] = t;
            Array.Copy(y, 0, buffer, 1, y.Length);
            var d = new double[compiled.Length];
            for (var i = 0; i < d.Length; i++) d[i] = compiled[i](buffer);
            return d;
        };
        var solution = OdeSolver.Solve(f, t0, initial, t1, settings.Method, new OdeOptions(settings.Tolerance, settings.FixedStep, MaximumSteps: settings.MaximumSteps));
        if (!solution.Complete)
            return SymbolicResult.Failed($"{solution.Method}: {solution.Termination}. {solution.Diagnostic}", Solve);
        var final = solution.Final;
        return SymbolicResult.Evaluated(final.Length == 1 ? NumericalOperations.Number(final[0]) : Ex.Fn("vector", final.Select(NumericalOperations.Number).ToArray()), Solve);
    }

    // ---- classification -------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateClassify(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeclassify", Classify, 3, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression x || call.Arguments[2] is not SymbolExpression y || x.Name == y.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct variable names (independent, then dependent).", Classify);
        var f = call.Arguments[0];
        var autonomous = !Ex.FreeSymbols(f).Contains(x.Name);
        var fy = Diff(f, y.Name);
        var fyy = fy is null ? null : Diff(fy, y.Name);
        string linear = "unknown", homogeneous = "unknown", separable = "unknown";
        if (fyy is not null && RationalFunctionIdentity.IsIdenticallyZero(fyy) is bool second)
        {
            linear = second ? "linear" : "nonlinear";
            if (second)
            {
                var atZero = Simplify(Ex.Substitute(f, y.Name, Ex.Int(0)));
                if (RationalFunctionIdentity.IsIdenticallyZero(atZero) is bool zero) homogeneous = zero ? "homogeneous" : "nonhomogeneous";
            }
        }
        var fx = Diff(f, x.Name);
        var fxy = fx is null ? null : Diff(fx, y.Name);
        if (fx is not null && fy is not null && fxy is not null)
        {
            var test = Ex.Sub(Ex.Mul(f, fxy), Ex.Mul(fx, fy));
            if (RationalFunctionIdentity.IsIdenticallyZero(test) is bool zero) separable = zero ? "separable" : "notseparable";
        }
        var parts = new[] { autonomous ? "autonomous" : "nonautonomous", linear, homogeneous, separable };
        var result = SymbolicResult.Evaluated(Ex.Fn("vector", parts.Select(static p => (ExpressionNode)new SymbolExpression(p)).ToArray()), Classify);
        return result with { Rules = ["first-order-scalar-classification", "unknown-means-not-decided-by-exact-rational-identity"] };
    }

    // ---- first-order linear ---------------------------------------------------------------------------------------------------------

    internal static SymbolicResult EvaluateLinear(ExpressionNode expression)
    {
        if (!TryCall(expression, "odelinear", Linear, 3, 5, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 4) return SymbolicResult.Failed("An initial value needs both the point and the value: odelinear(P, Q, x, x0, y0).", Linear);
        if (call.Arguments[2] is not SymbolExpression xs) return SymbolicResult.Failed("The third argument must be the independent variable name.", Linear);
        var x = xs.Name;
        var p = call.Arguments[0];
        var q = call.Arguments[1];
        if (Ex.FreeSymbols(p).Concat(Ex.FreeSymbols(q)).Any(s => s != x))
            return SymbolicResult.Failed("P and Q may depend only on the independent variable.", Linear);
        var intP = SymbolicIntegrator.Integrate(p, x);
        if (intP.Status != CalculusStatus.Exact)
            return SymbolicResult.Failed("The integrating factor needs the integral of P, which has no registered exact antiderivative.", Linear);
        var mu = IntegratingFactor.Exp(intP.Antiderivative, x, out var usedLogarithm, out var factorConditions);
        var integrand = OdeTermCollector.Collect(Simplify(Ex.Mul(q, mu)));
        var intQ = SymbolicIntegrator.Integrate(integrand, x);
        if (intQ.Status != CalculusStatus.Exact)
            return SymbolicResult.Failed("The closed form needs the integral of Q times the integrating factor, which has no registered exact antiderivative. No solution is claimed.", Linear);
        ExpressionNode constant = new SymbolExpression("C");
        if (call.Arguments.Length == 5)
        {
            var x0 = call.Arguments[3];
            var y0 = call.Arguments[4];
            constant = Simplify(Ex.Sub(Ex.Mul(y0, Ex.Substitute(mu, x, x0)), Ex.Substitute(intQ.Antiderivative, x, x0)));
        }
        var solution = OdeTermCollector.Collect(Simplify(Ex.Div(Ex.Add(intQ.Antiderivative, constant), mu)));
        var residual = Residual(solution, x, 1, y => Ex.Sub(Ex.Add(y.d1, Ex.Mul(p, y.d0)), q), constant is SymbolExpression);
        if (residual == ResidualOutcome.Failed) return SymbolicResult.Failed("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", Linear);
        var rules = new[] { "integrating-factor", residual == ResidualOutcome.Verified ? "verified-by-substitution" : "substitution-check-had-no-defined-sample-points" };
        if (factorConditions.Count == 0) return SymbolicResult.Evaluated(solution, Linear) with { Rules = usedLogarithm ? [.. rules, "integrating-factor-power-of-a-positive-expression"] : rules };
        return SymbolicResult.Conditional(solution, new Dictionary<string, string>(), Linear, factorConditions) with { Rules = [.. rules, factorConditions.All(static c => c is BinaryExpression { Operator: "!=" }) ? "integrating-factor-valid-where-its-base-is-not-zero" : "integrating-factor-power-valid-where-its-base-is-positive"] };
    }

    internal enum ResidualOutcome { Verified, NoSamples, Failed }

    internal readonly record struct Derivs(ExpressionNode d0, ExpressionNode d1, ExpressionNode d2);

    /// <summary>Substitutes the candidate and its derivatives into the equation at sample points; any sample where the residual is not tiny fails the check.</summary>
    internal static ResidualOutcome Residual(ExpressionNode solution, string x, int order, Func<Derivs, ExpressionNode> equation, bool hasFreeConstant, params string[] extraConstants)
    {
        var d1 = Diff(solution, x);
        if (d1 is null) return ResidualOutcome.NoSamples;
        var d2 = order >= 2 ? Diff(d1, x) : d1;
        if (d2 is null) return ResidualOutcome.NoSamples;
        var residual = equation(new(solution, d1, d2));
        var constants = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        if (hasFreeConstant) constants["C"] = Ex.Literal(1.37);
        foreach (var name in extraConstants) constants[name] = Ex.Literal(name == "C1" ? 1.37 : -0.61);
        var bound = constants.Count == 0 ? residual : SymbolicEngine.Substitute(residual, constants);
        var scaleExpr = constants.Count == 0 ? solution : SymbolicEngine.Substitute(solution, constants);
        if (!DoubleFunction.TryCompile(bound, x, out var r, out _) || !DoubleFunction.TryCompile(scaleExpr, x, out var s, out _)) return ResidualOutcome.NoSamples;
        var sampled = 0;
        foreach (var point in new[] { 0.3, 0.7, 1.1, 1.9, 2.6 })
        {
            double residualValue, scale;
            try { residualValue = r(point); scale = s(point); } catch (Exception) { continue; }
            if (!double.IsFinite(residualValue) || !double.IsFinite(scale)) continue;
            sampled++;
            if (Math.Abs(residualValue) > 1e-8 * Math.Max(1, Math.Abs(scale))) return ResidualOutcome.Failed;
        }
        return sampled == 0 ? ResidualOutcome.NoSamples : ResidualOutcome.Verified;
    }

    // ---- separable ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateSeparable(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeseparable", Separable, 4, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[2] is not SymbolExpression x || call.Arguments[3] is not SymbolExpression y || x.Name == y.Name)
            return SymbolicResult.Failed("The third and fourth arguments must be two distinct variable names (independent, then dependent).", Separable);
        var g = call.Arguments[0];
        var h = call.Arguments[1];
        if (Ex.FreeSymbols(g).Any(s => s != x.Name) || Ex.FreeSymbols(h).Any(s => s != y.Name))
            return SymbolicResult.Failed("g may depend only on the independent variable and h only on the dependent variable.", Separable);
        var left = SymbolicIntegrator.Integrate(Simplify(Ex.Div(Ex.Int(1), h)), y.Name);
        if (left.Status != CalculusStatus.Exact) return SymbolicResult.Failed("The integral of 1/h has no registered exact antiderivative. No solution is claimed.", Separable);
        var right = SymbolicIntegrator.Integrate(g, x.Name);
        if (right.Status != CalculusStatus.Exact) return SymbolicResult.Failed("The integral of g has no registered exact antiderivative. No solution is claimed.", Separable);
        var pair = Ex.Fn("vector", left.Antiderivative, right.Antiderivative);
        var nonzero = new BinaryExpression("!=", h, Ex.Int(0));
        return SymbolicResult.Conditional(pair, new Dictionary<string, string>(), Separable, [nonzero]) with
        {
            Rules = ["separation-of-variables", "constant-solutions-where-h-is-zero-are-not-covered-by-this-family"]
        };
    }

    // ---- constant coefficient second order ------------------------------------------------------------------------------------------

    internal static SymbolicResult EvaluateConstantCoefficient(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeconst", ConstantCoefficient, 4, 7, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length is 5 or 6) return SymbolicResult.Failed("Initial values need the point, the value and the slope: odeconst(a, b, c, x, x0, y0, v0).", ConstantCoefficient);
        if (args[3] is not SymbolExpression xs) return SymbolicResult.Failed("The fourth argument must be the independent variable name.", ConstantCoefficient);
        if (!Ex.TryRational(args[0], out var a) || !Ex.TryRational(args[1], out var b) || !Ex.TryRational(args[2], out var c))
            return SymbolicResult.Failed("The coefficients must be rational numbers.", ConstantCoefficient);
        if (a == Rational.Zero) return SymbolicResult.Failed("The leading coefficient is zero, so the equation is not second order.", ConstantCoefficient);
        var x = xs.Name;
        var xe = (ExpressionNode)xs;
        var disc = b * b - new Rational(4, 1) * a * c;
        ExpressionNode f1, f2;
        var twoA = new Rational(2, 1) * a;
        if (disc == Rational.Zero)
        {
            var r = -b / twoA;
            f1 = Ex.Fn("exp", Ex.Mul(Ex.Rat(r), xe));
            f2 = Ex.Mul(xe, f1);
        }
        else if (disc > Rational.Zero)
        {
            var (r1, r2) = (Root(-b, disc, twoA, +1), Root(-b, disc, twoA, -1));
            f1 = Ex.Fn("exp", Ex.Mul(r1, xe));
            f2 = Ex.Fn("exp", Ex.Mul(r2, xe));
        }
        else
        {
            var alpha = -b / twoA;
            var beta = SquareRootOver(-disc, a < Rational.Zero ? -twoA : twoA);
            var envelope = Ex.Fn("exp", Ex.Mul(Ex.Rat(alpha), xe));
            f1 = Ex.Mul(envelope, Ex.Fn("cos", Ex.Mul(beta, xe)));
            f2 = Ex.Mul(envelope, Ex.Fn("sin", Ex.Mul(beta, xe)));
        }
        ExpressionNode c1 = new SymbolExpression("C1"), c2 = new SymbolExpression("C2");
        var free = args.Length == 4;
        if (!free)
        {
            var fitted = FitConstants(f1, f2, x, args[4], args[5], args[6]);
            if (fitted is null) return SymbolicResult.Failed("The basis could not be differentiated exactly, or has a zero Wronskian at the starting point, so the initial values cannot be fitted.", ConstantCoefficient);
            (c1, c2) = fitted.Value;
        }
        var solution = Simplify(Ex.Add(Ex.Mul(c1, f1), Ex.Mul(c2, f2)));
        var verdict = Residual(solution, x, 2, y => Ex.Add(Ex.Add(Ex.Mul(Ex.Rat(a), y.d2), Ex.Mul(Ex.Rat(b), y.d1)), Ex.Mul(Ex.Rat(c), y.d0)), false, free ? ["C1", "C2"] : []);
        if (verdict == ResidualOutcome.Failed) return SymbolicResult.Failed("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", ConstantCoefficient);
        return SymbolicResult.Evaluated(solution, ConstantCoefficient) with
        {
            Rules = ["characteristic-polynomial", disc == Rational.Zero ? "repeated-root" : disc > Rational.Zero ? "distinct-real-roots" : "complex-conjugate-roots", "general-solution-from-the-roots", .. (free ? Array.Empty<string>() : ["constants-fitted-to-the-initial-values"]), verdict == ResidualOutcome.Verified ? "verified-by-substitution" : "substitution-check-had-no-defined-sample-points"]
        };
    }

    /// <summary>The constants of y = C1 f1 + C2 f2 for y(x0) = y0, y'(x0) = v0; null when the basis cannot be differentiated or its Wronskian vanishes at x0.</summary>
    internal static (ExpressionNode C1, ExpressionNode C2)? FitConstants(ExpressionNode f1, ExpressionNode f2, string x, ExpressionNode x0, ExpressionNode y0, ExpressionNode v0)
    {
        var d1 = Diff(f1, x);
        var d2 = Diff(f2, x);
        if (d1 is null || d2 is null) return null;
        ExpressionNode At(ExpressionNode n) => Simplify(Ex.Substitute(n, x, x0));
        var (f1a, f2a, d1a, d2a) = (At(f1), At(f2), At(d1), At(d2));
        var w = Simplify(Ex.Sub(Ex.Mul(f1a, d2a), Ex.Mul(f2a, d1a)));
        if (Ex.IsZero(w)) return null;
        return (Simplify(Ex.Div(Ex.Sub(Ex.Mul(y0, d2a), Ex.Mul(v0, f2a)), w)), Simplify(Ex.Div(Ex.Sub(Ex.Mul(v0, f1a), Ex.Mul(y0, d1a)), w)));
    }

    /// <summary>(-b +/- sqrt(disc)) / (2a) as an exact node, folding to a rational when the discriminant is a rational square.</summary>
    internal static ExpressionNode Root(Rational negB, Rational disc, Rational twoA, int sign)
    {
        if (TryRationalSqrt(disc, out var s)) return Ex.Rat((negB + new Rational(sign, 1) * s) / twoA);
        var radical = Ex.Fn("sqrt", Ex.Rat(disc));
        var numerator = sign > 0 ? Ex.Add(Ex.Rat(negB), radical) : Ex.Sub(Ex.Rat(negB), radical);
        return Ex.Div(numerator, Ex.Rat(twoA));
    }

    internal static ExpressionNode SquareRootOver(Rational value, Rational denominator)
        => TryRationalSqrt(value, out var s) ? Ex.Rat(s / denominator) : Ex.Div(Ex.Fn("sqrt", Ex.Rat(value)), Ex.Rat(denominator));

    internal static bool TryRationalSqrt(Rational value, out Rational root)
    {
        root = default;
        if (value < Rational.Zero) return false;
        var n = IntegerSqrt(value.Numerator);
        var d = IntegerSqrt(value.Denominator);
        if (n * n != value.Numerator || d * d != value.Denominator) return false;
        root = new Rational(n, d);
        return true;
    }

    private static System.Numerics.BigInteger IntegerSqrt(System.Numerics.BigInteger n)
    {
        if (n.IsZero) return n;
        var x = (System.Numerics.BigInteger)Math.Sqrt((double)n);
        while (x * x > n) x--;
        while ((x + 1) * (x + 1) <= n) x++;
        return x;
    }

    // ---- linear stability -----------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateLinearStability(ExpressionNode expression)
    {
        if (!TryCall(expression, "odelinstab", LinearStability, 4, 4, out var call, out var failure)) return failure!;
        var v = new Rational[4];
        for (var i = 0; i < 4; i++)
            if (!Ex.TryRational(call.Arguments[i], out v[i])) return SymbolicResult.Failed("The four entries a, b, c, d of the matrix [[a, b], [c, d]] must be rational numbers.", LinearStability);
        var trace = v[0] + v[3];
        var det = v[0] * v[3] - v[1] * v[2];
        var disc = trace * trace - new Rational(4, 1) * det;
        string kind;
        if (det < Rational.Zero) kind = "saddle";
        else if (det == Rational.Zero) kind = "nonisolated";
        else if (trace == Rational.Zero) kind = "center";
        else
        {
            var stable = trace < Rational.Zero;
            kind = disc < Rational.Zero ? (stable ? "stablespiral" : "unstablespiral") : (stable ? "stablenode" : "unstablenode");
        }
        var caveat = kind is "center" or "nonisolated"
            ? "nonhyperbolic: a linear centre is neutrally stable, but a nonlinear system with this linearization needs further evidence"
            : "hyperbolic: the linearization decides the local behaviour of a smooth nonlinear system";
        return SymbolicResult.Evaluated(new SymbolExpression(kind), LinearStability) with { Rules = ["trace-determinant-classification", caveat] };
    }

    // ---- Wronskian ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateWronskian(ExpressionNode expression)
    {
        if (!TryCall(expression, "wronskian", Wronskian, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } list || call.Arguments[1] is not SymbolExpression xs)
            return SymbolicResult.Failed("Use wronskian(vector(f1, ..., fn), x).", Wronskian);
        var n = list.Arguments.Length;
        if (n < 1 || n > 4) return SymbolicResult.Failed("The Wronskian is supported for one to four functions.", Wronskian);
        var rows = new ExpressionNode[n][];
        rows[0] = [.. list.Arguments];
        for (var r = 1; r < n; r++)
        {
            rows[r] = new ExpressionNode[n];
            for (var c = 0; c < n; c++)
            {
                var d = Diff(rows[r - 1][c], xs.Name);
                if (d is null) return SymbolicResult.Failed("A function could not be differentiated exactly.", Wronskian);
                rows[r][c] = d;
            }
        }
        var det = Simplify(Determinant(rows));
        if (det.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "exp" })) det = Simplify(ExponentialForm.Normalize(det));
        var zero = RationalFunctionIdentity.IsIdenticallyZero(det);
        if (zero == true) return SymbolicResult.Evaluated(Ex.Int(0), Wronskian) with { Rules = ["identically-zero-by-exact-rational-identity", "zero-wronskian-alone-does-not-prove-dependence-for-non-analytic-functions"] };
        return SymbolicResult.Evaluated(det, Wronskian) with { Rules = [zero == false ? "not-identically-zero" : "identically-zero-not-decided", "nonzero-at-a-point-proves-independence"] };
    }

    private static ExpressionNode Determinant(ExpressionNode[][] m)
    {
        var n = m.Length;
        if (n == 1) return m[0][0];
        ExpressionNode total = Ex.Int(0);
        for (var col = 0; col < n; col++)
        {
            var minor = new ExpressionNode[n - 1][];
            for (var r = 1; r < n; r++) minor[r - 1] = [.. m[r].Where((_, c) => c != col)];
            var term = Ex.Mul(m[0][col], Determinant(minor));
            total = col % 2 == 0 ? Ex.Add(total, term) : Ex.Sub(total, term);
        }
        return total;
    }
}
