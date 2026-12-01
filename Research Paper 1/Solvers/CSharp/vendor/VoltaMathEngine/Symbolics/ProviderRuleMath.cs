using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// The mathematics that goes under a recorded rule, so each step of a provider's working is shown as MathPrint and not as a caption alone.
/// Only what follows from the question and the provider's own answers is written: the characteristic polynomial from the coefficients, its
/// roots from the roots operation, the check from the solution put back into the equation. A rule with nothing to show here keeps its caption.
/// </summary>
public static class ProviderRuleMath
{
    public static ExpressionNode? For(string operation, string rule, ExpressionNode? call, ExpressionNode result)
    {
        if (call is not FunctionExpression function) return null;
        try
        {
            return operation switch
            {
                "ode-constant-coefficient" or "ode-undetermined-coefficients" => SecondOrder(operation, rule, function),
                "ode-nth-order-constant-coefficient" => NthOrder(rule, function),
                "ode-linear" => Linear(rule, function),
                "ode-separable" or "ode-separable-solve" => Separable(rule, function, result),
                "ode-bernoulli" => Bernoulli(rule, function),
                "ode-homogeneous" => Homogeneous(rule, function, result),
                "ode-exact" => Exact(rule, function),
                "ode-integrating-factor" => IntegratingFactor(rule, function),
                "ode-euler-cauchy" => EulerCauchy(rule, function),
                "ode-logistic" => Logistic(rule, function, result),
                "ode-characteristic-roots" => RootsOf(result),
                "ode-two-point-boundary" => Boundary(rule, function, result),
                "ode-matrix-exponential" when function.Arguments.Length == 2 && function.Arguments[1] is SymbolExpression time && rule.Contains("the-derivative-of-E-is-A-E", StringComparison.Ordinal)
                    => And(Eq(Derivative(S("E"), time, 1), Mul(S("A"), S("E"))), Eq(Fn("E", Int(0)), S("I"))),
                "ode-wronskian" => rule is "not-identically-zero" or "identically-zero-not-decided" or "identically-zero-by-exact-rational-identity" ? Eq(S("W"), result) : null,
                "ode-state-reduction" => Reduction(rule, function, result),
                "ode-equilibria" => rule == "roots-of-the-numerator-of-a-rational-right-hand-side" ? Eq(function.Arguments[0], Int(0)) : null,
                "contour-integral-circle" => Contour(rule, function),
                "laplace-transform" => Laplace(rule, function),
                "fourier-transform" or "inverse-fourier-transform" => Fourier(rule, function, operation == "fourier-transform"),
                "z-transform" => ZTransform(rule, function),
                _ => null
            };
        }
        catch (Exception ex) when (ex is ArgumentException or IndexOutOfRangeException or InvalidCastException) { return null; }
    }

    private static ExpressionNode S(string name) => new SymbolExpression(name);
    private static ExpressionNode Neg(ExpressionNode node) => new UnaryExpression("-", node);
    private static ExpressionNode Pow(ExpressionNode b, ExpressionNode e) => new BinaryExpression("^", b, e);
    private static ExpressionNode Div(ExpressionNode a, ExpressionNode b) => new BinaryExpression("/", a, b);
    private static ExpressionNode Sub(ExpressionNode a, ExpressionNode b) => new BinaryExpression("-", a, b);
    private static ExpressionNode And(ExpressionNode a, ExpressionNode b) => new BinaryExpression("and", a, b);
    private static ExpressionNode Fn(string name, params ExpressionNode[] args) => new FunctionExpression(name, args);
    private static ExpressionNode Partial(ExpressionNode f, ExpressionNode variable) => Fn("partial", f, variable);
    private static ExpressionNode Exp(ExpressionNode argument) => Fn("exp", argument);
    private static ExpressionNode Infinity => S("infinity");
    private static ExpressionNode Integral(ExpressionNode body, ExpressionNode variable, ExpressionNode? lower = null, ExpressionNode? upper = null)
        => new BoundExpression("integral", ((SymbolExpression)variable).Name, body, lower, upper);


    // The residue theorem writes the integral as 2 pi i times the residues at the poles inside the circle; each residue is then computed by the residue operation.
    private static ExpressionNode? Contour(string rule, FunctionExpression call)
    {
        if (rule is not ("residue-theorem" or "exponential-taylor-series") || call.Arguments.Length != 5) return null;
        var poles = VoltaMathEngine.Transforms.TransformOperations.ContourPolesInside(call);
        if (poles is null || poles.Count == 0) return null;
        var residues = poles.Select(pole => (ExpressionNode)Fn("residue", call.Arguments[0], call.Arguments[1], VoltaMathEngine.Calculus.Ex.Rat(pole))).ToList();
        if (rule == "residue-theorem")
        {
            var sum = residues.Aggregate((a, b) => new BinaryExpression("+", a, b));
            return Eq(call, Mul(Mul(Mul(Int(2), new NamedConstantExpression("pi", Math.PI.ToString("R", System.Globalization.CultureInfo.InvariantCulture))), S("i")), sum));
        }
        var values = new List<ExpressionNode>();
        foreach (var residue in residues)
        {
            if (ProviderCalls.TryEvaluate((FunctionExpression)residue, new SymbolicContext(AssumptionContext.Empty)) is not { IsSuccess: true, Expression: { } value }) return null;
            values.Add(Eq(residue, value));
        }
        return values.Aggregate((a, b) => And(a, b));
    }
    // ---- first order -------------------------------------------------------------------------------------------------------------

    // y' + P y = Q: the factor is exp of the integral of P, and the check puts the pieces of the question back.
    private static ExpressionNode? Linear(string rule, FunctionExpression call)
    {
        if (call.Arguments.Length < 3 || call.Arguments[2] is not SymbolExpression x) return null;
        var (p, q) = (call.Arguments[0], call.Arguments[1]);
        return rule switch
        {
            "integrating-factor" => IntegratingFactorValue(p, x) is { } value ? Eq(Eq(S("mu"), Exp(Integral(p, x))), value) : Eq(S("mu"), Exp(Integral(p, x))),
            "verified-by-substitution" => Eq(Combine((Int(1), Derivative(S("y"), x, 1)), (p, S("y"))), q),
            _ => null
        };
    }

    /// <summary>The integrating factor written out, so the step reads mu = e^(integral of P) = x^3 and not only the definition; null when the integral of P has no exact antiderivative.</summary>
    private static ExpressionNode? IntegratingFactorValue(ExpressionNode p, SymbolExpression x)
    {
        var integral = Calculus.SymbolicIntegrator.Integrate(p, x.Name);
        if (integral.Status != Calculus.CalculusStatus.Exact) return null;
        var mu = DifferentialEquations.IntegratingFactor.Exp(integral.Antiderivative, x.Name, out _);
        return Reciprocal(Calculus.Ex.SimplifyKeeping(mu, []));
    }

    /// <summary>A factor with a negative whole-number power reads as one over the positive power, so cos(x)^-1 is shown as 1 / cos(x).</summary>
    private static ExpressionNode Reciprocal(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "^" } p when Calculus.Ex.TryRational(p.Right, out var power) && power.Denominator.IsOne && power.Numerator.Sign < 0
            => Calculus.Ex.Div(Calculus.Ex.Int(1), Calculus.Ex.Pow(p.Left, Calculus.Ex.Rat(-power))),
        BinaryExpression { Operator: "*" } product => new BinaryExpression("*", Reciprocal(product.Left), Reciprocal(product.Right)),
        _ => node
    };

    // Separation moves 1/h with dy and g with dx, then each side is integrated.
    private static ExpressionNode? Separable(string rule, FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 4 || call.Arguments[2] is not SymbolExpression x || call.Arguments[3] is not SymbolExpression y) return null;
        var (g, h) = (call.Arguments[0], call.Arguments[1]);
        if (rule == "separation-of-variables") return Eq(Integral(Div(Int(1), h), y), Integral(g, x));
        if (rule.StartsWith("relation-solved-for-y", StringComparison.Ordinal)) return Eq(y, result);
        return rule switch
        {
            "implicit-relation-left-equals-right" => Relation(result),
            "verified-by-substitution" => Eq(Derivative(y, x, 1), Mul(g, h)),
            "constant-solutions-where-h-is-zero-are-not-covered-by-this-family" or "repeated-root-h" or "quadratic-h-with-distinct-rational-roots" => Eq(h, Int(0)),
            "constant-right-hand-side-in-y" or "linear-h-gives-exponential-family" => Eq(Derivative(y, x, 1), Mul(g, h)),
            "initial-value-is-an-equilibrium" when call.Arguments.Length == 6 => Eq(VoltaMathEngine.Calculus.Ex.Substitute(h, y.Name, call.Arguments[5]), Int(0)),
            _ => null
        };
    }

    /// <summary>A vector of two sides is how a solver hands back an implicit relation; as math it is the equation left = right.</summary>
    private static ExpressionNode? Relation(ExpressionNode result) => result is FunctionExpression { Name: "vector", Arguments.Length: 2 } sides ? Eq(sides.Arguments[0], sides.Arguments[1]) : null;

    // 1 - n written as a number when n is one.
    private static ExpressionNode OneMinus(ExpressionNode n)
        => n is LiteralExpression { LiteralKind: LiteralKind.Integer } literal && System.Numerics.BigInteger.TryParse(literal.Value, out var value)
            ? LiteralExpression.Integer(1 - value) : Sub(Int(1), n);

    private static ExpressionNode Scaled(ExpressionNode factor, ExpressionNode node)
        => IsNumber(factor, 1) ? node : Calculus.Ex.SimplifyKeeping(Mul(factor, node), []);

    private static ExpressionNode? Bernoulli(string rule, FunctionExpression call)
    {
        if (call.Arguments.Length < 4 || call.Arguments[3] is not SymbolExpression x) return null;
        var (p, q, n) = (call.Arguments[0], call.Arguments[1], call.Arguments[2]);
        var (y, v) = (S("y"), S("v"));
        var k = OneMinus(n);
        return rule switch
        {
            "bernoulli-substitution-v-equals-y-to-1-minus-n" => Eq(v, Pow(y, k)),
            "reduced-to-linear-equation" => Eq(Combine((Int(1), Derivative(v, x, 1)), (Scaled(k, p), v)), Scaled(k, q)),
            "verified-by-substitution" => Eq(Combine((Int(1), Derivative(y, x, 1)), (p, y)), Mul(q, Pow(y, n))),
            "y-equals-zero-is-also-a-solution-for-n-above-0" => Eq(y, Int(0)),
            _ => null
        };
    }

    private static ExpressionNode? Homogeneous(string rule, FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 3 || call.Arguments[1] is not SymbolExpression x || call.Arguments[2] is not SymbolExpression y) return null;
        var v = S("v");
        var f = call.Arguments[0];
        ExpressionNode G() => VoltaMathEngine.DifferentialEquations.OdeOperations.Simplify(VoltaMathEngine.Calculus.Ex.Substitute(VoltaMathEngine.Calculus.Ex.Substitute(f, x.Name, Int(1)), y.Name, v));
        ExpressionNode H() => VoltaMathEngine.DifferentialEquations.OdeOperations.Simplify(Sub(G(), v));
        if (rule.StartsWith("relation-solved-for-y", StringComparison.Ordinal) || rule.StartsWith("logarithms-combined", StringComparison.Ordinal) || rule == "every-ray-through-the-origin-is-a-solution") return Eq(y, result);
        return rule switch
        {
            "substitution-y-equals-x-v" => Eq(y, Mul(x, v)),
            "degree-zero-decided-by-exact-rational-identity" or "degree-zero-checked-by-sampling" => Eq(VoltaMathEngine.Calculus.Ex.Substitute(f, y.Name, Mul(x, v)), G()),
            "reduced-to-separable-equation-x-v-prime-equals-g-of-v-minus-v" => Eq(Mul(x, Derivative(v, x, 1)), H()),
            "separation-of-variables" => Eq(Integral(Div(Int(1), H()), v), Integral(Div(Int(1), x), x)),
            "implicit-relation-left-equals-right-with-v-replaced-by-y-over-x" => Relation(result),
            "verified-by-substitution" => Eq(Derivative(y, x, 1), f),
            "constant-solutions-where-h-is-zero-are-not-covered-by-this-family" => Eq(H(), Int(0)),
            "excluded-x-equals-0" => new BinaryExpression("!=", x, Int(0)),
            _ => null
        };
    }

    // The two end conditions as the problem states them, then the same conditions read off the finished solution.
    private static ExpressionNode? Boundary(string rule, FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 9 || call.Arguments[4] is not SymbolExpression x) return null;
        var (x0, v0, x1, v1) = (call.Arguments[5], call.Arguments[6], call.Arguments[7], call.Arguments[8]);
        if (rule.StartsWith("general-solution-then", StringComparison.Ordinal)) return And(Eq(Fn("y", x0), v0), Eq(Fn("y", x1), v1));
        if (rule != "boundary-values-checked-by-substitution") return null;
        ExpressionNode At(ExpressionNode point) => VoltaMathEngine.DifferentialEquations.OdeTermCollector.Collect(VoltaMathEngine.DifferentialEquations.OdeOperations.Simplify(VoltaMathEngine.Calculus.Ex.Substitute(result, x.Name, point)));
        return And(Eq(Fn("y", x0), At(x0)), Eq(Fn("y", x1), At(x1)));
    }

    // Each state's derivative: the next state, and for the last one the solved highest derivative.
    private static ExpressionNode? Reduction(string rule, FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 3 || call.Arguments[1] is not SymbolExpression x || call.Arguments[2] is not FunctionExpression { Name: "vector" } states || result is not FunctionExpression { Name: "vector" } field) return null;
        if (rule != "each-state-derivative-is-the-next-state-except-the-last-which-is-the-solved-highest-derivative" || states.Arguments.Length < field.Arguments.Length) return null;
        return Enumerable.Range(0, field.Arguments.Length).Select(i => (ExpressionNode)Eq(Derivative(states.Arguments[i], x, 1), field.Arguments[i])).Aggregate((a, b) => And(a, b));
    }

    private static ExpressionNode? Exact(string rule, FunctionExpression call)
    {
        if (call.Arguments.Length < 4 || call.Arguments[2] is not SymbolExpression x || call.Arguments[3] is not SymbolExpression y) return null;
        var (m, n) = (call.Arguments[0], call.Arguments[1]);
        var potential = Fn("F", x, y);
        return rule switch
        {
            "exact-equation-potential" or "verified-by-differentiating-the-potential" => And(Eq(Partial(potential, x), m), Eq(Partial(potential, y), n)),
            "exactness-checked-by-sampling-not-by-exact-identity" or "exactness-decided-by-exact-rational-identity" => Eq(Partial(m, y), Partial(n, x)),
            "implicit-relation-potential-equals-constant" => Eq(potential, S("C")),
            _ => null
        };
    }

    /// <summary>The test ratio worked out, then the factor e^(integral of the ratio) with the integral evaluated.</summary>
    private static ExpressionNode FactorSteps(ExpressionNode m, ExpressionNode n, SymbolExpression x, SymbolExpression y, bool onX)
    {
        var (variable, other) = onX ? (x, y) : (y, x);
        var my = VoltaMathEngine.DifferentialEquations.OdeOperations.Diff(m, y.Name);
        var nx = VoltaMathEngine.DifferentialEquations.OdeOperations.Diff(n, x.Name);
        var shown = onX ? Div(Sub(Partial(m, y), Partial(n, x)), n) : Div(Sub(Partial(n, x), Partial(m, y)), m);
        if (my is null || nx is null) return Eq(S("mu"), Exp(Integral(shown, variable)));
        var ratio = VoltaMathEngine.DifferentialEquations.OdeTermCollector.Collect(VoltaMathEngine.DifferentialEquations.OdeOperations.Simplify(onX ? Div(Sub(my, nx), n) : Div(Sub(nx, my), m)));
        var definition = Eq(S("mu"), Exp(Integral(ratio, variable)));
        return IntegratingFactorValue(ratio, variable) is { } value ? And(Eq(shown, ratio), Eq(definition, value)) : definition;
    }

    private static ExpressionNode? IntegratingFactor(string rule, FunctionExpression call)
    {
        if (call.Arguments.Length < 4 || call.Arguments[2] is not SymbolExpression x || call.Arguments[3] is not SymbolExpression y) return null;
        var (m, n) = (call.Arguments[0], call.Arguments[1]);
        return rule switch
        {
            "integrating-factor-depending-on-x-only" => FactorSteps(m, n, x, y, true),
            "integrating-factor-depending-on-y-only" => FactorSteps(m, n, x, y, false),
            "already-exact-the-factor-is-one" => Eq(Partial(m, y), Partial(n, x)),
            _ => null
        };
    }

    // ---- second order ------------------------------------------------------------------------------------------------------------

    // a r(r - 1) + b r + c = 0 collected as a r^2 + (b - a) r + c = 0.
    private static ExpressionNode? EulerCauchy(string rule, FunctionExpression call)
    {
        if (call.Arguments.Length < 4) return null;
        var (a, b, c) = (call.Arguments[0], call.Arguments[1], call.Arguments[2]);
        var middle = VoltaMathEngine.Calculus.Ex.TryRational(a, out var av) && VoltaMathEngine.Calculus.Ex.TryRational(b, out var bv)
            ? VoltaMathEngine.Calculus.Ex.Rat(bv - av) : Sub(b, a);
        var r = S("r");
        if (rule == "verified-by-substitution" && call.Arguments[3] is SymbolExpression xv)
        {
            var shown = S("y");
            return Eq(Combine((a, Mul(Pow(xv, Int(2)), Derivative(shown, xv, 2))), (b, Mul(xv, Derivative(shown, xv, 1))), (c, shown)), Int(0));
        }
        if (rule.StartsWith("indicial-equation", StringComparison.Ordinal)) return Eq(Combine((a, Pow(r, Int(2))), (middle, r), (c, null)), Int(0));
        if (rule is not ("repeated-indicial-root" or "distinct-real-indicial-roots" or "complex-conjugate-indicial-roots")) return null;
        return ProviderCalls.TryEvaluate(new FunctionExpression("odecharroots", [a, middle, c]), new SymbolicContext(AssumptionContext.Empty)) is { IsSuccess: true, Expression: { } roots } ? RootsOf(roots) : null;
    }

    // P' = r P (1 - P / K): the closed form, the two equilibria, and the check.
    private static ExpressionNode? Logistic(string rule, FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 3 || call.Arguments[2] is not SymbolExpression t) return null;
        var (r, k, p) = (call.Arguments[0], call.Arguments[1], S("P"));
        return rule switch
        {
            "logistic-closed-form" => Eq(p, result),
            "equilibria-0-and-k" or "equilibria-0-and-K" => And(Eq(p, Int(0)), Eq(p, k)),
            "verified-by-substitution" => Eq(Derivative(p, t, 1), Mul(Mul(r, p), Sub(Int(1), Div(p, k)))),
            _ => null
        };
    }

    private static ExpressionNode? RootsOf(ExpressionNode roots)
    {
        if (roots is not FunctionExpression { Name: "vector" } vector) return null;
        var distinct = vector.Arguments.Distinct().ToArray();
        return distinct.Length == 0 ? null : distinct.Select(root => (ExpressionNode)Eq(S("r"), root)).Aggregate(And);
    }

    // ---- transforms --------------------------------------------------------------------------------------------------------------

    // L(f)(s) is the integral of f times exp(-s t) over t from 0 to infinity.
    private static ExpressionNode? Laplace(string rule, FunctionExpression call)
    {
        if (rule != "laplace-table-one-sided" || call.Arguments.Length < 3 || call.Arguments[1] is not SymbolExpression t || call.Arguments[2] is not SymbolExpression s) return null;
        return Eq(Fn("L", call.Arguments[0]), Integral(Mul(call.Arguments[0], Exp(Neg(Mul(s, t)))), t, Int(0), Infinity));
    }

    // The forward kernel is exp(-i w t) and the inverse kernel exp(i w t) with the factor 1/(2 pi).
    private static ExpressionNode? Fourier(string rule, FunctionExpression call, bool forward)
    {
        if (call.Arguments.Length < 3 || call.Arguments[1] is not SymbolExpression from || call.Arguments[2] is not SymbolExpression to) return null;
        if (rule is not ("fourier-transform-table" or "inverse-fourier-transform-table")) return null;
        var kernelArgument = Mul(Mul(S("i"), forward ? to : from), forward ? from : to);
        var kernel = Exp(forward ? Neg(kernelArgument) : kernelArgument);
        var integral = Integral(Mul(call.Arguments[0], kernel), from, Neg(Infinity), Infinity);
        return forward ? Eq(Fn("F", call.Arguments[0]), integral) : Eq(Fn("f", call.Arguments[0]), Mul(Div(Int(1), Mul(Int(2), S("pi"))), integral));
    }

    private static ExpressionNode? ZTransform(string rule, FunctionExpression call)
    {
        if (rule != "z-transform-geometric-stirling" || call.Arguments.Length < 3 || call.Arguments[1] is not SymbolExpression n || call.Arguments[2] is not SymbolExpression z) return null;
        return Eq(Fn("Z", call.Arguments[0]), new BoundExpression("summation", n.Name, Mul(call.Arguments[0], Pow(z, Neg(n))), Int(0), Infinity));
    }

    private static ExpressionNode? SecondOrder(string operation, string rule, FunctionExpression function)
    {
        if (function.Arguments.Length < 4) return null;
        var undetermined = operation == "ode-undetermined-coefficients";
        if (function.Arguments[undetermined ? 4 : 3] is not SymbolExpression x) return null;
        var (a, b, c) = (function.Arguments[0], function.Arguments[1], function.Arguments[2]);
        var r = new SymbolExpression("r");
        switch (rule)
        {
            case "characteristic-polynomial":
                return Eq(Combine((a, new BinaryExpression("^", r, Int(2))), (b, r), (c, null)), Int(0));
            case "distinct-real-roots" or "repeated-root" or "complex-conjugate-roots":
                if (ProviderCalls.TryEvaluate(new FunctionExpression("odecharroots", [a, b, c]), new SymbolicContext(AssumptionContext.Empty)) is not { IsSuccess: true, Expression: FunctionExpression { Name: "vector" } roots }) return null;
                var distinct = roots.Arguments.Distinct().ToArray();
                return distinct.Select(root => (ExpressionNode)Eq(r, root)).Aggregate((left, right) => new BinaryExpression("and", left, right));
            case "general-solution-from-the-roots":
                if (ProviderCalls.TryEvaluate(new FunctionExpression("odeconst", [a, b, c, x]), new SymbolicContext(AssumptionContext.Empty)) is not { IsSuccess: true, Expression: { } general }) return null;
                return Eq(new SymbolExpression("y"), general);
            case "constants-fitted-to-the-initial-values":
                if (function.Arguments.Length < 7 || ProviderCalls.TryEvaluate(new FunctionExpression("odeconst", [a, b, c, x]), new SymbolicContext(AssumptionContext.Empty)) is not { IsSuccess: true, Expression: { } sum}) return null;
                // The basis is read by setting one constant to 1 and the other to 0, so it does not depend on how the general solution is factored.
                ExpressionNode Basis(int first, int second) => SymbolicEngine.Substitute(sum, new Dictionary<string, ExpressionNode> { ["C1"] = Int(first), ["C2"] = Int(second) });
                if (VoltaMathEngine.DifferentialEquations.OdeOperations.FitConstants(Basis(1, 0), Basis(0, 1), x.Name, function.Arguments[4], function.Arguments[5], function.Arguments[6]) is not { } fit) return null;
                return new BinaryExpression("and", Eq(new SymbolExpression("C1"), fit.C1), Eq(new SymbolExpression("C2"), fit.C2));
            case "verified-by-substitution":
                var shown = new SymbolExpression("y");
                return Eq(Combine((a, Derivative(shown, x, 2)), (b, Derivative(shown, x, 1)), (c, shown)), undetermined ? function.Arguments[3] : Int(0));
            case { } when rule.StartsWith("resonance", StringComparison.Ordinal):
                var driven = new SymbolExpression("y");
                return Eq(Combine((a, Derivative(driven, x, 2)), (b, Derivative(driven, x, 1)), (c, driven)), function.Arguments[3]);
            case { } when rule.StartsWith("undetermined-coefficients", StringComparison.Ordinal):
                var unknown = new SymbolExpression("y");
                return Eq(Combine((a, Derivative(unknown, x, 2)), (b, Derivative(unknown, x, 1)), (c, unknown)), Int(0));
            default:
                return null;
        }
    }

    private static ExpressionNode? NthOrder(string rule, FunctionExpression function)
    {
        if (function.Arguments.Length < 3 || function.Arguments[0] is not FunctionExpression { Name: "vector" } list || function.Arguments[2] is not SymbolExpression x) return null;
        var n = list.Arguments.Length - 1;
        var r = new SymbolExpression("r");
        var y = new SymbolExpression("y");
        switch (rule)
        {
            case "characteristic-polynomial":
                return Eq(Combine([.. list.Arguments.Select((coefficient, i) => (coefficient, n - i == 0 ? null : n - i == 1 ? (ExpressionNode)r : new BinaryExpression("^", r, Int(n - i))))]), Int(0));
            case "roots-of-the-characteristic-polynomial-with-multiplicity":
            {
                var coefficients = new List<Numerics.Rational>();
                foreach (var argument in list.Arguments)
                {
                    if (!Calculus.Ex.TryRational(argument, out var value)) return null;
                    coefficients.Add(value);
                }
                var roots = DifferentialEquations.HigherOrderSolvers.NthOrderRoots(coefficients);
                return roots is null || roots.Count == 0 ? null : roots.Select(root => (ExpressionNode)Eq(r, root)).Aggregate((left, right) => new BinaryExpression("and", left, right));
            }
            case "verified-by-substitution":
                return Eq(Combine([.. list.Arguments.Select((coefficient, i) => (coefficient, n - i == 0 ? (ExpressionNode)y : Derivative(y, x, n - i)))]), function.Arguments[1]);
            case { } when rule.StartsWith("resonance", StringComparison.Ordinal):
                return Eq(Combine([.. list.Arguments.Select((coefficient, i) => (coefficient, n - i == 0 ? (ExpressionNode)y : Derivative(y, x, n - i)))]), function.Arguments[1]);
            default:
                return null;
        }
    }

    private static bool IsNumber(ExpressionNode node, int value) => VoltaMathEngine.Calculus.Ex.TryRational(node, out var exact) ? exact == new VoltaMathEngine.Numerics.Rational(value, 1) : node is LiteralExpression { LiteralKind: LiteralKind.Integer } literal && literal.Value == value.ToString(System.Globalization.CultureInfo.InvariantCulture);

    private static (bool Negative, ExpressionNode Magnitude) Split(ExpressionNode coefficient) => coefficient switch
    {
        _ when VoltaMathEngine.Calculus.Ex.TryRational(coefficient, out var exact) && exact < VoltaMathEngine.Numerics.Rational.Zero => (true, VoltaMathEngine.Calculus.Ex.Rat(-exact)),
        LiteralExpression { LiteralKind: LiteralKind.Integer } literal when literal.Value.StartsWith('-') => (true, LiteralExpression.Integer(System.Numerics.BigInteger.Abs(System.Numerics.BigInteger.Parse(literal.Value)))),
        UnaryExpression { Operator: "-" } negated => (true, negated.Operand),
        _ => (false, coefficient)
    };

    /// <summary>Coefficient times factor for each pair, written the way a person would: no zero terms, no coefficient of 1, subtraction for a negative coefficient. A factor of null is the bare coefficient.</summary>
    private static ExpressionNode Combine(params (ExpressionNode Coefficient, ExpressionNode? Factor)[] terms)
    {
        ExpressionNode? sum = null;
        foreach (var (coefficient, factor) in terms)
        {
            if (IsNumber(coefficient, 0)) continue;
            var (negative, magnitude) = Split(coefficient);
            ExpressionNode term = factor is null ? magnitude : IsNumber(magnitude, 1) ? factor : Mul(magnitude, factor);
            sum = sum is null ? (negative ? new UnaryExpression("-", term) : term) : new BinaryExpression(negative ? "-" : "+", sum, term);
        }
        return sum ?? Int(0);
    }

    private static ExpressionNode Derivative(ExpressionNode y, SymbolExpression x, int order)
        => order == 1 ? new FunctionExpression("diff", [y, x]) : new FunctionExpression("diff", [y, x, Int(order)]);
    private static ExpressionNode Int(int value) => LiteralExpression.Integer(value);
    private static ExpressionNode Eq(ExpressionNode left, ExpressionNode right) => new BinaryExpression("=", left, right);
    private static ExpressionNode Mul(ExpressionNode left, ExpressionNode right) => new BinaryExpression("*", left, right);
}
