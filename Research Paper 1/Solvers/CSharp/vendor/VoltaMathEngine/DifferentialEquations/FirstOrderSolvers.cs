using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.DifferentialEquations.OdeOperations;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Closed-form first-order solvers: separable with an initial value, logistic, exact, integrating factors, Bernoulli, homogeneous of degree zero,
/// and the equilibrium and stability analysis of an autonomous equation. A returned closed form has been substituted back into its equation.
/// </summary>
internal static class FirstOrderSolvers
{
    internal const string SeparableSolve = "ode-separable-solve";
    internal const string Equilibria = "ode-equilibria";
    internal const string Stability = "ode-stability-1d";
    internal const string PhaseLine = "ode-phase-line";
    internal const string Logistic = "ode-logistic";
    internal const string Exact = "ode-exact";
    internal const string IntegratingFactorOperation = "ode-integrating-factor";
    internal const string Bernoulli = "ode-bernoulli";
    internal const string Homogeneous = "ode-homogeneous";

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (SeparableSolve, "Solution of y' = g(x) h(y) with an optional initial value: explicit when h is a polynomial of degree two or less with rational roots, else the implicit relation", (e, _) => EvaluateSeparableSolve(e)),
        (Equilibria, "Real equilibria of y' = f(y): the roots of a rational right-hand side, named exactly", (e, _) => EvaluateEquilibria(e)),
        (Stability, "Stability of an equilibrium of y' = f(y) from the first nonzero derivative of f: stable, unstable or semistable", (e, _) => EvaluateStability(e)),
        (PhaseLine, "Equilibria of y' = f(y) with the stability of each, as a list of (equilibrium, label) pairs", (e, _) => EvaluatePhaseLine(e)),
        (Logistic, "Logistic growth y' = r y (1 - y / K), closed form with equilibria 0 and K and an optional initial value", (e, _) => EvaluateLogistic(e)),
        (Exact, "Exact equation M dx + N dy = 0: the potential F with F = C, checked exact by M_y = N_x, with an optional initial point", (e, _) => EvaluateExact(e)),
        (IntegratingFactorOperation, "Integrating factor of M dx + N dy = 0 that depends only on x or only on y", (e, _) => EvaluateIntegratingFactor(e)),
        (Bernoulli, "Bernoulli equation y' + P(x) y = Q(x) y^n by the substitution v = y^(1 - n), with an optional initial value", (e, _) => EvaluateBernoulli(e)),
        (Homogeneous, "Homogeneous (degree zero) equation y' = F(x, y) by the substitution y = x v, with an optional initial value", (e, _) => EvaluateHomogeneous(e))
    ];

    private static SymbolicResult Fail(string message, string operation) => SymbolicResult.Failed(message, operation);

    private static bool TwoNames(ExpressionNode a, ExpressionNode b, out string x, out string y)
    {
        x = y = "";
        if (a is not SymbolExpression xs || b is not SymbolExpression ys || xs.Name == ys.Name) return false;
        (x, y) = (xs.Name, ys.Name);
        return true;
    }

    // ---- separable ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateSeparableSolve(ExpressionNode expression)
    {
        if (!TryCall(expression, "odesepsolve", SeparableSolve, 4, 6, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 5) return Fail("An initial value needs both the point and the value: odesepsolve(g, h, x, y, x0, y0).", SeparableSolve);
        if (!TwoNames(args[2], args[3], out var x, out var y)) return Fail("The third and fourth arguments must be two distinct variable names (independent, then dependent).", SeparableSolve);
        var (g, h) = (args[0], args[1]);
        if (Ex.FreeSymbols(g).Any(s => s != x) || Ex.FreeSymbols(h).Any(s => s != y))
            return Fail("g may depend only on the independent variable and h only on the dependent variable.", SeparableSolve);
        var hasValue = args.Length == 6;
        ExpressionNode x0 = hasValue ? args[4] : Ex.Int(0), y0 = hasValue ? args[5] : Ex.Int(0);
        if (hasValue && (Ex.FreeSymbols(x0).Count > 0 || Ex.FreeSymbols(y0).Count > 0)) return Fail("The initial point and value must be constants.", SeparableSolve);
        var integralG = SymbolicIntegrator.Integrate(g, x);
        if (integralG.Status != CalculusStatus.Exact) return Fail("The integral of g has no registered exact antiderivative. No solution is claimed.", SeparableSolve);
        var bigG = integralG.Antiderivative;
        var atX0 = hasValue ? Simplify(Ex.Substitute(bigG, x, x0)) : Ex.Int(0);
        ExpressionNode shifted = hasValue ? Simplify(Ex.Sub(bigG, atX0)) : bigG;
        var xe = Ex.Sym(x);
        var rules = new List<string> { "separation-of-variables" };
        ExpressionNode? solution = null;
        ExpressionNode constant = Ex.Sym("C");

        if (RPoly.TryParse(h, y, out var p) && !p.IsZero && p.Degree <= 2)
        {
            switch (p.Degree)
            {
                case 0:
                    solution = Simplify(Ex.Add(Ex.Mul(Ex.Rat(p[0]), shifted), hasValue ? y0 : constant));
                    rules.Add("constant-right-hand-side-in-y");
                    break;
                case 1:
                {
                    var (a, b) = (p[1], p[0]);
                    var amplitude = hasValue ? Ex.Add(Ex.Mul(Ex.Rat(a), y0), Ex.Rat(b)) : constant;
                    solution = Simplify(Ex.Div(Ex.Sub(Ex.Mul(amplitude, Ex.Fn("exp", Ex.Mul(Ex.Rat(a), shifted))), Ex.Rat(b)), Ex.Rat(a)));
                    rules.Add("linear-h-gives-exponential-family");
                    break;
                }
                case 2:
                {
                    var (a, b, c) = (p[2], p[1], p[0]);
                    var disc = b * b - new Rational(4, 1) * a * c;
                    if (disc < Rational.Zero || !TryRationalSqrt(disc, out var root)) break;
                    var twoA = new Rational(2, 1) * a;
                    var (y1, y2) = ((-b + root) / twoA, (-b - root) / twoA);
                    if (disc == Rational.Zero)
                    {
                        if (hasValue && Ex.TryRational(y0, out var yy) && yy == y1) { solution = Ex.Rat(y1); rules.Add("initial-value-is-an-equilibrium"); break; }
                        var denominator = hasValue ? Ex.Add(shifted, Ex.Div(Ex.Int(-1), Ex.Mul(Ex.Rat(a), Ex.Sub(y0, Ex.Rat(y1))))) : Ex.Add(bigG, constant);
                        solution = Simplify(Ex.Sub(Ex.Rat(y1), Ex.Div(Ex.Int(1), Ex.Mul(Ex.Rat(a), denominator))));
                        rules.Add("repeated-root-h");
                        break;
                    }
                    if (hasValue && Ex.TryRational(y0, out var yz) && yz == y2) { solution = Ex.Rat(y2); rules.Add("initial-value-is-an-equilibrium"); break; }
                    if (hasValue && !Ex.TryRational(y0, out _)) return Fail("With a quadratic h the initial value must be rational so it can be compared with the equilibria.", SeparableSolve);
                    var rate = Ex.Rat(a * (y1 - y2));
                    var k = hasValue ? Ex.Div(Ex.Sub(y0, Ex.Rat(y1)), Ex.Sub(y0, Ex.Rat(y2))) : constant;
                    var w = Ex.Mul(k, Ex.Fn("exp", Ex.Mul(rate, shifted)));
                    solution = Simplify(Ex.Div(Ex.Sub(Ex.Rat(y1), Ex.Mul(Ex.Rat(y2), w)), Ex.Sub(Ex.Int(1), w)));
                    rules.Add("quadratic-h-with-distinct-rational-roots");
                    break;
                }
            }
        }
        else if (RPoly.TryParse(h, y, out var zero) && zero.IsZero)
        {
            return Fail("h is identically zero, so y' = 0 and the solution is the constant initial value; there is nothing to separate.", SeparableSolve);
        }

        if (solution is not null)
        {
            var d = Diff(solution, x);
            if (d is null) return Fail("The candidate solution could not be differentiated exactly, so it was not returned.", SeparableSolve);
            var residual = Ex.Sub(d, Ex.Mul(g, Simplify(Ex.Substitute(h, y, solution))));
            var consts = hasValue ? new Dictionary<string, double>() : new Dictionary<string, double> { ["C"] = 1.37 };
            var outcome = OdeSupport.VerifyResidual(residual, solution, x, consts);
            if (outcome == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", SeparableSolve);
            rules.Add(OdeSupport.VerificationRule(outcome));
            rules.Add("valid-on-the-interval-around-the-initial-point-where-the-expression-is-defined");
            return SymbolicResult.Evaluated(solution, SeparableSolve) with { Rules = [.. rules] };
        }

        // implicit relation: integral of 1/h in y = integral of g in x (+ constant)
        var left = SymbolicIntegrator.Integrate(Simplify(Ex.Div(Ex.Int(1), h)), y);
        if (left.Status != CalculusStatus.Exact) return Fail("The integral of 1/h has no registered exact antiderivative. No solution is claimed.", SeparableSolve);
        ExpressionNode rhs = hasValue ? Ex.Add(shifted, Simplify(Ex.Substitute(left.Antiderivative, y, y0))) : Ex.Add(bigG, constant);
        var simplifiedRhs = Simplify(rhs);
        if (OdeSupport.ExplicitFromLogRelation(left.Antiderivative, simplifiedRhs, x, y, hasValue ? x0 : null, hasValue ? y0 : null, out var rangeConditions) is { } explicitSolution)
        {
            var dExplicit = Diff(explicitSolution, x);
            var check = dExplicit is null ? ResidualOutcome.Failed : OdeSupport.VerifyResidual(Ex.Sub(dExplicit, Ex.Mul(g, Simplify(Ex.Substitute(h, y, explicitSolution)))), explicitSolution, x,
                hasValue ? new Dictionary<string, double>() : new Dictionary<string, double> { ["C"] = 1.37 });
            if (check != ResidualOutcome.Failed)
            {
                rules.Add("relation-solved-for-y" + (hasValue ? "-on-the-branch-through-the-initial-point" : ""));
                rules.Add(OdeSupport.VerificationRule(check));
                return SymbolicResult.Conditional(explicitSolution, new Dictionary<string, string>(), SeparableSolve, [new BinaryExpression("!=", h, Ex.Int(0)), .. rangeConditions, .. OdeSupport.DomainConditions(explicitSolution)]) with { Rules = [.. rules, "constant-solutions-where-h-is-zero-are-not-covered-by-this-family"] };
            }
        }
        rules.Add("implicit-relation-left-equals-right");
        return SymbolicResult.Conditional(Ex.Fn("vector", left.Antiderivative, Simplify(rhs)), new Dictionary<string, string>(), SeparableSolve, [new BinaryExpression("!=", h, Ex.Int(0))]) with { Rules = [.. rules, "constant-solutions-where-h-is-zero-are-not-covered-by-this-family"] };
    }

    // ---- equilibria and stability ---------------------------------------------------------------------------------------------------

    private static bool OneVariable(ExpressionNode f, string y, string operation, out SymbolicResult? failure)
    {
        failure = Ex.FreeSymbols(f).Any(s => s != y) ? Fail("The right-hand side may depend only on the state variable (an autonomous equation).", operation) : null;
        return failure is null;
    }

    private static SymbolicResult EvaluateEquilibria(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeequilibria", Equilibria, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression ys) return Fail("The second argument must be the state variable name.", Equilibria);
        if (!OneVariable(call.Arguments[0], ys.Name, Equilibria, out failure)) return failure!;
        if (!OdeSupport.TryRealRoots(call.Arguments[0], ys.Name, out var roots, out var reason)) return Fail(reason, Equilibria);
        var value = roots.Count == 0 ? new SymbolExpression("none") : Ex.Fn("vector", [.. roots]);
        return SymbolicResult.Evaluated(value, Equilibria) with { Rules = ["roots-of-the-numerator-of-a-rational-right-hand-side", "real-roots-only"] };
    }

    internal static (string? Label, string Detail) ClassifyEquilibrium(ExpressionNode f, string y, ExpressionNode point)
    {
        var atPoint = OdeOperations.Simplify(Ex.Substitute(f, y, point));
        if (OdeSupport.Sign(atPoint) is not 0) return (null, "The point is not an equilibrium: f(y*) is not zero.");
        for (var k = 1; k <= 8; k++)
        {
            var derivative = OdeSupport.Derivative(f, y, k);
            if (derivative is null) return (null, "The right-hand side could not be differentiated exactly.");
            var value = OdeSupport.Sign(Ex.Substitute(derivative, y, point));
            if (value is null) return (null, "The sign of a derivative at the equilibrium could not be decided.");
            if (value == 0) continue;
            if (k % 2 == 0) return ("semistable", $"first nonzero derivative f^({k}) has even order");
            return (value < 0 ? "stable" : "unstable", k == 1 ? "f'(y*) decides (hyperbolic)" : $"f' through f^({k - 1}) vanish; f^({k}) {(value < 0 ? "<" : ">")} 0 decides");
        }
        return (null, "all derivatives through order eight vanish at the point; the test is inconclusive");
    }

    private static SymbolicResult EvaluateStability(ExpressionNode expression)
    {
        if (!TryCall(expression, "odestability", Stability, 3, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression ys) return Fail("The second argument must be the state variable name.", Stability);
        if (!OneVariable(call.Arguments[0], ys.Name, Stability, out failure)) return failure!;
        if (Ex.FreeSymbols(call.Arguments[2]).Count > 0) return Fail("The equilibrium must be a constant.", Stability);
        var (label, detail) = ClassifyEquilibrium(call.Arguments[0], ys.Name, call.Arguments[2]);
        if (label is null) return Fail(detail, Stability);
        return SymbolicResult.Evaluated(new SymbolExpression(label), Stability) with { Rules = ["first-nonzero-derivative-test", detail] };
    }

    private static SymbolicResult EvaluatePhaseLine(ExpressionNode expression)
    {
        if (!TryCall(expression, "odephaseline", PhaseLine, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression ys) return Fail("The second argument must be the state variable name.", PhaseLine);
        if (!OneVariable(call.Arguments[0], ys.Name, PhaseLine, out failure)) return failure!;
        if (!OdeSupport.TryRealRoots(call.Arguments[0], ys.Name, out var roots, out var reason)) return Fail(reason, PhaseLine);
        if (roots.Count == 0) return SymbolicResult.Evaluated(new SymbolExpression("none"), PhaseLine) with { Rules = ["no-real-equilibria"] };
        var pairs = new List<ExpressionNode>();
        foreach (var root in roots)
        {
            var (label, detail) = ClassifyEquilibrium(call.Arguments[0], ys.Name, root);
            if (label is null) return Fail(detail, PhaseLine);
            pairs.Add(Ex.Fn("vector", root, new SymbolExpression(label)));
        }
        return SymbolicResult.Evaluated(Ex.Fn("vector", [.. pairs]), PhaseLine) with { Rules = ["first-nonzero-derivative-test", "equilibria-ascending"] };
    }

    // ---- logistic -------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateLogistic(ExpressionNode expression)
    {
        if (!TryCall(expression, "odelogistic", Logistic, 3, 5, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 4) return Fail("An initial value needs both the point and the value: odelogistic(r, K, x, x0, P0).", Logistic);
        if (args[2] is not SymbolExpression xs) return Fail("The third argument must be the independent variable name.", Logistic);
        if (!TryNumber(args[0], out var rv) || !TryNumber(args[1], out var kv) || rv == 0 || kv == 0)
            return Fail("The growth rate r and the carrying capacity K must be nonzero constants.", Logistic);
        var (r, k, x) = (args[0], args[1], xs.Name);
        var xe = Ex.Sym(x);
        var rules = new List<string> { "logistic-closed-form", "equilibria-0-and-K" };
        ExpressionNode solution;
        if (args.Length == 5)
        {
            var (x0, p0) = (args[3], args[4]);
            if (Ex.FreeSymbols(x0).Count > 0 || Ex.FreeSymbols(p0).Count > 0 || !TryNumber(p0, out var p0v)) return Fail("The initial point and value must be constants.", Logistic);
            if (p0v == 0) { solution = Ex.Int(0); rules.Add("initial-value-is-the-zero-equilibrium"); }
            else
            {
                var c = Simplify(Ex.Div(Ex.Sub(k, p0), p0));
                solution = Simplify(Ex.Div(k, Ex.Add(Ex.Int(1), Ex.Mul(c, Ex.Fn("exp", Ex.Neg(Ex.Mul(r, Ex.Sub(xe, x0))))))));
                if (p0v < 0 == kv > 0 || p0v > kv == kv > 0 && Math.Abs(p0v) > Math.Abs(kv)) rules.Add("initial-value-outside-0-to-K-the-solution-may-blow-up-in-finite-time");
            }
        }
        else solution = Simplify(Ex.Div(k, Ex.Add(Ex.Int(1), Ex.Mul(Ex.Sym("C"), Ex.Fn("exp", Ex.Neg(Ex.Mul(r, xe)))))));
        var d = Diff(solution, x);
        if (d is null) return Fail("The candidate solution could not be differentiated exactly, so it was not returned.", Logistic);
        var residual = Ex.Sub(d, Ex.Mul(Ex.Mul(r, solution), Ex.Sub(Ex.Int(1), Ex.Div(solution, k))));
        var outcome = OdeSupport.VerifyResidual(residual, solution, x, args.Length == 5 ? new Dictionary<string, double>() : new() { ["C"] = 1.37 });
        if (outcome == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", Logistic);
        rules.Add(OdeSupport.VerificationRule(outcome));
        return SymbolicResult.Evaluated(solution, Logistic) with { Rules = [.. rules] };
    }

    // ---- exact and integrating factor -----------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateExact(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeexact", Exact, 4, 6, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 5) return Fail("An initial point needs both coordinates: odeexact(M, N, x, y, x0, y0).", Exact);
        if (!TwoNames(args[2], args[3], out var x, out var y)) return Fail("The third and fourth arguments must be two distinct variable names.", Exact);
        var (m, n) = (args[0], args[1]);
        if (Ex.FreeSymbols(m).Concat(Ex.FreeSymbols(n)).Any(s => s != x && s != y)) return Fail("M and N may depend only on x and y.", Exact);
        var my = Diff(m, y);
        var nx = Diff(n, x);
        if (my is null || nx is null) return Fail("M or N could not be differentiated exactly.", Exact);
        var difference = Simplify(Ex.Sub(my, nx));
        var exact = OdeSupport.IdenticallyZero(difference, x, y, out var numericalTest);
        if (exact is null) return Fail("Whether M_y equals N_x could not be decided.", Exact);
        if (exact == false) return Fail($"The equation is not exact: M_y - N_x = {difference.CanonicalForm} is not identically zero. Try an integrating factor.", Exact);
        var partial = SymbolicIntegrator.Integrate(m, x);
        if (partial.Status != CalculusStatus.Exact) return Fail("The integral of M in x has no registered exact antiderivative. No solution is claimed.", Exact);
        var fy = Diff(partial.Antiderivative, y);
        if (fy is null) return Fail("The potential could not be differentiated exactly.", Exact);
        var remainder = OdeTermCollector.Collect(Simplify(Ex.Sub(n, fy)));
        if (OdeSupport.IdenticallyZero(Diff(remainder, x) ?? Ex.Sym("\u0001"), x, y, out _) != true && Ex.Mentions(remainder, x))
            return Fail("N minus the y-derivative of the integral of M still depends on x, so no potential was found.", Exact);
        var tail = SymbolicIntegrator.Integrate(remainder, y);
        if (tail.Status != CalculusStatus.Exact) return Fail("The integral of the remaining part of N in y has no registered exact antiderivative. No solution is claimed.", Exact);
        var potential = OdeTermCollector.Collect(Simplify(Ex.Add(partial.Antiderivative, tail.Antiderivative)));
        if (BivariatePolynomial.TryParse(m, x, y, out var mPoly) && BivariatePolynomial.TryParse(n, x, y, out var nPoly)) potential = BivariatePolynomial.Potential(mPoly, nPoly).ToExpression(x, y);
        // the potential must reproduce both M and N
        var fxCheck = Diff(potential, x);
        var fyCheck = Diff(potential, y);
        if (fxCheck is null || fyCheck is null
            || OdeSupport.IdenticallyZero(Simplify(Ex.Sub(fxCheck, m)), x, y, out _) != true
            || OdeSupport.IdenticallyZero(Simplify(Ex.Sub(fyCheck, n)), x, y, out _) != true)
            return Fail("The candidate potential did not reproduce M and N when differentiated, so it was not returned.", Exact);
        ExpressionNode level = args.Length == 6 ? Simplify(Ex.Substitute(Ex.Substitute(potential, x, args[4]), y, args[5])) : Ex.Sym("C");
        var rules = new List<string> { "exact-equation-potential", numericalTest ? "exactness-checked-by-sampling-not-by-exact-identity" : "exactness-decided-by-exact-rational-identity", "implicit-relation-potential-equals-constant", "verified-by-differentiating-the-potential" };
        return SymbolicResult.Evaluated(Ex.Fn("vector", potential, level), Exact) with { Rules = [.. rules] };
    }

    private static SymbolicResult EvaluateIntegratingFactor(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeintfactor", IntegratingFactorOperation, 4, 4, out var call, out var failure)) return failure!;
        if (!TwoNames(call.Arguments[2], call.Arguments[3], out var x, out var y)) return Fail("The third and fourth arguments must be two distinct variable names.", IntegratingFactorOperation);
        var (m, n) = (call.Arguments[0], call.Arguments[1]);
        if (Ex.FreeSymbols(m).Concat(Ex.FreeSymbols(n)).Any(s => s != x && s != y)) return Fail("M and N may depend only on x and y.", IntegratingFactorOperation);
        var my = Diff(m, y);
        var nx = Diff(n, x);
        if (my is null || nx is null) return Fail("M or N could not be differentiated exactly.", IntegratingFactorOperation);
        var difference = Simplify(Ex.Sub(my, nx));
        var already = OdeSupport.IdenticallyZero(difference, x, y, out _);
        if (already == true) return SymbolicResult.Evaluated(Ex.Int(1), IntegratingFactorOperation) with { Rules = ["already-exact-the-factor-is-one"] };
        if (already is null) return Fail("Whether M_y equals N_x could not be decided.", IntegratingFactorOperation);

        ExpressionNode? mu = null;
        string rule = "";
        if (OdeSupport.IdenticallyZero(n, x, y, out _) != true)
        {
            var r = Simplify(Ex.Div(difference, n));
            var drdy = Diff(r, y);
            if (drdy is not null && OdeSupport.IdenticallyZero(drdy, x, y, out _) == true)
            {
                var integral = SymbolicIntegrator.Integrate(OdeSupport.OneVariableForm(r, x, y) ?? r, x);
                if (integral.Status == CalculusStatus.Exact) { mu = IntegratingFactor.Exp(integral.Antiderivative, x, out _); rule = "integrating-factor-depending-on-x-only"; }
            }
        }
        if (mu is null && OdeSupport.IdenticallyZero(m, x, y, out _) != true)
        {
            var s = Simplify(Ex.Div(Ex.Neg(difference), m));
            var dsdx = Diff(s, x);
            if (dsdx is not null && OdeSupport.IdenticallyZero(dsdx, x, y, out _) == true)
            {
                var integral = SymbolicIntegrator.Integrate(OdeSupport.OneVariableForm(s, y, x) ?? s, y);
                if (integral.Status == CalculusStatus.Exact) { mu = IntegratingFactor.Exp(integral.Antiderivative, y, out _); rule = "integrating-factor-depending-on-y-only"; }
            }
        }
        if (mu is null) return Fail("No integrating factor depending only on x or only on y was found (the test ratios are not functions of one variable, or their integral has no registered antiderivative).", IntegratingFactorOperation);
        mu = Simplify(mu);
        var mm = Simplify(Ex.Mul(mu, m));
        var nn = Simplify(Ex.Mul(mu, n));
        var a = Diff(mm, y);
        var b = Diff(nn, x);
        if (a is null || b is null || OdeSupport.IdenticallyZero(Simplify(Ex.Sub(a, b)), x, y, out _) != true)
            return Fail("The candidate factor did not make the equation exact, so it was not returned.", IntegratingFactorOperation);
        return SymbolicResult.Evaluated(mu, IntegratingFactorOperation) with { Rules = [rule, "verified-the-scaled-equation-is-exact", "constant-multiples-of-the-factor-are-equivalent"] };
    }

    // ---- Bernoulli ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateBernoulli(ExpressionNode expression)
    {
        if (!TryCall(expression, "odebernoulli", Bernoulli, 4, 6, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 5) return Fail("An initial value needs both the point and the value: odebernoulli(P, Q, n, x, x0, y0).", Bernoulli);
        if (args[3] is not SymbolExpression xs) return Fail("The fourth argument must be the independent variable name.", Bernoulli);
        if (!Ex.TryRational(args[2], out var n)) return Fail("The exponent n must be a rational number.", Bernoulli);
        if (n == Rational.Zero) return Fail("n = 0 makes the equation linear; use odelinear with Q as the forcing term.", Bernoulli);
        if (n == Rational.One) return Fail("n = 1 makes the equation linear and homogeneous (y' = (Q - P) y); use odelinear or odesepsolve. The Bernoulli substitution would divide by zero.", Bernoulli);
        var x = xs.Name;
        var (p, q) = (args[0], args[1]);
        if (Ex.FreeSymbols(p).Concat(Ex.FreeSymbols(q)).Any(s => s != x)) return Fail("P and Q may depend only on the independent variable.", Bernoulli);
        var m = Rational.One - n;
        var linearArgs = new List<ExpressionNode> { Simplify(Ex.Mul(Ex.Rat(m), p)), Simplify(Ex.Mul(Ex.Rat(m), q)), xs };
        var hasValue = args.Length == 6;
        if (hasValue)
        {
            if (!Ex.TryRational(args[5], out var y0v) || y0v == Rational.Zero)
                return Fail("The initial value must be a nonzero rational: the substitution v = y^(1 - n) needs y0 != 0 (y = 0 is itself a solution for n > 0).", Bernoulli);
            if (y0v < Rational.Zero && !(m.Denominator.IsOne)) return Fail("A negative initial value with a non-integer power of y is outside the real domain handled here.", Bernoulli);
            linearArgs.Add(args[4]);
            linearArgs.Add(Simplify(Ex.Pow(args[5], Ex.Rat(m))));
        }
        var linear = EvaluateLinear(Ex.Fn("odelinear", [.. linearArgs]));
        if (!linear.IsSuccess || linear.Expression is null) return Fail("The reduced linear equation could not be solved: " + linear.Diagnostic, Bernoulli);
        var power = Rational.One / m;
        var reduced = OdeTermCollector.Ordered(linear.Expression);
        var solution = OdeSupport.Tidy(Simplify(Ex.Pow(OdeSupport.Tidy(reduced), Ex.Rat(power))));
        var d = Diff(solution, x);
        if (d is null) return Fail("The candidate solution could not be differentiated exactly, so it was not returned.", Bernoulli);
        var residual = Ex.Sub(Ex.Add(d, Ex.Mul(p, solution)), Ex.Mul(q, Ex.Pow(solution, Ex.Rat(n))));
        var outcome = OdeSupport.VerifyResidual(residual, solution, x, hasValue ? new Dictionary<string, double>() : new() { ["C"] = 1.37 });
        if (outcome == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", Bernoulli);
        var rules = new[] { "bernoulli-substitution-v-equals-y-to-1-minus-n", "reduced-to-linear-equation", OdeSupport.VerificationRule(outcome), "y-equals-zero-is-also-a-solution-for-n-above-0" };
        var conditions = new List<ExpressionNode>(linear.ValidityConditions);
        if (!power.Denominator.IsOne || !m.Denominator.IsOne) conditions.Add(new BinaryExpression(">", reduced, Ex.Int(0)));
        if (conditions.Count == 0) return SymbolicResult.Evaluated(solution, Bernoulli) with { Rules = rules };
        return SymbolicResult.Conditional(solution, new Dictionary<string, string>(), Bernoulli, conditions) with { Rules = rules };
    }

    // ---- homogeneous ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateHomogeneous(ExpressionNode expression)
    {
        if (!TryCall(expression, "odehomog", Homogeneous, 3, 5, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 4) return Fail("An initial value needs both the point and the value: odehomog(F, x, y, x0, y0).", Homogeneous);
        if (!TwoNames(args[1], args[2], out var x, out var y)) return Fail("The second and third arguments must be two distinct variable names.", Homogeneous);
        var f = args[0];
        if (Ex.FreeSymbols(f).Any(s => s != x && s != y)) return Fail("F may depend only on x and y.", Homogeneous);
        var v = new[] { "v", "w", "u", "s" }.First(name => name != x && name != y);
        var xe = Ex.Sym(x);
        var ve = Ex.Sym(v);
        var fv = Simplify(Ex.Substitute(f, y, Ex.Mul(xe, ve)));
        var dfdx = Diff(fv, x);
        if (dfdx is null) return Fail("F could not be differentiated exactly.", Homogeneous);
        // F(x, x v) is independent of x exactly when F is homogeneous of degree zero
        var degreeZero = OdeSupport.IdenticallyZero(dfdx, x, v, out var sampled);
        if (degreeZero is null) return Fail("Whether F is homogeneous of degree zero could not be decided.", Homogeneous);
        if (degreeZero == false) return Fail("F(x, y) is not homogeneous of degree zero: F(x, x v) still depends on x.", Homogeneous);
        var g = Simplify(Ex.Substitute(fv, x, Ex.Int(1)));
        var h = Simplify(Ex.Sub(g, ve));
        var hasValue = args.Length == 5;
        var rules = new List<string> { "substitution-y-equals-x-v", sampled ? "degree-zero-checked-by-sampling" : "degree-zero-decided-by-exact-rational-identity", "reduced-to-separable-equation-x-v-prime-equals-g-of-v-minus-v" };
        ExpressionNode? solution = null;
        var extraConditions = new List<ExpressionNode>();
        if (OdeSupport.IdenticallyZero(h, v, "0001", out _) == true)
        {
            solution = hasValue ? Simplify(Ex.Mul(Ex.Div(args[4], args[3]), xe)) : Ex.Mul(Ex.Sym("C"), xe);
            rules.Add("every-ray-through-the-origin-is-a-solution");
        }
        else
        {
            var sepArgs = new List<ExpressionNode> { Ex.Div(Ex.Int(1), xe), h, xe, ve };
            if (hasValue)
            {
                if (Ex.TryRational(args[3], out var x0v) && x0v == Rational.Zero) return Fail("The initial point x0 = 0 is excluded: the substitution y = x v divides by x.", Homogeneous);
                sepArgs.Add(args[3]);
                sepArgs.Add(Simplify(Ex.Div(args[4], args[3])));
            }
            var separated = EvaluateSeparableSolve(Ex.Fn("odesepsolve", [.. sepArgs]));
            if (!separated.IsSuccess || separated.Expression is null) return Fail("The separated equation could not be solved: " + separated.Diagnostic, Homogeneous);
            if (separated.Expression is FunctionExpression { Name: "vector", Arguments.Length: 2 } relation)
            {
                var back = Ex.Div(Ex.Sym(y), xe);
                var implicitLeft = Simplify(Ex.Substitute(relation.Arguments[0], v, back));
                if (hasValue && OdeSupport.ExplicitFromLogRelation(implicitLeft, relation.Arguments[1], x, y, args[3], args[4], out var rangeConditions) is { } explicitSolution)
                {
                    solution = explicitSolution;
                    extraConditions.AddRange(rangeConditions);
                    rules.Add("logarithms-combined-and-solved-for-y-on-the-branch-through-the-initial-point");
                    goto verify;
                }
                var (shownLeft, shownRight) = OdeSupport.RegroupLogarithms(implicitLeft, relation.Arguments[1], x) ?? (implicitLeft, relation.Arguments[1]);
                return SymbolicResult.Conditional(Ex.Fn("vector", shownLeft, shownRight), new Dictionary<string, string>(), Homogeneous, [new BinaryExpression("!=", xe, Ex.Int(0))]) with
                {
                    Rules = [.. rules, "implicit-relation-left-equals-right-with-v-replaced-by-y-over-x", "excluded-x-equals-0"]
                };
            }
            solution = Simplify(Ex.Mul(xe, separated.Expression));
            rules.AddRange(separated.AppliedRules);
        }
    verify:
        var d = Diff(solution, x);
        if (d is null) return Fail("The candidate solution could not be differentiated exactly, so it was not returned.", Homogeneous);
        var residual = Ex.Sub(d, Simplify(Ex.Substitute(f, y, solution)));
        var outcome = OdeSupport.VerifyResidual(residual, solution, x, hasValue ? new Dictionary<string, double>() : new() { ["C"] = 1.37 });
        if (outcome == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", Homogeneous);
        rules.Add(OdeSupport.VerificationRule(outcome));
        rules.Add("excluded-x-equals-0");
        List<ExpressionNode> allConditions = [new BinaryExpression("!=", xe, Ex.Int(0)), .. extraConditions, .. OdeSupport.DomainConditions(solution)];
        var distinctConditions = allConditions.DistinctBy(static c => c.CanonicalForm).ToList();
        return SymbolicResult.Conditional(solution, new Dictionary<string, string>(), Homogeneous, distinctConditions) with { Rules = [.. rules.Distinct()] };
    }
}
