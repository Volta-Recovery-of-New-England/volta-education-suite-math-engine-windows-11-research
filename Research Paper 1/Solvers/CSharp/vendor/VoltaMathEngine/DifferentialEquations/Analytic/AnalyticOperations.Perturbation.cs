using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>Calculator calls into the perturbation engine (regular expansions, Poincaré–Lindstedt, multiple scales) and the WKB connection and quantization.</summary>
internal static partial class AnalyticOperations
{
    // ---- shared reading and writing ----------------------------------------------------------------------------------------------------

    /// <summary>Reads the weakly nonlinear term f as a polynomial in the function and its derivative, named by the caller.</summary>
    private static bool TryNonlinearity(ExpressionNode node, string function, string derivative, string operation, out PerturbationNonlinearity f, out SymbolicResult? failure)
    {
        f = PerturbationNonlinearity.None;
        if (!BivariatePolynomial.TryParse(node, function, derivative, out var polynomial))
        {
            failure = Fail(operation, $"f must be a polynomial in {function} and {derivative} with rational coefficients, where {derivative} stands for {function}'.");
            return false;
        }
        f = new PerturbationNonlinearity(polynomial.Terms.Select(static kv => (kv.Key.X, kv.Key.Y, kv.Value)));
        failure = null;
        return true;
    }

    private static bool TryTwoNames(ExpressionNode first, ExpressionNode second, string operation, out string function, out string derivative, out SymbolicResult? failure)
    {
        derivative = "";
        if (!TryVariable(first, operation, out function, out failure)) return false;
        if (second is not SymbolExpression { Name: var name } || name == function)
        {
            failure = Fail(operation, $"Name the derivative {function}' with a second, different name such as v.");
            return false;
        }
        if (function is "eps" or "t" or "tau" || name is "eps" or "t" or "tau")
        {
            failure = Fail(operation, "eps, t and tau are used in the answer: name the function and its derivative something else, such as x and v.");
            return false;
        }
        derivative = name;
        return true;
    }

    /// <summary>A polynomial with rational coefficients (lowest degree first) in the named variable, highest degree first.</summary>
    private static ExpressionNode PolynomialExpression(IReadOnlyList<Rational> coefficients, string variable)
    {
        ExpressionNode? sum = null;
        for (var i = coefficients.Count - 1; i >= 0; i--)
        {
            var c = coefficients[i];
            if (c == Rational.Zero) continue;
            var negative = c < Rational.Zero;
            ExpressionNode power = i == 0 ? Ex.Int(1) : i == 1 ? Symbol(variable) : Ex.Pow(Symbol(variable), i);
            var term = Ex.Mul(Ex.Rat(negative ? -c : c), power);
            sum = sum is null ? (negative ? Ex.Neg(term) : term) : negative ? Ex.Sub(sum, term) : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    /// <summary>
    /// A real exponential polynomial Σ p_λ(t) e^{λt} written with real functions: a real exponent gives p(t) e^{at}, and a conjugate pair a ± ib gives
    /// 2 e^{at} (Re p(t) cos(bt) − Im p(t) sin(bt)). Null when the function is not real, which the engine does not produce for real data.
    /// </summary>
    internal static ExpressionNode? ExponentialPolynomialExpression(PerturbationExpPoly function, string variable)
    {
        if (!function.IsReal) return null;
        ExpressionNode? sum = null;
        void Append(ExpressionNode term) => sum = sum is null ? term : Ex.Add(sum, term);
        ExpressionNode Exponential(Rational rate, ExpressionNode body) =>
            rate == Rational.Zero ? body : Ex.Mul(body, Ex.Fn("exp", Ex.Mul(Ex.Rat(rate), Symbol(variable))));

        foreach (var (lambda, coefficients) in function.Terms.Where(static kv => kv.Key.Im >= Rational.Zero).OrderBy(static kv => kv.Key.Im).ThenBy(static kv => kv.Key.Re))
        {
            if (lambda.Im == Rational.Zero)
            {
                var real = PolynomialExpression([.. coefficients.Select(static c => c.Re)], variable);
                if (!Ex.IsZero(real)) Append(Exponential(lambda.Re, real));
                continue;
            }
            var two = new Rational(2, 1);
            var cosine = PolynomialExpression([.. coefficients.Select(c => c.Re * two)], variable);
            var sine = PolynomialExpression([.. coefficients.Select(c => -c.Im * two)], variable);
            var angle = Ex.Mul(Ex.Rat(lambda.Im), Symbol(variable));
            ExpressionNode? wave = null;
            if (!Ex.IsZero(cosine)) wave = Ex.Mul(cosine, Ex.Fn("cos", angle));
            if (!Ex.IsZero(sine))
            {
                var term = Ex.Mul(sine, Ex.Fn("sin", angle));
                wave = wave is null ? term : Ex.Add(wave, term);
            }
            if (wave is not null) Append(Exponential(lambda.Re, wave));
        }
        return sum ?? Ex.Int(0);
    }

    /// <summary>Σ ε^k terms[k], each written in the named variable.</summary>
    private static ExpressionNode? SeriesInEpsilon(IReadOnlyList<PerturbationExpPoly> terms, string variable)
    {
        ExpressionNode? sum = null;
        for (var k = 0; k < terms.Count; k++)
        {
            if (ExponentialPolynomialExpression(terms[k], variable) is not { } term) return null;
            if (Ex.IsZero(term)) continue;
            var scaled = k == 0 ? term : Ex.Mul(k == 1 ? Symbol("eps") : Ex.Pow(Symbol("eps"), k), term);
            sum = sum is null ? scaled : Ex.Add(sum, scaled);
        }
        return sum ?? Ex.Int(0);
    }

    private static string ResidualNote(PerturbationResidual residual, int order, string equation) =>
        residual.IsOrder(order)
            ? $"Put back into {equation}, every power of eps through eps^{order} cancels exactly, so the residual is of order eps^{order + 1}."
            : $"Put back into {equation}, the powers of eps cancel exactly only through eps^{residual.VanishesThroughOrder}.";

    private static string MethodName(PerturbationMethod method) => method switch
    {
        PerturbationMethod.PoincareLindstedt => "the Poincaré–Lindstedt method (lindstedt)",
        PerturbationMethod.MultipleScales => "multiple scales (multiplescales)",
        PerturbationMethod.MatchedAsymptotics => "matched asymptotic expansions",
        _ => "another method",
    };

    // ---- regular perturbation ----------------------------------------------------------------------------------------------------------

    // perturb(p2, p1, p0, f, y, v, y0, v0, n): p2 y'' + p1 y' + p0 y + eps f(y, v) = 0 with v standing for y', y(0) = y0, y'(0) = v0, carried to eps^n
    private static SymbolicResult EvaluateRegularPerturbation(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "perturb", RegularPerturbation, 9, 9, out var call, out var failure)) return failure!;
        if (!TryRationalValue(call.Arguments[0], RegularPerturbation, "The coefficient p2 of y''", out var p2, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[1], RegularPerturbation, "The coefficient p1 of y'", out var p1, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[2], RegularPerturbation, "The coefficient p0 of y", out var p0, out failure)) return failure!;
        if (!TryTwoNames(call.Arguments[4], call.Arguments[5], RegularPerturbation, out var y, out var v, out failure)) return failure!;
        if (!TryNonlinearity(call.Arguments[3], y, v, RegularPerturbation, out var f, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[6], RegularPerturbation, "The starting value y0", out var y0, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[7], RegularPerturbation, "The starting slope v0", out var v0, out failure)) return failure!;
        if (!TryCount(call.Arguments[8], RegularPerturbation, "The order n", 0, PerturbationRegular.MaximumOrder, out var order, out failure)) return failure!;

        var result = PerturbationRegular.Solve(new PerturbationLinearOperator(p0, p1, p2), f, y0, v0, order);
        if (result.Refusal is not null) return Refused(RegularPerturbation, result.Refusal);
        if (SeriesInEpsilon(result.Terms, "t") is not { } answer) return Fail(RegularPerturbation, "refused: the expansion has a term that is not a real function, which this call does not write out.");
        var notes = new List<string>
        {
            $"The answer is {y}(t) = {y}0(t) + eps {y}1(t) + ... through eps^{order}, the regular expansion of p2 {y}'' + p1 {y}' + p0 {y} + eps f({y}, {y}') = 0 with {y}(0) = {Fmt(y0)} and {y}'(0) = {Fmt(v0)}.",
        };
        if (result.Residual is { } residual) notes.Add(ResidualNote(residual, order, "the equation"));
        if (result.Secular is { } secular)
            notes.Add($"Secular growth: the order-{secular.Order} correction grows faster than the leading term as t grows, so the expansion is good only for t much less than 1/eps. Use {MethodName(secular.Recommended)} for longer times.");
        else
            notes.Add("No correction grows faster than the leading term, so no secular term appears through this order.");
        return Answer(RegularPerturbation, answer, result.Status, "An expansion in powers of eps: it is not shown to converge and its error is not bounded.", notes);
    }

    // ---- Poincaré–Lindstedt -------------------------------------------------------------------------------------------------------------

    // lindstedt(f, x, v, A, n): x'' + x + eps f(x, v) = 0 with v standing for x', x(0) = A, x'(0) = 0, carried to eps^n
    private static SymbolicResult EvaluateLindstedt(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "lindstedt", Lindstedt, 5, 5, out var call, out var failure)) return failure!;
        if (!TryTwoNames(call.Arguments[1], call.Arguments[2], Lindstedt, out var x, out var v, out failure)) return failure!;
        if (!TryNonlinearity(call.Arguments[0], x, v, Lindstedt, out var f, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[3], Lindstedt, "The amplitude A", out var amplitude, out failure)) return failure!;
        if (!TryCount(call.Arguments[4], Lindstedt, "The order n", 1, PerturbationOscillator.MaximumLindstedtOrder, out var order, out failure)) return failure!;

        var result = PerturbationOscillator.PoincareLindstedt(f, amplitude, order);
        if (result.Refusal is not null)
        {
            var advice = result.Recommended == PerturbationMethod.None ? "" : $" Use {MethodName(result.Recommended)} instead.";
            return Fail(Lindstedt, $"refused: {Plain(result.Refusal)}{advice}");
        }
        if (SeriesInEpsilon(result.Terms, "tau") is not { } solution) return Fail(Lindstedt, "refused: the expansion has a term that is not a real function, which this call does not write out.");
        var omega = PolynomialExpression(result.Frequency, "eps");
        var notes = new List<string>
        {
            $"The answer is vector(omega, {x}): the frequency omega as a series in eps, and {x} as a series in eps written in the stretched time tau = omega t.",
            $"This is the periodic solution of {x}'' + {x} + eps f({x}, {x}') = 0 with {x}(0) = {Fmt(amplitude)} and {x}'(0) = 0, carried through eps^{order}. Each frequency correction is chosen to remove the term that would grow with time.",
        };
        if (result.Residual is { } residual) notes.Add(ResidualNote(residual, order, "omega^2 x'' + x + eps f(x, omega x') = 0"));
        return Answer(Lindstedt, Ex.Fn("vector", omega, solution), result.Status, "An expansion in powers of eps: it is not shown to converge and its error is not bounded.", notes);
    }

    // ---- multiple scales ----------------------------------------------------------------------------------------------------------------

    // multiplescales(f, x, v): slow amplitude and phase equations of x'' + x + eps f(x, v) = 0 with v standing for x'
    private static SymbolicResult EvaluateMultipleScales(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "multiplescales", MultipleScales, 3, 3, out var call, out var failure)) return failure!;
        if (!TryTwoNames(call.Arguments[1], call.Arguments[2], MultipleScales, out var x, out var v, out failure)) return failure!;
        if (!TryNonlinearity(call.Arguments[0], x, v, MultipleScales, out var f, out failure)) return failure!;

        var result = PerturbationOscillator.MultipleScales(f);
        if (result.Refusal is not null) return Refused(MultipleScales, result.Refusal);
        var notes = new List<string>
        {
            $"The answer is vector(R(a), Phi(a)): for {x} ≈ a cos(t + phi), the amplitude and phase change slowly by a' = eps R(a) and phi' = eps Phi(a), to first order in eps.",
        };
        notes.Add(result.Behavior switch
        {
            PerturbationAmplitudeBehavior.ConservativeFamily => "R is zero: every small amplitude gives a periodic orbit, so the amplitude is set by the starting values.",
            PerturbationAmplitudeBehavior.DecaysToRest => "R(a) < 0 for every a > 0: the oscillation decays to rest.",
            PerturbationAmplitudeBehavior.GrowsWithoutBound => "R(a) > 0 for every a > 0: the amplitude grows until the small-eps approximation no longer holds.",
            _ => "R vanishes at a positive amplitude: there is a limit cycle.",
        });
        foreach (var cycle in result.LimitCycles)
        {
            var size = cycle.ExactAmplitude is { } exact ? Show(AsymptoticOperations.ConstantExpression(exact)) : $"about {cycle.Amplitude:G12}";
            var kind = cycle.SemiStable ? "semi-stable" : cycle.Stable ? "stable" : "unstable";
            var shift = cycle.FrequencyShift is { } s && s != Rational.Zero ? $", with frequency 1 + ({Fmt(s)}) eps" : "";
            notes.Add($"Limit cycle of amplitude a = {size}: {kind}{shift}.");
        }
        var answer = Ex.Fn("vector", result.AmplitudeRate.ToExpression("a"), result.PhaseRate.ToExpression("a"));
        return Answer(MultipleScales, answer, result.Status, "A first-order two-timing result: it holds for times up to order 1/eps and its error is not bounded.", notes);
    }

    // ---- WKB connection ----------------------------------------------------------------------------------------------------------------

    // wkbconnect(Q, x, a, b) or wkbconnect(Q, x, a, b, eps, xp): connection across the single simple turning point of eps^2 y'' = Q y in [a, b]
    private static SymbolicResult EvaluateWkbConnection(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "wkbconnect", WkbConnect, 4, 6, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 5) return Fail(WkbConnect, "For a number, give both eps and the point: wkbconnect(Q, x, a, b, eps, xp).");
        if (!TryVariable(call.Arguments[1], WkbConnect, out var x, out failure)) return failure!;
        if (x == "eps") return Fail(WkbConnect, "The variable must not be named eps: eps is the small parameter.");
        if (!RPoly.TryParse(call.Arguments[0], x, out var q)) return Fail(WkbConnect, $"Q must be a polynomial in {x} with rational coefficients.");
        if (!TryRationalValue(call.Arguments[2], WkbConnect, "The left end a", out var lo, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[3], WkbConnect, "The right end b", out var hi, out failure)) return failure!;

        var result = WkbConnection.AtSimpleTurningPoint(q, lo, hi);
        if (result.Refusal is not null) return Refused(WkbConnect, result.Refusal);
        var exactPoint = result.Point.Low == result.Point.High;
        var place = exactPoint ? Fmt(result.Point.Low) : $"{result.Location:G15}";
        var allowed = result.AllowedOnLeft ? "left" : "right";
        var forbidden = result.AllowedOnLeft ? "right" : "left";
        var notes = new List<string>
        {
            $"Q has one simple zero in [{Fmt(lo)}, {Fmt(hi)}], the turning point {x}0 = {place}. Solutions oscillate on its {allowed} (Q < 0) and grow or decay on its {forbidden} (Q > 0).",
            $"The solution |Q|^(-1/4) exp(-S/eps) that decays on the {forbidden} side continues as 2 |Q|^(-1/4) cos(S/eps - pi/4) on the {allowed} side, where S is the integral of sqrt(|Q|) from {x}0 to {x}.",
            "Langer's uniform form 2 sqrt(pi) (xi/Q)^(1/4) Ai(xi), with xi = ((3/2) S/eps)^(2/3) taken positive on the decaying side, stays finite through the turning point and matches both sides.",
        };

        ExpressionNode answer;
        if (call.Arguments.Length == 6)
        {
            if (!OdeOperations.TryNumber(call.Arguments[4], out var eps) || eps <= 0) return Fail(WkbConnect, "eps must be a positive number.");
            if (!OdeOperations.TryNumber(call.Arguments[5], out var point) || point < Dbl(lo) || point > Dbl(hi)) return Fail(WkbConnect, "The evaluation point must be a number between the ends.");
            var value = result.EvaluateUniform(q, eps, point);
            if (!double.IsFinite(value)) return Fail(WkbConnect, "The uniform form is not a finite number at this eps and point.");
            answer = LinearAlgebra.ApproximateNumber.Write(value);
            notes.Add($"The value is Langer's uniform form at eps = {eps:R} and {x} = {point:R}, a decimal and not an exact value.");
        }
        else
        {
            answer = exactPoint ? Ex.Rat(result.Point.Low) : LinearAlgebra.ApproximateNumber.Write(result.Location);
            notes.Insert(0, "The answer is the turning point; give eps and a point as two more arguments to get the value of the connected solution there.");
        }
        return Answer(WkbConnect, answer, result.Status, "The connection formula holds to leading order in eps; its error is not bounded.", notes);
    }

    // ---- Bohr–Sommerfeld quantization --------------------------------------------------------------------------------------------------

    // bohrsommerfeld(V, x, n): the n-th level of -eps^2 y'' + V y = E y for a quadratic well V
    private static SymbolicResult EvaluateBohrSommerfeld(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "bohrsommerfeld", BohrSommerfeld, 3, 3, out var call, out var failure)) return failure!;
        if (!TryVariable(call.Arguments[1], BohrSommerfeld, out var x, out failure)) return failure!;
        if (x == "eps") return Fail(BohrSommerfeld, "The variable must not be named eps: eps is the small parameter.");
        if (!RPoly.TryParse(call.Arguments[0], x, out var potential) || potential.Degree != 2)
            return Fail(BohrSommerfeld, $"V must be a quadratic polynomial in {x}, such as {x}^2 or 2*{x}^2-{x}+1.");
        if (!TryCount(call.Arguments[2], BohrSommerfeld, "The level n", 0, WkbQuantization.MaximumLevel, out var level, out failure)) return failure!;

        var result = WkbQuantization.QuadraticWell(potential[2], potential[1], potential[0], level);
        if (result.Refusal is not null)
            return result.Refusal.Contains("not-a-single-well", StringComparison.Ordinal)
                ? Fail(BohrSommerfeld, $"refused: V must open upward ({x}^2 coefficient above zero) to be a well. ({result.Refusal})")
                : Refused(BohrSommerfeld, result.Refusal);
        var answer = Ex.Add(Ex.Rat(result.MinimumPotential), Ex.Mul(AsymptoticOperations.ConstantExpression(result.EnergyPerEpsilon), Symbol("eps")));
        var notes = new List<string>
        {
            $"The answer is the energy E of level n = {level} of -eps^2 y'' + V y = E y: the bottom of the well plus (2n + 1) eps sqrt(a), where a is the {x}^2 coefficient.",
            "It comes from the Bohr–Sommerfeld condition, the integral of sqrt(E - V) round the well = 2 pi eps (n + 1/2). The 1/2 is the -pi/4 phase picked up at each of the two turning points.",
            "For a quadratic well this agrees with the exact levels of the harmonic oscillator.",
        };
        return Answer(BohrSommerfeld, answer, result.Status, "The leading-order WKB quantization condition; its error is not bounded in general.", notes);
    }
}
