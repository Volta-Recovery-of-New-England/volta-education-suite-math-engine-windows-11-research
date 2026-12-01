using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;
using CEx = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// Calculator-facing calls into the asymptotic-analysis routines. Each call parses its arguments, runs one routine and reports what the routine returned:
/// the terms it found as an expression, and notes that say how far the error term is justified (exact, bounded, proven up to the stated order, or formal)
/// and which hypotheses the routine took on trust. A refusal from the routine becomes a failure that carries its reason; nothing is invented here.
/// </summary>
internal static class AsymptoticOperations
{
    internal const string Expansion = "asymptotic-expansion";
    internal const string Watson = "asymptotic-watson";
    internal const string Laplace = "asymptotic-laplace";
    internal const string StationaryPhase = "asymptotic-stationary-phase";
    internal const string SaddlePoint = "asymptotic-saddle-point";
    internal const string EulerMaclaurin = "asymptotic-euler-maclaurin";

    private const string Direction = "x→+∞";
    private const int DefaultOrder = 4;

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Expansion, "Expansion of an expression in powers of x and ln x as x tends to infinity, with the order of the error", (e, _) => Guard(e, Expansion, EvaluateExpansion)),
        (Watson, "Watson's lemma: the large-x expansion of the Laplace-type integral of g(t) e^(-x t) from 0", (e, _) => Guard(e, Watson, EvaluateWatson)),
        (Laplace, "Laplace's method: the large-x expansion of an integral of g(t) e^(x h(t)) over a finite interval", (e, _) => Guard(e, Laplace, EvaluateLaplace)),
        (StationaryPhase, "Stationary phase: the large-x expansion of an integral of g(t) e^(i x phi(t)) near a stationary point", (e, _) => Guard(e, StationaryPhase, EvaluateStationaryPhase)),
        (SaddlePoint, "Saddle point method: the large-x expansion of an integral of g(z) e^(x f(z)) along a contour", (e, _) => Guard(e, SaddlePoint, EvaluateSaddlePoint)),
        (EulerMaclaurin, "Euler-Maclaurin: the large-n expansion of a sum of powers, with a bound on the error", (e, _) => Guard(e, EulerMaclaurin, EvaluateEulerMaclaurin)),
    ];

    /// <summary>A handler must never throw: a routine that rejects its input with an exception is reported as a refusal of that input.</summary>
    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<ExpressionNode, SymbolicResult> handler)
    {
        try { return handler(expression); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or FormatException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---------------------------------------------------------------- asymptotic(f, x [, n])

    private static SymbolicResult EvaluateExpansion(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "asymptotic", Expansion, 2, 3, out var call, out var failure)) return failure!;
        if (!TryName(call.Arguments[1], "The variable", Expansion, out var variable, out failure)) return failure!;
        var order = DefaultOrder;
        if (call.Arguments.Length == 3 && !TryCount(call.Arguments[2], "The order", 1, 24, Expansion, out order, out failure)) return failure!;

        var floor = new AScale(new Rational(-order, 1), 0);
        var walk = new Walker(variable, floor).Eval(call.Arguments[0]);
        if (walk.Value is null) return Refused(Expansion, walk.Refusal!);
        var expansion = Deepen(call.Arguments[0], variable, floor, walk.Value).WithFloor(floor);

        var notes = new List<string>
        {
            expansion.Exact
                ? $"The terms shown equal the expression exactly as {variable} tends to infinity."
                : $"This is an asymptotic expansion as {variable} tends to infinity, not an equality. After the terms shown the error is O({ScaleText(expansion.Remainder, variable)}).",
            StatusLine(expansion.Status, expansion.Exact),
        };
        return SymbolicResult.Evaluated(TermsExpression(expansion.Terms, variable), Expansion) with { Notes = notes };
    }

    private const int DeepenAttempts = 4;
    private const int DeepestFloor = 64;

    /// <summary>
    /// The walk truncates every intermediate expansion at the requested floor, so cancellation of leading terms or a factor that grows like a positive
    /// power of the variable leaves the result short of that floor: x²·(e^(1/x) − 1) − x expanded to O(x^-3) comes back with error O(x^-1). Walk again
    /// with the internal floor lowered by the shortfall until the remainder reaches the requested floor, within a cap; the caller truncates back to it.
    /// A deeper walk the routines refuse leaves the last good expansion, whose larger error the notes then state.
    /// </summary>
    private static AsymptoticExpansion Deepen(ExpressionNode body, string variable, AScale floor, AsymptoticExpansion expansion)
    {
        var depth = floor.A;
        for (var attempt = 0; attempt < DeepenAttempts && expansion.Remainder > floor; attempt++)
        {
            var shortfall = expansion.Remainder.A - floor.A;
            var step = shortfall.Numerator.Sign > 0 ? (int)BigInteger.Divide(shortfall.Numerator + shortfall.Denominator - 1, shortfall.Denominator) : 0;
            depth -= new Rational(Math.Max(1, step), 1);
            if (depth < new Rational(-DeepestFloor, 1)) break;
            var deeper = new Walker(variable, new AScale(depth, 0)).Eval(body);
            if (deeper.Value is null) break;
            expansion = deeper.Value;
        }
        return expansion;
    }

    /// <summary>Builds an expansion of an expression from the routines' arithmetic: sums, products, quotients, rational powers, exp, ln and sqrt of expansions. Every refusal comes from the routines.</summary>
    private sealed class Walker(string variable, AScale floor)
    {
        internal AsymResult Eval(ExpressionNode node)
        {
            if (CEx.TryRational(node, out var number)) return AsymResult.Ok(AsymptoticExpansion.Constant(AConst.Of(number), Direction));
            switch (node)
            {
                case SymbolExpression { Name: var name } when name == variable:
                    return AsymResult.Ok(AsymptoticExpansion.Identity(Direction));
                case NamedConstantExpression { Name: "pi" } or SymbolExpression { Name: "pi" }:
                    return AsymResult.Ok(AsymptoticExpansion.Constant(AConst.Pi, Direction));
                case NamedConstantExpression { Name: "e" } or SymbolExpression { Name: "e" }:
                    return AsymResult.Ok(AsymptoticExpansion.Constant(AConst.E(Rational.One), Direction));
                case SymbolExpression symbol:
                    return AsymResult.Refuse($"the expression uses {symbol.Name}, but only {variable}, numbers, pi and e can appear");
                case UnaryExpression { Operator: "-", Operand: var operand }:
                    return Eval(operand) is { Value: { } inner } ? inner.Negate() : Eval(operand);
                case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary:
                    return Arithmetic(binary);
                case BinaryExpression { Operator: "^", Left: var left, Right: var right }:
                    return Power(left, right);
                case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                    return Eval(root.Arguments[0]) is { Value: { } radicand } ? radicand.Power(new Rational(1, 2), floor) : Eval(root.Arguments[0]);
                case FunctionExpression { Name: "exp", Arguments.Length: 1 } exp:
                    return Eval(exp.Arguments[0]) is { Value: { } exponent } ? exponent.Exp(floor) : Eval(exp.Arguments[0]);
                case FunctionExpression { Name: "ln", Arguments.Length: 1 } log:
                    return Eval(log.Arguments[0]) is { Value: { } argument } ? argument.Log(floor) : Eval(log.Arguments[0]);
                case FunctionExpression { Name: "log", Arguments.Length: 1 }:
                    return AsymResult.Refuse("write the natural logarithm as ln");
                default:
                    return AsymResult.Refuse("the expansion handles sums, products, quotients, powers, sqrt, exp and ln of the variable");
            }
        }

        private AsymResult Arithmetic(BinaryExpression binary)
        {
            var left = Eval(binary.Left);
            if (left.Value is null) return left;
            var right = Eval(binary.Right);
            if (right.Value is null) return right;
            return binary.Operator switch
            {
                "+" => left.Value.Add(right.Value),
                "-" => left.Value.Subtract(right.Value),
                "*" => left.Value.Multiply(right.Value),
                _ => left.Value.Divide(right.Value, floor),
            };
        }

        private AsymResult Power(ExpressionNode left, ExpressionNode right)
        {
            if (CEx.TryRational(right, out var q))
            {
                var baseExpansion = Eval(left);
                if (baseExpansion.Value is null) return baseExpansion;
                if (q.Denominator.IsOne && q.Numerator.Sign >= 0 && q.Numerator <= 64)
                {
                    var result = AsymptoticExpansion.Constant(AConst.One, Direction);
                    for (var i = 0; i < (int)q.Numerator; i++)
                    {
                        var next = result.Multiply(baseExpansion.Value);
                        if (next.Value is null) return next;
                        result = next.Value;
                    }
                    return AsymResult.Ok(result);
                }
                return baseExpansion.Value.Power(q, floor);
            }
            if (CEx.IsEulerConstant(left, variable))
            {
                var exponent = Eval(right);
                return exponent.Value is null ? exponent : exponent.Value.Exp(floor);
            }
            return AsymResult.Refuse("a power is handled when its exponent is a rational number, or when its base is e");
        }
    }

    // ---------------------------------------------------------------- watson

    // watson(g, t, x [, n])  or  watson(lambda, beta, vector(a0, a1, ...), x)
    private static SymbolicResult EvaluateWatson(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "watson", Watson, 3, 4, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        Rational[] coefficients;
        Rational lambda = Rational.Zero, beta = Rational.One;
        string large;
        bool checkedGrowth;
        if (args.Length == 4 && args[2] is FunctionExpression { Name: "vector" } series)
        {
            if (!TryRational(args[0], "The exponent lambda", Watson, out lambda, out failure)) return failure!;
            if (!TryRational(args[1], "The step beta", Watson, out beta, out failure)) return failure!;
            if (!TryName(args[3], "The large parameter", Watson, out large, out failure)) return failure!;
            var list = new List<Rational>();
            foreach (var item in series.Arguments)
            {
                if (!TryRational(item, "Each coefficient", Watson, out var value, out failure)) return failure!;
                list.Add(value);
            }
            if (list.Count == 0 || list.Count > 24) return SymbolicResult.Failed("Give between 1 and 24 coefficients in vector(a0, a1, ...).", Watson);
            coefficients = [.. list];
            checkedGrowth = false;
        }
        else
        {
            if (!TryName(args[1], "The integration variable", Watson, out var t, out failure)) return failure!;
            if (!TryName(args[2], "The large parameter", Watson, out large, out failure)) return failure!;
            if (t == large) return SymbolicResult.Failed("The integration variable and the large parameter must be different names.", Watson);
            var count = 4;
            if (args.Length == 4 && !TryCount(args[3], "The number of terms", 1, 24, Watson, out count, out failure)) return failure!;
            if (!TryRationalFunction(args[0], t, out var numerator, out var denominator))
                return SymbolicResult.Failed("Use watson(g, t, x) with g a polynomial or a quotient of polynomials in t; for any other g give its series, as watson(lambda, beta, vector(a0, a1, ...), x).", Watson);
            if (!(denominator[0] > Rational.Zero && denominator.Coefficients.All(static c => c >= Rational.Zero)))
                return SymbolicResult.Failed("refused: the denominator must have a positive constant term and no negative coefficients, so that it has no zero for t at or above 0. For another g give its series, as watson(lambda, beta, vector(a0, a1, ...), x).", Watson);
            var inverse = PowerSeriesToolkit.Reciprocal(Pad(denominator, count), count);
            if (inverse is null) return SymbolicResult.Failed("refused: the denominator vanishes at 0.", Watson);
            coefficients = PowerSeriesToolkit.Multiply(Pad(numerator, count), inverse, count);
            checkedGrowth = true;
        }

        var result = AsymptoticIntegrals.Watson(lambda, beta, coefficients, true);
        if (result.Value is not { } expansion) return Refused(Watson, result.Refusal!);
        var notes = new List<string>
        {
            $"This is an asymptotic expansion as {large} tends to infinity of the integral from 0 of g(t) e^(−{large} t) dt, not an equality. After the terms shown the error is O({ScaleText(expansion.Remainder, large)}).",
            StatusLine(expansion.Status, expansion.Exact),
            checkedGrowth
                ? "The growth condition holds: g is a quotient of polynomials whose denominator stays positive, so it grows at most like a power of t."
                : "Assumed, not checked: the part of g beyond the terms you gave grows at most exponentially in t.",
            "Method: " + expansion.Provenance + ".",
        };
        return SymbolicResult.Evaluated(TermsExpression(expansion.Terms, large), Watson) with { Notes = notes };
    }

    // ---------------------------------------------------------------- laplacemethod

    // laplacemethod(g, h, t, a, b, t0, x [, n])
    private static SymbolicResult EvaluateLaplace(ExpressionNode expression)
    {
        if (expression is FunctionExpression { Name: "laplacemethod", Arguments: { Length: >= 3 } multiple } && multiple[2] is FunctionExpression { Name: "vector" })
            return EvaluateMultivariateLaplace(expression);
        if (!OdeOperations.TryCall(expression, "laplacemethod", Laplace, 7, 8, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (!TryName(args[2], "The integration variable", Laplace, out var t, out failure)) return failure!;
        if (!TryName(args[6], "The large parameter", Laplace, out var large, out failure)) return failure!;
        if (t == large) return SymbolicResult.Failed("The integration variable and the large parameter must be different names.", Laplace);
        if (!TryPolynomial(args[0], t, "g", Laplace, out var g, out failure)) return failure!;
        if (!TryPolynomial(args[1], t, "h", Laplace, out var h, out failure)) return failure!;
        if (!TryRational(args[3], "The lower limit", Laplace, out var a, out failure)) return failure!;
        if (!TryRational(args[4], "The upper limit", Laplace, out var b, out failure)) return failure!;
        if (!TryRational(args[5], "The position t0 of the maximum", Laplace, out var t0, out failure)) return failure!;
        var terms = 3;
        if (args.Length == 8 && !TryCount(args[7], "The number of terms", 1, 24, Laplace, out terms, out failure)) return failure!;
        if (b <= a) return SymbolicResult.Failed("refused: the interval is empty; the lower limit must be below the upper limit.", Laplace);

        // The separation radius only matters to the exact certificate, so a refusal is retried with smaller radii before it is reported.
        IntegralAsymptotics result = IntegralAsymptotics.Refuse("unsupported:separation-condition-not-certified");
        var delta = Rational.Zero;
        foreach (var divisor in new[] { 10, 100, 1000 })
        {
            delta = (b - a) / new Rational(divisor, 1);
            result = AsymptoticIntegrals.Laplace(g, h, a, b, t0, delta, terms);
            if (result.Value is not null || result.Refusal != "unsupported:separation-condition-not-certified") break;
        }
        if (result.Value is not { } value) return Refused(Laplace, result.Refusal!);

        var amplitude = value.Amplitude;
        var factor = value.Exponent == Rational.Zero ? null : CEx.Fn("exp", CEx.Mul(CEx.Rat(value.Exponent), CEx.Sym(large)));
        var answer = Times(factor, TermsExpression(amplitude.Terms, large));
        var notes = new List<string>
        {
            $"This is an asymptotic expansion as {large} tends to infinity, not an equality. After the terms shown the error is O({ScaleText(amplitude.Remainder, large)}) times the exponential factor.",
            StatusLine(amplitude.Status, amplitude.Exact),
            $"The exponential factor e^({large}·h(t0)) with h(t0) = {value.Exponent} is part of the answer.",
            $"The maximum of h on [{a}, {b}] at t0 = {t0} was confirmed by an exact check that h stays below h(t0) at distance {delta} or more from t0.",
            "Method: " + amplitude.Provenance + ".",
        };
        return SymbolicResult.Evaluated(answer, Laplace) with { Notes = notes };
    }

    // laplacemethod(g, h, vector(t1, ..., tn), vector(vector(a1, b1), ...), vector(t01, ..., t0n), x [, n])
    private static SymbolicResult EvaluateMultivariateLaplace(ExpressionNode expression)
    {
        const string Usage = "In several variables use laplacemethod(g, h, vector(t1, t2, ...), vector(vector(a1, b1), vector(a2, b2), ...), vector(t01, t02, ...), x), optionally followed by the number of terms.";
        if (!OdeOperations.TryCall(expression, "laplacemethod", Laplace, 6, 7, out var call, out _)) return SymbolicResult.Failed(Usage, Laplace);
        var args = call.Arguments;
        if (args[2] is not FunctionExpression { Name: "vector" } variableList || args[3] is not FunctionExpression { Name: "vector" } boxList || args[4] is not FunctionExpression { Name: "vector" } pointList)
            return SymbolicResult.Failed(Usage, Laplace);
        if (!TryName(args[5], "The large parameter", Laplace, out var large, out var failure)) return failure!;
        var variables = new List<string>();
        foreach (var item in variableList.Arguments)
        {
            if (!TryName(item, "Each integration variable", Laplace, out var name, out failure)) return failure!;
            if (variables.Contains(name, StringComparer.OrdinalIgnoreCase)) return SymbolicResult.Failed($"The integration variable {name} is listed twice.", Laplace);
            if (string.Equals(name, large, StringComparison.OrdinalIgnoreCase)) return SymbolicResult.Failed("The integration variables and the large parameter must be different names.", Laplace);
            variables.Add(name);
        }
        var n = variables.Count;
        if (n == 1) return SymbolicResult.Failed("For one variable use laplacemethod(g, h, t, a, b, t0, x).", Laplace);
        if (n > 3) return SymbolicResult.Failed("refused: Laplace's method in several variables handles two or three variables.", Laplace);
        if (boxList.Arguments.Length != n || pointList.Arguments.Length != n) return SymbolicResult.Failed($"Give one interval and one coordinate of t0 for each of the {n} variables.", Laplace);
        var box = new List<(Rational, Rational)>();
        foreach (var item in boxList.Arguments)
        {
            if (item is not FunctionExpression { Name: "vector", Arguments.Length: 2 } interval) return SymbolicResult.Failed("Write each interval as vector(a, b).", Laplace);
            if (!TryRational(interval.Arguments[0], "Each lower limit", Laplace, out var low, out failure)) return failure!;
            if (!TryRational(interval.Arguments[1], "Each upper limit", Laplace, out var high, out failure)) return failure!;
            box.Add((low, high));
        }
        var t0 = new List<Rational>();
        foreach (var item in pointList.Arguments)
        {
            if (!TryRational(item, "Each coordinate of t0", Laplace, out var value, out failure)) return failure!;
            t0.Add(value);
        }
        var terms = 3;
        if (args.Length == 7 && !TryCount(args[6], "The number of terms", 1, 8, Laplace, out terms, out failure)) return failure!;
        if (!TryPolynomialIn(args[0], variables, "g", out var g, out failure)) return failure!;
        if (!TryPolynomialIn(args[1], variables, "h", out var h, out failure)) return failure!;

        var result = MultivariateLaplace.Expand(g, h, variables, box, t0, terms);
        if (result.Amplitude is not { } amplitude) return Refused(Laplace, result.Refusal!);
        var factor = result.Exponent == Rational.Zero ? null : CEx.Fn("exp", CEx.Mul(CEx.Rat(result.Exponent), CEx.Sym(large)));
        var answer = Times(factor, TermsExpression(amplitude.Terms, large));
        var names = string.Join(", ", variables);
        var notes = new List<string>
        {
            $"This is an asymptotic expansion as {large} tends to infinity, not an equality. After the terms shown the error is O({ScaleText(amplitude.Remainder, large)}) times the exponential factor.",
            StatusLine(amplitude.Status, amplitude.Exact),
            $"The exponential factor e^({large}·h(t0)) with h(t0) = {result.Exponent} is part of the answer. The leading factor (2π/{large})^({n}/2)/√det(A) uses det(A) = {result.Determinant}, where A is minus the Hessian of h at t0.",
            $"The maximum at t0 = ({string.Join(", ", t0)}) in ({names}) was confirmed exactly: h is strictly concave on the cube of half-width {result.Radius} around t0, and h stays below h(t0) everywhere else in the box ({result.Boxes} boxes checked).",
            "Method: " + amplitude.Provenance + ".",
        };
        return SymbolicResult.Evaluated(answer, Laplace) with { Notes = notes };
    }

    /// <summary>A polynomial with rational coefficients in the listed variables and no other symbol.</summary>
    private static bool TryPolynomialIn(ExpressionNode node, IReadOnlyList<string> variables, string what, out SparsePolynomial polynomial, out SymbolicResult? failure)
    {
        failure = null;
        if (SparsePolynomial.TryFromExpression(node, out polynomial)
            && polynomial.Terms.Keys.SelectMany(static m => m.Exponents.Keys).All(name => variables.Contains(name, StringComparer.OrdinalIgnoreCase)))
            return true;
        failure = SymbolicResult.Failed($"{what} must be a polynomial in {string.Join(", ", variables)} with rational coefficients and no other symbol.", Laplace);
        return false;
    }

    // ---------------------------------------------------------------- statphase

    // statphase(g, phi, t, t0, x [, declared])
    private static SymbolicResult EvaluateStationaryPhase(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "statphase", StationaryPhase, 5, 6, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (!TryName(args[2], "The integration variable", StationaryPhase, out var t, out failure)) return failure!;
        if (!TryName(args[4], "The large parameter", StationaryPhase, out var large, out failure)) return failure!;
        if (t == large) return SymbolicResult.Failed("The integration variable and the large parameter must be different names.", StationaryPhase);
        if (!TryPolynomial(args[0], t, "g", StationaryPhase, out var g, out failure)) return failure!;
        if (!TryPolynomial(args[1], t, "phi", StationaryPhase, out var phi, out failure)) return failure!;
        if (!TryRational(args[3], "The stationary point t0", StationaryPhase, out var t0, out failure)) return failure!;
        var declared = false;
        if (args.Length == 6)
        {
            if (args[5] is not SymbolExpression { Name: "declared" }) return SymbolicResult.Failed("Use statphase(g, phi, t, t0, x, declared): the last argument is the word declared, which states that g is smooth with compact support and that t0 is the only critical point and there are no endpoints.", StationaryPhase);
            declared = true;
        }

        var result = AsymptoticIntegrals.StationaryPhase(g, phi, t0, new AsymptoticIntegrals.PhaseHypotheses(declared, declared));
        if (result.Value is not { } value) return Refused(StationaryPhase, result.Refusal!);

        var amplitude = value.Amplitude;
        var factor = value.Exponent == Rational.Zero ? null : CEx.Fn("exp", CEx.Mul(CEx.Mul(CEx.Sym("i"), CEx.Rat(value.Exponent)), CEx.Sym(large)));
        var answer = Times(factor, TermsExpression(amplitude.Terms, large));
        var notes = new List<string>
        {
            $"This is an asymptotic expansion as {large} tends to infinity, not an equality. After the terms shown the error is O({ScaleText(amplitude.Remainder, large)}) times the oscillating factor.",
            StatusLine(amplitude.Status, amplitude.Exact),
            declared
                ? "You declared that g is smooth with compact support and that t0 is the only critical point and there are no endpoints. These are not checked."
                : "Not declared: that g is smooth with compact support and that t0 is the only critical point with no endpoints. Without them the error term is formal; add declared as the last argument to state them.",
            "Method: " + amplitude.Provenance + ".",
        };
        if (!value.Oscillatory) notes.Add("The factor is not oscillatory.");
        return SymbolicResult.Evaluated(answer, StationaryPhase) with { Notes = notes };
    }

    // ---------------------------------------------------------------- saddlepoint

    // saddlepoint(g, f, z, x, start, end [, n])   with start and end written ray(a) (infinity along arg z = a*pi), point(re, im), or a real number
    private static SymbolicResult EvaluateSaddlePoint(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "saddlepoint", SaddlePoint, 6, 7, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (!TryName(args[2], "The contour variable", SaddlePoint, out var z, out failure)) return failure!;
        if (!TryName(args[3], "The large parameter", SaddlePoint, out var large, out failure)) return failure!;
        if (z == large) return SymbolicResult.Failed("The contour variable and the large parameter must be different names.", SaddlePoint);
        // A rational amplitude keeps its own path; anything else is read as s·P/D·∏(a_k·z + c_k)^{α_k}, or refused with the reason.
        SaddleAmplitudeForm amplitude;
        if (TryRationalFunction(args[0], z, out var numerator, out var denominator)) amplitude = new(numerator, denominator, [], Complex.One);
        else if (SaddleAmplitudeParser.TryParse(args[0], z, out amplitude) is { } amplitudeRefusal) return Refused(SaddlePoint, amplitudeRefusal);
        if (!TryPolynomial(args[1], z, "f", SaddlePoint, out var phase, out failure)) return failure!;
        if (!TryEnd(args[4], "The start of the contour", out var start, out failure)) return failure!;
        if (!TryEnd(args[5], "The end of the contour", out var end, out failure)) return failure!;
        var terms = 1;
        if (args.Length == 7 && !TryCount(args[6], "The number of terms", 1, 6, SaddlePoint, out terms, out failure)) return failure!;

        var result = AsymptoticIntegrals.SaddlePoint(phase, amplitude, start, end, terms);
        if (result.Refusal is not null) return Refused(SaddlePoint, result.Refusal);
        var dominant = result.Dominant.ToList();
        if (dominant.Count == 0) return SymbolicResult.Failed("refused: no saddle or end of the contour gives a dominant contribution.", SaddlePoint);

        ExpressionNode? answer = null;
        foreach (var contribution in dominant)
        {
            var series = SaddleSeries(contribution, large);
            var exponent = contribution.ExactExponent is { } exact ? ExactComplex(exact) : NumericComplex(contribution.Exponent);
            var factor = IsZero(exponent) ? null : CEx.Fn("exp", CEx.Mul(exponent, CEx.Sym(large)));
            var part = Times(factor, series);
            answer = answer is null ? part : CEx.Add(answer, part);
        }

        var notes = new List<string>
        {
            $"This is an asymptotic expansion as {large} tends to infinity, not an equality. Only the dominant contribution{(dominant.Count == 1 ? "" : "s")} are shown; every other contribution is exponentially smaller.",
            result.Numerical ? NumericalSaddleStatusLine : SaddleStatusLine(result.Status),
            "Saddle locations and coefficients are computed in double precision and shown as decimals, except where an exact leading term was found. They are numerical values, whatever the status says.",
        };
        notes.AddRange(result.Notes);
        notes.AddRange(result.Stokes.Where(static s => s.AffectsContour).Select(static _ => "A Stokes line affects this contour, so the decomposition depends on the direction of the large parameter."));
        if (result.Incomplete) notes.Add("The decomposition of the contour is incomplete, so the expansion is formal.");
        return SymbolicResult.Evaluated(answer!, SaddlePoint) with { Notes = notes };
    }

    private static ExpressionNode SaddleSeries(SaddleContribution contribution, string large)
    {
        ExpressionNode? sum = null;
        for (var k = 0; k < contribution.Coefficients.Count; k++)
        {
            var power = new AScale(contribution.LeadingPower - new Rational(k, 1), 0);
            ExpressionNode term = k == 0 && contribution.ExactLeading is { } exactLeading
                ? TermsExpression(exactLeading.Terms, large)
                : CEx.Mul(NumericComplex(contribution.Coefficients[k]), VariablePower(power, large));
            sum = sum is null ? term : CEx.Add(sum, term);
        }
        // A complex power x^(p + iq) is written x^p·e^(i·q·ln x).
        if (sum is not null && contribution.LeadingPowerImaginary != Rational.Zero)
            sum = CEx.Mul(CEx.Fn("exp", CEx.Mul(CEx.Mul(CEx.Rat(contribution.LeadingPowerImaginary), CEx.Sym("i")), CEx.Fn("ln", CEx.Sym(large)))), sum);
        return sum ?? CEx.Int(0);
    }

    private static bool TryEnd(ExpressionNode node, string what, out ContourEnd end, out SymbolicResult? failure)
    {
        failure = null;
        end = null!;
        if (node is FunctionExpression { Name: "ray", Arguments.Length: 1 } ray && CEx.TryRational(ray.Arguments[0], out var angle)) { end = new ContourEnd.AtInfinity(angle); return true; }
        if (node is FunctionExpression { Name: "point", Arguments.Length: 2 } point && CEx.TryRational(point.Arguments[0], out var re) && CEx.TryRational(point.Arguments[1], out var im)) { end = new ContourEnd.AtPoint(new ComplexRational(re, im)); return true; }
        if (CEx.TryRational(node, out var real)) { end = new ContourEnd.AtPoint(new ComplexRational(real, Rational.Zero)); return true; }
        failure = SymbolicResult.Failed($"{what} must be ray(a) for infinity along the direction a·π, point(re, im) for a finite point, or a real number.", SaddlePoint);
        return false;
    }

    // ---------------------------------------------------------------- eulermaclaurin

    // eulermaclaurin(f, k, n [, m])
    private static SymbolicResult EvaluateEulerMaclaurin(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "eulermaclaurin", EulerMaclaurin, 3, 4, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (!TryName(args[1], "The summation index", EulerMaclaurin, out var k, out failure)) return failure!;
        if (!TryName(args[2], "The upper limit", EulerMaclaurin, out var n, out failure)) return failure!;
        if (k == n) return SymbolicResult.Failed("The summation index and the upper limit must be different names.", EulerMaclaurin);
        var summand = PowerTerms(args[0], k);
        if (summand is null || summand.Count == 0)
            return SymbolicResult.Failed("Use eulermaclaurin(f, k, n) with f a sum of terms c*k^a, where c and a are rational numbers, such as k^2, 1/k^2 or sqrt(k).", EulerMaclaurin);

        var corrections = args.Length == 4 ? -1 : DefaultCorrections(summand);
        if (args.Length == 4 && !TryCount(args[3], "The number of corrections", 0, AsymptoticSums.MaximumCorrections, EulerMaclaurin, out corrections, out failure)) return failure!;

        var result = AsymptoticSums.EulerMaclaurin(summand, corrections, RegisteredBernoulliProvider.Instance);
        if (result.Refusal is not null) return Refused(EulerMaclaurin, result.Refusal);
        var expansion = result.Expansion!;

        var answer = TermsExpression(expansion.Terms, n);
        var notes = new List<string>
        {
            expansion.Exact
                ? $"The terms shown equal the sum from {k} = 1 to {n} exactly."
                : $"This is an asymptotic expansion as {n} tends to infinity of the sum from {k} = 1 to {n}, not an equality.",
            StatusLine(expansion.Status, expansion.Exact),
        };
        if (result.Constant is null)
        {
            answer = CEx.Add(answer, CEx.Sym("C"));
            notes.Add("The summation constant C is not evaluated: " + result.ConstantNote + ".");
        }
        else notes.Add("The summation constant is " + (result.ConstantNote.Contains("exact", StringComparison.Ordinal) ? "exact and included in the terms." : result.ConstantNote + "."));
        if (result.Bound is { } bound && !expansion.Exact)
            notes.Add($"Explicit error bound: the sum differs from the expression shown by at most {bound.Constant}·{ScaleText(bound.Scale, n)} for every {n} from {bound.ValidFrom} up.");
        notes.Add($"{corrections} Bernoulli correction{(corrections == 1 ? "" : "s")} used.");
        return SymbolicResult.Evaluated(answer, EulerMaclaurin) with { Notes = notes };
    }

    private static int DefaultCorrections(IReadOnlyList<PowerTerm> summand)
    {
        var needed = 2;
        foreach (var term in summand)
        {
            var alpha = Math.Floor(term.Exponent.ToDouble());
            var polynomial = term.Exponent.Denominator.IsOne && term.Exponent >= Rational.Zero;
            needed = Math.Max(needed, polynomial ? (int)alpha / 2 + 1 : (int)Math.Floor((alpha - 1) / 2) + 1);
        }
        return Math.Min(needed, AsymptoticSums.MaximumCorrections);
    }

    /// <summary>The summand as a list of c·k^α terms with equal powers merged, or null when it is not one.</summary>
    private static List<PowerTerm>? PowerTerms(ExpressionNode node, string k)
    {
        var raw = Collect(node, k);
        if (raw is null) return null;
        var merged = new List<PowerTerm>();
        foreach (var term in raw)
        {
            var index = merged.FindIndex(m => m.Exponent == term.Exponent);
            if (index >= 0) merged[index] = new PowerTerm(merged[index].Coefficient + term.Coefficient, term.Exponent);
            else merged.Add(term);
        }
        merged.RemoveAll(static m => m.Coefficient == Rational.Zero);
        return merged;
    }

    private static List<PowerTerm>? Collect(ExpressionNode node, string k)
    {
        if (CEx.TryRational(node, out var constant)) return [new(constant, Rational.Zero)];
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == k:
                return [new(Rational.One, Rational.One)];
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Collect(operand, k)?.Select(static t => new PowerTerm(-t.Coefficient, t.Exponent)).ToList();
            case BinaryExpression { Operator: "+" or "-" } sum:
            {
                var left = Collect(sum.Left, k);
                var right = Collect(sum.Right, k);
                if (left is null || right is null) return null;
                return [.. left, .. right.Select(t => sum.Operator == "+" ? t : new PowerTerm(-t.Coefficient, t.Exponent))];
            }
            case BinaryExpression { Operator: "*" } product:
            {
                var left = Collect(product.Left, k);
                var right = Collect(product.Right, k);
                if (left is null || right is null) return null;
                return [.. left.SelectMany(l => right.Select(r => new PowerTerm(l.Coefficient * r.Coefficient, l.Exponent + r.Exponent)))];
            }
            case BinaryExpression { Operator: "/" } quotient:
            {
                var top = Collect(quotient.Left, k);
                var bottom = Collect(quotient.Right, k);
                if (top is null || bottom is not [{ } single] || single.Coefficient == Rational.Zero) return null;
                return [.. top.Select(t => new PowerTerm(t.Coefficient / single.Coefficient, t.Exponent - single.Exponent))];
            }
            case BinaryExpression { Operator: "^", Left: var left, Right: var right } when CEx.TryRational(right, out var q):
                return Raise(Collect(left, k), q);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                return Raise(Collect(root.Arguments[0], k), new Rational(1, 2));
            default:
                return null;
        }
    }

    private static List<PowerTerm>? Raise(List<PowerTerm>? terms, Rational q)
    {
        if (terms is not [{ } single] || single.Coefficient == Rational.Zero) return null;
        if (single.Coefficient == Rational.One) return [new(Rational.One, single.Exponent * q)];
        if (q.Denominator.IsOne && BigInteger.Abs(q.Numerator) <= 64)
            return [new(CEx.IntegerPower(single.Coefficient, (int)q.Numerator), single.Exponent * q)];
        return null;
    }

    // ---------------------------------------------------------------- reporting

    private static string StatusLine(RemainderStatus status, bool exact) => exact && status == RemainderStatus.Bounded
        ? "Status: exact. There is no error term."
        : status switch
        {
            RemainderStatus.Bounded => "Status: bounded. The error has an explicit bound that holds from the stated starting value.",
            RemainderStatus.OProven => "Status: proven up to the stated order. The error is of that order with a constant that is not given.",
            RemainderStatus.Formal => "Status: formal. Nothing was proven about the error term.",
            _ => "Status: formal and divergent. The series does not converge, so only a truncated sum is meaningful and nothing was proven.",
        };

    private static string SaddleStatusLine(RemainderStatus status) => status == RemainderStatus.OProven
        ? "Status: proven up to the stated order. The deformation of the contour was recorded and checked again independently; the error is of the stated order with a constant that is not given."
        : "Status: formal. The deformation of the contour could not be fully certified, so nothing was proven about the error term.";

    private const string NumericalSaddleStatusLine =
        "Status: numerical. The amplitude has branch points, whose cuts and branches were found in double precision and are not certified, so nothing was proven about the error term.";

    /// <summary>An engine refusal as a calculator failure: the engine's reason, written as words.</summary>
    private static SymbolicResult Refused(string operation, string reason)
    {
        var text = reason;
        var prefix = "refused: ";
        if (text.StartsWith("provider-missing:", StringComparison.Ordinal)) { prefix = "provider missing: "; text = text["provider-missing:".Length..]; }
        else if (text.StartsWith("unsupported:", StringComparison.Ordinal)) text = text["unsupported:".Length..];
        else if (text.StartsWith("inconclusive:", StringComparison.Ordinal)) { prefix = "inconclusive: "; text = text["inconclusive:".Length..]; }
        var split = text.IndexOf(' ');
        var head = split < 0 ? text : text[..split];
        var tail = split < 0 ? "" : text[split..];
        return SymbolicResult.Failed(prefix + head.Replace('-', ' ') + tail, operation);
    }

    private static string ScaleText(AScale scale, string variable)
    {
        var parts = new List<string>();
        if (scale.A != Rational.Zero)
            parts.Add(scale.A == Rational.One ? variable : $"{variable}^({scale.A})");
        if (scale.B == 1) parts.Add($"ln {variable}");
        else if (scale.B != 0) parts.Add($"(ln {variable})^{scale.B}");
        return parts.Count == 0 ? "1" : string.Join(" ", parts);
    }

    // ---------------------------------------------------------------- expressions

    /// <summary>An exact constant written as an expression.</summary>
    internal static ExpressionNode ConstantExpression(AConst value) => TermsExpression([(AScale.One, value)], "_");

    private static ExpressionNode TermsExpression(IReadOnlyList<(AScale Scale, AConst Coefficient)> terms, string variable)
    {
        ExpressionNode? sum = null;
        foreach (var (scale, coefficient) in terms)
            foreach (var (rational, powers) in coefficient.Monomials)
            {
                var negative = rational < Rational.Zero;
                ExpressionNode term = CEx.Rat(negative ? -rational : rational);
                foreach (var (key, exponent) in powers.OrderBy(static p => p.Key, StringComparer.Ordinal)) term = CEx.Mul(term, ConstantFactor(key, exponent));
                term = CEx.Mul(term, VariablePower(scale, variable));
                sum = sum is null ? (negative ? CEx.Neg(term) : term) : (negative ? CEx.Sub(sum, term) : CEx.Add(sum, term));
            }
        return sum ?? CEx.Int(0);
    }

    private static ExpressionNode VariablePower(AScale scale, string variable)
    {
        ExpressionNode result = CEx.Int(1);
        if (scale.A != Rational.Zero) result = CEx.Mul(result, CEx.Pow(CEx.Sym(variable), CEx.Rat(scale.A)));
        if (scale.B != 0) result = CEx.Mul(result, CEx.Pow(CEx.Fn("ln", CEx.Sym(variable)), CEx.Int(scale.B)));
        return result;
    }

    private static ExpressionNode ConstantFactor(string key, Rational exponent)
    {
        switch (key)
        {
            case "pi": return CEx.Pow(CEx.Pi, CEx.Rat(exponent));
            case "e": return CEx.Pow(CEx.E, CEx.Rat(exponent));
            case "ph":
                if (exponent == new Rational(1, 2)) return CEx.Sym("i");
                if (exponent == new Rational(-1, 2)) return CEx.Neg(CEx.Sym("i"));
                return CEx.Fn("exp", CEx.Mul(CEx.Mul(CEx.Sym("i"), CEx.Pi), CEx.Rat(exponent)));
        }
        if (key[0] == 'p') return CEx.Pow(CEx.Rat(new Rational(BigInteger.Parse(key[1..], CultureInfo.InvariantCulture), BigInteger.One)), CEx.Rat(exponent));
        var parts = key[1..].Split('/');
        var argument = new Rational(BigInteger.Parse(parts[0], CultureInfo.InvariantCulture), BigInteger.Parse(parts[1], CultureInfo.InvariantCulture));
        return CEx.Pow(CEx.Fn("gamma", CEx.Rat(argument)), CEx.Rat(exponent));
    }

    private static ExpressionNode Times(ExpressionNode? factor, ExpressionNode body) => factor is null ? body : CEx.Mul(factor, body);

    private static bool IsZero(ExpressionNode node) => CEx.IsZero(node);

    private static ExpressionNode ExactComplex(ComplexRational value)
        => CEx.Add(CEx.Rat(value.Re), CEx.Mul(CEx.Rat(value.Im), CEx.Sym("i")));

    /// <summary>A double-precision complex number written as a decimal sum; twelve significant digits, with values below 1e-12 taken as zero.</summary>
    private static ExpressionNode NumericComplex(Complex value)
        => CEx.Add(Decimal(value.Real), CEx.Mul(Decimal(value.Imaginary), CEx.Sym("i")));

    private static ExpressionNode Decimal(double value)
    {
        if (!double.IsFinite(value)) throw new ArithmeticException("a coefficient is not a finite number");
        if (Math.Abs(value) < 1e-12) return CEx.Int(0);
        var digits = double.Parse(value.ToString("G12", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        return CEx.Literal(digits);
    }

    // ---------------------------------------------------------------- arguments

    private static bool TryName(ExpressionNode node, string what, string operation, out string name, out SymbolicResult? failure)
    {
        if (node is SymbolExpression symbol) { name = symbol.Name; failure = null; return true; }
        name = "";
        failure = SymbolicResult.Failed($"{what} must be a name.", operation);
        return false;
    }

    private static bool TryRational(ExpressionNode node, string what, string operation, out Rational value, out SymbolicResult? failure)
    {
        if (CEx.TryRational(node, out value)) { failure = null; return true; }
        failure = SymbolicResult.Failed($"{what} must be an exact rational number.", operation);
        return false;
    }

    private static bool TryCount(ExpressionNode node, string what, int min, int max, string operation, out int count, out SymbolicResult? failure)
    {
        count = 0;
        if (CEx.TryRational(node, out var value) && value.Denominator.IsOne && value.Numerator >= min && value.Numerator <= max) { count = (int)value.Numerator; failure = null; return true; }
        failure = SymbolicResult.Failed($"{what} must be a whole number from {min} to {max}.", operation);
        return false;
    }

    private static bool TryPolynomial(ExpressionNode node, string variable, string what, string operation, out RPoly polynomial, out SymbolicResult? failure)
    {
        if (RPoly.TryParse(node, variable, out polynomial)) { failure = null; return true; }
        failure = SymbolicResult.Failed($"{what} must be a polynomial in {variable} with rational coefficients.", operation);
        return false;
    }

    /// <summary>A polynomial, or a quotient of two polynomials, in the variable.</summary>
    private static bool TryRationalFunction(ExpressionNode node, string variable, out RPoly numerator, out RPoly denominator)
    {
        denominator = RPoly.One;
        if (node is BinaryExpression { Operator: "/" } quotient && RPoly.TryParse(quotient.Left, variable, out var top) && RPoly.TryParse(quotient.Right, variable, out var bottom) && !bottom.IsZero)
        {
            numerator = top;
            denominator = bottom;
            return true;
        }
        // a polynomial to a negative whole power, such as (1+t)^(-1), is the same quotient written another way
        if (node is BinaryExpression { Operator: "^" } power && CEx.TryRational(power.Right, out var exponent) && exponent.Denominator.IsOne
            && exponent.Numerator.Sign < 0 && exponent.Numerator >= -RPoly.MaxParsedDegree && RPoly.TryParse(power.Left, variable, out var inner) && !inner.IsZero)
        {
            numerator = RPoly.One;
            denominator = inner.Pow((int)-exponent.Numerator);
            return true;
        }
        return RPoly.TryParse(node, variable, out numerator);
    }

    private static Rational[] Pad(RPoly polynomial, int length) => Enumerable.Range(0, length).Select(i => polynomial[i]).ToArray();
}
