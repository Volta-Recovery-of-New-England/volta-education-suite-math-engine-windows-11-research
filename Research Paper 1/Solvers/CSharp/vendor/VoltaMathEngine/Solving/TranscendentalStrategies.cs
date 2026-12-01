using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>Helpers shared by strategies that isolate one special term and reduce the rest to a polynomial.</summary>
internal static class Isolation
{
    internal sealed record Single(ExpressionNode Body, Rational Coefficient, SparsePolynomial Rest);

    /// <summary>The equation f = 0 as c * body + rest = 0 with exactly one special body, or null.</summary>
    internal static Single? One(ExpressionNode f, Func<ExpressionNode, bool> isSpecial)
    {
        var split = EquationSolver.Decompose(f, isSpecial);
        if (split is not { } parts || parts.Specials.Count != 1) return null;
        return new(parts.Specials[0].Body, parts.Specials[0].Coefficient, parts.Remainder);
    }

    internal static bool OnlyUnknown(SparsePolynomial polynomial, string variable)
        => polynomial.Terms.Keys.All(m => m.Exponents.Keys.All(name => name == variable));

    internal static bool IsConstant(SparsePolynomial polynomial)
        => polynomial.IsZero || (polynomial.Terms.Count == 1 && polynomial.Terms.Keys.Single().Exponents.Count == 0);

    internal static Rational ConstantOf(SparsePolynomial polynomial) => polynomial.IsZero ? Rational.Zero : polynomial.Terms.Values.Single();

    internal static bool TryInteger(Rational value, out int integer)
    {
        integer = 0;
        if (!value.Denominator.IsOne || BigInteger.Abs(value.Numerator) > 1000) return false;
        integer = (int)value.Numerator;
        return true;
    }

    /// <summary>The rational power of a rational base, for small integer exponents.</summary>
    internal static Rational? Power(Rational baseValue, int exponent)
    {
        if (Math.Abs(exponent) > 64) return null;
        var result = Rational.One;
        for (var i = 0; i < Math.Abs(exponent); i++) result *= baseValue;
        if (exponent < 0) { if (result == Rational.Zero) return null; result = Rational.One / result; }
        return result;
    }

    /// <summary>The integer m with base^m equal to value, or null.</summary>
    internal static int? ExactLogarithm(Rational baseValue, Rational value)
    {
        for (var m = -64; m <= 64; m++)
            if (Power(baseValue, m) is { } p && p == value) return m;
        return null;
    }
}

/// <summary>|A| + ... = B: split on the sign of the argument, solve each branch, keep the candidates that satisfy the original.</summary>
internal sealed class AbsoluteValueStrategy : ISolveStrategy
{
    public string Id => "absolute-value";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("absolute value in the complex domain is not supported");
        var f = Sub(left, right);
        var split = Isolation.One(f, static n => n is FunctionExpression { Name: "abs", Arguments.Length: 1 });
        if (split is null) return new Declined("not a single absolute value plus a polynomial");
        var argument = ((FunctionExpression)split.Body).Arguments[0];
        if (!TryPolynomial(argument, out var a) || !Isolation.OnlyUnknown(a, variable) || !Isolation.OnlyUnknown(split.Rest, variable))
            return new Declined("the argument or the rest is not a polynomial in the unknown");

        var b = split.Rest.Scale(-Rational.One / split.Coefficient);
        var positive = a.Subtract(b);
        var negative = a.Add(b);
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("isolate-absolute-value", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                Equation(Fn("abs", a.ToExpression()), b.ToExpression()), "Moved everything except the absolute value to the other side."),
            EquationSolver.Step("split-on-sign", SolverTransformationKind.AbsoluteValueBranchSplit, Equation(Fn("abs", a.ToExpression()), b.ToExpression()),
                Equation(a.ToExpression(), b.ToExpression()), "Solved the case where the argument is not negative and the case where it is negative.")
        };
        var candidates = new List<Candidate>();
        foreach (var branch in new[] { positive, negative })
        {
            if (branch.IsZero)
            {
                var holds = new BinaryExpression("or",
                    new BinaryExpression("and", new BinaryExpression(">=", a.ToExpression(), Int(0)), new BinaryExpression("==", positive.ToExpression(), Int(0))),
                    new BinaryExpression("and", new BinaryExpression("<=", a.ToExpression(), Int(0)), new BinaryExpression("==", negative.ToExpression(), Int(0))));
                return new Produced(InequalitySolver.Reroute(request, Id, steps, holds));
            }
            if (branch.DegreeIn(variable) < 1) continue;
            var outcome = PolynomialSolutions.Candidates(branch, variable, request, Equation(a.ToExpression(), b.ToExpression()));
            if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
            candidates.AddRange(outcome.Candidates.Select(static c => c with { Trusted = false }));
        }
        return new Produced(EquationSolver.Finite(request, Id, steps, candidates));
    }
}

/// <summary>One radical term: isolate it, raise both sides to its index, solve the polynomial, and discard the extraneous candidates.</summary>
internal sealed class RadicalStrategy : ISolveStrategy
{
    public string Id => "radical";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("radicals in the complex domain are not supported");
        var f = Sub(left, right);
        var split = Isolation.One(f, static n => n is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } or FunctionExpression { Name: "root", Arguments.Length: 2 });
        if (split is null) return new Declined("not a single radical plus a polynomial");
        var radical = (FunctionExpression)split.Body;
        var index = 2;
        ExpressionNode argument = radical.Arguments[0];
        if (radical.Name == "root")
        {
            if (radical.Arguments[0] is not LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } || !int.TryParse(text, out index) || index < 2 || index > 8)
                return new Declined("the root index is not a small integer");
            argument = radical.Arguments[1];
        }
        if (!TryPolynomial(argument, out var a) || !Isolation.OnlyUnknown(a, variable) || !Isolation.OnlyUnknown(split.Rest, variable))
            return new Declined("the radicand or the rest is not a polynomial in the unknown");

        var b = split.Rest.Scale(-Rational.One / split.Coefficient);
        var powered = a.Subtract(b.Power(index));
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("isolate-radical", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                Equation(radical, b.ToExpression()), "Moved everything except the radical to the other side."),
            EquationSolver.Step("raise-to-index", SolverTransformationKind.SquaringBothSides, Equation(radical, b.ToExpression()),
                Equation(a.ToExpression(), b.Power(index).ToExpression()), "Raising both sides to the index can add values that do not satisfy the original.")
        };
        if (powered.IsZero)
        {
            if (index != 2) return new Declined("the powered equation holds for a whole range and the index is not two");
            var holds = new BinaryExpression("and", new BinaryExpression(">=", a.ToExpression(), Int(0)), new BinaryExpression(">=", b.ToExpression(), Int(0)));
            return new Produced(InequalitySolver.Reroute(request, Id, steps, holds));
        }
        if (powered.DegreeIn(variable) < 1) return new Produced(EquationSolver.Finite(request, Id, steps, []));
        var outcome = PolynomialSolutions.Candidates(powered, variable, request, steps[^1].After);
        if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
        return new Produced(EquationSolver.Finite(request, Id, steps, outcome.Candidates.Select(static c => c with { Trusted = false })));
    }
}

/// <summary>Logarithmic equations in one base: combine into one polynomial relation, then check every candidate against the domain.</summary>
internal sealed class LogarithmicStrategy : ISolveStrategy
{
    public string Id => "logarithmic";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("logarithms in the complex domain are not supported");
        var f = Sub(left, right);
        var split = EquationSolver.Decompose(f, static n => n is FunctionExpression { Name: "log" or "ln" or "log2" or "log10", Arguments.Length: 1 } or FunctionExpression { Name: "log", Arguments.Length: 2 });
        if (split is not { } parts || parts.Specials.Count == 0) return new Declined("no logarithm of the unknown");
        if (!Isolation.IsConstant(parts.Remainder)) return new Declined("the terms outside the logarithms depend on the unknown");

        Rational? baseValue = null;
        var natural = true;
        var terms = new List<(int Coefficient, SparsePolynomial Argument)>();
        foreach (var (coefficient, body) in parts.Specials)
        {
            var function = (FunctionExpression)body;
            var (functionBase, argument) = SolverSupport.LogarithmParts(function, variable);
            if (functionBase is not null)
            {
                if (EquationSolver.ConstantValue(functionBase) is not { } b || b <= Rational.Zero || b == Rational.One) return new Declined("the logarithm base is not a positive rational other than one");
                if (natural && terms.Count > 0 || baseValue is { } other && other != b) return new Declined("the logarithms use different bases");
                baseValue = b; natural = false;
            }
            else if (!natural) return new Declined("the logarithms use different bases");
            if (!Isolation.TryInteger(coefficient, out var integer) || integer == 0) return new Declined("a logarithm coefficient is not a small integer");
            if (!TryPolynomial(argument, out var polynomial) || !Isolation.OnlyUnknown(polynomial, variable)) return new Declined("a logarithm argument is not a polynomial in the unknown");
            terms.Add((integer, polynomial));
        }

        var t = -Isolation.ConstantOf(parts.Remainder);
        Rational? rhs = natural ? (t == Rational.Zero ? Rational.One : null)
            : (Isolation.TryInteger(t, out var power) ? Isolation.Power(baseValue!.Value, power) : null);

        var steps = new List<SolveStep>();
        SparsePolynomial relation;
        if (rhs is { } rhsValue)
        {
            var numerator = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One);
            var denominator = SparsePolynomial.FromTerm(new PolynomialMonomial(), rhsValue);
            foreach (var (coefficient, argument) in terms)
            {
                if (Math.Abs(coefficient) > 8) return new Declined("a logarithm coefficient is too large to combine");
                if (coefficient > 0) numerator = numerator.Multiply(argument.Power(coefficient));
                else denominator = denominator.Multiply(argument.Power(-coefficient));
            }
            relation = numerator.Subtract(denominator);
        }
        else
        {
            if (terms.Count != 1) return new Declined("the right side is not a rational power of the base");
            // log(A) = t / c with an irrational A = e^(t/c) or b^(t/c): solvable when A is linear.
            var (coefficient, argument) = terms[0];
            if (argument.DegreeIn(variable) != 1) return new Declined("the argument is not linear");
            var target = t / new Rational(coefficient, 1);
            ExpressionNode image = natural ? Pow(Sym("e"), Num(target)) : Pow(Num(baseValue!.Value), Num(target));
            var slope = argument.CoefficientOf(variable, 1);
            var intercept = argument.CoefficientOf(variable, 0);
            var constantSlope = Isolation.ConstantOf(slope);
            var constantIntercept = Isolation.ConstantOf(intercept);
            var shifted = constantIntercept == Rational.Zero ? image : Sub(image, Num(constantIntercept));
            var value = constantSlope == Rational.One ? shifted : Div(shifted, Num(constantSlope));
            var approximation = Number(value, new Dictionary<string, ExpressionNode>());
            steps.Add(EquationSolver.Step("exponentiate", SolverTransformationKind.LogarithmicOrExponentialTransform, Equation(left, right),
                Equation(argument.ToExpression(), image), "Rewriting the logarithm as a power can change the domain."));
            return new Produced(EquationSolver.Finite(request, Id, steps, [new Candidate(value, 1, approximation)]));
        }
        steps.Add(EquationSolver.Step("combine-logarithms", SolverTransformationKind.LogarithmicOrExponentialTransform, Equation(left, right),
            Equation(relation.ToExpression(), Int(0)), "Combining logarithms into one polynomial relation can add values outside the domain."));
        if (relation.IsZero)
        {
            var domain = terms.Select(static t => (ExpressionNode)new BinaryExpression(">", t.Argument.ToExpression(), Int(0))).Aggregate(static (x, y) => new BinaryExpression("and", x, y));
            return new Produced(InequalitySolver.Reroute(request, Id, steps, domain));
        }
        if (relation.DegreeIn(variable) < 1) return new Produced(EquationSolver.Finite(request, Id, steps, []));
        var outcome = PolynomialSolutions.Candidates(relation, variable, request, steps[0].After);
        if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
        return new Produced(EquationSolver.Finite(request, Id, steps, outcome.Candidates.Select(static c => c with { Trusted = false })));
    }
}

/// <summary>Equations in powers of one base: a single power, or powers of a common linear exponent that form a polynomial in that one power.</summary>
internal sealed class ExponentialStrategy : ISolveStrategy
{
    public string Id => "exponential";

    private static bool TryPower(ExpressionNode body, string variable, out Rational? baseValue, out ExpressionNode exponent)
    {
        baseValue = null; exponent = body;
        switch (body)
        {
            case FunctionExpression { Name: "exp", Arguments: [var argument] } when Mentions(argument, variable):
                exponent = argument; return true;
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" } or NamedConstantExpression { Name: "e" }, Right: var power } when Mentions(power, variable):
                exponent = power; return true;
            case BinaryExpression { Operator: "^", Left: var b, Right: var power } when Mentions(power, variable) && EquationSolver.ConstantValue(b) is { } value && value > Rational.Zero && value != Rational.One:
                baseValue = value; exponent = power; return true;
            default:
                return false;
        }
    }

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("exponentials in the complex domain are not supported");
        var f = Sub(left, right);
        var split = EquationSolver.Decompose(f, body => TryPower(body, variable, out _, out _));
        if (split is not { } parts || parts.Specials.Count == 0) return new Declined("no power with the unknown in the exponent");
        if (!Isolation.IsConstant(parts.Remainder)) return new Declined("the terms outside the powers depend on the unknown");

        Rational? baseValue = null;
        var natural = true;
        var raw = new List<(Rational Coefficient, Rational? Base, SparsePolynomial Exponent)>();
        foreach (var (coefficient, body) in parts.Specials)
        {
            TryPower(body, variable, out var b, out var exponent);
            if (!TryPolynomial(exponent, out var polynomial) || !Isolation.OnlyUnknown(polynomial, variable)) return new Declined("an exponent is not a polynomial in the unknown");
            raw.Add((coefficient, b, polynomial));
        }
        if (raw.Any(static r => r.Base is null) && raw.Any(static r => r.Base is not null)) return new Declined("the powers mix e with a rational base");
        natural = raw[0].Base is null;
        var terms = new List<(Rational Coefficient, SparsePolynomial Exponent)>();
        if (natural) terms.AddRange(raw.Select(static r => (r.Coefficient, r.Exponent)));
        else
        {
            // Bases that are integer powers of the smallest base are rewritten in it: 4^x becomes 2^(2x).
            baseValue = raw.Min(static r => r.Base!.Value);
            foreach (var (coefficient, b, exponent) in raw)
            {
                if (Isolation.ExactLogarithm(baseValue.Value, b!.Value) is not { } k || k < 1) return new Declined("the powers use bases that are not powers of one base");
                terms.Add((coefficient, exponent.Scale(new Rational(k, 1))));
            }
        }


        // All exponents must be integer multiples of one common exponent h, so the powers are integer powers of b^h.
        var h = terms.Select(static t => t.Exponent).Aggregate(static (a, b) => MinimalPositiveMultiple(a, b) ?? a);
        var multipliers = new List<int>();
        foreach (var (_, exponent) in terms)
        {
            var ratio = RatioOf(exponent, h);
            if (ratio is not { } r || !Isolation.TryInteger(r, out var m) || m < 1 || m > 8) return new Declined("the exponents are not small multiples of one exponent");
            multipliers.Add(m);
        }
        var substitute = FreshName(request);
        var polynomialInT = SparsePolynomial.FromTerm(new PolynomialMonomial(), Isolation.ConstantOf(parts.Remainder));
        for (var i = 0; i < terms.Count; i++)
            polynomialInT = polynomialInT.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [substitute] = multipliers[i] }), terms[i].Coefficient));

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("substitute-power", SolverTransformationKind.LogarithmicOrExponentialTransform, Equation(left, right),
                Equation(polynomialInT.ToExpression(), Int(0)),
                $"Let {substitute} = {VoltaMathEngine.Ui.ReadableMathFormatter.Format(Pow(natural ? Sym("e") : Num(baseValue!.Value), h.ToExpression()))}, so the repeated power becomes a single unknown; taking its logarithm afterwards can change the domain.")
        };
        var rejected = new List<RejectedCandidate>();
        var candidates = new List<Candidate>();
        if (polynomialInT.DegreeIn(substitute) < 1)
            return polynomialInT.IsZero ? new Declined("the powers cancel completely") : new Produced(EquationSolver.Finite(request, Id, steps, []));
        var analysis = PolynomialRealRoots.Analyze(polynomialInT, substitute, request.Profile);
        foreach (var root in analysis.Roots)
        {
            if (root.Rational is not { } t)
                return new Declined("a root of the power polynomial is irrational");
            if (t <= Rational.Zero)
            {
                rejected.Add(new(Num(t), RejectionReason.OutsideDomain, "A positive base raised to a real power is never zero or negative."));
                continue;
            }
            // b^h = t  ->  h = log_b(t)
            var exact = natural ? (t == Rational.One ? 0 : (int?)null) : Isolation.ExactLogarithm(baseValue!.Value, t);
            ExpressionNode target = exact is { } m2 ? Int(m2)
                : natural ? Fn("ln", Num(t)) : Div(Fn("ln", Num(t)), Fn("ln", Num(baseValue!.Value)));
            var equation = h.Subtract(exact is { } m3 ? SparsePolynomial.FromTerm(new PolynomialMonomial(), new Rational(m3, 1)) : SparsePolynomial.Zero);
            if (exact is not null)
            {
                if (equation.DegreeIn(variable) < 1) { if (equation.IsZero) return new Declined("the power is constant"); continue; }
                var outcome = PolynomialSolutions.Candidates(equation, variable, request, Equation(h.ToExpression(), target));
                if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
                candidates.AddRange(outcome.Candidates.Select(static c => c with { Trusted = false }));
            }
            else
            {
                if (h.DegreeIn(variable) != 1) return new Declined("the exponent is not linear and the logarithm is irrational");
                var slope = Isolation.ConstantOf(h.CoefficientOf(variable, 1));
                var intercept = Isolation.ConstantOf(h.CoefficientOf(variable, 0));
                var shifted = intercept == Rational.Zero ? target : Sub(target, Num(intercept));
                var value = slope == Rational.One ? shifted : Div(shifted, Num(slope));
                candidates.Add(new Candidate(value, 1, Number(value, new Dictionary<string, ExpressionNode>())));
            }
        }
        return new Produced(EquationSolver.Finite(request, Id, steps, candidates, rejected));
    }

    private static string FreshName(SolverRequest request)
    {
        var taken = Symbols(request.Relation).ToHashSet(StringComparer.Ordinal);
        foreach (var name in new[] { "t", "u", "w", "s" }) if (!taken.Contains(name)) return name;
        for (var i = 1; ; i++) if (!taken.Contains("t" + i)) return "t" + i;
    }

    /// <summary>The exponent that divides both, taken as the one with the smaller leading magnitude when the other is an integer multiple of it.</summary>
    private static SparsePolynomial? MinimalPositiveMultiple(SparsePolynomial a, SparsePolynomial b)
    {
        if (RatioOf(a, b) is { } ab && ab.Numerator.Sign > 0 && ab.Denominator.IsOne) return b;
        if (RatioOf(b, a) is { } ba && ba.Numerator.Sign > 0 && ba.Denominator.IsOne) return a;
        return null;
    }

    private static Rational? RatioOf(SparsePolynomial numerator, SparsePolynomial denominator)
    {
        if (denominator.IsZero) return null;
        var lead = denominator.LeadingTerm!.Value;
        var matching = numerator.Terms.FirstOrDefault(pair => pair.Key.Equals(lead.Key));
        if (matching.Key is null) return null;
        var ratio = matching.Value / lead.Value;
        return numerator.Subtract(denominator.Scale(ratio)).IsZero ? ratio : null;
    }
}
