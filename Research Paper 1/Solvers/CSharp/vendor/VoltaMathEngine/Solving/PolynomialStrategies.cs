using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>Closed forms for the roots of a quadratic with rational coefficients, with the square factor taken out of the radicand.</summary>
internal static class QuadraticClosedForm
{
    internal sealed record Pair(ExpressionNode Plus, ExpressionNode Minus, bool Real, double? PlusApproximation, double? MinusApproximation, Rational? RationalPlus, Rational? RationalMinus);

    /// <summary>Roots of a*x^2 + b*x + c, or null when the radicand is too large to factor within the trial-division limit.</summary>
    internal static Pair? Roots(Rational a, Rational b, Rational c)
    {
        var discriminant = b * b - new Rational(4, 1) * a * c;
        var twoA = new Rational(2, 1) * a;
        var center = -b / twoA;
        var scaled = discriminant.Numerator * discriminant.Denominator;
        var negative = scaled.Sign < 0;
        if (scaled.IsZero) return new(Num(center), Num(center), true, RealRoot.ToDouble(center), RealRoot.ToDouble(center), center, center);
        if (!TrySquareFree(scaled, out var square, out var free)) return null;
        var root = AbsRational(new Rational(square, discriminant.Denominator) / twoA);
        if (free.IsOne && !negative)
        {
            var plus = center + root;
            var minus = center - root;
            return new(Num(plus), Num(minus), true, RealRoot.ToDouble(plus), RealRoot.ToDouble(minus), plus, minus);
        }
        ExpressionNode radical = free.IsOne ? Int(1) : Fn("sqrt", LiteralExpression.Integer(free));
        ExpressionNode surd = negative ? (free.IsOne ? Sym("i") : Mul(Sym("i"), radical)) : radical;
        var common = BigInteger.One;
        if (center != Rational.Zero || root.Denominator != BigInteger.One) common = center == Rational.Zero ? root.Denominator : center.Denominator * root.Denominator / BigInteger.GreatestCommonDivisor(center.Denominator, root.Denominator);
        var scale = new Rational(common, BigInteger.One);
        var numeratorRoot = root * scale;
        var term = numeratorRoot == Rational.One ? surd : Mul(Num(numeratorRoot), surd);
        ExpressionNode Over(ExpressionNode top) => common.IsOne ? top : Div(top, LiteralExpression.Integer(common));
        ExpressionNode PlusExpr() => Over(center == Rational.Zero ? term : Add(Num(center * scale), term));
        ExpressionNode MinusExpr() => center == Rational.Zero ? (common.IsOne ? Neg(term) : Over(Neg(term))) : Over(Sub(Num(center * scale), term));
        if (negative) return new(PlusExpr(), MinusExpr(), false, null, null, null, null);
        var magnitude = RealRoot.ToDouble(root) * Math.Sqrt((double)free);
        return new(PlusExpr(), MinusExpr(), true, RealRoot.ToDouble(center) + magnitude, RealRoot.ToDouble(center) - magnitude, null, null);
    }

    private static Rational AbsRational(Rational value) => value.Numerator.Sign < 0 ? -value : value;
}

internal static class PolynomialSolutions
{
    internal sealed record Outcome(List<Candidate> Candidates, List<SolveStep> Steps, string? MissingProvider);

    /// <summary>Candidates for the roots of a univariate polynomial in the requested domain, from exact arithmetic only.</summary>
    internal static Outcome Candidates(SparsePolynomial polynomial, string variable, SolverRequest request, ExpressionNode before)
    {
        var steps = new List<SolveStep>();
        var candidates = new List<Candidate>();
        var analysis = PolynomialRealRoots.Analyze(polynomial, variable, request.Profile);
        steps.AddRange(WorkingSteps(polynomial, variable, before, analysis));
        foreach (var root in analysis.Roots) candidates.Add(RootCandidate(root));

        if (request.Domain == SolveDomain.Real) return new(candidates, steps, null);

        var missing = polynomial.DegreeIn(variable) - analysis.TotalMultiplicity;
        if (missing == 0) return new(candidates, steps, null);
        // Remaining roots are complex. Exact closed forms exist for quadratic factors; anything larger needs the numerical engine.
        foreach (var (part, multiplicity) in PolynomialRealRoots.SquareFreeDecomposition(polynomial, variable))
        {
            var remaining = part;
            foreach (var rational in analysis.Roots.Where(r => r.Rational is not null && r.Multiplicity == multiplicity).Select(r => r.Rational!.Value))
                if (PolynomialRealRoots.Evaluate(remaining, variable, rational) == Rational.Zero)
                    remaining = remaining.DivideBy(PolynomialRealRoots.FromCoefficients([Rational.One, -rational], variable), variable).Quotient;
            var degree = remaining.DegreeIn(variable);
            if (degree < 1) continue;
            var realHere = PolynomialRealRoots.Analyze(remaining, variable, request.Profile).TotalMultiplicity;
            if (realHere == degree) continue;
            if (degree != 2) return new(candidates, steps, SolverProviders.NumericalRootMethods);
            var coefficients = remaining.CoefficientList(variable);
            var pair = QuadraticClosedForm.Roots(coefficients[0], coefficients[1], coefficients[2]);
            if (pair is null) return new(candidates, steps, SolverProviders.NumericalRootMethods);
            candidates.Add(new(pair.Plus, multiplicity, null, null, null, true));
            candidates.Add(new(pair.Minus, multiplicity, null, null, null, true));
        }
        return new(candidates, steps, null);
    }

    /// <summary>The derivation a reader would write: collect terms, then factor or apply the quadratic formula, then read off the roots.</summary>
    private static List<SolveStep> WorkingSteps(SparsePolynomial polynomial, string variable, ExpressionNode before, RealRootAnalysis analysis)
    {
        var steps = new List<SolveStep>();
        var standard = Equation(polynomial.ToDisplayExpression(), Int(0));
        var degree = polynomial.DegreeIn(variable);
        var coefficients = polynomial.CoefficientList(variable);
        var current = before;
        if (before.CanonicalForm != standard.CanonicalForm)
        {
            steps.Add(EquationSolver.Step("collect-terms", SolverTransformationKind.EquivalencePreserving, before, standard,
                "Moved every term to one side and collected like terms."));
            current = standard;
        }
        if (degree == 1 && analysis.Roots.Length == 1 && analysis.Roots[0].Rational is { } only)
        {
            steps.Add(EquationSolver.Step("isolate-unknown", SolverTransformationKind.EquivalencePreserving, current, Equation(Sym(variable), Num(only)),
                "Divided both sides by the coefficient of " + variable + "."));
            return steps;
        }
        if (degree >= 2 && analysis.Roots.Length > 0 && analysis.Roots.All(static r => r.Rational is not null) && analysis.TotalMultiplicity == degree)
        {
            ExpressionNode product = Int(1);
            foreach (var root in analysis.Roots)
            {
                ExpressionNode factor = root.Rational!.Value == Rational.Zero ? Sym(variable) : Sub(Sym(variable), Num(root.Rational.Value));
                if (root.Multiplicity > 1) factor = Pow(factor, Int(root.Multiplicity));
                product = product is LiteralExpression ? factor : Mul(product, factor);
            }
            var lead = coefficients[0];
            if (lead != Rational.One) product = Mul(Num(lead), product);
            steps.Add(EquationSolver.Step("factor", SolverTransformationKind.EquivalencePreserving, current, Equation(product, Int(0)),
                "Factored the polynomial; a product is zero only when a factor is zero."));
            return steps;
        }
        if (degree == 2)
        {
            var (a, b, c) = (coefficients[0], coefficients[1], coefficients[2]);
            var discriminant = b * b - new Rational(4, 1) * a * c;
            steps.Add(EquationSolver.Step("quadratic-formula", SolverTransformationKind.EquivalencePreserving, current,
                QuadraticSolutions(variable, a, b, c),
                $"Quadratic formula with a = {Plain(a)}, b = {Plain(b)}, c = {Plain(c)}; the discriminant b^2 - 4ac is {Plain(discriminant)}."));
            return steps;
        }
        if (analysis.Roots.Any(static r => r.Rational is not null))
        {
            var remaining = polynomial;
            ExpressionNode product = Int(1);
            foreach (var root in analysis.Roots.Where(static r => r.Rational is not null))
            {
                var rational = root.Rational!.Value;
                var linear = PolynomialRealRoots.FromCoefficients([Rational.One, -rational], variable);
                for (var count = 0; count < root.Multiplicity && PolynomialRealRoots.Evaluate(remaining, variable, rational) == Rational.Zero; count++)
                    remaining = remaining.DivideBy(linear, variable).Quotient;
                ExpressionNode factor = rational == Rational.Zero ? Sym(variable) : Sub(Sym(variable), Num(rational));
                if (root.Multiplicity > 1) factor = Pow(factor, Int(root.Multiplicity));
                product = product is LiteralExpression ? factor : Mul(product, factor);
            }
            var rest = remaining.DegreeIn(variable) >= 1 ? new BinaryExpression("*", product, remaining.ToDisplayExpression()) : product;
            steps.Add(EquationSolver.Step("factor", SolverTransformationKind.EquivalencePreserving, current, Equation(rest, Int(0)),
                "Factored out the rational roots; a product is zero only when a factor is zero."));
            if (remaining.DegreeIn(variable) == 2)
            {
                var q = remaining.CoefficientList(variable);
                var disc = q[1] * q[1] - new Rational(4, 1) * q[0] * q[2];
                steps.Add(EquationSolver.Step("quadratic-formula", SolverTransformationKind.EquivalencePreserving, Equation(rest, Int(0)), QuadraticSolutions(variable, q[0], q[1], q[2]),
                    $"Quadratic formula on the remaining factor with a = {Plain(q[0])}, b = {Plain(q[1])}, c = {Plain(q[2])}; the discriminant is {Plain(disc)}."));
            }
            return steps;
        }
        steps.Add(EquationSolver.Step("exact-real-roots", SolverTransformationKind.EquivalencePreserving, current, standard,
            "Factored out rational roots, split repeated factors, then isolated the remaining real roots exactly."));
        return steps;
    }

    /// <summary>The two solutions of a x^2 + b x + c = 0 with the square factor taken out of the radicand, falling back to the raw formula when the radicand cannot be factored.</summary>
    private static ExpressionNode QuadraticSolutions(string variable, Rational a, Rational b, Rational c)
    {
        if (QuadraticClosedForm.Roots(a, b, c) is { } pair)
            return new BinaryExpression("or", Equation(Sym(variable), pair.Plus), Equation(Sym(variable), pair.Minus));
        var discriminant = b * b - new Rational(4, 1) * a * c;
        var root = Fn("sqrt", Num(discriminant));
        var twoA = Num(new Rational(2, 1) * a);
        ExpressionNode Side(Func<ExpressionNode, ExpressionNode, ExpressionNode> sign) => Equation(Sym(variable), Div(sign(Num(-b), root), twoA));
        return new BinaryExpression("or", Side(Add), Side(Sub));
    }

    private static string Plain(Rational value) => VoltaMathEngine.Ui.ReadableMathFormatter.Format(Num(value));

    internal static Candidate RootCandidate(RealRoot root)
    {
        if (root.Rational is { } rational) return new(Num(rational), root.Multiplicity, RealRoot.ToDouble(rational), null, rational, true);
        var algebraic = root.Algebraic!;
        var approximation = algebraic.Approximate();
        var polynomial = algebraic.DefiningPolynomial;
        if (polynomial.DegreeIn(algebraic.Variable) == 2)
        {
            var c = polynomial.CoefficientList(algebraic.Variable);
            var pair = QuadraticClosedForm.Roots(c[0], c[1], c[2]);
            if (pair is { Real: true })
            {
                var usePlus = Math.Abs(pair.PlusApproximation!.Value - approximation) <= Math.Abs(pair.MinusApproximation!.Value - approximation);
                return new(usePlus ? pair.Plus : pair.Minus, root.Multiplicity, approximation, algebraic, null, true);
            }
        }
        if (polynomial.DegreeIn(algebraic.Variable) == 3 && CubicClosedForm.Select(polynomial.CoefficientList(algebraic.Variable), approximation) is { } radical)
            return new(radical, root.Multiplicity, approximation, algebraic, null, true);
        if (polynomial.DegreeIn(algebraic.Variable) == 4)
        {
            var c = polynomial.CoefficientList(algebraic.Variable);
            if (c[1] == Rational.Zero && c[3] == Rational.Zero && QuadraticClosedForm.Roots(c[0], c[2], c[4]) is { Real: true } square)
            {
                var target = approximation * approximation;
                var usePlus = Math.Abs(square.PlusApproximation!.Value - target) <= Math.Abs(square.MinusApproximation!.Value - target);
                var inner = usePlus ? square.Plus : square.Minus;
                var squareRoot = Fn("sqrt", inner);
                return new(approximation < 0 ? Neg(squareRoot) : squareRoot, root.Multiplicity, approximation, algebraic, null, true);
            }
        }
        return new(root.ToExpression(), root.Multiplicity, approximation, algebraic, null, true);
    }
}

/// <summary>Polynomial equations in one unknown with rational coefficients: exact real roots with multiplicity, and complex roots where a closed form exists.</summary>
internal sealed class PolynomialStrategy : ISolveStrategy
{
    public string Id => "polynomial";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var f = Sub(left, right);
        if (!TryPolynomial(f, out var polynomial)) return new Declined("the equation is not a polynomial with rational coefficients");
        if (polynomial.Terms.Keys.Any(m => m.Exponents.Keys.Any(name => name != variable))) return new Declined("other symbols are present");
        if (polynomial.IsZero) return new Produced(EquationSolver.Decide(request, Id, new UniversalSolutionSet(), note: "Both sides are identical."));
        if (polynomial.DegreeIn(variable) < 1) return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), note: "A nonzero constant never equals zero."));

        var outcome = PolynomialSolutions.Candidates(polynomial, variable, request, Equation(left, right));
        if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
        return new Produced(EquationSolver.Finite(request, Id, outcome.Steps, outcome.Candidates, checkAgainstOriginal: false));
    }
}

/// <summary>Rational equations: clear the denominator, solve the numerator, then drop every root that makes a denominator vanish.</summary>
internal sealed class RationalStrategy : ISolveStrategy
{
    public string Id => "rational";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (Symbols(Sub(left, right)).Any(name => name != variable)) return new Declined("other symbols are present");
        if (!TryRationalFunction(Sub(left, right), out var numerator, out var denominator)) return new Declined("not a ratio of polynomials");
        if (denominator.DegreeIn(variable) < 1) return new Declined("the denominator is constant");
        if (numerator.IsZero)
        {
            var cleared0 = new List<SolveStep>
            {
                EquationSolver.Step("identity-away-from-poles", SolverTransformationKind.EquivalencePreserving, Equation(left, right), new BinaryExpression("!=", denominator.ToExpression(), Int(0)),
                    "Both sides agree wherever the denominator is not zero, so the solutions are every value that keeps it nonzero.")
            };
            return new Produced(InequalitySolver.Reroute(request, Id, cleared0, new BinaryExpression("!=", denominator.ToExpression(), Int(0))));
        }
        if (numerator.DegreeIn(variable) < 1) return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), note: "A nonzero constant numerator never vanishes."));

        var before = Equation(left, right);
        var cleared = Equation(numerator.ToExpression(), Int(0));
        var outcome = PolynomialSolutions.Candidates(numerator, variable, request, cleared);
        if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("clear-denominator", SolverTransformationKind.MultiplyingByPotentiallyZeroExpression, before, cleared,
                "Multiplying through by the denominator can add values that make it zero.")
        };
        steps.AddRange(outcome.Steps);

        var rejected = new List<RejectedCandidate>();
        var kept = new List<Candidate>();
        foreach (var candidate in outcome.Candidates)
        {
            if (VanishesInDenominator(candidate, denominator, variable))
                rejected.Add(new(candidate.Value, RejectionReason.OutsideDomain, "The denominator is zero at this value."));
            else kept.Add(candidate);
        }
        return new Produced(EquationSolver.Finite(request, Id, steps, kept, rejected));
    }

    private static bool VanishesInDenominator(Candidate candidate, SparsePolynomial denominator, string variable)
    {
        if (candidate.RationalValue is { } rational) return PolynomialRealRoots.Evaluate(denominator, variable, rational) == Rational.Zero;
        if (candidate.Algebraic is { } algebraic)
        {
            var shared = algebraic.DefiningPolynomial.Gcd(denominator, variable);
            if (shared.DegreeIn(variable) < 1) return false;
            var low = PolynomialRealRoots.Evaluate(shared, variable, algebraic.LowerBound);
            var high = PolynomialRealRoots.Evaluate(shared, variable, algebraic.UpperBound);
            return low.Numerator.Sign * high.Numerator.Sign < 0;
        }
        // Complex candidates: a denominator that is zero there shares the factor that defines the root. Check by exact residual later.
        return false;
    }
}

/// <summary>Linear equations whose coefficients involve other symbols: the answer depends on which parameter values keep the leading coefficient nonzero.</summary>
internal sealed class ParametricLinearStrategy : ISolveStrategy
{
    public string Id => "parametric-linear";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var f = Sub(left, right);
        if (!TryPolynomial(f, out var polynomial)) return new Declined("not a polynomial");
        if (!polynomial.Terms.Keys.Any(m => m.Exponents.Keys.Any(name => name != variable))) return new Declined("no parameters are present");
        if (polynomial.DegreeIn(variable) != 1) return new Declined("not linear in the unknown");

        var a = polynomial.CoefficientOf(variable, 1);
        var b = polynomial.CoefficientOf(variable, 0);
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("collect-linear-terms", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                Equation(Add(Mul(a.ToExpression(), Sym(variable)), b.ToExpression()), Int(0)), "Collected the coefficient of the unknown and the constant part.")
        };
        var aIsConstant = a.Terms.Count == 1 && a.Terms.Keys.Single().Exponents.Count == 0;
        var value = b.IsZero ? Int(0) : aIsConstant ? b.Scale(-Rational.One / a.Terms.Values.Single()).ToExpression() : Div(Neg(b.ToExpression()), a.ToExpression());
        var solution = new FiniteSolutionSet([new(value, 1, SolutionVerification.NotChecked)]);
        if (aIsConstant)
            return new Produced(EquationSolver.Decide(request, Id, solution, steps));

        var nonzero = new BinaryExpression("!=", a.ToExpression(), Int(0));
        var zero = new BinaryExpression("==", a.ToExpression(), Int(0));
        var branches = new List<ConditionalBranch> { new(nonzero, solution) };
        if (b.IsZero) branches.Add(new(zero, new UniversalSolutionSet()));
        else
        {
            var bIsConstant = b.Terms.Count == 1 && b.Terms.Keys.Single().Exponents.Count == 0;
            if (bIsConstant) branches.Add(new(zero, new EmptySolutionSet()));
            else
            {
                branches.Add(new(new BinaryExpression("and", zero, new BinaryExpression("==", b.ToExpression(), Int(0))), new UniversalSolutionSet()));
                branches.Add(new(new BinaryExpression("and", zero, new BinaryExpression("!=", b.ToExpression(), Int(0))), new EmptySolutionSet()));
            }
        }
        return new Produced(EquationSolver.Decide(request, Id, new ConditionalSolutionSet([.. branches]), steps));
    }
}

/// <summary>Quadratics whose coefficients involve other symbols, such as a*x^2 + b*x + c = 0: the quadratic formula, with the parameter values it needs written as conditions.</summary>
internal sealed class ParametricQuadraticStrategy : ISolveStrategy
{
    public string Id => "parametric-quadratic";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var f = Sub(left, right);
        if (!TryPolynomial(f, out var polynomial)) return new Declined("not a polynomial");
        if (!polynomial.Terms.Keys.Any(m => m.Exponents.Keys.Any(name => name != variable))) return new Declined("no parameters are present");
        if (polynomial.DegreeIn(variable) != 2) return new Declined("not quadratic in the unknown");

        var a = polynomial.CoefficientOf(variable, 2);
        var b = polynomial.CoefficientOf(variable, 1);
        var c = polynomial.CoefficientOf(variable, 0);
        var discriminant = b.Multiply(b).Subtract(a.Multiply(c).Scale(new Rational(4, 1)));
        var aText = a.ToDisplayExpression();
        var bText = b.ToDisplayExpression();
        var dText = discriminant.ToDisplayExpression();
        var aIsConstantFirst = a.Terms.Count == 1 && a.Terms.Keys.Single().Exponents.Count == 0;
        var negB = b.Scale(-Rational.One).ToDisplayExpression();
        var pure = b.IsZero;
        var rest = pure ? (aIsConstantFirst ? c.Scale(-Rational.One / a.Terms.Values.Single()).ToDisplayExpression() : Div(c.Scale(-Rational.One).ToDisplayExpression(), aText)) : dText;
        var twoA = aIsConstantFirst ? a.Scale(new Rational(2, 1)).ToDisplayExpression() : Mul(Int(2), aText);
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("quadratic-formula", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                pure ? new BinaryExpression("or", Equation(Sym(variable), Fn("sqrt", rest)), Equation(Sym(variable), Neg(Fn("sqrt", rest))))
                    : new BinaryExpression("or", Equation(Sym(variable), Formula(negB, dText, twoA, Add)), Equation(Sym(variable), Formula(negB, dText, twoA, Sub))),
                "Applied the quadratic formula with a, b and c read off as the coefficients of " + variable + "^2, " + variable + " and the constant part.")
        };
        FiniteSolutionSet solutions;
        if (pure && c.IsZero) solutions = new FiniteSolutionSet([new(Int(0), 2, SolutionVerification.NotChecked)]);
        else if (pure)
            solutions = new FiniteSolutionSet([new(Fn("sqrt", rest), 1, SolutionVerification.NotChecked), new(Neg(Fn("sqrt", rest)), 1, SolutionVerification.NotChecked)]);
        else
            solutions = new FiniteSolutionSet(
            [
                new(Formula(negB, dText, twoA, Add), 1, SolutionVerification.NotChecked),
                new(Formula(negB, dText, twoA, Sub), 1, SolutionVerification.NotChecked)
            ]);
        var aIsConstant = aIsConstantFirst;
        var dIsConstant = pure ? c.IsZero : discriminant.IsZero || discriminant.Terms.Count == 1 && discriminant.Terms.Keys.Single().Exponents.Count == 0;
        ExpressionNode? holds = aIsConstant ? null : new BinaryExpression("!=", aText, Int(0));
        if (request.Domain == SolveDomain.Real && !dIsConstant)
        {
            var real = new BinaryExpression(">=", rest, Int(0));
            holds = holds is null ? real : new BinaryExpression("and", holds, real);
        }
        if (holds is null) return new Produced(EquationSolver.Decide(request, Id, solutions, steps));
        var branches = new List<ConditionalBranch> { new(holds, solutions) };
        var otherwise = request.Domain == SolveDomain.Real && !dIsConstant && !aIsConstant
            ? new UnresolvedSolutionSet("When " + VoltaMathEngine.Ui.ReadableMathFormatter.Format(aText) + " = 0 the equation is linear, and when the discriminant is negative there is no real solution; each needs its own check.")
            : (SolutionSet)new UnresolvedSolutionSet("When " + VoltaMathEngine.Ui.ReadableMathFormatter.Format(aText) + " = 0 the equation is linear in " + variable + " and needs a separate analysis.");
        if (aIsConstant) otherwise = new EmptySolutionSet();
        branches.Add(new(LiteralEquationStrategy.Negate(holds), otherwise));
        return new Produced(EquationSolver.Decide(request, Id, new ConditionalSolutionSet([.. branches]), steps,
            completeness: aIsConstant ? SolutionCompleteness.ProvenComplete : SolutionCompleteness.SearchLimited));
    }

    private static ExpressionNode Formula(ExpressionNode negB, ExpressionNode discriminant, ExpressionNode twoA, Func<ExpressionNode, ExpressionNode, ExpressionNode> sign)
        => Div(sign(negB, Fn("sqrt", discriminant)), twoA);
}

/// <summary>
/// Closed forms for a cubic root: Cardano's radicals when there is one real root, the trigonometric form when there are three.
/// Coefficients run from the leading term down. A closed form is returned only when it evaluates to the isolated root, so it can never replace the exact algebraic number
/// with a different value.
/// </summary>
internal static class CubicClosedForm
{
    private static Rational? TrySquareRoot(Rational value)
    {
        if (value < Rational.Zero) return null;
        var top = IntegerSquareRoot(value.Numerator);
        var bottom = IntegerSquareRoot(value.Denominator);
        return top is { } t && bottom is { } b ? new Rational(t, b) : null;
    }

    private static BigInteger? IntegerSquareRoot(BigInteger value)
    {
        if (value.Sign < 0 || value > BigInteger.Pow(10, 30)) return null;
        var root = (BigInteger)Math.Sqrt((double)value);
        for (var candidate = root - 1; candidate <= root + 1; candidate++)
            if (candidate.Sign >= 0 && candidate * candidate == value) return candidate;
        return null;
    }

    private static ExpressionNode? CubeRoot(Rational value)
    {
        if (value == Rational.Zero) return null;
        var top = IntegerCubeRoot(value.Numerator);
        var bottom = IntegerCubeRoot(value.Denominator);
        return top is { } t && bottom is { } b ? Num(new Rational(t, b)) : Fn("root", Int(3), Num(value));
    }

    private static BigInteger? IntegerCubeRoot(BigInteger value)
    {
        if (BigInteger.Abs(value) > BigInteger.Pow(10, 30)) return null;
        var root = (BigInteger)Math.Round(Math.Cbrt((double)value));
        for (var candidate = root - 1; candidate <= root + 1; candidate++)
            if (candidate * candidate * candidate == value) return candidate;
        return null;
    }

    /// <summary>The angle, as a multiple of pi, whose cosine is the given value, when that angle is one of the familiar ones.</summary>
    private static Rational? InverseCosineInPi(Rational cosine)
    {
        if (cosine == new Rational(-1, 1)) return new Rational(1, 1);
        if (cosine == new Rational(-1, 2)) return new Rational(2, 3);
        if (cosine == Rational.Zero) return new Rational(1, 2);
        if (cosine == new Rational(1, 2)) return new Rational(1, 3);
        if (cosine == Rational.One) return Rational.Zero;
        return null;
    }

    private static ExpressionNode PiMultiple(Rational multiple)
    {
        ExpressionNode top = multiple.Numerator.IsOne ? PiConstant : Mul(Num(new Rational(multiple.Numerator, 1)), PiConstant);
        return multiple.Denominator.IsOne ? top : Div(top, Num(new Rational(multiple.Denominator, 1)));
    }

    internal static ExpressionNode? Select(IReadOnlyList<Rational> c, double target)
    {
        var a = c[0];
        if (a == Rational.Zero) return null;
        var b = c[1] / a;
        var middle = c[2] / a;
        var p = middle - (b * b / new Rational(3, 1));
        var q = (new Rational(2, 1) * b * b * b / new Rational(27, 1)) - (b * middle / new Rational(3, 1)) + (c[3] / a);
        var shift = b / new Rational(3, 1);
        ExpressionNode Shifted(ExpressionNode value) => shift == Rational.Zero ? value : shift > Rational.Zero ? Sub(value, Num(shift)) : Add(value, Num(-shift));
        var discriminant = (q * q / new Rational(4, 1)) + (p * p * p / new Rational(27, 1));
        var candidates = new List<ExpressionNode>();
        if (discriminant > Rational.Zero)
        {
            var half = -q / new Rational(2, 1);
            if (TrySquareRoot(discriminant) is { } exactRoot)
            {
                var terms = new[] { CubeRoot(half + exactRoot), CubeRoot(half - exactRoot) }.OfType<ExpressionNode>().ToList();
                candidates.Add(Shifted(terms.Count == 0 ? Int(0) : terms.Count == 1 ? terms[0] : Add(terms[0], terms[1])));
            }
            else
            {
                var s = Fn("sqrt", Num(discriminant));
                var u = Fn("root", Int(3), Add(Num(half), s));
                var v = Fn("root", Int(3), Sub(Num(half), s));
                candidates.Add(Shifted(Add(u, v)));
            }
        }
        else if (discriminant < Rational.Zero && p < Rational.Zero)
        {
            var radiusSquare = -p / new Rational(3, 1);
            var radius = TrySquareRoot(radiusSquare) is { } radiusRoot ? Num(new Rational(2, 1) * radiusRoot) : Mul(Int(2), Fn("sqrt", Num(radiusSquare)));
            var scale = new Rational(-3, 1) / p;
            var cosine = new Rational(3, 1) * q / (new Rational(2, 1) * p);
            var argument = TrySquareRoot(scale) is { } scaleRoot ? cosine * scaleRoot : (Rational?)null;
            var turns = argument is { } known ? InverseCosineInPi(known) : null;
            var inner = argument is { } rational ? Fn("acos", Num(rational)) : Fn("acos", Mul(Num(cosine), Fn("sqrt", Num(scale))));
            for (var k = 0; k < 3; k++)
            {
                ExpressionNode cosineOfAngle;
                if (turns is { } exact)
                {
                    var multiple = (exact - new Rational(2 * k, 1)) / new Rational(3, 1);
                    if (multiple < Rational.Zero) multiple = -multiple;
                    cosineOfAngle = multiple == Rational.Zero ? Int(1) : Fn("cos", PiMultiple(multiple));
                }
                else
                {
                    var angle = k == 0 ? Div(inner, Int(3)) : Sub(Div(inner, Int(3)), Div(Mul(Int(2L * k), PiConstant), Int(3)));
                    cosineOfAngle = Fn("cos", angle);
                }
                candidates.Add(Shifted(Mul(radius, cosineOfAngle)));
            }
        }
        else if (discriminant == Rational.Zero)
        {
            return null;
        }
        foreach (var candidate in candidates)
            if (Number(candidate, new Dictionary<string, ExpressionNode>()) is { } value && Math.Abs(value - target) <= 1e-9 * (1 + Math.Abs(target)))
                return candidate;
        return null;
    }
}
