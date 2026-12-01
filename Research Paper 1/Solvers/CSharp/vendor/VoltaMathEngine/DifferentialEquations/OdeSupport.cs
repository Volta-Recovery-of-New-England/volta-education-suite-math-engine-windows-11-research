using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>Shared pieces of the closed-form ODE solvers: substitution checks with free constants, real roots of rational right-hand sides, derivative signs.</summary>
internal static class OdeSupport
{
    internal static readonly double[] DefaultPoints = [0.3, 0.7, 1.1, 1.9, 2.6];

    /// <summary>
    /// Substitutes numeric values for the named constants and evaluates <paramref name="residual"/> at sample points; every defined sample must be
    /// tiny relative to <paramref name="scale"/>. Points where either expression is undefined are skipped, and when none is defined the outcome says so.
    /// </summary>
    internal static OdeOperations.ResidualOutcome VerifyResidual(ExpressionNode residual, ExpressionNode scale, string x, IReadOnlyDictionary<string, double> constants, double[]? points = null)
    {
        var map = constants.ToDictionary(static p => p.Key, static p => Ex.Literal(p.Value), StringComparer.Ordinal);
        var bound = map.Count == 0 ? residual : SymbolicEngine.Substitute(residual, map);
        var boundScale = map.Count == 0 ? scale : SymbolicEngine.Substitute(scale, map);
        if (!DoubleFunction.TryCompile(bound, x, out var r, out _) || !DoubleFunction.TryCompile(boundScale, x, out var s, out _)) return OdeOperations.ResidualOutcome.NoSamples;
        var sampled = 0;
        foreach (var point in points ?? DefaultPoints)
        {
            double residualValue, scaleValue;
            try { residualValue = r(point); scaleValue = s(point); } catch (Exception) { continue; }
            if (!double.IsFinite(residualValue) || !double.IsFinite(scaleValue)) continue;
            sampled++;
            if (Math.Abs(residualValue) > 1e-8 * Math.Max(1, Math.Abs(scaleValue))) return OdeOperations.ResidualOutcome.Failed;
        }
        return sampled == 0 ? OdeOperations.ResidualOutcome.NoSamples : OdeOperations.ResidualOutcome.Verified;
    }

    internal static string VerificationRule(OdeOperations.ResidualOutcome outcome)
        => outcome == OdeOperations.ResidualOutcome.Verified ? "verified-by-substitution" : "substitution-check-had-no-defined-sample-points";

    /// <summary>The real roots of the numerator of a rational function in <paramref name="variable"/>, ascending. False with a reason when some roots cannot be named exactly.</summary>
    internal static bool TryRealRoots(ExpressionNode f, string variable, out List<ExpressionNode> roots, out string reason)
    {
        roots = [];
        reason = "";
        if (!RationalFunction.TryParse(f, variable, out var function)) { reason = "The right-hand side must be a rational function of the state variable to list its equilibria exactly."; return false; }
        if (function.Numerator.IsZero) { reason = "The right-hand side is identically zero, so every value is an equilibrium."; return false; }
        var factorization = PolynomialFactoring.Factor(function.Numerator);
        if (factorization.Unfactored.Length > 0) { reason = "The right-hand side has a factor of degree four or more with no rational root that is not split here, so its roots are not all named exactly."; return false; }
        var found = new List<(double Value, ExpressionNode Node)>();
        foreach (var factor in factorization.Factors)
        {
            if (factor.Poly.Degree == 1) { var root = -factor.Poly[0] / factor.Poly[1]; found.Add((root.ToDouble(), Ex.Rat(root))); }
            else if (factor.Poly.Degree == 2)
            {
                var (a, b, c) = (factor.Poly[2], factor.Poly[1], factor.Poly[0]);
                var disc = b * b - new Rational(4, 1) * a * c;
                if (disc < Rational.Zero) continue;
                foreach (var sign in new[] { -1, 1 })
                {
                    var node = OdeOperations.Root(-b, disc, new Rational(2, 1) * a, sign);
                    if (OdeOperations.TryNumber(node, out var value)) found.Add((value, node));
                }
            }
        }
        roots = [.. found.OrderBy(static p => p.Value).Select(static p => p.Node)];
        return true;
    }

    internal static ExpressionNode? Derivative(ExpressionNode expression, string variable, int order)
    {
        var current = expression;
        for (var i = 0; i < order; i++)
        {
            var next = OdeOperations.Diff(current, variable);
            if (next is null) return null;
            current = OdeOperations.Simplify(next);
        }
        return current;
    }

    /// <summary>
    /// Whether an expression in two variables is identically zero. Rational functions are decided exactly; anything else is sampled on a grid, where one
    /// clearly nonzero sample proves "not zero" and all-zero samples are reported as numerical evidence only.
    /// </summary>
    internal static bool? IdenticallyZero(ExpressionNode expression, string x, string y, out bool numerical)
    {
        numerical = false;
        var exact = RationalFunctionIdentity.IsIdenticallyZero(expression);
        if (exact is not null) return exact;
        if (!DoubleFunction.TryCompile2(expression, x, y, out var f)) return null;
        var sampled = 0;
        foreach (var px in new[] { 0.31, 0.77, 1.3, 1.9 })
            foreach (var py in new[] { 0.43, 0.91, 1.6, 2.2 })
            {
                double v;
                try { v = f(px, py); } catch (Exception) { continue; }
                if (!double.IsFinite(v)) continue;
                sampled++;
                if (Math.Abs(v) > 1e-9) return false;
            }
        if (sampled < 6) return null;
        numerical = true;
        return true;
    }

    /// <summary>Presentation clean-up that does not change the value: negative powers become divisions, division by a negative power becomes a product.</summary>
    internal static ExpressionNode Tidy(ExpressionNode node)
    {
        if (node.Children.Length == 0) return node;
        var kids = node.Children.Select(Tidy).ToArray();
        ExpressionNode rebuilt = node switch
        {
            UnaryExpression u => new UnaryExpression(u.Operator, kids[0]),
            BinaryExpression b => new BinaryExpression(b.Operator, kids[0], kids[1]),
            FunctionExpression f => new FunctionExpression(f.Name, kids),
            _ => node
        };
        if (rebuilt is BinaryExpression { Operator: "/" } quotient && quotient.Right is BinaryExpression { Operator: "^" } denominator
            && Ex.TryRational(denominator.Right, out var k) && k < Rational.Zero)
            return Ex.Mul(quotient.Left, Ex.Pow(denominator.Left, Ex.Rat(-k)));
        if (rebuilt is BinaryExpression { Operator: "^" } power && Ex.TryRational(power.Right, out var e) && e < Rational.Zero)
            return Ex.Div(Ex.Int(1), Ex.Pow(power.Left, Ex.Rat(-e)));
        return rebuilt;
    }

    /// <summary>
    /// Rewrites the validity conditions of an ode result so that conditions on one variable are stated as the set they describe: x &gt; 0 together with -x^4 + 2x^3 &gt; 0 becomes
    /// 0 &lt; x and x &lt; 2. Conditions that mention a constant such as C, that are not comparisons, or that the inequality solver cannot decide are kept exactly as they were.
    /// </summary>
    internal static SymbolicResult Polish(SymbolicResult result)
    {
        if (result.IsSuccess && result.Expression is { } raw && TidyLogs(raw) is { } tidied && !ReferenceEquals(tidied, raw)) result = result with { Expression = tidied };
        if (result.IsSuccess && result.Expression is { } expression && OdeTermCollector.Collect(expression) is { } collected && !ReferenceEquals(collected, expression)) result = result with { Expression = collected };
        if (result.IsSuccess && result.Expression is { } ordered) result = result with { Expression = ConstantFactorsFirst(ordered) };
        return ConsolidateConditions(result);
    }

    /// <summary>A bracketed constant multiplying a function of the variable is written in front of it, (1 - pi/16) sin(2x) and not sin(2x) (1 - pi/16), the way a coefficient is written.</summary>
    internal static ExpressionNode ConstantFactorsFirst(ExpressionNode node)
        => node switch
        {
            BinaryExpression { Operator: "*" } product when ConstantFactorsFirst(product.Left) is var left && ConstantFactorsFirst(product.Right) is var right
                => right is BinaryExpression { Operator: "+" or "-" } && Ex.FreeSymbols(right).Count == 0 && Ex.FreeSymbols(left).Count > 0 ? new BinaryExpression("*", right, left) : new BinaryExpression("*", left, right),
            BinaryExpression binary => new BinaryExpression(binary.Operator, ConstantFactorsFirst(binary.Left), ConstantFactorsFirst(binary.Right)),
            UnaryExpression unary => new UnaryExpression(unary.Operator, ConstantFactorsFirst(unary.Operand)),
            FunctionExpression function when function.Arguments.Length > 0 => new FunctionExpression(function.Name, [.. function.Arguments.Select(ConstantFactorsFirst)]),
            _ => node
        };

    /// <summary>ln(u^k) for odd integer k becomes k ln(u), and exp(c ln(u)) becomes u^c. Exact rewrites on the domain where the original is defined.</summary>
    internal static ExpressionNode TidyLogs(ExpressionNode node)
    {
        if (node is FunctionExpression function && function.Arguments.Length > 0)
        {
            var arguments = function.Arguments.Select(TidyLogs).ToArray();
            if (function.Name == "ln" && arguments[0] is BinaryExpression { Operator: "^" } power && Ex.TryRational(power.Right, out var k) && k.Denominator.IsOne && !k.Numerator.IsEven)
                return Ex.Mul(Ex.Rat(k), Ex.Fn("ln", power.Left));
            if (function.Name == "exp")
            {
                var terms = SignedTerms(arguments[0], 1).ToList();
                if (terms.Count == 1)
                {
                    var (coefficient, rest) = SplitCoefficient(terms[0].Term);
                    if (rest is FunctionExpression { Name: "ln", Arguments.Length: 1 } log) return Ex.Pow(log.Arguments[0], Ex.Rat(terms[0].Sign > 0 ? coefficient : -coefficient));
                }
            }
            return arguments.SequenceEqual(function.Arguments) ? node : new FunctionExpression(function.Name, arguments);
        }
        if (node is BinaryExpression binary)
        {
            var (l, r) = (TidyLogs(binary.Left), TidyLogs(binary.Right));
            return ReferenceEquals(l, binary.Left) && ReferenceEquals(r, binary.Right) ? node : new BinaryExpression(binary.Operator, l, r);
        }
        if (node is UnaryExpression unary)
        {
            var inner = TidyLogs(unary.Operand);
            return ReferenceEquals(inner, unary.Operand) ? node : new UnaryExpression(unary.Operator, inner);
        }
        return node;
    }

    internal static SymbolicResult ConsolidateConditions(SymbolicResult result)
    {
        var conditions = result.ValidityConditions;
        if (!result.IsSuccess || conditions.Count == 0) return result;
        var groups = new Dictionary<string, List<ExpressionNode>>(StringComparer.Ordinal);
        var kept = new List<ExpressionNode>();
        foreach (var condition in conditions)
        {
            var free = Ex.FreeSymbols(condition);
            if (condition is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "!=" } && free.Distinct().Count() == 1)
            {
                var name = free.Distinct().Single();
                if (!groups.TryGetValue(name, out var list)) groups[name] = list = [];
                list.Add(condition);
            }
            else kept.Add(condition);
        }
        var changed = false;
        var rewritten = new List<ExpressionNode>();
        foreach (var (name, list) in groups)
        {
            var stated = list.Count == 1 && list[0] is BinaryExpression { Left: SymbolExpression, Right: var bound } && Ex.TryRational(bound, out _) ? null : StateAsSet(list, name);
            if (stated is null) { rewritten.AddRange(list); continue; }
            changed = true;
            if (stated.Value.Condition is not null) rewritten.Add(stated.Value.Condition);
        }
        if (!changed) return result;
        var all = new List<ExpressionNode>(rewritten);
        all.AddRange(kept);
        return result with { Conditions = all, Status = all.Count == 0 && result.Status == SymbolicResultStatus.Conditional ? SymbolicResultStatus.Evaluated : result.Status };
    }

    /// <summary>The conditions on one variable solved together; the condition is null when they hold everywhere. Null when the set cannot be decided or is empty.</summary>
    private static (ExpressionNode? Condition, bool Holds)? StateAsSet(List<ExpressionNode> conditions, string variable)
    {
        try
        {
            var relation = conditions.Aggregate(static (a, b) => new BinaryExpression("and", a, b));
            var solved = Solving.RelationSolver.Solve(new Solving.SolverRequest(relation, [variable], Solving.SolveDomain.Real));
            if (solved.Status != Solving.SolveStatus.Solved) return null;
            switch (solved.Solutions)
            {
                case Solving.UniversalSolutionSet: return (null, true);
                case Solving.IntervalSolutionSet { Intervals: var intervals } when !intervals.IsEmpty:
                {
                    if (intervals.Any(interval => (interval.Lower?.ToExpression().TraversePreOrder() ?? []).Concat(interval.Upper?.ToExpression().TraversePreOrder() ?? []).Any(node => node is FunctionExpression { Name: "polyroot" }))) return null;
                    var x = Ex.Sym(variable);
                    ExpressionNode? whole = null;
                    foreach (var interval in intervals)
                    {
                        ExpressionNode? low = interval.Lower is null ? null : new BinaryExpression(interval.LowerClosed ? "<=" : "<", interval.Lower.ToExpression(), x);
                        ExpressionNode? high = interval.Upper is null ? null : new BinaryExpression(interval.UpperClosed ? "<=" : "<", x, interval.Upper.ToExpression());
                        ExpressionNode? part = low is null ? high : high is null ? low : new BinaryExpression("and", low, high);
                        if (part is null) return (null, true);
                        whole = whole is null ? part : new BinaryExpression("or", whole, part);
                    }
                    return (whole, true);
                }
                default: return null;
            }
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    /// <summary>
    /// A ratio already known not to depend on <paramref name="other"/> (its derivative in that variable is identically zero), written as a function of <paramref name="keep"/> alone with
    /// common polynomial factors cancelled: (x + y) / (x^2 + x y) becomes 1/x. Null when no sample value of the other variable gives a defined polynomial quotient.
    /// </summary>
    internal static ExpressionNode? OneVariableForm(ExpressionNode ratio, string keep, string other)
    {
        foreach (var sample in new long[] { 1, 2, 3, -1, 5, 7 })
        {
            var candidate = Ex.Substitute(ratio, other, Ex.Int(sample));
            if (Ex.FreeSymbols(candidate).Any(name => name != keep)) continue;
            var cancelled = PolynomialAlgebra.Simplify(candidate);
            var form = cancelled.IsSuccess && cancelled.Expression is { } reduced ? reduced : candidate;
            var tidy = OdeTermCollector.Collect(OdeOperations.Simplify(form));
            if (OdeOperations.TryNumber(Ex.Substitute(tidy, keep, Ex.Literal(1.7)), out _)) return tidy;
        }
        return null;
    }

    /// <summary>
    /// Turns an implicit relation whose sides are sums of logarithms, such as ln(1 + (y/x)^2) = ln|x| + ln(5), into the algebraic relation 1 + (y/x)^2 = 5 x and solves it for y.
    /// Only the branch through the initial point is kept. Null when a side is not a sum of rational multiples of logarithms, the algebraic relation cannot be solved for y,
    /// or not exactly one branch passes through the initial point.
    /// </summary>
    internal static ExpressionNode? ExplicitFromLogRelation(ExpressionNode left, ExpressionNode right, string x, string y, ExpressionNode? x0, ExpressionNode? y0, out List<ExpressionNode> conditions)
    {
        conditions = [];
        try
        {
            var hasPoint = x0 is not null && y0 is not null;
            double x0Value = 0, y0Value = 0;
            if (hasPoint && (!OdeOperations.TryNumber(x0!, out x0Value) || !OdeOperations.TryNumber(y0!, out y0Value))) return null;
            ExpressionNode relation = new BinaryExpression("=", left, right);
            if (hasPoint && LogProduct(left, x, y, x0Value, y0Value) is { } a && LogProduct(right, x, y, x0Value, y0Value) is { } b)
                relation = new BinaryExpression("=", OdeTermCollector.Collect(OdeOperations.Simplify(a)), OdeTermCollector.Collect(OdeOperations.Simplify(b)));
            var peeled = new List<ExpressionNode>();
            if (relation is BinaryExpression { Left: FunctionExpression { Name: "atan" or "asin" or "acos", Arguments.Length: 1 } inverse } peel && !Ex.Mentions(peel.Right, y))
            {
                var inverseName = inverse.Name switch { "atan" => "tan", "asin" => "sin", _ => "cos" };
                relation = new BinaryExpression("=", inverse.Arguments[0], Ex.Fn(inverseName, peel.Right));
                var piHalf = Ex.Div(Ex.Pi, Ex.Int(2));
                peeled.Add(new BinaryExpression(">", peel.Right, inverse.Name == "acos" ? Ex.Int(0) : Ex.Neg(piHalf)));
                peeled.Add(new BinaryExpression("<", peel.Right, inverse.Name == "acos" ? Ex.Pi : piHalf));
            }
            var solved = Solving.RelationSolver.Solve(new Solving.SolverRequest(relation, [y], Solving.SolveDomain.Real));
            var candidates = new List<ExpressionNode>();
            void Gather(Solving.SolutionSet set)
            {
                if (set is Solving.FiniteSolutionSet finite) candidates.AddRange(finite.Entries.Select(entry => entry.Value));
                else if (set is Solving.ConditionalSolutionSet conditional) foreach (var branch in conditional.Branches) Gather(branch.Solutions);
            }
            Gather(solved.Solutions);
            var matching = candidates
                .Where(candidate => hasPoint
                    ? !Ex.FreeSymbols(candidate).Any(name => name != x)
                        && OdeOperations.TryNumber(Ex.Substitute(candidate, x, x0!), out var atStart) && Math.Abs(atStart - y0Value) <= 1e-9 * Math.Max(1, Math.Abs(y0Value))
                    : !Ex.FreeSymbols(candidate).Contains(y) && Ex.FreeSymbols(candidate).All(name => name == x || name == "C"))
                .GroupBy(candidate => candidate.CanonicalForm).Select(group => group.First()).ToList();
            if (matching.Count != 1) return null;
            conditions = peeled;
            return TidyLogs(OdeTermCollector.Collect(OdeOperations.Simplify(matching[0])));
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    /// <summary>The product of u^c over a sum of terms c*ln(u) or c*ln(abs(u)), with abs resolved by the sign of u at the initial point. Null for any other term.</summary>
    private static ExpressionNode? LogProduct(ExpressionNode side, string x, string y, double x0, double y0)
    {
        ExpressionNode product = Ex.Int(1);
        foreach (var (sign, term) in SignedTerms(side, 1))
        {
            var (coefficient, log) = SplitCoefficient(term);
            if (log is not FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } f) return null;
            var inner = f.Arguments[0];
            if (inner is FunctionExpression { Name: "abs", Arguments.Length: 1 } abs)
            {
                var probe = Ex.Substitute(Ex.Substitute(abs.Arguments[0], x, Ex.Literal(x0)), y, Ex.Literal(y0));
                if (!OdeOperations.TryNumber(probe, out var at) || Math.Abs(at) < 1e-12) return null;
                inner = at > 0 ? abs.Arguments[0] : Ex.Neg(abs.Arguments[0]);
            }
            product = Ex.Mul(product, Ex.Pow(inner, Ex.Rat(sign > 0 ? coefficient : -coefficient)));
        }
        return product;
    }

    private static IEnumerable<(int Sign, ExpressionNode Term)> SignedTerms(ExpressionNode node, int sign)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum: return SignedTerms(sum.Left, sign).Concat(SignedTerms(sum.Right, sign));
            case BinaryExpression { Operator: "-" } difference: return SignedTerms(difference.Left, sign).Concat(SignedTerms(difference.Right, -sign));
            case UnaryExpression { Operator: "-" } negation: return SignedTerms(negation.Operand, -sign);
            default: return [(sign, node)];
        }
    }

    private static (Rational Coefficient, ExpressionNode Remainder) SplitCoefficient(ExpressionNode term)
    {
        if (term is BinaryExpression { Operator: "*" } product)
        {
            if (Ex.TryRational(product.Left, out var left)) return (left, product.Right);
            if (Ex.TryRational(product.Right, out var right)) return (right, product.Left);
        }
        if (term is BinaryExpression { Operator: "/" } quotient && Ex.TryRational(quotient.Right, out var divisor) && divisor != Rational.Zero) return (Rational.One / divisor, quotient.Left);
        return (Rational.One, term);
    }

    /// <summary>Conditions under which a closed form is real because of its radicals and logarithms: each even-root argument and each logarithm argument is positive.</summary>
    internal static List<ExpressionNode> DomainConditions(ExpressionNode solution)
    {
        var found = new List<ExpressionNode>();
        foreach (var node in solution.TraversePreOrder())
        {
            ExpressionNode? argument = node switch
            {
                FunctionExpression { Name: "sqrt" or "ln" or "log", Arguments.Length: 1 } f => f.Arguments[0],
                BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && !e.Denominator.IsOne && e.Denominator.IsEven => p.Left,
                _ => null
            };
            if (argument is null || Ex.FreeSymbols(argument).Count == 0) continue;
            var condition = argument is FunctionExpression { Name: "abs", Arguments.Length: 1 } absolute
                ? (ExpressionNode)new BinaryExpression("!=", absolute.Arguments[0], Ex.Int(0))
                : new BinaryExpression(">", argument, Ex.Int(0));
            if (!found.Any(existing => existing.CanonicalForm == condition.CanonicalForm)) found.Add(condition);
        }
        return found;
    }

    /// <summary>The sign of a constant expression: -1, 0 or 1, exactly when it is rational and by a high-precision float otherwise. Null when it cannot be decided.</summary>
    internal static int? Sign(ExpressionNode constant)
    {
        var simplified = OdeOperations.Simplify(constant);
        if (Ex.TryRational(simplified, out var exact)) return exact == Rational.Zero ? 0 : exact < Rational.Zero ? -1 : 1;
        if (!OdeOperations.TryNumber(simplified, out var value)) return null;
        return Math.Abs(value) < 1e-12 ? null : Math.Sign(value);
    }

    /// <summary>
    /// An implicit relation from y = x v written the way it is worked on paper: ln(1 + (y/x)^2) is ln(x^2 + y^2) - 2 ln|x|, and when the ln|x| terms then cancel the logarithms go to the right
    /// beside C, so atan(y/x) - ln(1 + (y/x)^2)/2 = C + ln|x| reads atan(y/x) = ln(x^2 + y^2)/2 + C. Null when nothing is gained.
    /// </summary>
    internal static (ExpressionNode Left, ExpressionNode Right)? RegroupLogarithms(ExpressionNode left, ExpressionNode right, string x)
    {
        var xe = Ex.Sym(x);
        var absolute = Ex.Fn("ln", Ex.Fn("abs", xe));
        ExpressionNode Rewrite(ExpressionNode node)
        {
            if (node is FunctionExpression { Name: "ln", Arguments: [var argument] } && Ex.Mentions(argument, x))
            {
                var scaled = OdeTermCollector.Ordered(Ex.Mul(argument, Ex.Pow(xe, 2)));
                if (!scaled.TraversePreOrder().Any(n => n is BinaryExpression { Operator: "/" } q && Ex.Mentions(q.Right, x)) && !scaled.CanonicalForm.Equals(argument.CanonicalForm, StringComparison.Ordinal))
                    return Ex.Sub(Ex.Fn("ln", scaled), Ex.Mul(Ex.Int(2), absolute));
            }
            return node switch
            {
                BinaryExpression b => new BinaryExpression(b.Operator, Rewrite(b.Left), Rewrite(b.Right)),
                UnaryExpression u => new UnaryExpression(u.Operator, Rewrite(u.Operand)),
                FunctionExpression f when f.Arguments.Length > 0 => new FunctionExpression(f.Name, [.. f.Arguments.Select(Rewrite)]),
                _ => node
            };
        }
        var rewritten = Rewrite(left);
        if (rewritten.CanonicalForm == left.CanonicalForm) return null;
        var difference = OdeTermCollector.Collect(OdeOperations.Simplify(Ex.Sub(rewritten, right)));
        if (difference.TraversePreOrder().Any(n => n.CanonicalForm == absolute.CanonicalForm)) return null;
        var terms = new List<(ExpressionNode Term, bool Negative)>();
        void Flatten(ExpressionNode node, bool negative)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "+" } sum: Flatten(sum.Left, negative); Flatten(sum.Right, negative); break;
                case BinaryExpression { Operator: "-" } diff: Flatten(diff.Left, negative); Flatten(diff.Right, !negative); break;
                case UnaryExpression { Operator: "-" } neg: Flatten(neg.Operand, !negative); break;
                default: terms.Add((node, negative)); break;
            }
        }
        Flatten(difference, false);
        bool Moves(ExpressionNode t) => t.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "ln" } || n is SymbolExpression { Name: "C" });
        ExpressionNode? l = null, r = null;
        foreach (var (term, negative) in terms)
        {
            if (Moves(term)) r = r is null ? (negative ? term : Ex.Neg(term)) : negative ? Ex.Add(r, term) : Ex.Sub(r, term);
            else l = l is null ? (negative ? Ex.Neg(term) : term) : negative ? Ex.Sub(l, term) : Ex.Add(l, term);
        }
        return l is null || r is null ? null : (l, r);
    }
}

/// <summary>A polynomial in two variables with rational coefficients, used to present polynomial potentials in collected form.</summary>
internal sealed class BivariatePolynomial
{
    internal Dictionary<(int X, int Y), Rational> Terms { get; } = [];

    private void Add((int X, int Y) key, Rational value)
    {
        var existing = Terms.TryGetValue(key, out var found) ? found : Rational.Zero;
        var sum = existing + value;
        if (sum == Rational.Zero) Terms.Remove(key); else Terms[key] = sum;
    }

    internal static bool TryParse(ExpressionNode node, string x, string y, out BivariatePolynomial result)
    {
        result = new();
        if (Ex.TryRational(node, out var constant)) { result.Add((0, 0), constant); return true; }
        switch (node)
        {
            case SymbolExpression s when s.Name == x: result.Add((1, 0), Rational.One); return true;
            case SymbolExpression s when s.Name == y: result.Add((0, 1), Rational.One); return true;
            case UnaryExpression { Operator: "-" } u when TryParse(u.Operand, x, y, out var inner):
                foreach (var (k, v) in inner.Terms) result.Add(k, -v);
                return true;
            case BinaryExpression { Operator: "+" or "-" } b when TryParse(b.Left, x, y, out var l) && TryParse(b.Right, x, y, out var r):
                foreach (var (k, v) in l.Terms) result.Add(k, v);
                foreach (var (k, v) in r.Terms) result.Add(k, b.Operator == "+" ? v : -v);
                return true;
            case BinaryExpression { Operator: "*" } b when TryParse(b.Left, x, y, out var l) && TryParse(b.Right, x, y, out var r):
                foreach (var (k1, v1) in l.Terms) foreach (var (k2, v2) in r.Terms) result.Add((k1.X + k2.X, k1.Y + k2.Y), v1 * v2);
                return result.Terms.Keys.All(static k => k.X + k.Y <= 48);
            case BinaryExpression { Operator: "/" } b when TryParse(b.Left, x, y, out var l) && Ex.TryRational(b.Right, out var d) && d != Rational.Zero:
                foreach (var (k, v) in l.Terms) result.Add(k, v / d);
                return true;
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var e) && e.Denominator.IsOne && e.Numerator.Sign >= 0 && e.Numerator <= 12 && TryParse(b.Left, x, y, out var bas):
            {
                var acc = new BivariatePolynomial();
                acc.Add((0, 0), Rational.One);
                for (var i = 0; i < (int)e.Numerator; i++)
                {
                    var next = new BivariatePolynomial();
                    foreach (var (k1, v1) in acc.Terms) foreach (var (k2, v2) in bas.Terms) next.Add((k1.X + k2.X, k1.Y + k2.Y), v1 * v2);
                    acc = next;
                }
                result = acc;
                return true;
            }
            default: return false;
        }
    }

    internal ExpressionNode ToExpression(string x, string y)
    {
        ExpressionNode? total = null;
        foreach (var (key, coefficient) in Terms.OrderByDescending(static t => t.Key.X + t.Key.Y).ThenByDescending(static t => t.Key.X))
        {
            ExpressionNode monomial = Ex.Int(1);
            if (key.X > 0) monomial = key.X == 1 ? Ex.Sym(x) : Ex.Pow(Ex.Sym(x), key.X);
            if (key.Y > 0) monomial = Ex.Mul(monomial, key.Y == 1 ? Ex.Sym(y) : Ex.Pow(Ex.Sym(y), key.Y));
            var magnitude = coefficient < Rational.Zero ? -coefficient : coefficient;
            var term = Ex.Mul(Ex.Rat(magnitude), monomial);
            var negative = coefficient < Rational.Zero;
            total = total is null ? negative ? Ex.Neg(term) : term : negative ? Ex.Sub(total, term) : Ex.Add(total, term);
        }
        return total ?? Ex.Int(0);
    }

    /// <summary>The potential of a polynomial exact form: the x-antiderivative of M plus the y-antiderivative of the x-free part of N.</summary>
    internal static BivariatePolynomial Potential(BivariatePolynomial m, BivariatePolynomial n)
    {
        var f = new BivariatePolynomial();
        foreach (var (k, v) in m.Terms) f.Add((k.X + 1, k.Y), v / new Rational(k.X + 1, 1));
        foreach (var (k, v) in n.Terms) if (k.X == 0) f.Add((0, k.Y + 1), v / new Rational(k.Y + 1, 1));
        return f;
    }
}
