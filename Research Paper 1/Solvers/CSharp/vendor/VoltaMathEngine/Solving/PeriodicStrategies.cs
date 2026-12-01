using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>Reads c*f(a*x + b) + k = 0 for one named function f, returning the target value and the linear argument.</summary>
internal static class ElementaryForm
{
    internal sealed record Reading(string Function, Rational Target, Rational Slope, SparsePolynomial Intercept, ExpressionNode Argument);

    internal static Reading? Read(ExpressionNode f, string variable, params string[] names)
    {
        var split = Isolation.One(f, body => body is FunctionExpression { Arguments.Length: 1 } fn && names.Contains(fn.Name));
        if (split is null || !Isolation.IsConstant(split.Rest)) return null;
        var function = (FunctionExpression)split.Body;
        if (!TryPolynomial(function.Arguments[0], out var argument) || argument.DegreeIn(variable) != 1) return null;
        var slopePolynomial = argument.CoefficientOf(variable, 1);
        if (!Isolation.IsConstant(slopePolynomial) || slopePolynomial.IsZero) return null;
        var intercept = argument.CoefficientOf(variable, 0);
        if (intercept.Terms.Keys.Any(m => m.Exponents.Keys.Any(name => name == variable))) return null;
        var target = -Isolation.ConstantOf(split.Rest) / split.Coefficient;
        return new(function.Name, target, Isolation.ConstantOf(slopePolynomial), intercept, function.Arguments[0]);
    }

    /// <summary>Solves slope*x + intercept = angle for x.</summary>
    internal static ExpressionNode Unknown(Reading reading, ExpressionNode angle)
    {
        var shifted = reading.Intercept.IsZero ? angle : Sub(angle, reading.Intercept.ToExpression());
        return reading.Slope == Rational.One ? shifted : Div(shifted, Num(reading.Slope));
    }
}

/// <summary>sin, cos and tan of a linear argument equal to a rational: every solution as families over an integer parameter.</summary>
internal sealed class TrigonometricStrategy : ISolveStrategy
{
    public string Id => "trigonometric";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("trigonometric equations in the complex domain are not supported");
        var reading = ElementaryForm.Read(Sub(left, right), variable, "sin", "cos", "tan");
        if (reading is null) return new Declined("not a single sine, cosine or tangent of a linear argument equal to a constant");

        var t = reading.Target;
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("isolate-function", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                Equation(Fn(reading.Function, reading.Argument), Num(t)), "Moved everything except the trigonometric function to the other side.")
        };
        if (reading.Function is "sin" or "cos" && (t > Rational.One || t < -Rational.One))
            return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), steps, note: "Sine and cosine only take values from -1 to 1."));

        var name = EquationSolver.FreshParameter(Symbols(request.Relation));
        var n = Sym(name);
        var pi = PiConstant;
        var parameter = new BoundParameter(name, ParameterRole.Integer);
        ExpressionNode TwoPiN() => Mul(Mul(Int(2), pi), n);
        ExpressionNode PiN() => Mul(pi, n);

        var angles = new List<ExpressionNode>();
        switch (reading.Function)
        {
            case "sin":
                if (t == Rational.Zero) angles.Add(PiN());
                else if (t == Rational.One) angles.Add(Add(Div(pi, Int(2)), TwoPiN()));
                else if (t == -Rational.One) angles.Add(Sub(TwoPiN(), Div(pi, Int(2))));
                else if (t == new Rational(1, 2)) { angles.Add(Add(Div(pi, Int(6)), TwoPiN())); angles.Add(Add(Div(Mul(Int(5), pi), Int(6)), TwoPiN())); }
                else if (t == new Rational(-1, 2)) { angles.Add(Sub(TwoPiN(), Div(pi, Int(6)))); angles.Add(Sub(TwoPiN(), Div(Mul(Int(5), pi), Int(6)))); }
                else { var a = Fn("asin", Num(t)); angles.Add(Add(a, TwoPiN())); angles.Add(Add(Sub(pi, a), TwoPiN())); }
                break;
            case "cos":
                if (t == Rational.One) angles.Add(TwoPiN());
                else if (t == -Rational.One) angles.Add(Add(pi, TwoPiN()));
                else if (t == Rational.Zero) angles.Add(Add(Div(pi, Int(2)), PiN()));
                else if (t == new Rational(1, 2)) { angles.Add(Add(Div(pi, Int(3)), TwoPiN())); angles.Add(Sub(TwoPiN(), Div(pi, Int(3)))); }
                else if (t == new Rational(-1, 2)) { angles.Add(Add(Div(Mul(Int(2), pi), Int(3)), TwoPiN())); angles.Add(Sub(TwoPiN(), Div(Mul(Int(2), pi), Int(3)))); }
                else { var a = Fn("acos", Num(t)); angles.Add(Add(a, TwoPiN())); angles.Add(Sub(TwoPiN(), a)); }
                break;
            default:
                if (t == Rational.Zero) angles.Add(PiN());
                else if (t == Rational.One) angles.Add(Add(Div(pi, Int(4)), PiN()));
                else if (t == -Rational.One) angles.Add(Sub(PiN(), Div(pi, Int(4))));
                else angles.Add(Add(Fn("atan", Num(t)), PiN()));
                break;
        }

        var families = angles.Select(angle => new SolutionFamily([parameter], ElementaryForm.Unknown(reading, angle))).ToImmutableArray();
        if (request.SearchScope is { } scope) return WithinScope(request, scope, families, steps, variable, left, right);
        var result = EquationSolver.Decide(request, Id, new FamilySolutionSet(families), steps,
            note: "Every solution is covered by the listed families as the integer parameter varies.");
        return new Produced(SolutionVerifier.AuditFamilies(result));
    }

    /// <summary>
    /// Restricts the periodic families to the search interval. A bounded interval holds finitely many members, which are listed and
    /// checked like any finite answer; an unbounded one keeps the families with interval membership as their condition.
    /// </summary>
    private StrategyOutcome WithinScope(SolverRequest request, Substrate.IntervalSet scope, ImmutableArray<SolutionFamily> families, List<SolveStep> steps,
        string variable, ExpressionNode left, ExpressionNode right)
    {
        // Members can only be listed when they are numbers; a family that depends on other symbols keeps the interval as its condition.
        var numeric = !Symbols(Sub(left, right)).Any(name => name != variable);
        var set = new FamilySolutionSet(families);
        if (numeric && scope.Intervals.All(static interval => interval.Lower is not null && interval.Upper is not null))
        {
            try
            {
                var candidates = new List<Candidate>();
                foreach (var interval in scope.Intervals)
                    foreach (var member in SolutionSetOperations.MembersWithin(set, RealRoot.ToDouble(interval.Lower!.Value) - 1, RealRoot.ToDouble(interval.Upper!.Value) + 1))
                    {
                        var value = AlgebraicNormalizer.Normalize(member.Value).Expression;
                        candidates.Add(new Candidate(value, 1, member.Approximation, RationalValue: EquationSolver.ConstantValue(value)));
                    }
                return new Produced(EquationSolver.Finite(request, Id, steps, candidates,
                    note: "Every member of the periodic families that lies in the search interval is listed."));
            }
            catch (InvalidOperationException)
            {
                // Too many members to list: keep the families and state the interval as their condition.
            }
        }

        var restricted = families.Select(family => Membership(family.Template, scope) is { } condition ? family with { Condition = condition } : family).ToImmutableArray();
        var result = EquationSolver.Decide(request, Id, new FamilySolutionSet(restricted), steps,
            note: "Every solution in the search interval is covered by the listed families for the integer values that satisfy the stated condition.");
        return new Produced(SolutionVerifier.AuditFamilies(result));
    }

    /// <summary>The condition that a value lies in the interval set, or null when the set is the whole line.</summary>
    private static ExpressionNode? Membership(ExpressionNode value, Substrate.IntervalSet scope)
    {
        if (scope.Intervals.Any(static interval => interval.Lower is null && interval.Upper is null)) return null;
        if (scope.Intervals.IsEmpty) return new BinaryExpression("<", Int(1), Int(0));
        return scope.Intervals.Select(interval =>
        {
            ExpressionNode? low = interval.Lower is { } lower ? new BinaryExpression(interval.LowerClosed ? ">=" : ">", value, Num(lower)) : null;
            ExpressionNode? high = interval.Upper is { } upper ? new BinaryExpression(interval.UpperClosed ? "<=" : "<", value, Num(upper)) : null;
            return low is null ? high! : high is null ? low : new BinaryExpression("and", low, high);
        }).Aggregate(static (a, b) => new BinaryExpression("or", a, b));
    }
}

/// <summary>sinh, cosh and tanh of a linear argument equal to a rational, with the inverse written through log and sqrt.</summary>
internal sealed class HyperbolicStrategy : ISolveStrategy
{
    public string Id => "hyperbolic";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("hyperbolic equations in the complex domain are not supported");
        var reading = ElementaryForm.Read(Sub(left, right), variable, "sinh", "cosh", "tanh");
        if (reading is null) return new Declined("not a single hyperbolic function of a linear argument equal to a constant");

        var t = reading.Target;
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("isolate-function", SolverTransformationKind.EquivalencePreserving, Equation(left, right),
                Equation(Fn(reading.Function, reading.Argument), Num(t)), "Moved everything except the hyperbolic function to the other side.")
        };
        var angles = new List<ExpressionNode>();
        ExpressionNode Root(Rational radicand) => radicand == Rational.One ? Int(1) : Fn("sqrt", Num(radicand));
        switch (reading.Function)
        {
            case "sinh":
                angles.Add(t == Rational.Zero ? Int(0) : Fn("log", Add(Num(t), Root(t * t + Rational.One))));
                break;
            case "cosh":
                if (t < Rational.One) return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), steps, note: "Hyperbolic cosine is at least 1."));
                if (t == Rational.One) { angles.Add(Int(0)); break; }
                var arc = Fn("log", Add(Num(t), Root(t * t - Rational.One)));
                angles.Add(arc); angles.Add(Neg(arc));
                break;
            default:
                if (t <= -Rational.One || t >= Rational.One) return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), steps, note: "Hyperbolic tangent lies strictly between -1 and 1."));
                angles.Add(t == Rational.Zero ? Int(0) : Div(Fn("log", Div(Add(Int(1), Num(t)), Sub(Int(1), Num(t)))), Int(2)));
                break;
        }
        var candidates = angles.Select(angle =>
        {
            var value = ElementaryForm.Unknown(reading, angle);
            return new Candidate(value, 1, Number(value, new Dictionary<string, ExpressionNode>()));
        });
        return new Produced(EquationSolver.Finite(request, Id, steps, candidates));
    }
}
