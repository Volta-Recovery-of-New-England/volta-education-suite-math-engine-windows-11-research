using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Several absolute values of linear expressions plus a linear remainder, such as |x - 1| + |x + 2| = 5. Each absolute value changes sign at one point, so the
/// line splits into intervals on which every sign is fixed. Each interval gives a linear equation, and only a root inside its own interval is kept.
/// </summary>
internal sealed class AbsoluteValueSumStrategy : ISolveStrategy
{
    public string Id => "absolute-value-sum";

    private const int MaximumTerms = 6;

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        if (request.Domain != SolveDomain.Real) return new Declined("absolute value in the complex domain is not supported");
        var f = Sub(left, right);
        var split = EquationSolver.Decompose(f, static n => n is FunctionExpression { Name: "abs", Arguments.Length: 1 });
        if (split is not { } parts || parts.Specials.Count < 2) return new Declined("fewer than two absolute values");
        if (parts.Specials.Count > MaximumTerms) return new Declined("too many absolute values");
        if (!Isolation.OnlyUnknown(parts.Remainder, variable) || parts.Remainder.DegreeIn(variable) > 1) return new Declined("the terms outside the absolute values are not linear in the unknown");

        var terms = new List<(Rational Coefficient, SparsePolynomial Argument)>();
        foreach (var (coefficient, body) in parts.Specials)
        {
            if (!TryPolynomial(((FunctionExpression)body).Arguments[0], out var argument) || !Isolation.OnlyUnknown(argument, variable) || argument.DegreeIn(variable) > 1)
                return new Declined("an absolute value argument is not linear in the unknown");
            terms.Add((coefficient, argument));
        }

        var breakpoints = terms.Where(static term => !term.Argument.IsZero)
            .Select(term => (Slope: Isolation.ConstantOf(term.Argument.CoefficientOf(variable, 1)), Intercept: Isolation.ConstantOf(term.Argument.CoefficientOf(variable, 0))))
            .Where(static line => line.Slope != Rational.Zero)
            .Select(static line => -line.Intercept / line.Slope)
            .Distinct().OrderBy(static point => point).ToList();

        var pieces = new List<(Rational? Lower, Rational? Upper, Rational Sample)>();
        if (breakpoints.Count == 0) pieces.Add((null, null, Rational.Zero));
        else
        {
            pieces.Add((null, breakpoints[0], breakpoints[0] - Rational.One));
            for (var index = 0; index + 1 < breakpoints.Count; index++)
                pieces.Add((breakpoints[index], breakpoints[index + 1], (breakpoints[index] + breakpoints[index + 1]) / new Rational(2, 1)));
            pieces.Add((breakpoints[^1], null, breakpoints[^1] + Rational.One));
        }

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("split-on-sign", SolverTransformationKind.AbsoluteValueBranchSplit, Equation(left, right), Equation(left, right),
                "Each absolute value changes sign at one point, so the line is split at " + string.Join(", ", breakpoints.Select(static point => point.ToString())) + " and each part is solved on its own.")
        };
        var candidates = new List<Candidate>();
        var wholeIntervals = new List<ExpressionNode>();
        foreach (var (lower, upper, sample) in pieces)
        {
            var piece = parts.Remainder;
            foreach (var (coefficient, argument) in terms)
            {
                var value = argument.IsZero ? Rational.Zero : Isolation.ConstantOf(argument.CoefficientOf(variable, 1)) * sample + Isolation.ConstantOf(argument.CoefficientOf(variable, 0));
                if (value == Rational.Zero) continue;
                piece = piece.Add(argument.Scale(value > Rational.Zero ? coefficient : -coefficient));
            }
            if (piece.IsZero)
            {
                ExpressionNode? span = null;
                if (lower is { } start) span = new BinaryExpression(">=", Sym(variable), Num(start));
                if (upper is { } end) span = span is null ? new BinaryExpression("<=", Sym(variable), Num(end)) : new BinaryExpression("and", span, new BinaryExpression("<=", Sym(variable), Num(end)));
                wholeIntervals.Add(span ?? new BinaryExpression("==", Int(0), Int(0)));
                continue;
            }
            if (piece.DegreeIn(variable) < 1) continue;
            var outcome = PolynomialSolutions.Candidates(piece, variable, request, Equation(left, right));
            if (outcome.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
            foreach (var candidate in outcome.Candidates)
            {
                if (candidate.RationalValue is not { } root) return new Declined("a root of a piece could not be placed in its interval");
                if (lower is { } low && root < low || upper is { } high && root > high) continue;
                if (candidates.Any(existing => existing.RationalValue == root)) continue;
                candidates.Add(candidate with { Trusted = false });
            }
        }
        if (wholeIntervals.Count > 0)
        {
            var holds = wholeIntervals.Concat(candidates.Select(candidate => (ExpressionNode)new BinaryExpression("==", Sym(variable), candidate.Value))).Aggregate(static (a, b) => new BinaryExpression("or", a, b));
            return new Produced(InequalitySolver.Reroute(request, Id, steps, holds));
        }
        return new Produced(EquationSolver.Finite(request, Id, steps, candidates));
    }
}
