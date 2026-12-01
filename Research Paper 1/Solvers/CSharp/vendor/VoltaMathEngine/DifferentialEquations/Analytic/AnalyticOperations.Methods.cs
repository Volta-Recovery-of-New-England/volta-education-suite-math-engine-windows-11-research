using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

internal static partial class AnalyticOperations
{
    private static double Dbl(Rational value) => value.ToDouble();

    private static bool TryBoundary(ExpressionNode node, string operation, out SturmLiouvilleBoundary boundary, out SymbolicResult? failure)
    {
        boundary = SturmLiouvilleBoundary.Dirichlet;
        if (node is SymbolExpression symbol)
        {
            var name = symbol.Name.ToLowerInvariant();
            if (name == "dirichlet") { failure = null; return true; }
            if (name == "neumann") { boundary = SturmLiouvilleBoundary.Neumann; failure = null; return true; }
        }
        if (node is FunctionExpression { Name: "vector", Arguments.Length: 2 } pair
            && Ex.TryRational(pair.Arguments[0], out var alpha1) && Ex.TryRational(pair.Arguments[1], out var alpha2))
        {
            boundary = new SturmLiouvilleBoundary(alpha1, alpha2);
            if (boundary.IsValid) { failure = null; return true; }
            failure = Fail(operation, "A Robin end condition vector(c1, c2), meaning c1 y + c2 p y' = 0, needs c1 and c2 not both zero.");
            return false;
        }
        failure = Fail(operation, "An end condition must be dirichlet (the value is zero), neumann (the flux p y' is zero), or vector(c1, c2) with rational c1 and c2 for the Robin condition c1 y + c2 p y' = 0.");
        return false;
    }

    private static string BoundaryWords(SturmLiouvilleBoundary boundary)
        => boundary.IsNeumann ? "Neumann" : boundary.IsDirichlet ? "Dirichlet" : $"Robin ({Fmt(boundary.Alpha1)}) y + ({Fmt(boundary.Alpha2)}) p y' = 0";

    private static string ConditionWords(SturmLiouvilleBoundary boundary, string end)
        => boundary.IsDirichlet ? $"u = 0 at {end}" : boundary.IsNeumann ? $"p u' = 0 at {end}" : $"({Fmt(boundary.Alpha1)}) u + ({Fmt(boundary.Alpha2)}) p u' = 0 at {end}";

    // ---- Sturm-Liouville --------------------------------------------------------------------------------------------------------------

    // sturmliouville(p, q, w, x, a, b, n) or sturmliouville(p, q, w, x, a, b, n, left, right)
    private static SymbolicResult EvaluateSturmLiouville(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "sturmliouville", SturmLiouville, 7, 9, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 8) return Fail(SturmLiouville, "Give both end conditions or neither: sturmliouville(p, q, w, x, a, b, n, left, right).");
        if (!TryVariable(call.Arguments[3], SturmLiouville, out var x, out failure)) return failure!;
        if (!TryCoefficient(call.Arguments[0], x, SturmLiouville, "p", out var p, out failure)) return failure!;
        if (!TryCoefficient(call.Arguments[1], x, SturmLiouville, "q", out var q, out failure)) return failure!;
        if (!TryCoefficient(call.Arguments[2], x, SturmLiouville, "w", out var w, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[4], SturmLiouville, "The left end a", out var a, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[5], SturmLiouville, "The right end b", out var b, out failure)) return failure!;
        if (!TryCount(call.Arguments[6], SturmLiouville, "The index n", 1, 20, out var n, out failure)) return failure!;
        var left = SturmLiouvilleBoundary.Dirichlet;
        var right = SturmLiouvilleBoundary.Dirichlet;
        if (call.Arguments.Length == 9)
        {
            if (!TryBoundary(call.Arguments[7], SturmLiouville, out left, out failure)) return failure!;
            if (!TryBoundary(call.Arguments[8], SturmLiouville, out right, out failure)) return failure!;
        }

        var result = SturmLiouvilleSolver.SolveIndex(SturmLiouvilleProblem.Separated(p, q, w, a, b, left, right), n);
        if (result.Disposition == SturmLiouvilleDisposition.Refused) return Fail(SturmLiouville, $"refused: {result.Reason}");
        if (result.Disposition == SturmLiouvilleDisposition.Blocked) return Blocked(SturmLiouville, result.Reason);
        var pair = result.Pair!;

        ExpressionNode answer = pair.Exact is { } exact
            ? Ex.Add(Ex.Mul(Ex.Rat(exact.PiSquaredCoefficient), Ex.Pow(Ex.Pi, 2)), Ex.Rat(exact.Shift))
            : LinearAlgebra.ApproximateNumber.Write(pair.Value);
        var singular = pair.SingularEnds;
        string EndWords(SturmLiouvilleBoundary condition, bool isSingular) => isSingular ? "a boundedness" : $"a {BoundaryWords(condition)}";
        var notes = new List<string>
        {
            $"Eigenvalue number {n} (counting from 1, in increasing order) of -(p y')' + q y = lambda w y on [{Fmt(a)}, {Fmt(b)}], with {EndWords(left, singular?.Left == true)} condition at the left end and {EndWords(right, singular?.Right == true)} condition at the right end.",
            pair.Certificate.Certified
                ? $"The index is certified: the eigenfunction has the {pair.Certificate.ExpectedZeros} zeros that eigenvalue number {n} requires."
                : "The index could not be certified.",
        };
        if (pair.Exact is null)
        {
            notes.Add($"The value is the decimal {pair.Value:R} with an error estimate of {pair.ErrorEstimate:E2}. It is not a closed form.");
            if (pair.Comparison.Agrees) notes.Add("Two independent numerical routes, shooting and collocation, agree within their tolerance.");
        }
        foreach (var (isSingular, end) in new[] { (singular?.Left == true, a), (singular?.Right == true, b) })
            if (isSingular)
                notes.Add($"p vanishes at x = {Fmt(end)} (a simple zero), so that end is singular: one solution is analytic there and every other grows like log|x - {Fmt(end)}|. "
                    + "The eigenfunction is the bounded solution (the Friedrichs condition, under which p y' tends to 0), which takes the place of the condition stated for that end; a value condition such as y = 0 cannot be imposed at a singular end.");
        if (pair.Multiplicity > 1) notes.Add($"The eigenvalue has multiplicity {pair.Multiplicity}.");
        return Answer(SturmLiouville, answer, pair.Status, null, notes);
    }

    // ---- Green's function -------------------------------------------------------------------------------------------------------------

    // greens(p, q, x, a, b, sign, s [, xp] [, left, right]), sign 1 for (p u')' + q u or -1 for -(p u')' + q u; the ends are Dirichlet unless both conditions are given
    private static SymbolicResult EvaluateGreens(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "greens", Greens, 7, 10, out var call, out var failure)) return failure!;
        var leftCondition = SturmLiouvilleBoundary.Dirichlet;
        var rightCondition = SturmLiouvilleBoundary.Dirichlet;
        var pointArguments = call.Arguments.Length;
        if (call.Arguments.Length >= 9)
        {
            if (!TryBoundary(call.Arguments[^2], Greens, out leftCondition, out failure)) return failure!;
            if (!TryBoundary(call.Arguments[^1], Greens, out rightCondition, out failure)) return failure!;
            pointArguments -= 2;
        }
        if (!TryVariable(call.Arguments[2], Greens, out var x, out failure)) return failure!;
        if (!TryCoefficient(call.Arguments[0], x, Greens, "p", out var p, out failure)) return failure!;
        if (!TryCoefficient(call.Arguments[1], x, Greens, "q", out var q, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[3], Greens, "The left end a", out var a, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[4], Greens, "The right end b", out var b, out failure)) return failure!;
        if (!Ex.TryRational(call.Arguments[5], out var sign) || (sign != Rational.One && sign != -Rational.One))
            return Fail(Greens, "The convention must be stated as the sign in front of (p u')': 1 for the operator (p u')' + q u, or -1 for -(p u')' + q u. The two differ by a sign, so none is assumed.");
        var convention = sign == Rational.One ? GreensConvention.PlusFlux : GreensConvention.MinusFlux;
        if (!TryRationalValue(call.Arguments[6], Greens, "The source point s", out var s, out failure)) return failure!;
        if (!(a < s && s < b)) return Fail(Greens, "The source point s must lie strictly between the ends.");
        Rational? at = null;
        if (pointArguments == 8)
        {
            if (!TryRationalValue(call.Arguments[7], Greens, "The evaluation point", out var xp, out failure)) return failure!;
            if (xp < a || xp > b) return Fail(Greens, "The evaluation point must lie between the ends.");
            at = xp;
        }

        var built = GreensFunctionSolver.Build(new GreensProblem(p, q, a, b, leftCondition, rightCondition, convention));
        if (built.Disposition == GreensDisposition.Refused) return Fail(Greens, $"refused: {built.Reason}");
        if (built.Disposition == GreensDisposition.Blocked) return Blocked(Greens, built.Reason);
        var function = built.Function!;

        var operatorText = convention == GreensConvention.PlusFlux ? "(p u')' + q u" : "-(p u')' + q u";
        var notes = new List<string>
        {
            leftCondition.IsDirichlet && rightCondition.IsDirichlet
                ? $"Green's function G(x, s) of the operator {operatorText} on [{Fmt(a)}, {Fmt(b)}] with u = 0 at both ends, for the source point s = {Fmt(s)}."
                : $"Green's function G(x, s) of the operator {operatorText} on [{Fmt(a)}, {Fmt(b)}] with {ConditionWords(leftCondition, Fmt(a))} and {ConditionWords(rightCondition, Fmt(b))}, for the source point s = {Fmt(s)}.",
        };
        ExpressionNode answer;
        var branches = function.Kernel.ExactBranches(s);
        if (at is { } point)
        {
            if (function.TryEvaluateExact(point, s, out var exactValue)) answer = Ex.Rat(exactValue);
            else answer = LinearAlgebra.ApproximateNumber.Write(function.Evaluate(Dbl(point), Dbl(s)));
            notes.Add($"The value of G({Fmt(point)}, {Fmt(s)}), taking the branch for x {(point < s ? "below" : "at or above")} s.");
        }
        else if (branches is not null)
        {
            answer = Ex.Fn("vector", ToExpression(branches.Left, x), ToExpression(branches.Right, x));
            notes.Add($"The answer is vector(left, right): the first branch holds for {x} below {Fmt(s)} and the second for {x} at or above it.");
        }
        else return Fail(Greens, "This Green's function has no exact form here. Give an evaluation point as an eighth argument to get a numerical value.");

        notes.Add(function.Resonant
            ? "The problem is resonant: the homogeneous equation has a nonzero solution with these ends, so this is a modified Green's function and the equation is solvable only for forcing that is orthogonal to it."
            : "The problem is not resonant: the homogeneous equation has only the zero solution with these ends.");
        if (function.Identities.Checks.Count > 0)
            notes.Add("Identity checks: " + string.Join("; ", function.Identities.Checks.Select(c => $"{c.Name} {(c.Passed ? "passed" : "FAILED")}{(c.Exact ? " (exact)" : "")}")) + ".");
        return Answer(Greens, answer, function.Status, "The Green's function was not confirmed.", notes);
    }

    // ---- boundary layer ----------------------------------------------------------------------------------------------------------------

    private static ExpressionNode OuterExponent(PerturbationOuterExponent exponent, string x, ExpressionNode at)
    {
        var sum = Ex.Substitute(exponent.PolynomialPart.Antiderivative().ToExpression(x), x, at);
        foreach (var (pole, coefficient, power) in exponent.Terms)
        {
            var distance = Ex.Sub(at, Ex.Rat(pole));
            var term = power == 1
                ? Ex.Mul(Ex.Rat(coefficient), Ex.Fn("ln", Ex.Fn("abs", distance)))
                : Ex.Mul(Ex.Rat(coefficient / new Rational(1 - power, 1)), Ex.Pow(distance, 1 - power));
            sum = Ex.Add(sum, term);
        }
        return sum;
    }

    // boundarylayer(a, b, x, L, R, yL, yR) or boundarylayer(a, b, x, L, R, yL, yR, eps, xp); a and b are polynomials in x
    private static SymbolicResult EvaluateBoundaryLayer(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "boundarylayer", BoundaryLayer, 7, 9, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 8) return Fail(BoundaryLayer, "For a number, give both eps and the point: boundarylayer(a, b, x, L, R, yL, yR, eps, xp).");
        if (!TryVariable(call.Arguments[2], BoundaryLayer, out var x, out failure)) return failure!;
        if (x == "eps") return Fail(BoundaryLayer, "The variable must not be named eps: eps is the small parameter.");
        if (!RPoly.TryParse(call.Arguments[0], x, out var a)) return Fail(BoundaryLayer, $"The coefficient a of y' must be a polynomial in {x} with rational coefficients.");
        if (!RPoly.TryParse(call.Arguments[1], x, out var b)) return Fail(BoundaryLayer, $"The coefficient b of y must be a polynomial in {x} with rational coefficients.");
        if (!TryRationalValue(call.Arguments[3], BoundaryLayer, "The left end L", out var lo, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[4], BoundaryLayer, "The right end R", out var hi, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[5], BoundaryLayer, "The left value yL", out var leftValue, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[6], BoundaryLayer, "The right value yR", out var rightValue, out failure)) return failure!;

        var result = PerturbationBoundaryLayer.Solve(a, b, lo, hi, leftValue, rightValue);
        if (result.Refusal is not null) return Refused(BoundaryLayer, result.Refusal);
        var exponent = result.Exponent!;
        var atLeft = result.Side == PerturbationLayerSide.Left;
        var notes = new List<string>
        {
            $"The boundary layer sits at the {(atLeft ? "left" : "right")} end, {x} = {Fmt(result.Edge)}, and is about eps/{Fmt(result.DecayRate)} thick.",
            "The outer solution satisfies a y' + b y = 0 and takes the value given at the other end.",
            "This is the leading-order matched approximation: the error is not bounded here, and it is meaningful for small positive eps only.",
        };

        ExpressionNode answer;
        if (call.Arguments.Length == 9)
        {
            if (!OdeOperations.TryNumber(call.Arguments[7], out var eps) || eps <= 0) return Fail(BoundaryLayer, "eps must be a positive number.");
            if (!OdeOperations.TryNumber(call.Arguments[8], out var point) || point < Dbl(lo) || point > Dbl(hi)) return Fail(BoundaryLayer, "The evaluation point must be a number between the ends.");
            var value = result.Composite(eps, point);
            if (!double.IsFinite(value)) return Fail(BoundaryLayer, "The composite is not a finite number at this eps and point.");
            answer = LinearAlgebra.ApproximateNumber.Write(value);
            notes.Add($"The value is the composite approximation at eps = {eps:R} and {x} = {point:R}, a decimal and not an exact value.");
        }
        else if (exponent.QuadraticTerms.Count > 0)
        {
            return Fail(BoundaryLayer, "refused: the outer solution contains an arctangent or a logarithm of an irreducible quadratic, which is not written as a formula here. Give eps and a point as the last two arguments to get a number.");
        }
        else
        {
            var farEnd = atLeft ? hi : lo;
            var farValue = atLeft ? rightValue : leftValue;
            var edgeValue = atLeft ? leftValue : rightValue;
            ExpressionNode Outer(ExpressionNode at) => Ex.Mul(Ex.Rat(farValue), Ex.Fn("exp", Ex.Sub(OuterExponent(exponent, x, Ex.Rat(farEnd)), OuterExponent(exponent, x, at))));
            var edge = Ex.Rat(result.Edge);
            var amplitude = Ex.Sub(Ex.Rat(edgeValue), Outer(edge));
            var rate = atLeft ? -result.DecayRate : result.DecayRate;
            var inner = Ex.Mul(amplitude, Ex.Fn("exp", Ex.Div(Ex.Mul(Ex.Rat(rate), Ex.Sub(Symbol(x), edge)), Symbol("eps"))));
            answer = Ex.Add(Outer(Symbol(x)), inner);
            notes.Add("The answer is outer solution plus a correction that is large only within the layer, written with the symbol eps.");
        }
        return Answer(BoundaryLayer, answer, result.Status, "A leading-order matched asymptotic approximation; its error is not bounded.", notes);
    }

    // ---- WKB ---------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode ElementExpression(WkbElement element, string x, ExpressionNode root)
    {
        ExpressionNode? sum = null;
        if (!element.R.IsZero) sum = ToExpression(element.R, x);
        if (!element.T.IsZero)
        {
            var factor = ToExpression(element.T, x);
            var term = Ex.IsOne(factor) ? root : Ex.Mul(factor, root);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    // wkb(Q, x, a, b, n): eps^2 y'' = Q(x) y on [a, b], with Q a polynomial in x and n the highest order carried
    private static SymbolicResult EvaluateWkb(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "wkb", Wkb, 5, 5, out var call, out var failure)) return failure!;
        if (!TryVariable(call.Arguments[1], Wkb, out var x, out failure)) return failure!;
        if (x == "eps") return Fail(Wkb, "The variable must not be named eps: eps is the small parameter.");
        if (!RPoly.TryParse(call.Arguments[0], x, out var q)) return Fail(Wkb, $"Q must be a polynomial in {x} with rational coefficients.");
        if (!TryRationalValue(call.Arguments[2], Wkb, "The left end a", out var lo, out failure)) return failure!;
        if (!TryRationalValue(call.Arguments[3], Wkb, "The right end b", out var hi, out failure)) return failure!;
        if (!TryCount(call.Arguments[4], Wkb, "The order n", 1, WkbApproximation.MaximumOrder, out var order, out failure)) return failure!;

        var result = WkbApproximation.Solve(q, lo, hi, order);
        if (result.Refusal is not null) return Refused(Wkb, result.Refusal);

        var root = Ex.Fn("sqrt", q.ToExpression(x));
        ExpressionNode? sum = null;
        for (var n = 0; n < result.Coefficients.Count; n++)
        {
            if (result.Coefficients[n].IsZero) continue;
            var element = ElementExpression(result.Coefficients[n], x, root);
            var term = n == 1 ? element : Ex.Mul(Ex.Pow(Symbol("eps"), n - 1), element);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        var notes = new List<string>
        {
            "The answer is w = y'/y for a solution y of eps^2 y'' = Q y, as a series in eps: the term of order eps^(n-1) is the n-th WKB coefficient. A solution is y = exp(integral of w dx), and the opposite sign of the square root gives the second solution.",
            result.Region == WkbRegion.Exponential
                ? $"Q is positive on [{Fmt(lo)}, {Fmt(hi)}] and has no turning point there, so the solutions grow and decay exponentially."
                : $"Q is negative on [{Fmt(lo)}, {Fmt(hi)}] and has no turning point there, so sqrt(Q) is imaginary and the solutions oscillate; real solutions are the real and imaginary parts.",
        };
        if (result.ErrorControl is { } control)
            notes.Add($"The leading term is proven up to an explicit bound: {control.Claim}. The higher terms carried beyond it are formal.");
        if (result.Residual is { } residual)
            notes.Add($"Put back into the Riccati equation eps^2 (w' + w^2) = Q, the coefficients of eps^0 through eps^{residual.VanishesThroughOrder} of the residual cancel exactly.");
        return Answer(Wkb, sum!, result.Status, "An asymptotic series in eps: it is not shown to converge and its error is not bounded.", notes);
    }
}
