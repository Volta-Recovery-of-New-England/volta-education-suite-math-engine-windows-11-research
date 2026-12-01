using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;
using static VoltaMathEngine.DifferentialEquations.OdeOperations;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Linear constant-coefficient equations of any order, a_n y^(n) + ... + a_1 y' + a_0 y = f(x). The characteristic polynomial is factored over the rationals into linear and
/// quadratic factors, each factor gives its part of the basis with its multiplicity, and forcing built from polynomials, exponentials, cosines and sines is handled by the
/// complex exponential operator identity. A characteristic polynomial with a factor that is not split that way is refused with the reason, never approximated.
/// </summary>
internal static partial class HigherOrderSolvers
{
    internal const string NthOrder = "ode-nth-order-constant-coefficient";
    internal const int MaxNthOrder = 12;

    private static readonly double[] ConstantSamples = [1.37, -0.61, 0.83, -1.19, 0.57, -0.93, 1.11, -0.29, 0.71, -1.43, 0.47, -0.79];

    private static bool IsZeroComplex(ComplexRational value) => value.Re == Rational.Zero && value.Im == Rational.Zero;

    /// <summary>The basis of the homogeneous equation and its distinct characteristic roots, or null with the reason when the polynomial does not split over the rationals into linear and quadratic factors.</summary>
    internal static List<ExpressionNode>? NthBasis(RPoly polynomial, string x, out List<ExpressionNode> roots, out string? reason)
    {
        roots = [];
        reason = null;
        var xe = Ex.Sym(x);
        var factorization = PolynomialFactoring.Factor(polynomial);
        if (factorization.Unfactored.Length > 0)
        {
            var degree = factorization.Unfactored.Max(static f => f.Poly.Degree);
            reason = $"The characteristic polynomial has a factor of degree {degree} with no rational root that does not split into quadratics over the rationals, so its roots are not located exactly. No solution is claimed.";
            return null;
        }
        var groups = new List<(int Kind, double Key, double Tie, List<ExpressionNode> Functions, List<ExpressionNode> Roots)>();

        ExpressionNode Power(int j) => j == 0 ? Ex.Int(1) : j == 1 ? xe : Ex.Pow(xe, Ex.Int(j));
        ExpressionNode Product(params ExpressionNode[] parts)
        {
            ExpressionNode? result = null;
            foreach (var part in parts) if (!(Ex.TryRational(part, out var one) && one == Rational.One)) result = result is null ? part : Ex.Mul(result, part);
            return result ?? Ex.Int(1);
        }
        ExpressionNode? Exponential(ExpressionNode root) => Ex.IsZero(root) ? null : Ex.Fn("exp", Ex.Mul(root, xe));
        double Value(ExpressionNode node) => TryNumber(node, out var v) ? v : double.NaN;

        foreach (var factor in factorization.Factors)
        {
            var m = factor.Multiplicity;
            if (factor.Poly.Degree == 1)
            {
                var root = Ex.Rat(-factor.Poly[0]);
                var exp = Exponential(root);
                groups.Add((0, Value(root), 0, [.. Enumerable.Range(0, m).Select(j => exp is null ? Power(j) : Product(Power(j), exp))], [root]));
                continue;
            }
            var (p, q) = (factor.Poly[1], factor.Poly[0]);
            var disc = p * p - new Rational(4, 1) * q;
            if (disc > Rational.Zero)
            {
                foreach (var sign in new[] { -1, 1 })
                {
                    var root = Root(-p, disc, new Rational(2, 1), sign);
                    var exp = Exponential(root)!;
                    groups.Add((0, Value(root), 0, [.. Enumerable.Range(0, m).Select(j => Product(Power(j), exp))], [root]));
                }
                continue;
            }
            var alpha = Ex.Rat(-p / new Rational(2, 1));
            var beta = SquareRootOver(-disc, new Rational(2, 1));
            var envelope = Exponential(alpha);
            var cos = Ex.Fn("cos", Ex.Mul(beta, xe));
            var sin = Ex.Fn("sin", Ex.Mul(beta, xe));
            var functions = new List<ExpressionNode>();
            for (var j = 0; j < m; j++)
            {
                functions.Add(envelope is null ? Product(Power(j), cos) : Product(Power(j), envelope, cos));
                functions.Add(envelope is null ? Product(Power(j), sin) : Product(Power(j), envelope, sin));
            }
            var imaginary = Ex.Mul(beta, Ex.Sym("i"));
            var realPart = Ex.IsZero(alpha);
            ExpressionNode lower = realPart ? Ex.Neg(imaginary) : new BinaryExpression("-", alpha, imaginary), upper = realPart ? imaginary : new BinaryExpression("+", alpha, imaginary);
            groups.Add((1, Value(alpha), Value(beta), functions, [lower, upper]));
        }
        var ordered = groups.OrderBy(static g => g.Kind).ThenBy(static g => g.Key).ThenBy(static g => g.Tie).ToList();
        roots = [.. ordered.SelectMany(static g => g.Roots)];
        return [.. ordered.SelectMany(static g => g.Functions)];
    }

    /// <summary>The distinct characteristic roots of a_n r^n + ... + a_0 for the explanation shown under the solution, or null when they are not located exactly.</summary>
    internal static IReadOnlyList<ExpressionNode>? NthOrderRoots(IReadOnlyList<Rational> highestFirst)
    {
        var polynomial = new RPoly(highestFirst.Reverse());
        if (polynomial.IsZero || polynomial.Degree < 1) return null;
        return NthBasis(polynomial, "x", out var roots, out _) is null ? null : roots;
    }

    /// <summary>The polynomial u with L[u e^(lambda x)] = x^m e^(lambda x) for L = P(D), and the multiplicity of lambda as a root of P. With r_j = P^(j)(lambda) / j! and s the first nonzero one, D^s R(D) u = x^m is solved by inverting the series R.</summary>
    private static (ComplexRational[] U, int Multiplicity) NthParticularPolynomial(RPoly polynomial, ComplexRational lambda, int m)
    {
        var n = polynomial.Degree;
        var taylor = Enumerable.Range(0, n + 1).Select(i => ComplexRational.Real(polynomial[i])).ToArray();
        for (var i = 0; i <= n; i++)
            for (var k = n - 1; k >= i; k--) taylor[k] += lambda * taylor[k + 1];
        var s = 0;
        while (s < n && IsZeroComplex(taylor[s])) s++;
        var rho = taylor.Skip(s).ToArray();
        var inverse = new ComplexRational[m + 1];
        inverse[0] = ComplexRational.Real(Rational.One) / rho[0];
        for (var i = 1; i <= m; i++)
        {
            var sum = ComplexRational.Zero;
            for (var k = 1; k <= Math.Min(i, rho.Length - 1); k++) sum += rho[k] * inverse[i - k];
            inverse[i] = (ComplexRational.Zero - sum) / rho[0];
        }
        var w = new ComplexRational[m + 1];
        var falling = Rational.One;
        for (var i = 0; i <= m; i++)
        {
            w[m - i] = ComplexRational.Real(falling) * inverse[i];
            falling *= new Rational(m - i, 1);
        }
        for (var repeat = 0; repeat < s; repeat++)
        {
            var integrated = new ComplexRational[w.Length + 1];
            integrated[0] = ComplexRational.Zero;
            for (var p = 0; p < w.Length; p++) integrated[p + 1] = w[p] / ComplexRational.Real(new Rational(p + 1, 1));
            w = integrated;
        }
        return (w, s);
    }

    private static SymbolicResult EvaluateNthOrder(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeconstn", NthOrder, 3, 5, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length == 4) return Fail("Initial values need the point and one value per derivative below the order: odeconstn(vector(an, ..., a0), f, x, x0, vector(y0, y1, ...)).", NthOrder);
        if (args[0] is not FunctionExpression { Name: "vector" } list || list.Arguments.Length < 2 || list.Arguments.Length > MaxNthOrder + 1)
            return Fail($"The first argument must be vector(an, ..., a1, a0), the coefficients from the highest derivative down, for an order from 1 to {MaxNthOrder}.", NthOrder);
        if (args[2] is not SymbolExpression xs) return Fail("The third argument must be the independent variable name.", NthOrder);
        var coefficients = new Rational[list.Arguments.Length];
        for (var i = 0; i < coefficients.Length; i++)
            if (!Ex.TryRational(list.Arguments[i], out coefficients[i])) return Fail("Every coefficient must be a rational number.", NthOrder);
        var n = coefficients.Length - 1;
        if (coefficients[0] == Rational.Zero) return Fail($"The leading coefficient is zero, so the equation is not of order {n}.", NthOrder);
        var x = xs.Name;
        var xe = (ExpressionNode)xs;
        var f = Simplify(args[1]);
        if (Ex.FreeSymbols(f).Any(s => s != x)) return Fail("The forcing may depend only on the independent variable.", NthOrder);
        if (!TryForcing(f, x, out var terms))
            return Fail("The forcing is outside the supported family: sums of rational multiples of x^m, exp(kx), cos(wx) and sin(wx) and their products with at most one trigonometric factor, with rational k and w. Another method (variation of parameters) is needed.", NthOrder);

        var polynomial = new RPoly(coefficients.Reverse());
        var basis = NthBasis(polynomial, x, out var roots, out var reason);
        if (basis is null) return Fail(reason!, NthOrder);
        if (basis.Count != n) return Fail("The solution basis does not have one function per order, so no solution is claimed.", NthOrder);

        var rules = new List<string> { "characteristic-polynomial", "roots-of-the-characteristic-polynomial-with-multiplicity" };
        var particular = AssembleParticular(terms, x, (lambda, power) => NthParticularPolynomial(polynomial, lambda, power), out var maxResonance);
        if (maxResonance > 0) rules.Add($"resonance-the-forcing-exponent-is-a-characteristic-root-of-multiplicity-{maxResonance}-so-the-trial-solution-carries-x-to-that-power");

        var hasValues = args.Length == 5;
        ExpressionNode[] constants = [.. Enumerable.Range(1, n).Select(static i => (ExpressionNode)Ex.Sym("C" + i))];
        if (hasValues)
        {
            if (args[4] is not FunctionExpression { Name: "vector" } values || values.Arguments.Length != n)
                return Fail($"An equation of order {n} takes {n} initial values at one point, written vector(y0, y1, ..., y{n - 1}) for the unknown and its derivatives.", NthOrder);
            var fitted = FitNthConstants(basis, particular, x, args[3], [.. values.Arguments], out var fitReason);
            if (fitted is null) return Fail(fitReason!, NthOrder);
            constants = fitted;
        }
        ExpressionNode homogeneous = Ex.Mul(constants[0], basis[0]);
        for (var i = 1; i < n; i++) homogeneous = Ex.Add(homogeneous, Ex.Mul(constants[i], basis[i]));
        homogeneous = Simplify(homogeneous);
        var solution = Ex.IsZero(particular) ? homogeneous : Ex.Add(homogeneous, particular);
        if (hasValues) solution = OdeTermCollector.Ordered(Simplify(solution));

        var verdict = NthResidual(solution, x, coefficients, f, hasValues ? [] : [.. Enumerable.Range(1, n).Select(static i => "C" + i)]);
        if (verdict == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", NthOrder);
        if (hasValues && NthInitialError(solution, x, args[3], [.. ((FunctionExpression)args[4]).Arguments]) is { } mismatch) return Fail(mismatch, NthOrder);
        rules.Add(OdeSupport.VerificationRule(verdict));
        return SymbolicResult.Evaluated(solution, NthOrder) with { Rules = [.. rules] };
    }

    /// <summary>Derivatives 0..order of an expression, each simplified; null when one cannot be differentiated exactly.</summary>
    private static ExpressionNode[]? Derivatives(ExpressionNode expression, string x, int order)
    {
        var result = new ExpressionNode[order + 1];
        result[0] = expression;
        for (var k = 1; k <= order; k++)
        {
            var d = Diff(result[k - 1], x);
            if (d is null) return null;
            result[k] = Simplify(d);
        }
        return result;
    }

    /// <summary>Solves the n by n system for the constants: row k says the k-th derivative of the solution at x0 equals the prescribed value. Entries stay exact; the floating solution only cross-checks them.</summary>
    private static ExpressionNode[]? FitNthConstants(List<ExpressionNode> basis, ExpressionNode particular, string x, ExpressionNode x0, ExpressionNode[] values, out string? reason)
    {
        reason = null;
        var n = basis.Count;
        var basisDerivatives = new ExpressionNode[n][];
        for (var i = 0; i < n; i++)
        {
            var d = Derivatives(basis[i], x, n - 1);
            if (d is null) { reason = "The basis could not be differentiated exactly."; return null; }
            basisDerivatives[i] = d;
        }
        var particularDerivatives = Derivatives(particular, x, n - 1);
        if (particularDerivatives is null) { reason = "The particular solution could not be differentiated exactly."; return null; }
        ExpressionNode At(ExpressionNode node) => Simplify(Ex.Substitute(node, x, x0));
        var matrix = new ExpressionNode[n, n];
        var right = new ExpressionNode[n];
        for (var k = 0; k < n; k++)
        {
            for (var i = 0; i < n; i++) matrix[k, i] = At(basisDerivatives[i][k]);
            right[k] = Simplify(Ex.Sub(values[k], At(particularDerivatives[k])));
        }

        var numeric = new double[n, n + 1];
        for (var k = 0; k < n; k++)
        {
            for (var i = 0; i < n; i++) if (!TryNumber(matrix[k, i], out numeric[k, i])) { reason = "The solution basis is undefined at the starting point."; return null; }
            if (!TryNumber(right[k], out numeric[k, n])) { reason = "An initial value or the particular solution is undefined at the starting point."; return null; }
        }
        var approximate = SolveDoubles(numeric, n);
        if (approximate is null) { reason = "The initial values cannot be fitted: the basis is singular at the starting point."; return null; }

        var exact = SolveExact(matrix, right, n);
        if (exact is not null)
        {
            var agrees = true;
            for (var i = 0; i < n && agrees; i++)
                agrees = TryNumber(exact[i], out var v) && Math.Abs(v - approximate[i]) <= 1e-8 * Math.Max(1, Math.Abs(approximate[i]));
            if (agrees) return exact;
        }
        return [.. approximate.Select(ExactConstant)];
    }

    private static double[]? SolveDoubles(double[,] augmented, int n)
    {
        var scale = 1.0;
        for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) scale = Math.Max(scale, Math.Abs(augmented[r, c]));
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var r = col + 1; r < n; r++) if (Math.Abs(augmented[r, col]) > Math.Abs(augmented[pivot, col])) pivot = r;
            if (Math.Abs(augmented[pivot, col]) <= 1e-12 * scale) return null;
            if (pivot != col) for (var c = col; c <= n; c++) (augmented[col, c], augmented[pivot, c]) = (augmented[pivot, c], augmented[col, c]);
            for (var r = 0; r < n; r++)
            {
                if (r == col) continue;
                var factor = augmented[r, col] / augmented[col, col];
                for (var c = col; c <= n; c++) augmented[r, c] -= factor * augmented[col, c];
            }
        }
        return [.. Enumerable.Range(0, n).Select(i => augmented[i, n] / augmented[i, i])];
    }

    private static ExpressionNode[]? SolveExact(ExpressionNode[,] matrix, ExpressionNode[] right, int n)
    {
        try
        {
            var m = (ExpressionNode[,])matrix.Clone();
            var b = (ExpressionNode[])right.Clone();
            for (var col = 0; col < n; col++)
            {
                var pivot = -1;
                for (var r = col; r < n && pivot < 0; r++) if (!Ex.IsZero(m[r, col])) pivot = r;
                if (pivot < 0) return null;
                if (pivot != col)
                {
                    for (var c = 0; c < n; c++) (m[col, c], m[pivot, c]) = (m[pivot, c], m[col, c]);
                    (b[col], b[pivot]) = (b[pivot], b[col]);
                }
                for (var r = 0; r < n; r++)
                {
                    if (r == col || Ex.IsZero(m[r, col])) continue;
                    var factor = Simplify(Ex.Div(m[r, col], m[col, col]));
                    for (var c = col; c < n; c++) m[r, c] = Simplify(Ex.Sub(m[r, c], Ex.Mul(factor, m[col, c])));
                    b[r] = Simplify(Ex.Sub(b[r], Ex.Mul(factor, b[col])));
                }
            }
            return [.. Enumerable.Range(0, n).Select(i => Simplify(Ex.Div(b[i], m[i, i])))];
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException) { return null; }
    }

    /// <summary>Substitutes the candidate and its derivatives into the equation at sample points; any sample where the residual is not tiny relative to the size of its terms fails the check.</summary>
    private static ResidualOutcome NthResidual(ExpressionNode solution, string x, Rational[] highestFirst, ExpressionNode forcing, string[] constants)
    {
        var n = highestFirst.Length - 1;
        var derivatives = Derivatives(solution, x, n);
        if (derivatives is null) return ResidualOutcome.NoSamples;
        var samples = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        for (var i = 0; i < constants.Length; i++) samples[constants[i]] = Ex.Literal(ConstantSamples[i % ConstantSamples.Length]);
        var compiled = new List<(Func<double, double> Evaluate, double Sign)>();
        void Add(ExpressionNode term, double sign)
        {
            var bound = samples.Count == 0 ? term : SymbolicEngine.Substitute(term, samples);
            if (DoubleFunction.TryCompile(bound, x, out var function, out _)) compiled.Add((function, sign));
        }
        for (var k = 0; k <= n; k++)
        {
            var coefficient = highestFirst[n - k];
            if (coefficient != Rational.Zero) Add(Ex.Mul(Ex.Rat(coefficient), derivatives[k]), 1);
        }
        if (!Ex.IsZero(forcing)) Add(forcing, -1);
        var expected = (highestFirst.Count(static c => c != Rational.Zero)) + (Ex.IsZero(forcing) ? 0 : 1);
        if (compiled.Count != expected) return ResidualOutcome.NoSamples;
        var sampled = 0;
        foreach (var point in new[] { 0.3, 0.7, 1.1, 1.9, 2.6 })
        {
            double residual = 0, scale = 0;
            var defined = true;
            foreach (var (evaluate, sign) in compiled)
            {
                double value;
                try { value = evaluate(point); } catch (Exception) { defined = false; break; }
                if (!double.IsFinite(value)) { defined = false; break; }
                residual += sign * value;
                scale += Math.Abs(value);
            }
            if (!defined) continue;
            sampled++;
            if (Math.Abs(residual) > 1e-8 * Math.Max(1, scale)) return ResidualOutcome.Failed;
        }
        return sampled == 0 ? ResidualOutcome.NoSamples : ResidualOutcome.Verified;
    }

    private static string? NthInitialError(ExpressionNode solution, string x, ExpressionNode x0, ExpressionNode[] values)
    {
        var derivatives = Derivatives(solution, x, values.Length - 1);
        if (derivatives is null) return "The solution could not be differentiated to check the initial values.";
        for (var k = 0; k < values.Length; k++)
        {
            if (!TryNumber(Simplify(values[k]), out var want)) continue;
            if (!TryNumber(Simplify(Ex.Substitute(derivatives[k], x, x0)), out var got)) continue;
            if (Math.Abs(got - want) > 1e-9 * Math.Max(1, Math.Abs(want)))
                return $"The solution gives a derivative of order {k} equal to {got:G10} at the starting point, not the requested {want:G10}.";
        }
        return null;
    }
}
