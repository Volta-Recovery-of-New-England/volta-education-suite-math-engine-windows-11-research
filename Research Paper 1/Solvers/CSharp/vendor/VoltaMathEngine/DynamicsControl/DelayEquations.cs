using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.SpecialFunctions.Named;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms.Conformal;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>A retarded equation y′ = F(t, y(t), y(t − τ)) with the history φ on [−τ, 0]; <see cref="Rhs"/> holds y(t) as y and y(t − τ) as the lag symbol.</summary>
internal sealed record DelayProblem(ExpressionNode Rhs, string T, string Y, double Tau, ExpressionNode TauNode, ExpressionNode History, ExpressionNode? Start, bool HasLag);

/// <summary>One piece of the method of steps on [Start, End], with whether it was confirmed by substitution.</summary>
internal sealed record DelayPiece(ExpressionNode Start, ExpressionNode End, ExpressionNode Piece, bool? Verified);

/// <summary>The pieces, y at the end, and the slopes of the history and of the solution at t = 0, whose difference is the derivative jump there.</summary>
internal sealed record DelaySteps(IReadOnlyList<DelayPiece> Pieces, ExpressionNode EndValue, ExpressionNode HistorySlope, ExpressionNode SolutionSlope, bool? SlopeJumps);

/// <summary>A fourth-order delay Runge–Kutta run: grid times and values, the step, and the value with twice the step when it was run.</summary>
internal sealed record DelayRun(double[] Times, double[] Values, double Step, double? Coarse);

/// <summary>A characteristic root λ = W_k(−βτe^(ατ))/τ − α with its branch and the residual of λ + α + βe^(−λτ).</summary>
internal sealed record DelayRoot(long Branch, Complex Lambda, double Residual);

/// <summary>The roots on the searched branches, the rightmost one, and the stability decision: stable, unstable or marginal.</summary>
internal sealed record DelaySpectrum(IReadOnlyList<DelayRoot> Roots, DelayRoot Rightmost, string Decision, bool Decided, double Tolerance);

/// <summary>The zeros of det(λI − A₀ − A₁e^(−λτ)) in the rectangle [X0, X1] × [−Y, Y], which holds every root with real part at least X0.</summary>
internal sealed record DelaySystemRoots(ZeroSearchResult Search, double X0, double X1, double Y, double NormBound);

/// <summary>
/// Retarded delay equations with one constant delay: the method of steps in closed form, a fourth-order delay Runge–Kutta scheme whose step divides
/// the delay, characteristic roots of the scalar linear equation from the Lambert W function, and characteristic roots of linear systems by zero
/// localization. Neutral, state-dependent, distributed, advanced and multiple-delay equations are refused.
/// </summary>
internal static class DelayEquations
{
    internal const string LagName = "zz_dde_lag";

    internal const int MaximumPieces = 10;

    private const int MaximumPieceSize = 4000;

    internal const long MaximumSteps = 4_000_000;

    internal static DelayProblem Read(ExpressionNode f, string y, string t, ExpressionNode tauNode, ExpressionNode history, ExpressionNode? start)
    {
        if (y == t) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the unknown and the time variable must be different.");
        var tau = DynamicsSupport.Number(tauNode, "delay");
        if (tau <= 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the delay must be positive.");
        if (Mentions(history, y)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the history must be a function of {t} alone.");
        if (start is not null && Mentions(start, y)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the initial value must not mention the unknown.");
        foreach (var node in f.TraversePreOrder())
        {
            if (node is FunctionExpression { Name: "diff" or "derivative" or "D" } d && Mentions(d, y))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the right side contains a derivative of {y}, which makes a neutral or implicit equation; only retarded equations y′ = F(t, y(t), y(t − τ)) are supported.");
            if (node is FunctionExpression { Name: "int" or "integrate" or "integral" } i && Mentions(i, y))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the right side integrates {y}, which makes a distributed delay; only a single constant delay is supported.");
            if (node is SymbolExpression { Name: var name } && name.StartsWith(y + "_prime", StringComparison.Ordinal))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the right side contains a derivative of {y}, which makes a neutral or implicit equation; only retarded equations are supported.");
        }
        var delays = new List<double>();
        var hasLag = false;
        var rhs = SymbolicTraversal.Replace(f, node =>
        {
            if (node is not FunctionExpression { Name: var name } call || name != y) return null;
            if (call.Arguments.Length != 1) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"{y} takes one argument, the time at which it is evaluated.");
            var argument = call.Arguments[0];
            if (Mentions(argument, y))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the delayed argument {VariationalAlgebra.Text(argument)} depends on {y}, which makes a state-dependent delay; only a constant delay is supported.");
            var shift = Ex.Sub(Ex.Sym(t), argument);
            var constant = Ex.FreeSymbols(shift).All(s => s == t) && VariationalAlgebra.IsIdenticallyZero(VariationalAlgebra.D(shift, t)) == true;
            var lag = double.NaN;
            if (!constant || !NumericalOperations.TryConstant(VariationalAlgebra.Simplify(Ex.Substitute(shift, t, Ex.Int(0))), out lag) || !double.IsFinite(lag))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the argument {VariationalAlgebra.Text(argument)} is not {t} minus a constant, so the delay is not constant; only a constant delay is supported.");
            if (Math.Abs(lag) <= 1e-12 * Math.Max(1, tau)) return Ex.Sym(y);
            if (lag < 0)
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"{y}({VariationalAlgebra.Text(argument)}) looks ahead in time, which makes an advanced equation; only retarded equations are supported.");
            if (!delays.Any(d => Math.Abs(d - lag) <= 1e-12 * Math.Max(1, lag))) delays.Add(lag);
            hasLag = true;
            return Ex.Sym(LagName);
        });
        if (delays.Count > 1)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedDelayClass, $"the right side has the delays {string.Join(", ", delays.Select(DynamicsSupport.G))}; only a single constant delay is supported.");
        if (delays.Count == 1 && Math.Abs(delays[0] - tau) > 1e-12 * Math.Max(1, tau))
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the right side has the delay {DynamicsSupport.G(delays[0])}, but the delay argument is {DynamicsSupport.G(tau)}.");
        return new(rhs, t, y, tau, tauNode, history, start, hasLag);
    }

    private static bool Mentions(ExpressionNode node, string y)
        => node.TraversePreOrder().Any(n => n is SymbolExpression { Name: var s } && s == y || n is FunctionExpression { Name: var f } && f == y);

    // ---- method of steps --------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The method of steps up to <paramref name="endNode"/>: on each interval [(n − 1)τ, nτ] the delayed term is the previous piece shifted by τ, and
    /// y′ = c y + g(t) with constant c is integrated exactly as y = e^(c(t − t₀))y₀ + ∫ e^(c(t − s))g(s) ds. Every piece is checked by substitution.
    /// </summary>
    internal static DelaySteps Steps(DelayProblem p, ExpressionNode endNode)
    {
        var end = DynamicsSupport.Number(endNode, "end time");
        if (end <= 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the end time must be positive.");
        var count = (int)Math.Ceiling(end / p.Tau - 1e-12);
        if (count > MaximumPieces)
            throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the end time needs {count} pieces and at most {MaximumPieces} are built in closed form, because each piece grows; use ddesolve for a longer run.");
        var t = Ex.Sym(p.T);
        var initial = VariationalAlgebra.Simplify(p.Start ?? Ex.Substitute(p.History, p.T, Ex.Int(0)));
        var pieces = new List<DelayPiece>();
        var previous = p.History;
        for (var n = 1; n <= count; n++)
        {
            var start = n == 1 ? Ex.Int(0) : VariationalAlgebra.Simplify(Ex.Mul(Ex.Int(n - 1), p.TauNode));
            var stop = n == count ? endNode : VariationalAlgebra.Simplify(Ex.Mul(Ex.Int(n), p.TauNode));
            var lagged = Ex.Substitute(previous, p.T, Ex.Sub(t, p.TauNode));
            var g = VariationalAlgebra.Simplify(Ex.Substitute(p.Rhs, LagName, lagged));
            var c = VariationalAlgebra.Simplify(VariationalAlgebra.D(g, p.Y));
            if (Ex.Mentions(c, p.Y) || Ex.Mentions(c, p.T))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedClosedForm, $"on [{VariationalAlgebra.Text(start)}, {VariationalAlgebra.Text(stop)}] the equation is not linear in {p.Y} with a constant coefficient, so no closed-form piece is built; ddesolve integrates it numerically.");
            var forcing = VariationalAlgebra.Simplify(Ex.Substitute(g, p.Y, Ex.Int(0)));
            var y0 = n == 1 ? initial : VariationalAlgebra.Simplify(Ex.Substitute(previous, p.T, start));
            ExpressionNode piece;
            if (VariationalAlgebra.IsIdenticallyZero(c) == true)
            {
                var h = Antiderivative(forcing, p.T, start, stop);
                piece = Ex.Add(y0, Ex.Sub(h, Ex.Substitute(h, p.T, start)));
            }
            else
            {
                var h = Antiderivative(Ex.Mul(Ex.Fn("exp", Ex.Neg(Ex.Mul(c, t))), forcing), p.T, start, stop);
                piece = Ex.Mul(Ex.Fn("exp", Ex.Mul(c, t)), Ex.Add(Ex.Mul(y0, Ex.Fn("exp", Ex.Neg(Ex.Mul(c, start)))), Ex.Sub(h, Ex.Substitute(h, p.T, start))));
            }
            piece = Tidy(piece);
            if (piece.TraversePreOrder().Count() > MaximumPieceSize)
                throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the piece on [{VariationalAlgebra.Text(start)}, {VariationalAlgebra.Text(stop)}] has grown past {MaximumPieceSize} terms; use ddesolve.");
            var residual = Ex.Sub(VariationalAlgebra.D(piece, p.T), Ex.Substitute(g, p.Y, piece));
            var joins = Ex.Sub(Ex.Substitute(piece, p.T, start), y0);
            var verified = (VariationalAlgebra.IsIdenticallyZero(residual), VariationalAlgebra.IsIdenticallyZero(joins)) switch
            {
                (true, true) => (bool?)true,
                (false, _) or (_, false) => false,
                _ => null,
            };
            pieces.Add(new(start, stop, piece, verified));
            previous = piece;
        }
        var endValue = Tidy(Ex.Substitute(previous, p.T, endNode));
        var historySlope = Tidy(Ex.Substitute(VariationalAlgebra.D(p.History, p.T), p.T, Ex.Int(0)));
        var atZero = Ex.Substitute(Ex.Substitute(Ex.Substitute(p.Rhs, LagName, Ex.Substitute(p.History, p.T, Ex.Neg(p.TauNode))), p.Y, initial), p.T, Ex.Int(0));
        var solutionSlope = Tidy(atZero);
        var jumps = VariationalAlgebra.IsIdenticallyZero(Ex.Sub(historySlope, solutionSlope)) is { } same ? !same : (bool?)null;
        return new(pieces, endValue, historySlope, solutionSlope, jumps);
    }

    private static ExpressionNode Antiderivative(ExpressionNode integrand, string t, ExpressionNode start, ExpressionNode stop)
    {
        var result = SymbolicIntegrator.Integrate(VariationalAlgebra.Simplify(integrand), t);
        if (!result.IsExact)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedClosedForm, $"no exact antiderivative of {VariationalAlgebra.Text(integrand)} was found on [{VariationalAlgebra.Text(start)}, {VariationalAlgebra.Text(stop)}]; ddesolve integrates the equation numerically.");
        return Ex.Tidy(result.Antiderivative);
    }

    private static ExpressionNode Tidy(ExpressionNode expression)
    {
        var simplified = VariationalAlgebra.Simplify(expression);
        if (Ex.TryRational(simplified, out var exact)) return Ex.Rat(exact);
        return VariationalAlgebra.IsPolynomial(simplified, out var polynomial) ? Ex.Tidy(polynomial.ToDisplayExpression()) : VariationalAlgebra.Smaller(simplified);
    }

    // ---- delay Runge–Kutta ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The classical fourth-order Runge–Kutta stages with the step dividing τ, so that the delayed argument of the first and last stage falls on a
    /// grid point. The delayed value at a half step is the cubic Hermite interpolant of the stored values and slopes, which keeps the scheme fourth
    /// order; in the history it is φ itself. Breaking points nτ are grid points, so no interpolation cell straddles one.
    /// </summary>
    internal static DelayRun Integrate(Func<double, double, double, double> f, Func<double, double> history, double initial, double tau, double end, double step)
    {
        var (perDelay, steps) = Grid(tau, end, step);
        var values = Run(f, history, initial, perDelay, steps, step);
        double? coarse = perDelay % 2 == 0 && steps % 2 == 0 && steps >= 2 ? Run(f, history, initial, perDelay / 2, steps / 2, 2 * step)[^1] : null;
        return new(Enumerable.Range(0, steps + 1).Select(i => i * step).ToArray(), values, step, coarse);
    }

    internal static (int PerDelay, int Steps) Grid(double tau, double end, double step)
    {
        if (!(step > 0) || !double.IsFinite(step)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the step must be positive.");
        if (!(end > 0) || !double.IsFinite(end)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the end time must be positive.");
        var perDelay = Math.Round(tau / step);
        if (perDelay < 1 || Math.Abs(perDelay * step - tau) > 1e-9 * tau)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the step {DynamicsSupport.G(step)} must divide the delay {DynamicsSupport.G(tau)}, so that the delayed argument lands on the grid.");
        var steps = Math.Round(end / step);
        if (Math.Abs(steps * step - end) > 1e-9 * end)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the end time {DynamicsSupport.G(end)} must be a whole number of steps {DynamicsSupport.G(step)}.");
        if (steps > MaximumSteps) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the run needs {steps:0} steps and at most {MaximumSteps} are taken; use a larger step.");
        return ((int)perDelay, (int)steps);
    }

    private static double[] Run(Func<double, double, double, double> f, Func<double, double> history, double initial, int perDelay, int steps, double h)
    {
        var ys = new double[steps + 1];
        var fs = new double[steps + 1];
        ys[0] = initial;
        // The delayed value at time half·h/2 − τ, where half counts half steps from t = 0.
        double Lag(int half)
        {
            var index = half - 2 * perDelay;
            if (index < 0) return history(half * h / 2 - perDelay * h);
            var (k, odd) = (index / 2, index % 2);
            return odd == 0 ? ys[k] : (ys[k] + ys[k + 1]) / 2 + h * (fs[k] - fs[k + 1]) / 8;
        }
        for (var i = 0; i < steps; i++)
        {
            var t = i * h;
            var y = ys[i];
            var k1 = fs[i] = f(t, y, Lag(2 * i));
            var middle = Lag(2 * i + 1);
            var k2 = f(t + h / 2, y + h / 2 * k1, middle);
            var k3 = f(t + h / 2, y + h / 2 * k2, middle);
            var k4 = f(t + h, y + h * k3, Lag(2 * i + 2));
            ys[i + 1] = y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
            if (!double.IsFinite(ys[i + 1]))
                throw new DynamicsStop(DynamicsControlCodes.Unverified, $"the numerical solution became infinite or undefined near t = {DynamicsSupport.G(t + h)}, so no value is reported.");
        }
        return ys;
    }

    // ---- characteristic roots -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The roots of λ + α + βe^(−λτ) = 0 on the branches −K to K: with μ = (λ + α)τ the equation is μe^μ = −βτe^(ατ), so λ = W_k(−βτe^(ατ))/τ − α.
    /// A real negative argument lies on the cut, and the value from above is taken there. The rightmost root breaks ties toward the smallest |k|.
    /// </summary>
    internal static DelaySpectrum Characteristic(double alpha, double beta, double tau, int branches)
    {
        if (!(tau > 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the delay must be positive.");
        var z = new Complex(-beta * tau * Math.Exp(alpha * tau), 0);
        if (!double.IsFinite(z.Real)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "βτe^(ατ) overflows, so the roots cannot be computed.");
        var side = z.Real < 0 ? CutSide.Above : CutSide.None;
        var roots = new List<DelayRoot>();
        for (long k = -branches; k <= branches; k++)
        {
            if (z == Complex.Zero && k != 0) continue;
            var w = LambertWFunction.W(z, k, side);
            if (w.IsRefusal) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"W_{k} could not be evaluated: {w.Refusal}.");
            var lambda = w.Value / tau - alpha;
            var residual = Complex.Abs(lambda + alpha + beta * Complex.Exp(-lambda * tau)) / (1 + Complex.Abs(lambda) + Math.Abs(alpha) + Math.Abs(beta) * Complex.Abs(Complex.Exp(-lambda * tau)));
            roots.Add(new(k, lambda, residual));
        }
        // Conjugate roots on different branches have equal real parts up to rounding, so real parts within the tolerance count as a tie.
        var highest = roots.Max(static r => r.Lambda.Real);
        var rightmost = roots.Where(r => r.Lambda.Real >= highest - 1e-12 * (1 + Complex.Abs(r.Lambda)))
            .OrderBy(static r => Math.Abs(r.Branch)).ThenByDescending(static r => r.Branch).First();
        var tolerance = 1e-12 * (1 + Complex.Abs(rightmost.Lambda));
        var re = rightmost.Lambda.Real;
        var decision = re < -tolerance ? "stable" : re > tolerance ? "unstable" : "marginal";
        return new(roots, rightmost, decision, decision != "marginal", tolerance);
    }

    /// <summary>
    /// The roots of det(λI − A₀ − A₁e^(−λτ)) with real part at least <paramref name="left"/>. Any such root is an eigenvalue of A₀ + A₁e^(−λτ), so
    /// |λ| ≤ ‖A₀‖ + ‖A₁‖e^(−left·τ) (Frobenius norms bound the spectral norm), and the rectangle [left, M] × [−M, M] with that M holds them all.
    /// </summary>
    internal static DelaySystemRoots SystemRoots(double[,] a0, double[,] a1, double tau, double left)
    {
        var n = a0.GetLength(0);
        if (n != a0.GetLength(1) || a1.GetLength(0) != n || a1.GetLength(1) != n)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "A0 and A1 must be square matrices of the same size.");
        if (!(tau > 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the delay must be positive.");
        double Frobenius(double[,] m) => Math.Sqrt(m.Cast<double>().Sum(static v => v * v));
        var bound = Frobenius(a0) + Frobenius(a1) * Math.Exp(-(left - 0.01) * tau); // 0.01 covers the nudged left edge below
        var reach = bound + 1;
        if (!double.IsFinite(reach) || reach > 400)
            throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"every root with real part at least {DynamicsSupport.G(left)} lies within |λ| ≤ {DynamicsSupport.G(bound)}, which is too large a region to search; raise the left edge.");
        Complex Det(Complex lambda)
        {
            var e = Complex.Exp(-lambda * tau);
            var m = new Complex[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    m[i, j] = (i == j ? lambda : Complex.Zero) - a0[i, j] - a1[i, j] * e;
            return Determinant(m);
        }
        ZeroSearchResult? search = null;
        var x0 = left;
        // Only the left edge can pass through a root, since every root lies strictly inside the other three; a refused edge is moved slightly left.
        foreach (var nudge in new[] { 0.0, -1.37e-3, -2.71e-3, -5.3e-3 })
        {
            x0 = left + nudge;
            search = ZeroLocalization.Isolate(Det, null, x0, -reach, reach + 1, reach);
            if (!search.IsRefused) break;
        }
        if (search!.IsRefused) throw new DynamicsStop(DynamicsControlCodes.Unverified, $"the root search could not run: {search.Message}");
        return new(search, x0, reach + 1, reach, bound);
    }

    private static Complex Determinant(Complex[,] matrix)
    {
        var n = matrix.GetLength(0);
        var m = (Complex[,])matrix.Clone();
        var det = Complex.One;
        for (var k = 0; k < n; k++)
        {
            var p = k;
            for (var i = k + 1; i < n; i++) if (Complex.Abs(m[i, k]) > Complex.Abs(m[p, k])) p = i;
            if (m[p, k] == Complex.Zero) return Complex.Zero;
            if (p != k)
            {
                for (var j = 0; j < n; j++) (m[k, j], m[p, j]) = (m[p, j], m[k, j]);
                det = -det;
            }
            det *= m[k, k];
            for (var i = k + 1; i < n; i++)
            {
                var f = m[i, k] / m[k, k];
                for (var j = k; j < n; j++) m[i, j] -= f * m[k, j];
            }
        }
        return det;
    }
}
