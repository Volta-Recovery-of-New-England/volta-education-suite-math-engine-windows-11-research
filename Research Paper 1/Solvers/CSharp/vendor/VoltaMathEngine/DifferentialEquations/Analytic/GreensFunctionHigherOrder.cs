using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>A homogeneous solution given by its derivatives of every order up to the operator order, and as a polynomial when it is one.</summary>
internal sealed record GreensDerivativeSolution(Func<double, int, double> Derivative, RPoly? Polynomial);

/// <summary>One homogeneous condition: the sum over k of Coefficients[k] times the k-th derivative of u at one endpoint is zero.</summary>
internal sealed record GreensHigherOrderCondition(bool AtLeft, Rational[] Coefficients);

/// <summary>The operator L[u] = sum_k Coefficients[k] u^(k) of order n = Coefficients.Count - 1, on [a, b] with n homogeneous conditions.</summary>
internal sealed record GreensHigherOrderProblem(
    IReadOnlyList<RFunc> Coefficients, Rational Left, Rational Right, IReadOnlyList<GreensHigherOrderCondition> Conditions,
    IReadOnlyList<GreensDerivativeSolution>? FundamentalSystem)
{
    internal int Order => Coefficients.Count - 1;
    internal double A => SturmLiouvilleNumerics.ToDouble(Left);
    internal double B => SturmLiouvilleNumerics.ToDouble(Right);
}

internal sealed record GreensHigherOrderResult(GreensDisposition Disposition, GreensHigherOrderFunction? Function, GreensRefusal Refusal, string Reason)
{
    internal static GreensHigherOrderResult Refused(GreensRefusal refusal, string reason) => new(GreensDisposition.Refused, null, refusal, reason);
}

/// <summary>Small dense linear solvers, one exact and one in floating point, used by the higher-order construction.</summary>
internal static class GreensLinear
{
    internal static bool SolveExact(Rational[,] matrix, Rational[] rhs, out Rational[] solution)
    {
        var n = rhs.Length;
        var m = (Rational[,])matrix.Clone();
        var r = (Rational[])rhs.Clone();
        solution = new Rational[n];
        for (var col = 0; col < n; col++)
        {
            var pivot = -1;
            for (var row = col; row < n; row++) if (m[row, col] != Rational.Zero) { pivot = row; break; }
            if (pivot < 0) return false;
            if (pivot != col)
            {
                for (var j = 0; j < n; j++) (m[col, j], m[pivot, j]) = (m[pivot, j], m[col, j]);
                (r[col], r[pivot]) = (r[pivot], r[col]);
            }
            for (var row = col + 1; row < n; row++)
            {
                var factor = m[row, col] / m[col, col];
                if (factor == Rational.Zero) continue;
                for (var j = col; j < n; j++) m[row, j] -= factor * m[col, j];
                r[row] -= factor * r[col];
            }
        }
        for (var row = n - 1; row >= 0; row--)
        {
            var sum = r[row];
            for (var j = row + 1; j < n; j++) sum -= m[row, j] * solution[j];
            solution[row] = sum / m[row, row];
        }
        return true;
    }

    /// <summary>Gaussian elimination with partial pivoting; reports the smallest pivot relative to the largest entry so near-singular systems are detected.</summary>
    internal static bool SolveDouble(double[,] matrix, double[] rhs, out double[] solution, out double pivotRatio)
    {
        var n = rhs.Length;
        var m = (double[,])matrix.Clone();
        var r = (double[])rhs.Clone();
        solution = new double[n];
        var largest = 0.0;
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) largest = Math.Max(largest, Math.Abs(m[i, j]));
        pivotRatio = double.PositiveInfinity;
        if (largest == 0) { pivotRatio = 0; return false; }
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var row = col + 1; row < n; row++) if (Math.Abs(m[row, col]) > Math.Abs(m[pivot, col])) pivot = row;
            pivotRatio = Math.Min(pivotRatio, Math.Abs(m[pivot, col]) / largest);
            if (Math.Abs(m[pivot, col]) <= 1e-13 * largest) return false;
            if (pivot != col)
            {
                for (var j = 0; j < n; j++) (m[col, j], m[pivot, j]) = (m[pivot, j], m[col, j]);
                (r[col], r[pivot]) = (r[pivot], r[col]);
            }
            for (var row = col + 1; row < n; row++)
            {
                var factor = m[row, col] / m[col, col];
                for (var j = col; j < n; j++) m[row, j] -= factor * m[col, j];
                r[row] -= factor * r[col];
            }
        }
        for (var row = n - 1; row >= 0; row--)
        {
            var sum = r[row];
            for (var j = row + 1; j < n; j++) sum -= m[row, j] * solution[j];
            solution[row] = sum / m[row, row];
        }
        return true;
    }
}

/// <summary>
/// A Green's function of an order-n operator built from a fundamental system y_1..y_n: G = sum A_i(s) y_i(x) below s and sum (A_i + C_i) y_i(x) above,
/// where C solves the jump conditions (derivatives 0..n-2 continuous, the (n-1)-th derivative jumping by 1/a_n(s)) and A the n boundary conditions.
/// </summary>
internal sealed class GreensHigherOrderFunction
{
    private readonly GreensHigherOrderProblem _problem;
    private readonly IReadOnlyList<GreensDerivativeSolution> _basis;
    private readonly Rational[,]? _exactBoundary;
    private readonly double[,] _boundary;

    internal GreensHigherOrderFunction(
        GreensHigherOrderProblem problem, IReadOnlyList<GreensDerivativeSolution> basis, AmpStatus status, double[,] boundary, Rational[,]? exactBoundary)
    {
        _problem = problem; _basis = basis; Status = status; _boundary = boundary; _exactBoundary = exactBoundary;
        Identities = new GreensIdentityReport([]);
    }

    internal GreensHigherOrderProblem Problem => _problem;
    internal AmpStatus Status { get; }
    internal GreensIdentityReport Identities { get; set; }
    internal int Order => _problem.Order;

    private bool ExactBasis => _exactBoundary is not null;

    private double LeadingAt(double s) => SturmLiouvilleNumerics.Evaluator(_problem.Coefficients[Order])(s);

    /// <summary>The coefficients (A, C) of the two branches at source point s, in floating point.</summary>
    private bool Coefficients(double s, out double[] below, out double[] jump)
    {
        var n = Order;
        var wronskian = new double[n, n];
        for (var k = 0; k < n; k++) for (var i = 0; i < n; i++) wronskian[k, i] = _basis[i].Derivative(s, k);
        var rhs = new double[n];
        rhs[n - 1] = 1 / LeadingAt(s);
        below = new double[n];
        if (!GreensLinear.SolveDouble(wronskian, rhs, out jump, out _)) return false;
        var boundaryRhs = new double[n];
        for (var j = 0; j < n; j++)
        {
            if (_problem.Conditions[j].AtLeft) continue;
            var sum = 0.0;
            for (var i = 0; i < n; i++) sum += jump[i] * _boundary[j, i];
            boundaryRhs[j] = -sum;
        }
        return GreensLinear.SolveDouble(_boundary, boundaryRhs, out below, out _);
    }

    private bool ExactCoefficients(Rational s, out Rational[] below, out Rational[] jump)
    {
        var n = Order;
        below = new Rational[n];
        jump = new Rational[n];
        if (!ExactBasis) return false;
        var wronskian = new Rational[n, n];
        for (var i = 0; i < n; i++)
        {
            var poly = _basis[i].Polynomial!;
            for (var k = 0; k < n; k++) wronskian[k, i] = poly.Evaluate(s);
            for (var k = 1; k < n; k++)
            {
                poly = poly.Derivative();
                wronskian[k, i] = poly.Evaluate(s);
            }
        }
        if (!_problem.Coefficients[n].TryEvaluate(s, out var lead) || lead == Rational.Zero) return false;
        var rhs = new Rational[n];
        for (var k = 0; k < n; k++) rhs[k] = Rational.Zero;
        rhs[n - 1] = Rational.One / lead;
        if (!GreensLinear.SolveExact(wronskian, rhs, out jump)) return false;
        var boundaryRhs = new Rational[n];
        for (var j = 0; j < n; j++)
        {
            var sum = Rational.Zero;
            if (!_problem.Conditions[j].AtLeft) for (var i = 0; i < n; i++) sum += jump[i] * _exactBoundary![j, i];
            boundaryRhs[j] = -sum;
        }
        return GreensLinear.SolveExact(_exactBoundary!, boundaryRhs, out below);
    }

    /// <summary>The k-th x-derivative of G(x, s) on the chosen side of the diagonal.</summary>
    internal double Derivative(int k, double x, double s, bool right)
    {
        if (!Coefficients(s, out var below, out var jump)) return double.NaN;
        var sum = 0.0;
        for (var i = 0; i < Order; i++) sum += (below[i] + (right ? jump[i] : 0)) * _basis[i].Derivative(x, k);
        return sum;
    }

    internal double Evaluate(double x, double s) => Derivative(0, x, s, x >= s);

    internal bool TryEvaluateExact(Rational x, Rational s, out Rational value)
    {
        value = Rational.Zero;
        if (!ExactCoefficients(s, out var below, out var jump)) return false;
        var right = !(x < s);
        for (var i = 0; i < Order; i++) value += (below[i] + (right ? jump[i] : Rational.Zero)) * _basis[i].Polynomial!.Evaluate(x);
        return true;
    }

    /// <summary>The exact branches (as polynomials in x) at a rational source point, when the fundamental system is polynomial.</summary>
    internal bool TryExactBranches(Rational s, out RPoly left, out RPoly right)
    {
        left = RPoly.Zero;
        right = RPoly.Zero;
        if (!ExactCoefficients(s, out var below, out var jump)) return false;
        for (var i = 0; i < Order; i++)
        {
            left = left.Add(_basis[i].Polynomial!.Scale(below[i]));
            right = right.Add(_basis[i].Polynomial!.Scale(below[i] + jump[i]));
        }
        return true;
    }

    /// <summary>
    /// The exact integral of G(x, s) over s at a rational x, for the pure polynomial structure (monomial basis, constant leading coefficient, no lower
    /// terms) where G is a polynomial of degree at most n - 1 in s, so the n-point interpolatory rule on each piece is exact.
    /// </summary>
    internal bool TryIntegrateOverSourceExact(Rational x, out Rational value)
    {
        value = Rational.Zero;
        if (!ExactBasis || !GreensHigherOrderSolver.IsPureMonomialStructure(_problem)) return false;
        var n = Order;
        foreach (var (lo, hi, right) in new[] { (_problem.Left, x, true), (x, _problem.Right, false) })
        {
            if (lo == hi) continue;
            // nodes equally spaced on [lo, hi]; weights are the integrals of the Lagrange basis, computed exactly
            var nodes = Enumerable.Range(0, n).Select(i => n == 1 ? lo : lo + (hi - lo) * new Rational(i, n - 1)).ToArray();
            for (var i = 0; i < n; i++)
            {
                var basis = RPoly.One;
                for (var j = 0; j < n; j++)
                {
                    if (j == i) continue;
                    basis = basis.Mul(new RPoly([-nodes[j], Rational.One])).Scale(Rational.One / (nodes[i] - nodes[j]));
                }
                var anti = basis.Antiderivative();
                var weight = anti.Evaluate(hi) - anti.Evaluate(lo);
                if (!TryEvaluateExact(x, nodes[i], out var g)) return false;
                // for s below x the point x lies above the source, which TryEvaluateExact selects itself
                _ = right;
                value += weight * g;
            }
        }
        return true;
    }
}

internal static class GreensHigherOrderSolver
{
    internal static bool IsPureMonomialStructure(GreensHigherOrderProblem problem)
    {
        var n = problem.Order;
        for (var k = 0; k < n; k++) if (!problem.Coefficients[k].IsZero) return false;
        return SturmLiouvilleNumerics.TryConstant(problem.Coefficients[n], out _);
    }

    /// <summary>The fundamental system of a pure derivative operator: 1, x, ..., x^(n-1).</summary>
    internal static IReadOnlyList<GreensDerivativeSolution> MonomialBasis(int order)
        => Enumerable.Range(0, order).Select(i => MonomialSolution(i)).ToArray();

    private static GreensDerivativeSolution MonomialSolution(int power)
    {
        var poly = RPoly.X.Pow(power);
        return new((x, k) =>
        {
            var d = poly;
            for (var i = 0; i < k; i++) d = d.Derivative();
            return SturmLiouvilleNumerics.Evaluator(d)(x);
        }, poly);
    }

    internal static GreensHigherOrderResult Build(GreensHigherOrderProblem problem)
    {
        var n = problem.Order;
        if (n < 2) return GreensHigherOrderResult.Refused(GreensRefusal.UnsupportedOrder, "The order must be at least two.");
        if (problem.Left >= problem.Right) return GreensHigherOrderResult.Refused(GreensRefusal.InvalidInterval, "The interval must satisfy a < b.");
        if (problem.Conditions.Count != n || problem.Conditions.Any(c => c.Coefficients.Length != n || c.Coefficients.All(v => v == Rational.Zero)))
            return GreensHigherOrderResult.Refused(GreensRefusal.InvalidBoundaryCondition, "Exactly n nonzero conditions on the derivatives of order 0..n-1 are required.");
        var lead = problem.Coefficients[n];
        if (lead.IsZero || SturmLiouvilleRealRoots.CountDistinctRoots(lead.Num, problem.Left, problem.Right) > 0 || SturmLiouvilleRealRoots.CountDistinctRoots(lead.Den, problem.Left, problem.Right) > 0)
            return GreensHigherOrderResult.Refused(GreensRefusal.NotRegular, "The leading coefficient must be nonzero and free of poles on [a, b].");

        var basis = problem.FundamentalSystem;
        if (basis is null)
        {
            if (!IsPureMonomialStructure(problem))
                return GreensHigherOrderResult.Refused(GreensRefusal.UnsupportedOrder, "A fundamental system must be supplied unless the operator is a pure derivative.");
            basis = MonomialBasis(n);
        }
        if (basis.Count != n) return GreensHigherOrderResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "A fundamental system has exactly n solutions.");

        var exactBasis = basis.All(b => b.Polynomial is not null);
        var a = problem.A;
        var bEnd = problem.B;

        // each supplied solution must actually solve the equation
        for (var i = 0; i < n; i++)
        {
            if (basis[i].Polynomial is { } poly)
            {
                var residual = RFunc.Zero;
                var d = poly;
                for (var k = 0; k <= n; k++)
                {
                    residual += problem.Coefficients[k] * RFunc.FromPoly(d);
                    d = d.Derivative();
                }
                if (!residual.IsZero) return GreensHigherOrderResult.Refused(GreensRefusal.DegenerateFundamentalSystem, $"Solution {i + 1} does not satisfy the equation.");
            }
            else
            {
                for (var t = 1; t <= 5; t++)
                {
                    var x = a + (bEnd - a) * t / 6;
                    var sum = 0.0;
                    var scale = 0.0;
                    for (var k = 0; k <= n; k++)
                    {
                        var term = SturmLiouvilleNumerics.Evaluator(problem.Coefficients[k])(x) * basis[i].Derivative(x, k);
                        sum += term;
                        scale += Math.Abs(term);
                    }
                    if (Math.Abs(sum) > 1e-8 * (1 + scale))
                        return GreensHigherOrderResult.Refused(GreensRefusal.DegenerateFundamentalSystem, $"Solution {i + 1} does not satisfy the equation.");
                }
            }
        }

        // independence: the Wronskian matrix must be nonsingular
        if (exactBasis)
        {
            var mid = problem.Left + (problem.Right - problem.Left) / new Rational(2, 1);
            var w = new Rational[n, n];
            for (var i = 0; i < n; i++)
            {
                var poly = basis[i].Polynomial!;
                for (var k = 0; k < n; k++)
                {
                    w[k, i] = poly.Evaluate(mid);
                    poly = poly.Derivative();
                }
            }
            var zero = new Rational[n];
            for (var k = 0; k < n; k++) zero[k] = Rational.Zero;
            if (!GreensLinear.SolveExact(w, zero, out _))
                return GreensHigherOrderResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The fundamental system is linearly dependent: its Wronskian matrix is singular.");
        }
        else
        {
            foreach (var t in new[] { 0.25, 0.5, 0.75 })
            {
                var x = a + (bEnd - a) * t;
                var w = new double[n, n];
                for (var i = 0; i < n; i++) for (var k = 0; k < n; k++) w[k, i] = basis[i].Derivative(x, k);
                if (!GreensLinear.SolveDouble(w, new double[n], out _, out var ratio) || ratio < 1e-10)
                    return GreensHigherOrderResult.Refused(GreensRefusal.DegenerateFundamentalSystem, "The fundamental system is linearly dependent or numerically degenerate.");
            }
        }

        // boundary matrix M[j, i] = condition j applied to solution i
        var boundary = new double[n, n];
        Rational[,]? exactBoundary = exactBasis ? new Rational[n, n] : null;
        for (var j = 0; j < n; j++)
        {
            var condition = problem.Conditions[j];
            var at = condition.AtLeft ? problem.Left : problem.Right;
            var atD = condition.AtLeft ? a : bEnd;
            for (var i = 0; i < n; i++)
            {
                var sum = 0.0;
                var exact = Rational.Zero;
                var poly = basis[i].Polynomial;
                for (var k = 0; k < n; k++)
                {
                    sum += SturmLiouvilleNumerics.ToDouble(condition.Coefficients[k]) * basis[i].Derivative(atD, k);
                    if (exactBasis)
                    {
                        exact += condition.Coefficients[k] * poly!.Evaluate(at);
                        poly = poly.Derivative();
                    }
                }
                boundary[j, i] = sum;
                if (exactBasis) exactBoundary![j, i] = exact;
            }
        }
        var singular = exactBasis
            ? !GreensLinear.SolveExact(exactBoundary!, Enumerable.Repeat(Rational.Zero, n).ToArray(), out _)
            : !GreensLinear.SolveDouble(boundary, new double[n], out _, out _);
        if (singular)
            return GreensHigherOrderResult.Refused(GreensRefusal.Resonant, "The boundary conditions admit a nonzero solution of the homogeneous equation (resonance); the modified construction is not provided for this order.");

        var function = new GreensHigherOrderFunction(problem, basis, exactBasis ? AmpStatus.Exact : AmpStatus.Numerical, boundary, exactBoundary);
        var report = exactBasis ? VerifyExact(function) : VerifyNumeric(function);
        function.Identities = report;
        if (!report.AllPassed)
            return new(GreensDisposition.Blocked, function, GreensRefusal.None, "The Green's function failed its verification identities: " + string.Join(", ", report.Checks.Where(c => !c.Passed).Select(c => c.Name)) + ".");
        return new(GreensDisposition.Built, function, GreensRefusal.None, "");
    }

    private static GreensIdentityReport VerifyExact(GreensHigherOrderFunction g)
    {
        var problem = g.Problem;
        var n = problem.Order;
        var span = problem.Right - problem.Left;
        bool continuity = true, jump = true, equation = true, conditions = true;
        for (var t = 1; t <= 5; t++)
        {
            var s = problem.Left + span * new Rational(t, 6);
            if (!g.TryExactBranches(s, out var left, out var right))
                return new([new("Construction", false, true, 1, 0)]);
            var dl = left;
            var dr = right;
            for (var k = 0; k < n; k++)
            {
                if (k < n - 1) continuity &= dl.Evaluate(s) == dr.Evaluate(s);
                else
                {
                    problem.Coefficients[n].TryEvaluate(s, out var lead);
                    jump &= dr.Evaluate(s) - dl.Evaluate(s) == Rational.One / lead;
                }
                dl = dl.Derivative();
                dr = dr.Derivative();
            }
            foreach (var branch in new[] { left, right })
            {
                var residual = RFunc.Zero;
                var d = branch;
                for (var k = 0; k <= n; k++)
                {
                    residual += problem.Coefficients[k] * RFunc.FromPoly(d);
                    d = d.Derivative();
                }
                equation &= residual.IsZero;
            }
            foreach (var condition in problem.Conditions)
            {
                var branch = condition.AtLeft ? left : right;
                var at = condition.AtLeft ? problem.Left : problem.Right;
                var sum = Rational.Zero;
                var d = branch;
                for (var k = 0; k < n; k++)
                {
                    sum += condition.Coefficients[k] * d.Evaluate(at);
                    d = d.Derivative();
                }
                conditions &= sum == Rational.Zero;
            }
        }
        return new([
            new("Continuity", continuity, true, continuity ? 0 : 1, 0),
            new("Jump", jump, true, jump ? 0 : 1, 0),
            new("Equation", equation, true, equation ? 0 : 1, 0),
            new("Conditions", conditions, true, conditions ? 0 : 1, 0),
        ]);
    }

    private static GreensIdentityReport VerifyNumeric(GreensHigherOrderFunction g)
    {
        var problem = g.Problem;
        var n = problem.Order;
        var a = problem.A;
        var b = problem.B;
        double continuity = 0, jump = 0, equation = 0, conditions = 0, magnitude = 1;
        foreach (var t in new[] { 0.25, 0.5, 0.75 })
        {
            var s = a + (b - a) * t;
            for (var k = 0; k < n; k++)
            {
                var lo = g.Derivative(k, s, s, false);
                var hi = g.Derivative(k, s, s, true);
                magnitude = Math.Max(magnitude, Math.Abs(hi));
                if (k < n - 1) continuity = Math.Max(continuity, Math.Abs(hi - lo));
                else jump = Math.Max(jump, Math.Abs(hi - lo - 1 / SturmLiouvilleNumerics.Evaluator(problem.Coefficients[n])(s)));
            }
            foreach (var right in new[] { false, true })
            {
                var x = right ? 0.5 * (s + b) : 0.5 * (a + s);
                var sum = 0.0;
                var scale = 0.0;
                for (var k = 0; k <= n; k++)
                {
                    var term = SturmLiouvilleNumerics.Evaluator(problem.Coefficients[k])(x) * g.Derivative(k, x, s, right);
                    sum += term;
                    scale += Math.Abs(term);
                }
                equation = Math.Max(equation, Math.Abs(sum) / (1 + scale));
            }
            foreach (var condition in problem.Conditions)
            {
                var at = condition.AtLeft ? a : b;
                var sum = 0.0;
                for (var k = 0; k < n; k++) sum += SturmLiouvilleNumerics.ToDouble(condition.Coefficients[k]) * g.Derivative(k, at, s, !condition.AtLeft);
                conditions = Math.Max(conditions, Math.Abs(sum));
            }
        }
        var tolerance = 1e-7 * magnitude;
        return new([
            new("Continuity", continuity <= tolerance, false, continuity, tolerance),
            new("Jump", jump <= tolerance, false, jump, tolerance),
            new("Equation", equation <= 1e-6, false, equation, 1e-6),
            new("Conditions", conditions <= tolerance, false, conditions, tolerance),
        ]);
    }
}
