using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.Amp;

/// <param name="Exponent">h(t0), the rate of the exponential factor.</param>
/// <param name="Determinant">det A for A = −(Hessian of h at t0).</param>
/// <param name="Radius">Half-width of the cube around t0 on which h was shown strictly concave.</param>
/// <param name="Boxes">Boxes the separation certificate examined.</param>
internal sealed record MultivariateLaplaceResult(Rational Exponent, Rational Determinant, AsymptoticExpansion? Amplitude, string? Refusal, Rational Radius, int Boxes)
{
    internal static MultivariateLaplaceResult Refuse(string reason) => new(Rational.Zero, Rational.Zero, null, reason, Rational.Zero, 0);
}

/// <summary>
/// Laplace's method in several variables: the integral of g(t) e^(x h(t)) over a box, for polynomial g and h with the maximum of h at an interior
/// point t0 where the Hessian is negative definite.
/// <para>
/// With t = t0 + u/√x the integral is e^(x h0) x^(−n/2) times the integral of e^(−uᵀAu/2) G(u, ε) with ε = x^(−1/2), where
/// G = (Σ ε^k g_k(u)) · exp(Σ_{k≥3} ε^(k−2) h_k(u)) and g_k, h_k are the homogeneous Taylor parts at t0. Integrating the Gaussian gives
/// (2π)^(n/2) det(A)^(−1/2) times the expectation under N(0, A⁻¹); odd powers of ε have odd polynomials and vanish, so the series runs in 1/x.
/// Gaussian moments come exactly from E[u_i m] = Σ_j (A⁻¹)_ij E[∂_j m].
/// </para>
/// <para>
/// The expansion holds when t0 is the only point where h reaches its maximum on the box. That is certified exactly, in two parts: on a cube N around
/// t0 the Hessian stays negative definite (A − μI is positive definite and the change of the Hessian over N has Frobenius norm below μ), so h is
/// strictly concave there and t0 is its only maximum in N; outside N, adaptive subdivision with a second-order upper bound shows h &lt; h(t0).
/// A failure to certify is a refusal, not a claim that the maximum is not unique.
/// </para>
/// </summary>
internal static class MultivariateLaplace
{
    private const string Direction = "x→+∞";
    private const int MaximumBoxes = 200_000;
    private const int MaximumDepth = 80;

    internal static MultivariateLaplaceResult Expand(SparsePolynomial g, SparsePolynomial h, IReadOnlyList<string> variables, IReadOnlyList<(Rational Low, Rational High)> box, IReadOnlyList<Rational> t0, int terms)
    {
        var n = variables.Count;
        if (n < 2 || box.Count != n || t0.Count != n) return MultivariateLaplaceResult.Refuse("unsupported:dimension");
        if (terms < 1 || terms > 8) return MultivariateLaplaceResult.Refuse("unsupported:term-count");
        for (var i = 0; i < n; i++)
        {
            if (box[i].High <= box[i].Low) return MultivariateLaplaceResult.Refuse("unsupported:empty-interval");
            if (t0[i] <= box[i].Low || t0[i] >= box[i].High) return MultivariateLaplaceResult.Refuse("unsupported:maximum-not-strictly-inside-the-box in several variables only an interior maximum is handled");
        }

        var at = Point(variables, t0);
        var h0 = PolynomialVectorField.Evaluate(h, at)!.Value;
        var gradient = variables.Select(v => h.Derivative(v)).ToArray();
        if (gradient.Any(d => PolynomialVectorField.Evaluate(d, at) != Rational.Zero))
            return MultivariateLaplaceResult.Refuse("unsupported:t0-is-not-a-critical-point the gradient of h is not zero there");

        var hessian = new SparsePolynomial[n, n];
        var a = new Rational[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                hessian[i, j] = gradient[i].Derivative(variables[j]);
                a[i, j] = -PolynomialVectorField.Evaluate(hessian[i, j], at)!.Value;
            }
        var determinant = Determinant(a, n);
        if (determinant == Rational.Zero) return MultivariateLaplaceResult.Refuse("unsupported:degenerate-maximum the Hessian of h at t0 is singular");
        if (!PositiveDefinite(a, n)) return MultivariateLaplaceResult.Refuse("unsupported:t0-is-not-a-maximum the Hessian of h at t0 is not negative definite");

        var certificate = Certify(h, gradient, hessian, variables, box, t0, a, h0);
        if (certificate.Refusal is not null) return MultivariateLaplaceResult.Refuse(certificate.Refusal);

        var coefficients = Coefficients(g, h, variables, t0, a, terms);
        var half = new Rational(n, 2);
        var prefactor = AConst.Of(2).Power(half)!.Multiply(AConst.Pi.Power(half)!).Multiply(AConst.Of(determinant).Power(new Rational(-1, 2))!);
        var outTerms = coefficients.Select((c, j) => (new AScale(-half - new Rational(j, 1), 0), prefactor.Scale(c))).Where(static t => !t.Item2.IsZero).ToList();
        var remainder = new AScale(-half - new Rational(terms, 1), 0);
        var amplitude = AsymptoticExpansion.Create(outTerms, remainder, RemainderStatus.OProven, Direction,
            $"Laplace's method in {n} variables at a nondegenerate interior maximum, with Gaussian moments computed exactly");
        return new(h0, determinant, amplitude, null, certificate.Radius, certificate.Boxes);
    }

    private static Dictionary<string, Rational> Point(IReadOnlyList<string> variables, IReadOnlyList<Rational> values)
    {
        var map = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < variables.Count; i++) map[variables[i]] = values[i];
        return map;
    }

    // ---------------------------------------------------------------- the series

    /// <summary>c_0, c_1, …: the expectation of the ε^(2j) coefficient of G under N(0, A⁻¹).</summary>
    internal static Rational[] Coefficients(SparsePolynomial g, SparsePolynomial h, IReadOnlyList<string> variables, IReadOnlyList<Rational> t0, Rational[,] a, int terms)
    {
        var n = variables.Count;
        var gs = Shift(g, variables, t0);
        var hs = Shift(h, variables, t0);
        var top = 2 * (terms - 1);
        var gSeries = new SparsePolynomial[top + 1];
        var exponent = new SparsePolynomial[top + 1];
        for (var k = 0; k <= top; k++)
        {
            gSeries[k] = Part(gs, k);
            exponent[k] = k == 0 ? SparsePolynomial.Zero : Part(hs, k + 2);
        }
        // exp(S) for S with no ε^0 term: Σ S^m / m!, truncated at ε^top
        var exp = new SparsePolynomial[top + 1];
        for (var k = 0; k <= top; k++) exp[k] = SparsePolynomial.Zero;
        exp[0] = PolynomialVectorField.Constant(Rational.One);
        var power = (SparsePolynomial[])exp.Clone();
        for (var m = 1; m <= top; m++)
        {
            power = MultiplySeries(power, exponent, top);
            var factorial = Rational.One;
            for (var f = 2; f <= m; f++) factorial *= new Rational(f, 1);
            for (var k = 0; k <= top; k++) exp[k] = exp[k].Add(power[k].Scale(Rational.One / factorial));
        }
        var series = MultiplySeries(gSeries, exp, top);
        var sigma = Inverse(a, n);
        var moments = new GaussianMoments(sigma, variables);
        return [.. Enumerable.Range(0, terms).Select(j => moments.Expectation(series[2 * j]))];
    }

    private static SparsePolynomial[] MultiplySeries(SparsePolynomial[] left, SparsePolynomial[] right, int top)
    {
        var result = new SparsePolynomial[top + 1];
        for (var k = 0; k <= top; k++)
        {
            var sum = SparsePolynomial.Zero;
            for (var i = 0; i <= k; i++)
                if (!left[i].IsZero && !right[k - i].IsZero) sum = sum.Add(left[i].Multiply(right[k - i]));
            result[k] = sum;
        }
        return result;
    }

    private static SparsePolynomial Shift(SparsePolynomial p, IReadOnlyList<string> variables, IReadOnlyList<Rational> by)
    {
        var shifted = p;
        for (var i = 0; i < variables.Count; i++)
            if (by[i] != Rational.Zero)
                shifted = shifted.Compose(variables[i], PolynomialVectorField.Variable(variables[i]).Add(PolynomialVectorField.Constant(by[i])));
        return shifted;
    }

    /// <summary>The terms of total degree k.</summary>
    private static SparsePolynomial Part(SparsePolynomial p, int k)
    {
        var sum = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in p.Terms)
            if (monomial.Exponents.Values.Sum() == k) sum = sum.Add(SparsePolynomial.FromTerm(monomial, coefficient));
        return sum;
    }

    /// <summary>Exact moments of a centred Gaussian with covariance Σ, by E[u_i m] = Σ_j Σ_ij E[∂_j m].</summary>
    private sealed class GaussianMoments(Rational[,] sigma, IReadOnlyList<string> variables)
    {
        private readonly Dictionary<string, Rational> _memo = [];

        internal Rational Expectation(SparsePolynomial p)
        {
            var total = Rational.Zero;
            foreach (var (monomial, coefficient) in p.Terms)
            {
                var powers = variables.Select(v => monomial.Exponents.TryGetValue(v, out var e) ? e : 0).ToArray();
                total += coefficient * Moment(powers);
            }
            return total;
        }

        private Rational Moment(int[] powers)
        {
            var degree = powers.Sum();
            if (degree == 0) return Rational.One;
            if (degree % 2 == 1) return Rational.Zero;
            var key = string.Join(",", powers);
            if (_memo.TryGetValue(key, out var known)) return known;
            var i = Array.FindIndex(powers, static e => e > 0);
            var rest = (int[])powers.Clone();
            rest[i]--;
            var sum = Rational.Zero;
            for (var j = 0; j < powers.Length; j++)
            {
                if (rest[j] == 0 || sigma[i, j] == Rational.Zero) continue;
                var lower = (int[])rest.Clone();
                lower[j]--;
                sum += sigma[i, j] * new Rational(rest[j], 1) * Moment(lower);
            }
            _memo[key] = sum;
            return sum;
        }
    }

    // ---------------------------------------------------------------- exact linear algebra

    private static Rational Determinant(Rational[,] matrix, int size)
    {
        var m = new Rational[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) m[i, j] = matrix[i, j];
        var det = Rational.One;
        for (var c = 0; c < size; c++)
        {
            var pivot = -1;
            for (var r = c; r < size; r++) if (m[r, c] != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) return Rational.Zero;
            if (pivot != c)
            {
                for (var k = 0; k < size; k++) (m[c, k], m[pivot, k]) = (m[pivot, k], m[c, k]);
                det = -det;
            }
            det *= m[c, c];
            for (var r = c + 1; r < size; r++)
            {
                var factor = m[r, c] / m[c, c];
                if (factor == Rational.Zero) continue;
                for (var k = c; k < size; k++) m[r, k] -= factor * m[c, k];
            }
        }
        return det;
    }

    /// <summary>Sylvester's criterion: every leading principal minor is positive.</summary>
    private static bool PositiveDefinite(Rational[,] matrix, int size)
    {
        for (var k = 1; k <= size; k++) if (Determinant(matrix, k) <= Rational.Zero) return false;
        return true;
    }

    private static Rational[,] Inverse(Rational[,] matrix, int size)
    {
        var m = new Rational[size, 2 * size];
        for (var i = 0; i < size; i++)
            for (var j = 0; j < 2 * size; j++)
                m[i, j] = j < size ? matrix[i, j] : (j - size == i ? Rational.One : Rational.Zero);
        for (var c = 0; c < size; c++)
        {
            var pivot = c;
            while (m[pivot, c] == Rational.Zero) pivot++;
            if (pivot != c) for (var k = 0; k < 2 * size; k++) (m[c, k], m[pivot, k]) = (m[pivot, k], m[c, k]);
            var scale = m[c, c];
            for (var k = 0; k < 2 * size; k++) m[c, k] /= scale;
            for (var r = 0; r < size; r++)
            {
                if (r == c || m[r, c] == Rational.Zero) continue;
                var factor = m[r, c];
                for (var k = 0; k < 2 * size; k++) m[r, k] -= factor * m[c, k];
            }
        }
        var inverse = new Rational[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) inverse[i, j] = m[i, j + size];
        return inverse;
    }

    // ---------------------------------------------------------------- the certificate

    private sealed record Certificate(string? Refusal, Rational Radius, int Boxes);

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static Certificate Certify(SparsePolynomial h, SparsePolynomial[] gradient, SparsePolynomial[,] hessian, IReadOnlyList<string> variables,
        IReadOnlyList<(Rational Low, Rational High)> box, IReadOnlyList<Rational> t0, Rational[,] a, Rational h0)
    {
        var n = variables.Count;
        const string NotCertified = "unsupported:separation-not-certified the check that h stays below h(t0) everywhere else in the box did not finish, so t0 is not shown to be the only maximum";

        // μ with A − μI positive definite
        var trace = Rational.Zero;
        for (var i = 0; i < n; i++) trace += a[i, i];
        Rational? mu = null;
        var candidate = trace / new Rational(n, 1);
        for (var k = 0; k < 80 && mu is null; k++)
        {
            candidate /= new Rational(2, 1);
            var shifted = (Rational[,])a.Clone();
            for (var i = 0; i < n; i++) shifted[i, i] -= candidate;
            if (PositiveDefinite(shifted, n)) mu = candidate;
        }
        if (mu is null) return new(NotCertified, Rational.Zero, 0);

        // δ so that the change of the Hessian over the cube |s| ≤ δ has Frobenius norm below μ
        var change = new SparsePolynomial[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var shifted = Shift(hessian[i, j], variables, t0);
                change[i, j] = shifted.Subtract(Part(shifted, 0));
            }
        var room = Enumerable.Range(0, n).Select(i => t0[i] - box[i].Low < box[i].High - t0[i] ? t0[i] - box[i].Low : box[i].High - t0[i]).Min();
        Rational? delta = null;
        var trial = room;
        for (var k = 0; k < 60 && delta is null; k++)
        {
            trial /= new Rational(2, 1);
            var frobenius = Rational.Zero;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    var bound = Rational.Zero;
                    foreach (var (monomial, coefficient) in change[i, j].Terms) bound += Abs(coefficient) * RationalPower(trial, monomial.Exponents.Values.Sum());
                    frobenius += bound * bound;
                }
            if (frobenius < mu.Value * mu.Value) delta = trial;
        }
        if (delta is null) return new(NotCertified, Rational.Zero, 0);

        // outside the cube: h(t) ≤ h(c) + Σ |∂_i h(c)| r_i + ½ Σ sup|H_ij| r_i r_j < h0
        var stack = new Stack<(Rational[] Low, Rational[] High, int Depth)>();
        stack.Push(([.. box.Select(static b => b.Low)], [.. box.Select(static b => b.High)], 0));
        var visited = 0;
        var two = new Rational(2, 1);
        while (stack.Count > 0)
        {
            var (low, high, depth) = stack.Pop();
            if (++visited > MaximumBoxes) return new(NotCertified, delta.Value, visited);
            var inside = true;
            for (var i = 0; i < n && inside; i++) inside = low[i] >= t0[i] - delta.Value && high[i] <= t0[i] + delta.Value;
            if (inside) continue;
            var centre = new Rational[n];
            var radius = new Rational[n];
            for (var i = 0; i < n; i++) { centre[i] = (low[i] + high[i]) / two; radius[i] = (high[i] - low[i]) / two; }
            var point = Point(variables, centre);
            var bound = PolynomialVectorField.Evaluate(h, point)!.Value;
            if (bound < h0)
            {
                for (var i = 0; i < n; i++) bound += Abs(PolynomialVectorField.Evaluate(gradient[i], point)!.Value) * radius[i];
                if (bound < h0)
                {
                    var largest = new Rational[n];
                    for (var i = 0; i < n; i++) largest[i] = Abs(low[i]) > Abs(high[i]) ? Abs(low[i]) : Abs(high[i]);
                    for (var i = 0; i < n && bound < h0; i++)
                        for (var j = 0; j < n; j++) bound += Majorant(hessian[i, j], variables, largest) * radius[i] * radius[j] / two;
                    if (bound < h0) continue;
                }
            }
            if (depth >= MaximumDepth) return new(NotCertified, delta.Value, visited);
            var axis = 0;
            for (var i = 1; i < n; i++) if (high[i] - low[i] > high[axis] - low[axis]) axis = i;
            var middle = centre[axis];
            var leftHigh = (Rational[])high.Clone();
            leftHigh[axis] = middle;
            var rightLow = (Rational[])low.Clone();
            rightLow[axis] = middle;
            stack.Push((low, leftHigh, depth + 1));
            stack.Push((rightLow, high, depth + 1));
        }
        return new(null, delta.Value, visited);
    }

    /// <summary>Σ |c| Π m_k^(e_k): an upper bound for |p| on the box where |t_k| ≤ m_k.</summary>
    private static Rational Majorant(SparsePolynomial p, IReadOnlyList<string> variables, Rational[] largest)
    {
        var total = Rational.Zero;
        foreach (var (monomial, coefficient) in p.Terms)
        {
            var term = Abs(coefficient);
            for (var k = 0; k < variables.Count; k++)
                if (monomial.Exponents.TryGetValue(variables[k], out var e)) term *= RationalPower(largest[k], e);
            total += term;
        }
        return total;
    }

    private static Rational RationalPower(Rational r, int e)
    {
        var result = Rational.One;
        for (var k = 0; k < e; k++) result *= r;
        return result;
    }
}
