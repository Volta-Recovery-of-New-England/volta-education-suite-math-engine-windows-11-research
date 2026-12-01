using System.Numerics;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The Fokas–Its–Kitaev Riemann–Hilbert problem for orthogonal polynomials with a weight w on ℝ, in double precision. Y is analytic off ℝ, Y₊ = Y₋[[1, w], [0, 1]]
/// on ℝ and Y z^(−nσ₃) → I at infinity; its solution is Y = [[π_n, C(π_n w)], [−2πi γ²_(n−1) π_(n−1), −2πi γ²_(n−1) C(π_(n−1) w)]], with π_k the monic orthogonal
/// polynomials, γ²_(n−1) = 1/h_(n−1), h_k = ∫π_k² w and C(f)(z) = (1/2πi)∫f(x)/(x − z)dx.
/// The polynomials come from the weight alone, by the discretized Stieltjes procedure on a trapezoid grid. Each Cauchy transform is a trapezoid sum on a line
/// Im u = ∓1 (below z for z in the upper half plane, above it for the lower), so the pole is at distance at least 1 and the rule converges like e^(−2π/h).
/// Two algebraically equal forms are summed, C(π_k w)(z) = (1/2πi)Σπ_k w/(u − z) and (1/2πi)Σπ_k² w/(u − z)/π_k(z) (equal by orthogonality), and the one with the
/// smaller cancellation factor Σ|terms|/|Σ terms| is kept. That factor, together with the one of det Y, estimates the digits double precision can deliver.
/// </summary>
internal static class RiemannHilbert
{
    internal const double DefaultStep = 0.0136;
    internal const double HermiteHalfWidth = 24;

    /// <summary>The largest condition factor κ for which κ·ε ≤ 10⁻¹⁰, so that ten digits are still guaranteed in double precision.</summary>
    internal const double CancellationLimit = 1e-10 / MachineEpsilon;

    internal const double MachineEpsilon = 2.220446049250313e-16;

    internal const double CheckTolerance = 1e-10;

    /// <summary>A weight sampled on the trapezoid grid s_j = −L + jh, with its analytic continuation for the shifted lines.</summary>
    internal sealed class Grid
    {
        internal required double Step { get; init; }
        internal required double[] Nodes { get; init; }
        internal required Func<Complex, Complex> Weight { get; init; }
        internal required double[] Recurrence { get; init; } // b_k
        internal required double[] A2 { get; init; } // a_k², index k = 1 … (a2[0] unused)
        internal required double[] Norms { get; init; } // h_k
        internal required bool Hermite { get; init; }

        /// <summary>π_k(z) by π_(j+1) = (z − b_j)π_j − a_j²π_(j−1), and the same recurrence on absolute values, whose ratio to |π_k(z)| is the cancellation factor of the evaluation.</summary>
        internal (Complex Value, double Kappa) Monic(int k, Complex z)
        {
            Complex previous = 0, current = 1;
            double bp = 0, bc = 1;
            for (var j = 0; j < k; j++)
            {
                var next = (z - Recurrence[j]) * current - (j > 0 ? A2[j] : 0) * previous;
                var bn = (z.Magnitude + Math.Abs(Recurrence[j])) * bc + (j > 0 ? A2[j] : 0) * bp;
                previous = current;
                current = next;
                bp = bc;
                bc = bn;
            }
            return (current, current == Complex.Zero ? double.PositiveInfinity : bc / current.Magnitude);
        }

        /// <summary>π_k(z)/z^k by the scaled recurrence p_(j+1) = (1 − b_j/z)p_j − (a_j²/z²)p_(j−1), which does not overflow for large |z|.</summary>
        internal Complex MonicOverPower(int k, Complex z)
        {
            Complex previous = 0, current = 1;
            for (var j = 0; j < k; j++)
            {
                var next = (1 - Recurrence[j] / z) * current - (j > 0 ? A2[j] : 0) / (z * z) * previous;
                previous = current;
                current = next;
            }
            return current;
        }
    }

    internal sealed record GridFailure(string Code, string Message);

    /// <summary>
    /// Builds the grid for the weight on [−L, L] and runs the discretized Stieltjes procedure to degree <paramref name="degree"/>. The weight must be positive on the
    /// grid; L is the first width at which w(±L)(1 + L)^(2·degree + 2) is below 10⁻³⁰ of the largest weight. The norms h_k are recomputed on the grid of half the step
    /// (step h/2); for a weight analytic in a strip the trapezoid rule converges geometrically and the two agree, so a disagreement beyond 10⁻¹² means the weight is
    /// not analytic or not resolved.
    /// </summary>
    internal static (Grid? Grid, GridFailure? Failure) Build(Func<Complex, Complex> weight, bool hermite, int degree, double step)
    {
        double halfWidth;
        if (hermite) halfWidth = HermiteHalfWidth;
        else
        {
            var peak = 0.0;
            for (var x = -10.0; x <= 10; x += 0.01) peak = Math.Max(peak, weight(x).Real);
            if (!(peak > 0) || !double.IsFinite(peak)) return (null, new GridFailure(RandomMatrixCodes.InvalidArgument, "The weight is not positive and finite on [−10, 10]."));
            halfWidth = 0;
            for (var l = 2.0; l <= 200; l += 1)
            {
                var tail = Math.Max(Math.Abs(weight(l).Real), Math.Abs(weight(-l).Real));
                if (tail * Math.Pow(1 + l, 2 * degree + 2) <= 1e-30 * peak) { halfWidth = l; break; }
            }
            if (halfWidth == 0) return (null, new GridFailure(RandomMatrixCodes.WeightNotAnalytic, $"The weight times x^{2 * degree + 2} has not decayed to 10⁻³⁰ of its peak by |x| = 200, so the trapezoid rule on a truncated line cannot integrate the polynomials of degree {degree} against it."));
        }
        var count = (int)Math.Round(2 * halfWidth / step);
        if (count % 2 == 1) count++;
        if (count > 40000) return (null, new GridFailure(RandomMatrixCodes.InvalidArgument, $"The step {step} needs {count} nodes on [−{halfWidth}, {halfWidth}]; at most 40000 are allowed."));
        var h = 2 * halfWidth / count;
        var nodes = new double[count + 1];
        var w = new double[count + 1];
        for (var j = 0; j <= count; j++)
        {
            nodes[j] = -halfWidth + j * h;
            var value = weight(nodes[j]);
            if (!double.IsFinite(value.Real) || value.Real < 0 || Math.Abs(value.Imaginary) > 1e-12 * Math.Abs(value.Real))
                return (null, new GridFailure(RandomMatrixCodes.InvalidArgument, $"The weight is not real and nonnegative at x = {nodes[j]:G6}."));
            w[j] = value.Real * h;
        }
        var (b, a2, norms) = Stieltjes(nodes, w, degree);
        // the same rule on the grid of half the step: for a weight analytic in a strip both are exact to rounding
        var fineNodes = new double[2 * count + 1];
        var fineWeights = new double[2 * count + 1];
        for (var j = 0; j <= 2 * count; j++)
        {
            fineNodes[j] = -halfWidth + j * h / 2;
            var value = j % 2 == 0 ? new Complex(w[j / 2] / h, 0) : weight(fineNodes[j]);
            fineWeights[j] = value.Real * h / 2;
        }
        var (_, _, fineNorms) = Stieltjes(fineNodes, fineWeights, degree);
        var disagreement = Enumerable.Range(0, degree + 1).Max(k => Math.Abs(fineNorms[k] / norms[k] - 1));
        if (!(disagreement <= 1e-12))
            return (null, new GridFailure(RandomMatrixCodes.WeightNotAnalytic, $"The trapezoid norms h_k at steps h and h/2 differ by {disagreement:E2} relative (h = {h:G4}). For a weight analytic in a strip around ℝ they agree to rounding, so this weight is not analytic there and the shifted-contour Cauchy transforms would not be valid."));
        return (new Grid { Step = h, Nodes = nodes, Weight = weight, Recurrence = b, A2 = a2, Norms = norms, Hermite = hermite }, null);
    }

    /// <summary>The discretized Stieltjes procedure with monic polynomials: b_k = Σ x π_k² w/h_k, π_(k+1) = (x − b_k)π_k − a_k²π_(k−1), a_(k+1)² = h_(k+1)/h_k.</summary>
    internal static (double[] B, double[] A2, double[] Norms) Stieltjes(double[] x, double[] w, int degree)
    {
        var b = new double[degree + 1];
        var a2 = new double[degree + 2];
        var norms = new double[degree + 1];
        var previous = new double[x.Length];
        var current = Enumerable.Repeat(1.0, x.Length).ToArray();
        norms[0] = w.Sum();
        for (var k = 0; k <= degree; k++)
        {
            var moment = 0.0;
            for (var j = 0; j < x.Length; j++) moment += w[j] * x[j] * current[j] * current[j];
            b[k] = moment / norms[k];
            if (k == degree) break;
            var next = new double[x.Length];
            var norm = 0.0;
            for (var j = 0; j < x.Length; j++)
            {
                next[j] = (x[j] - b[k]) * current[j] - (k > 0 ? a2[k] : 0) * previous[j];
                norm += w[j] * next[j] * next[j];
            }
            norms[k + 1] = norm;
            a2[k + 1] = norm / norms[k];
            previous = current;
            current = next;
        }
        return (b, a2, norms);
    }

    internal sealed record Transform(Complex Value, double Kappa, bool SquareForm);

    /// <summary>
    /// C(π_k w) at z, or its boundary value from the side given (+1 from above, −1 from below) when z is real. The line is Im u = −side·offset.
    /// </summary>
    internal static Transform Cauchy(Grid g, int k, Complex z, int side, double offset = 1)
    {
        var d = -side * offset;
        Complex direct = 0, square = 0;
        double directAbs = 0, squareAbs = 0;
        foreach (var s in g.Nodes)
        {
            var u = new Complex(s, d);
            var factor = g.Weight(u) * g.Step / (u - z);
            var p = k == 0 ? Complex.One : g.Monic(k, u).Value;
            var t = p * factor;
            direct += t;
            directAbs += t.Magnitude;
            var t2 = p * t;
            square += t2;
            squareAbs += t2.Magnitude;
        }
        var directValue = direct / (2 * Math.PI * Complex.ImaginaryOne);
        var directKappa = direct == Complex.Zero ? double.PositiveInfinity : directAbs / direct.Magnitude;
        if (k == 0) return new Transform(directValue, directKappa, false);
        var (pz, polyKappa) = g.Monic(k, z);
        var squareKappa = square == Complex.Zero || pz == Complex.Zero ? double.PositiveInfinity : squareAbs / square.Magnitude + polyKappa;
        return squareKappa < directKappa
            ? new Transform(square / pz / (2 * Math.PI * Complex.ImaginaryOne), squareKappa, true)
            : new Transform(directValue, directKappa, false);
    }

    internal sealed record Solution(Complex[,] Y, Complex Det, double DetKappa, double Kappa, double[] EntryKappas);

    /// <summary>Y at z (z off the real line, or the boundary value from <paramref name="side"/> on it).</summary>
    internal static Solution Assemble(Grid g, int n, Complex z, int side, double offset = 1)
    {
        var y = new Complex[2, 2];
        var kappas = new double[4];
        var (pn, pk) = g.Monic(n, z);
        var top = Cauchy(g, n, z, side, offset);
        y[0, 0] = pn;
        y[0, 1] = top.Value;
        kappas[0] = n == 0 ? 1 : pk;
        kappas[1] = top.Kappa;
        if (n == 0)
        {
            y[1, 0] = 0;
            y[1, 1] = 1;
            kappas[2] = kappas[3] = 1;
        }
        else
        {
            var factor = -2 * Math.PI * Complex.ImaginaryOne / g.Norms[n - 1];
            var (pm, pmk) = g.Monic(n - 1, z);
            var bottom = Cauchy(g, n - 1, z, side, offset);
            y[1, 0] = factor * pm;
            y[1, 1] = factor * bottom.Value;
            kappas[2] = n == 1 ? 1 : pmk;
            kappas[3] = bottom.Kappa;
        }
        var det = y[0, 0] * y[1, 1] - y[0, 1] * y[1, 0];
        var detKappa = (y[0, 0] * y[1, 1]).Magnitude + (y[0, 1] * y[1, 0]).Magnitude;
        detKappa = det == Complex.Zero ? double.PositiveInfinity : detKappa / det.Magnitude;
        return new Solution(y, det, detKappa, Math.Max(kappas.Max(), detKappa), kappas);
    }

    internal sealed record Jump(double X, double[] Residuals, double[] Scales, double[] Kappas);

    /// <summary>C₊(π_k w)(x) − C₋(π_k w)(x) − π_k(x)w(x) for k = n and n − 1: the jump Y₊ = Y₋[[1, w], [0, 1]] in its second column.</summary>
    internal static Jump JumpResidual(Grid g, int n, double x, double offset = 1)
    {
        var ks = n == 0 ? new[] { 0 } : new[] { n, n - 1 };
        var residuals = new double[ks.Length];
        var scales = new double[ks.Length];
        var kappas = new double[ks.Length];
        for (var i = 0; i < ks.Length; i++)
        {
            var plus = Cauchy(g, ks[i], x, 1, offset);
            var minus = Cauchy(g, ks[i], x, -1, offset);
            var exact = (ks[i] == 0 ? 1 : g.Monic(ks[i], x).Value.Real) * g.Weight(x).Real;
            residuals[i] = (plus.Value - minus.Value - exact).Magnitude;
            scales[i] = Math.Max(Math.Abs(exact), Math.Max(plus.Value.Magnitude, minus.Value.Magnitude));
            kappas[i] = Math.Max(plus.Kappa, minus.Kappa);
        }
        return new Jump(x, residuals, scales, kappas);
    }

    internal sealed record Normalization(double Radius, double Scaled, double LeadingScaled);

    /// <summary>
    /// R·max|Y z^(−nσ₃) − I| at z = iR, which tends to a constant when Y z^(−nσ₃) = I + O(1/z); and R²|Y₁₂/ref − 1| with ref = −h_n/(2πi) z^(−n−1), the leading term
    /// of Y₁₂, which tends to a constant when the next term is O(1/z²).
    /// </summary>
    internal static Normalization Normalize(Grid g, int n, double radius)
    {
        var z = new Complex(0, radius);
        var s = Assemble(g, n, z, 1);
        var zn = Complex.Pow(z, n);
        var m11 = s.Y[0, 0] / zn - 1;
        var m12 = s.Y[0, 1] * zn;
        var m21 = s.Y[1, 0] / zn;
        var m22 = s.Y[1, 1] * zn - 1;
        var largest = new[] { m11, m12, m21, m22 }.Max(c => c.Magnitude);
        var reference = -g.Norms[n] / (2 * Math.PI * Complex.ImaginaryOne) * Complex.Pow(z, -n - 1);
        return new Normalization(radius, radius * largest, radius * radius * (s.Y[0, 1] / reference - 1).Magnitude);
    }

    /// <summary>The readout contour Im u = −1/4: z = 10²⁰i is far from it, and nearer the real axis the sum cancels far less (|e^(−u²)| grows like e^(d²) off the axis).</summary>
    internal const double ReadoutOffset = 0.25;

    internal sealed record Readout(Complex Y1Upper, Complex Y1Lower, double A2, double Kappa);

    /// <summary>
    /// The 1/z coefficient Y₁ of Y z^(−nσ₃) = I + Y₁/z + …, read at z = 10²⁰i: (Y₁)₁₂ = lim z^(n+1)Y₁₂ and (Y₁)₂₁ = lim z^(−n+1)Y₂₁, both evaluated without overflow
    /// through π_k(z)/z^k; a_n² = (Y₁)₁₂(Y₁)₂₁.
    /// </summary>
    internal static Readout ReadRecurrence(Grid g, int n, double radius = 1e20, double offset = ReadoutOffset)
    {
        var z = new Complex(0, radius);
        Complex sum = 0;
        var total = 0.0;
        foreach (var s in g.Nodes)
        {
            var u = new Complex(s, -offset);
            var p = g.Monic(n, u).Value;
            // z^(n+1)·π_n(u)²w(u)h/(u − z)/π_n(z) = −π_n(u)²w(u)h/((1 − u/z)·(π_n(z)/z^n))
            var term = p * p * g.Weight(u) * g.Step / (1 - u / z);
            sum += term;
            total += term.Magnitude;
        }
        var upper = -sum / g.MonicOverPower(n, z) / (2 * Math.PI * Complex.ImaginaryOne);
        var lower = -2 * Math.PI * Complex.ImaginaryOne / g.Norms[n - 1] * g.MonicOverPower(n - 1, z);
        return new Readout(upper, lower, (upper * lower).Real, sum == Complex.Zero ? double.PositiveInfinity : total / sum.Magnitude);
    }

    // ---- recurrence coefficients for varying weights and the string equation ----------------------------------------------------------------------

    internal sealed record Coefficients(double[] A2, double MaxB, double HalfWidth, double Step, int Nodes);

    /// <summary>
    /// Recurrence coefficients a_1², …, a_K² of the orthonormal polynomials for e^(−N V(x)) by the discretized Stieltjes (Lanczos) procedure in double precision on a
    /// trapezoid grid on [−L, L]. Orthonormal vectors are normalised at every step, so nothing overflows; the string equation is never recursed forward.
    /// </summary>
    internal static Coefficients Lanczos(Func<double, double> v, int n, int count, double halfWidth, double step)
    {
        var nodes = (int)Math.Ceiling(2 * halfWidth / step);
        var h = 2 * halfWidth / nodes;
        var x = new double[nodes + 1];
        var w = new double[nodes + 1];
        var vmin = double.PositiveInfinity;
        for (var j = 0; j <= nodes; j++) { x[j] = -halfWidth + j * h; vmin = Math.Min(vmin, v(x[j])); }
        for (var j = 0; j <= nodes; j++) w[j] = Math.Exp(-n * (v(x[j]) - vmin)) * h;
        var total = w.Sum();
        var previous = new double[x.Length];
        var current = Enumerable.Repeat(1 / Math.Sqrt(total), x.Length).ToArray();
        var a2 = new double[count + 1];
        var an = 0.0;
        var maxB = 0.0;
        for (var k = 0; k < count; k++)
        {
            var bk = 0.0;
            for (var j = 0; j < x.Length; j++) bk += w[j] * x[j] * current[j] * current[j];
            maxB = Math.Max(maxB, Math.Abs(bk));
            var next = new double[x.Length];
            var norm = 0.0;
            for (var j = 0; j < x.Length; j++)
            {
                next[j] = (x[j] - bk) * current[j] - an * previous[j];
                norm += w[j] * next[j] * next[j];
            }
            an = Math.Sqrt(norm);
            for (var j = 0; j < x.Length; j++) next[j] /= an;
            previous = current;
            current = next;
            a2[k + 1] = an * an;
        }
        return new Coefficients(a2, maxB, halfWidth, h, nodes + 1);
    }

    /// <summary>|n/N − R_n(t + g_B(R_(n−1) + R_n + R_(n+1)))| for n = 1 … last, with R_0 = 0; R must hold R_1 … R_(last+1) at indices 1 … last + 1.</summary>
    internal static double[] StringResidual(double[] r, int n, double t, double gB, int last)
    {
        var res = new double[last + 1];
        for (var k = 1; k <= last; k++)
            res[k] = Math.Abs((double)k / n - r[k] * (t + gB * (r[k - 1] + r[k] + r[k + 1])));
        return res;
    }

    /// <summary>The constant solution R(α) of the string equation: the positive root of 3g_B R² + tR − α = 0, or α/t when g_B = 0.</summary>
    internal static double FixedPoint(double alpha, double t, double gB)
        => gB == 0 ? alpha / t : (-t + Math.Sqrt(t * t + 12 * gB * alpha)) / (6 * gB);
}
