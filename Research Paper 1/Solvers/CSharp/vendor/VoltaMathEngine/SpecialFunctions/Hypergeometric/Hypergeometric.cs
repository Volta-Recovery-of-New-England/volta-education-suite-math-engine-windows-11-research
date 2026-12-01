using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Continuation;

namespace VoltaMathEngine.SpecialFunctions.Hypergeometric;

/// <summary>Which side of a branch cut a point on the cut is taken from: the limit from above (positive imaginary part), from below, or not stated.</summary>
internal enum CutSide { None, Above, Below }

/// <summary>A value of a hypergeometric-type function, or a refusal, with the route that gave it and the labels that apply.</summary>
/// <param name="Error">An estimate of the absolute error, not a bound.</param>
/// <param name="Labels">Facts about the request, such as <c>boundary:conditional</c> or <c>terminating-before-pole</c>.</param>
internal sealed record HypergeometricValue(Complex Value, double Error, ApproximationStatus Status, string Route, string? Refusal, string? Detail, IReadOnlyList<string> Labels)
{
    internal bool Refused => Refusal is not null;

    internal static HypergeometricValue Refuse(string code, string detail, IEnumerable<string>? labels = null)
        => new(new Complex(double.NaN, double.NaN), 0, ApproximationStatus.Unverified, "none", code, detail, labels?.ToArray() ?? []);
}

/// <summary>
/// The generalized hypergeometric function pFq of DLMF 16.2, its regularized form pFq / (Gamma(b_1) ... Gamma(b_q)) (DLMF 16.2.5), and its value beyond the unit
/// disc. Inside the disc, and everywhere for p &lt;= q, the series is summed in double precision. Beyond the disc, and where the series would lose digits to
/// cancellation, the hypergeometric differential equation is continued from a point of modulus 1/2 by Taylor steps (the continuation code of this area). For
/// p &gt; q + 1 the series does not converge; the function is then the Mellin-Barnes integral of DLMF 16.5.1, valued by the Meijer G route.
/// </summary>
internal static class Hypergeometric
{
    internal const int MaxParameters = 12;
    private const int TermLimit = 400_000;

    internal static HypergeometricValue Evaluate(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex z, bool regularized = false, CutSide side = CutSide.None, bool seriesOnly = false)
    {
        foreach (var v in a.Concat(b).Append(z))
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return HypergeometricValue.Refuse(HypergeometricCodes.Invalid, "Every parameter and the argument must be a finite number.");
        if (a.Count > MaxParameters || b.Count > MaxParameters) return HypergeometricValue.Refuse(HypergeometricCodes.SizeLimit, $"At most {MaxParameters} upper and {MaxParameters} lower parameters are supported.");
        var labels = new List<string>();
        var upper = a.ToList();
        var lower = b.ToList();
        Complex factor = Complex.One;
        for (var i = upper.Count - 1; i >= 0; i--)
        {
            var j = lower.FindIndex(x => x == upper[i] && !HypergeometricGamma.IsPole(x));
            if (j < 0) continue;
            if (regularized) factor *= HypergeometricGamma.ReciprocalGamma(upper[i]);
            upper.RemoveAt(i);
            lower.RemoveAt(j);
            if (!labels.Contains("reduced:equal-parameters")) labels.Add("reduced:equal-parameters");
        }
        var p = upper.Count;
        var q = lower.Count;
        var terminating = upper.Where(HypergeometricGamma.IsPole).Select(static x => -x.Real).DefaultIfEmpty(-1).Min() is var mm && mm >= 0 ? (double?)mm : null;
        var polePosition = lower.Where(HypergeometricGamma.IsPole).Select(static x => -x.Real).DefaultIfEmpty(-1).Min() is var nn && nn >= 0 ? (double?)nn : null;
        if (terminating > 1e6 || polePosition > 1e6) return HypergeometricValue.Refuse(HypergeometricCodes.SizeLimit, "The polynomial has more than 10^6 terms.");
        var degree = terminating is { } t ? (int)t : -1;

        if (!regularized && polePosition is { } first)
        {
            if (terminating is null || degree > (int)first)
                return HypergeometricValue.Refuse(HypergeometricCodes.LowerPole,
                    $"A lower parameter is the nonpositive integer {-(int)first} and the series does not stop before it. The regularized form (the series divided by the product of the gamma functions of the lower parameters, DLMF 16.2.5) is defined.", labels);
            labels.Add(HypergeometricCodes.TerminatingBeforePole);
        }
        var start = regularized && polePosition is not null ? (int)lower.Where(HypergeometricGamma.IsPole).Max(static x => -x.Real) + 1 : 0;
        if (terminating is not null)
        {
            if (regularized && degree < start) return Done(Complex.Zero, 0, ApproximationStatus.Numerical, "terminating polynomial", labels);
            // Stop at the last term: the step after it divides by a lower parameter that may be zero.
            var poly = Series(upper, lower, z, start, regularized, 1, degree - start + 1);
            labels.Add("terminating");
            var roundoff = 2.2e-16 * poly.MaxTerm * Math.Sqrt(poly.Terms + 1.0);
            return Done(poly.State[0] * factor, roundoff * Complex.Abs(factor), ApproximationStatus.Numerical, "terminating polynomial", labels);
        }
        if (p > q + 1)
        {
            if (seriesOnly)
                return HypergeometricValue.Refuse(HypergeometricCodes.DivergentNoSeries, "The series diverges for every z other than 0 (p > q + 1). The function that DLMF 16.5.1 defines by an integral can be valued instead.", [HypergeometricCodes.DefinedBy]);
            return DefinedByIntegral(upper, lower, z, regularized, side, factor, labels);
        }
        if (z == Complex.Zero)
            return Done(start == 0 ? factor * (regularized ? lower.Aggregate(Complex.One, static (acc, x) => acc * HypergeometricGamma.ReciprocalGamma(x)) : Complex.One) : Complex.Zero, 0, ApproximationStatus.Numerical, "value at zero", labels);

        var disc = p == q + 1;
        var modulus = Complex.Abs(z);
        if (disc)
        {
            if (z == Complex.One) return UnitPoint(upper, lower, start, regularized, factor, labels);
            if (Math.Abs(modulus - 1) < 1e-12)
            {
                var gamma = lower.Aggregate(Complex.Zero, static (s, x) => s + x) - upper.Aggregate(Complex.Zero, static (s, x) => s + x);
                labels.Add(gamma.Real > 0 ? HypergeometricCodes.BoundaryAbsolute : gamma.Real > -1 ? HypergeometricCodes.BoundaryConditional : HypergeometricCodes.BoundaryDivergent);
            }
            if (z.Imaginary == 0 && z.Real > 1 && side == CutSide.None)
                return HypergeometricValue.Refuse(HypergeometricCodes.AmbiguousSide, "z lies on the cut [1, infinity); say whether the value is the limit from above or from below.", labels);
        }

        var seriesLimit = disc ? 0.75 : 30;
        if (modulus <= seriesLimit)
        {
            var s = Series(upper, lower, z, start, regularized, 1, TermLimit);
            var cancellation = Complex.Abs(s.State[0]) > 0 ? s.MaxTerm / Complex.Abs(s.State[0]) : double.PositiveInfinity;
            if (s.Converged && (cancellation < 1e4 || s.MaxTerm == 0))
                return Done(s.State[0] * factor, (s.Error + 1e-16 * s.MaxTerm) * Complex.Abs(factor), ApproximationStatus.Numerical, "series", labels);
            labels.Add("series-cancellation");
        }
        return Continued(upper, lower, z, start, regularized, side, factor, labels);
    }

    private static HypergeometricValue Done(Complex value, double error, ApproximationStatus status, string route, List<string> labels)
        => new(value, error, status, route, null, null, labels);

    /// <summary>
    /// Terms k = 0 .. n of the series, summed: the partial sum of the request. For the divergent series of p &gt; q + 1 these are the sums whose error against the
    /// function first falls and then rises.
    /// </summary>
    internal static Complex PartialSum(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex z, int lastIndex)
    {
        var sum = Complex.Zero;
        var term = Complex.One;
        for (var k = 0; k <= lastIndex; k++)
        {
            sum += term;
            var ratio = Complex.One;
            foreach (var x in a) ratio *= x + k;
            foreach (var y in b) ratio /= y + k;
            term *= ratio * z / (k + 1);
        }
        return sum;
    }

    /// <summary>The series and its first few derivatives at z, from index <paramref name="start"/>, with the largest term met.</summary>
    internal static (Complex[] State, double Error, double MaxTerm, bool Converged, Complex Next, int Terms) Series(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex z, int start, bool regularized, int order, int maxTerms)
    {
        var state = new Complex[order];
        var term = Complex.One;
        if (regularized)
        {
            foreach (var x in a) term *= HypergeometricGamma.Pochhammer(x, start);
            foreach (var y in b) term *= HypergeometricGamma.ReciprocalGamma(y + start);
            for (var i = 1; i <= start; i++) term *= z / i;
        }
        var maxTerm = 0.0;
        var quiet = 0;
        var last = 0.0;
        var previous = 0.0;
        var weight = Math.Pow(Math.Max(Complex.Abs(z), 1e-300), -(order - 1.0));
        var count = 0;
        var k = start;
        for (; count < maxTerms; count++, k++)
        {
            var size = Complex.Abs(term);
            for (var d = 0; d < order; d++)
            {
                var falling = 1.0;
                for (var i = 0; i < d; i++) falling *= k - i;
                if (falling != 0) state[d] += term * falling / Complex.Pow(z, d);
            }
            var w = size * Math.Pow(k + 1.0, order - 1) * weight;
            maxTerm = Math.Max(maxTerm, w);
            previous = last;
            last = w;
            var ratio = Complex.One;
            foreach (var x in a) ratio *= x + k;
            foreach (var y in b) ratio /= y + k;
            term *= ratio * z / (k + 1);
            if (w <= 1e-19 * maxTerm && Complex.Abs(ratio * z / (k + 1)) < 1) quiet++; else quiet = 0;
            if (quiet >= 6) break;
            if (!double.IsFinite(w)) return (state, double.PositiveInfinity, maxTerm, false, term, count);
        }
        var converged = quiet >= 6;
        var growth = previous > 0 ? Math.Min(last / previous, 0.9) : 0.5;
        var error = last * (1 + growth / (1 - growth)) + 1e-16 * state.Max(static v => Complex.Abs(v));
        return (state, error, maxTerm, converged, term, count);
    }

    private static HypergeometricValue UnitPoint(List<Complex> upper, List<Complex> lower, int start, bool regularized, Complex factor, List<string> labels)
    {
        var gamma = lower.Aggregate(Complex.Zero, static (s, x) => s + x) - upper.Aggregate(Complex.Zero, static (s, x) => s + x);
        if (gamma.Real <= 0)
            return HypergeometricValue.Refuse(HypergeometricCodes.UnitPoint, $"At z = 1 the series diverges or the function is infinite: the sum of the lower parameters minus the sum of the upper has real part {gamma.Real:G6}, not above 0.", labels);
        labels.Add(HypergeometricCodes.BoundaryAbsolute);
        if (upper.Count == 2)
        {
            // Gauss's theorem, DLMF 15.4.20.
            var c = lower[0];
            var value = HypergeometricGamma.Gamma(c - upper[0] - upper[1]) * HypergeometricGamma.ReciprocalGamma(c - upper[0]) * HypergeometricGamma.ReciprocalGamma(c - upper[1]);
            if (!regularized) value *= HypergeometricGamma.Gamma(c);
            return Done(value * factor, 1e-14 * Complex.Abs(value), ApproximationStatus.Numerical, "Gauss summation at z = 1", labels);
        }
        // Terms behave like C k^(-gamma - 1); the tail beyond N terms is about the next term times N / gamma.
        Complex Sum(int n)
        {
            var s = Series(upper, lower, Complex.One, start, regularized, 1, n);
            return s.State[0] + s.Next * (n + start + 0.5) / gamma.Real;
        }
        var one = Sum(3000);
        var two = Sum(6000);
        return Done(two * factor, Complex.Abs(two - one) * Complex.Abs(factor), ApproximationStatus.Estimate, "partial sums with an estimated tail at z = 1", labels);
    }

    private static HypergeometricValue Continued(List<Complex> upper, List<Complex> lower, Complex z, int start, bool regularized, CutSide side, Complex factor, List<string> labels)
    {
        var p = upper.Count;
        var q = lower.Count;
        var order = Math.Max(p, q + 1);
        var ode = Equation(upper, lower, order);
        var modulus = Complex.Abs(z);
        var z0 = modulus > 0.5 ? z * (0.5 / modulus) : z;
        var path = ContinuationPath.Polyline(z0, z);
        if (p == q + 1 && z.Real > 1)
        {
            var sign = z.Imaginary > 0 ? 1 : z.Imaginary < 0 ? -1 : side == CutSide.Above ? 1 : -1;
            z0 = 0.5;
            path = ContinuationPath.Polyline(z0, new Complex(1, 0.5 * sign), z);
        }
        var s = Series(upper, lower, z0, start, regularized, order, TermLimit);
        if (!s.Converged || !s.State.All(static v => Complex.IsFinite(v)))
            return HypergeometricValue.Refuse(HypergeometricCodes.SizeLimit, "The series at the starting point of the continuation did not settle.", labels);
        var transition = DFiniteContinuation.Transition(ode, path);
        if (transition.Matrix is null)
            return HypergeometricValue.Refuse(transition.Refusal ?? ContinuationCodes.NearSingularity, transition.Detail ?? "The continuation failed.", labels);
        var state = transition.Apply(s.State);
        var scale = s.State.Max(static v => Complex.Abs(v));
        var error = (transition.ErrorEstimate * Math.Max(scale, 1e-300) + s.Error + 1e-16 * scale) * Complex.Abs(factor);
        labels.Add("continued");
        return Done(state[0] * factor, error, ApproximationStatus.Estimate, $"differential equation continuation, {transition.Steps} Taylor steps", labels);
    }

    /// <summary>The equation [theta (theta + b_1 - 1) ... (theta + b_q - 1) - z (theta + a_1) ... (theta + a_p)] y = 0, written in derivatives of z.</summary>
    internal static LinearOde Equation(IReadOnlyList<Complex> upper, IReadOnlyList<Complex> lower, int order)
    {
        static Complex[] Product(IEnumerable<Complex> shifts)
        {
            var poly = new List<Complex> { Complex.One };
            foreach (var shift in shifts)
            {
                var next = new Complex[poly.Count + 1];
                for (var i = 0; i < poly.Count; i++)
                {
                    next[i] += poly[i] * shift;
                    next[i + 1] += poly[i];
                }
                poly = [.. next];
            }
            return [.. poly];
        }
        var left = Product(lower.Select(static x => x - 1).Prepend(Complex.Zero));
        var right = Product(upper);
        // theta^k = sum_j S(k, j) z^j D^j with S the Stirling numbers of the second kind.
        var stirling = new double[order + 2, order + 2];
        stirling[0, 0] = 1;
        for (var k = 1; k <= order + 1; k++)
            for (var j = 1; j <= k; j++) stirling[k, j] = j * stirling[k - 1, j] + stirling[k - 1, j - 1];
        var coefficients = new List<Complex[]>();
        for (var j = 0; j <= order; j++)
        {
            Complex pj = Complex.Zero, qj = Complex.Zero;
            for (var k = j; k < left.Length; k++) pj += left[k] * stirling[k, j];
            for (var k = j; k < right.Length; k++) qj += right[k] * stirling[k, j];
            var c = new Complex[j + 2];
            c[j] += pj;
            c[j + 1] -= qj;
            coefficients.Add(c);
        }
        return new LinearOde(coefficients);
    }

    // DLMF 16.5.1: pFq(a; b; z) = prod Gamma(b) / prod Gamma(a) * G^{1,p}_{p,q+1}(-z | 1 - a ; 0, 1 - b), the function the divergent series stands for.
    private static HypergeometricValue DefinedByIntegral(List<Complex> upper, List<Complex> lower, Complex z, bool regularized, CutSide side, Complex factor, List<string> labels)
    {
        labels.Add(HypergeometricCodes.DivergentNoSeries);
        labels.Add(HypergeometricCodes.DefinedBy);
        if (z == Complex.Zero) return Done(factor, 0, ApproximationStatus.Numerical, "value at zero", labels);
        var minus = -z;
        Complex logMinus;
        if (z.Imaginary == 0 && z.Real > 0)
        {
            if (side == CutSide.None)
                return HypergeometricValue.Refuse(HypergeometricCodes.AmbiguousSide, "z lies on the positive real axis, where the integral of DLMF 16.5.1 has a branch point of -z; say whether the value is the limit from above or from below.", labels);
            logMinus = new Complex(Math.Log(z.Real), side == CutSide.Above ? -Math.PI : Math.PI);
        }
        else logMinus = Complex.Log(minus);
        var top = upper.Select(static x => 1 - x).ToArray();
        var bottom = lower.Select(static y => 1 - y).Prepend(Complex.Zero).ToArray();
        var g = MeijerG.EvaluateLog(1, upper.Count, top, bottom, logMinus);
        if (g.Refused) return HypergeometricValue.Refuse(g.Code!, g.Detail ?? "The integral could not be valued.", labels);
        var prefactor = Complex.One;
        foreach (var x in upper) prefactor *= HypergeometricGamma.ReciprocalGamma(x);
        if (!regularized) foreach (var y in lower) prefactor *= HypergeometricGamma.Gamma(y);
        var value = prefactor * g.Value * factor;
        var detail = g.Detail;
        return new(value, g.Error * Complex.Abs(prefactor * factor), g.Status, $"Mellin-Barnes integral by Meijer G ({g.Route})", null, detail, labels);
    }
}
