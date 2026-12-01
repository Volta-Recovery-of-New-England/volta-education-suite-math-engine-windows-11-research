using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Hypergeometric;

/// <summary>The value of a Meijer G function, the routes that gave it and how far apart they were.</summary>
/// <param name="Value">The value, or NaN when the request was refused.</param>
/// <param name="Error">An estimate of the absolute error: the gap between two trapezoid levels or the size of the cut residue tail plus rounding, or the gap between routes. Not a bound.</param>
/// <param name="Status">Estimate when a route's own error figure is all there is, Unverified when two routes disagreed.</param>
/// <param name="Route">The routes used, in words.</param>
/// <param name="Code">A refusal code, or null.</param>
internal sealed record MeijerResult(Complex Value, double Error, ApproximationStatus Status, string Route, string? Code, string? Detail)
{
    internal bool Refused => Code is not null;

    internal static MeijerResult Refusal(string code, string detail) => new(new Complex(double.NaN, double.NaN), 0, ApproximationStatus.Unverified, "none", code, detail);
}

/// <summary>
/// The Meijer G function G^{m,n}_{p,q}(z; a; b) of DLMF 16.17.1, valued by its own Mellin-Barnes integral. Two independent routes are used: the integral on a
/// vertical line (trapezoid rule with the step halved until two levels agree), and the sum of residues of the closed loop contour (DLMF 16.17.2 and 16.17.3).
/// When both apply they are compared. Nothing here uses the Mellin transform code.
/// </summary>
internal static class MeijerG
{
    private const int MaxTerms = 20000;

    internal static MeijerResult Evaluate(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex z)
    {
        if (z == Complex.Zero) return MeijerResult.Refusal(HypergeometricCodes.Invalid, "z must be nonzero.");
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return MeijerResult.Refusal(HypergeometricCodes.Invalid, "z must be finite.");
        return EvaluateLog(m, n, a, b, Complex.Log(z));
    }

    /// <summary>The same with the argument given by its logarithm, so that an argument on the other side of the cut (arg z = pi against -pi) can be asked for.</summary>
    internal static MeijerResult EvaluateLog(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ)
    {
        var p = a.Count;
        var q = b.Count;
        if (m < 0 || m > q || n < 0 || n > p)
            return MeijerResult.Refusal(HypergeometricCodes.InvalidMeijer, $"Need 0 <= m <= q and 0 <= n <= p; got m = {m}, n = {n}, p = {p}, q = {q}.");
        if (p + q < 1) return MeijerResult.Refusal(HypergeometricCodes.InvalidMeijer, "G needs at least one parameter.");
        for (var k = 0; k < n; k++)
            for (var j = 0; j < m; j++)
            {
                var d = a[k] - b[j];
                if (d.Imaginary == 0 && d.Real > 0 && Math.Floor(d.Real) == d.Real)
                    return MeijerResult.Refusal(HypergeometricCodes.InvalidMeijer, $"a{k + 1} - b{j + 1} = {d.Real:G6} is a positive integer, so poles of the two gamma products meet.");
            }
        foreach (var v in a.Concat(b))
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return MeijerResult.Refusal(HypergeometricCodes.Invalid, "The parameters must be finite.");

        var parts = new List<(Complex Value, double Error, string Route)>();
        var notes = new List<string>();
        var line = Line(m, n, a, b, logZ, notes);
        if (line is not null) parts.Add(line.Value);
        var abs = logZ.Real;
        var right = m >= 1 && (p < q || (p == q && abs < 0));
        var left = n >= 1 && (p > q || (p == q && abs > 0));
        if (right)
        {
            var sum = Residues(m, n, a, b, logZ, true, notes);
            if (sum is not null) parts.Add(sum.Value);
        }
        if (left)
        {
            var sum = Residues(m, n, a, b, logZ, false, notes);
            if (sum is not null) parts.Add(sum.Value);
        }
        if (parts.Count == 0)
            return MeijerResult.Refusal(notes.Contains(HypergeometricCodes.CoincidentPoles) ? HypergeometricCodes.CoincidentPoles : HypergeometricCodes.NoContour,
                "No contour of DLMF 16.17 converges for these orders and this argument. " + string.Join(" ", notes.Where(static s => s != HypergeometricCodes.CoincidentPoles)));

        var best = parts.OrderBy(static x => x.Error).First();
        var scale = parts.Max(static x => Complex.Abs(x.Value));
        var gap = parts.Count < 2 ? 0 : parts.Max(x => Complex.Abs(x.Value - best.Value));
        var route = string.Join(" and ", parts.Select(static x => x.Route));
        var errorEstimate = Math.Max(best.Error, gap);
        var agree = gap <= 1e-8 * Math.Max(scale, 1e-300) + 4 * best.Error;
        var status = agree ? ApproximationStatus.Estimate : ApproximationStatus.Unverified;
        var detail = agree ? null : $"The routes disagree by {gap:G3} against a size of {scale:G3}; the value is not to be relied on.";
        return new(best.Value, errorEstimate, status, route, null, detail);
    }

    /// <summary>The vertical-line route alone, for a caller that sums the residue series by its own means and checks them separately.</summary>
    internal static MeijerResult VerticalLine(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ)
    {
        var notes = new List<string>();
        var line = Line(m, n, a, b, logZ, notes);
        if (line is not { } found) return MeijerResult.Refusal(HypergeometricCodes.NoContour, string.Join(" ", notes));
        return new(found.Value, found.Error, ApproximationStatus.Estimate, found.Route, null, null);
    }

    // The integrand Gamma products and z^s of DLMF 16.17.1, or null at one of the poles of the numerator.
    private static Complex? Integrand(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ, Complex s)
    {
        Complex sum = s * logZ;
        for (var j = 0; j < m; j++)
        {
            var x = b[j] - s;
            if (HypergeometricGamma.IsPole(x)) return null;
            sum += HypergeometricGamma.LogGamma(x);
        }
        for (var k = 0; k < n; k++)
        {
            var x = 1 - a[k] + s;
            if (HypergeometricGamma.IsPole(x)) return null;
            sum += HypergeometricGamma.LogGamma(x);
        }
        for (var j = m; j < b.Count; j++)
        {
            var x = 1 - b[j] + s;
            if (HypergeometricGamma.IsPole(x)) return Complex.Zero;
            sum -= HypergeometricGamma.LogGamma(x);
        }
        for (var k = n; k < a.Count; k++)
        {
            var x = a[k] - s;
            if (HypergeometricGamma.IsPole(x)) return Complex.Zero;
            sum -= HypergeometricGamma.LogGamma(x);
        }
        return sum.Real > 700 ? new Complex(double.PositiveInfinity, 0) : Complex.Exp(sum);
    }

    // The vertical line Re s = c between the left poles s = a_k - 1 - l and the right poles s = b_j + l.
    private static (Complex Value, double Error, string Route)? Line(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ, List<string> notes)
    {
        var p = a.Count;
        var q = b.Count;
        var delta = m + n - (p + q) / 2.0;
        if (delta <= 0) { notes.Add("The vertical line needs p + q < 2(m + n)."); return null; }
        if (Math.Abs(logZ.Imaginary) >= delta * Math.PI * (1 - 1e-9)) { notes.Add($"The vertical line needs |arg z| < {delta:G4} pi."); return null; }
        var lo = double.NegativeInfinity;
        var hi = double.PositiveInfinity;
        for (var k = 0; k < n; k++) lo = Math.Max(lo, a[k].Real - 1);
        for (var j = 0; j < m; j++) hi = Math.Min(hi, b[j].Real);
        if (lo >= hi) { notes.Add("No vertical line separates the poles of the two gamma products."); return null; }
        var c = double.IsInfinity(lo) && double.IsInfinity(hi) ? 0.5 : double.IsInfinity(lo) ? hi - 0.5 : double.IsInfinity(hi) ? lo + 0.5 : (lo + hi) / 2;
        var gap = Math.Min(double.IsInfinity(lo) ? 1 : c - lo, double.IsInfinity(hi) ? 1 : hi - c);
        Complex? F(double y) => Integrand(m, n, a, b, logZ, new Complex(c, y));

        // Where the integrand has fallen below rounding on each side.
        double Reach(int sign)
        {
            var peak = 0.0;
            var quiet = 0;
            for (var y = 0; y <= 2000; y++)
            {
                var v = F(sign * y);
                if (v is null) continue;
                var size = Complex.Abs(v.Value);
                if (!double.IsFinite(size)) return double.NaN;
                peak = Math.Max(peak, size);
                if (y > 0 && size <= 1e-19 * peak) quiet++; else quiet = 0;
                if (quiet >= 6) return y;
            }
            return double.NaN;
        }
        var plus = Reach(1);
        var minus = Reach(-1);
        if (double.IsNaN(plus) || double.IsNaN(minus)) { notes.Add("The integrand on the vertical line does not settle within the search range."); return null; }
        var h = Math.Min(0.5, gap);
        var sum = Complex.Zero;
        var peakValue = 0.0;
        var iPlus = (int)Math.Ceiling(plus / h);
        var iMinus = (int)Math.Ceiling(minus / h);
        for (var i = -iMinus; i <= iPlus; i++)
            if (F(i * h) is { } v) { sum += v; peakValue = Math.Max(peakValue, Complex.Abs(v)); }
        var previous = sum * h;
        var estimate = previous;
        var difference = double.PositiveInfinity;
        for (var level = 0; level < 9; level++)
        {
            h /= 2;
            var odd = Complex.Zero;
            var iP = (int)Math.Ceiling(plus / h);
            var iM = (int)Math.Ceiling(minus / h);
            for (var i = -iM; i <= iP; i++)
            {
                if (i % 2 == 0) continue;
                if (F(i * h) is { } v) { odd += v; peakValue = Math.Max(peakValue, Complex.Abs(v)); }
            }
            sum += odd;
            estimate = sum * h;
            difference = Complex.Abs(estimate - previous);
            previous = estimate;
            if (difference <= 1e-14 * Math.Max(Complex.Abs(estimate), 1e-300) + 1e-17 * peakValue * (plus + minus + 1)) break;
        }
        var value = estimate / (2 * Math.PI);
        var error = (difference + 1e-16 * peakValue * (plus + minus + 1)) / (2 * Math.PI);
        if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) return null;
        return (value, error, "vertical-line");
    }

    private static bool SameClass(Complex x, Complex y) => HypergeometricGamma.IsInteger(x - y);

    // Residue sums of DLMF 16.17.2 (right, over the poles of the b gammas) and 16.17.3 (left, over the poles of the a gammas).
    private static (Complex Value, double Error, string Route)? Residues(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ, bool right, List<string> notes)
    {
        var poles = right ? b.Take(m).ToArray() : a.Take(n).Select(static x => x - 1).ToArray();
        var simple = true;
        for (var i = 0; i < poles.Length && simple; i++)
            for (var j = i + 1; j < poles.Length; j++)
                if (SameClass(poles[i], poles[j])) { simple = false; break; }
        return simple ? SimpleResidues(m, n, a, b, logZ, right) : CircleResidues(m, n, a, b, logZ, right, notes);
    }

    private static (Complex Value, double Error, string Route)? SimpleResidues(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ, bool right)
    {
        var total = Complex.Zero;
        var maxTerm = 0.0;
        var tail = 0.0;
        var count = right ? m : n;
        for (var h = 0; h < count; h++)
        {
            var pole = right ? b[h] : a[h] - 1;
            var quiet = 0;
            var local = 0.0;
            var last = 0.0;
            for (var k = 0; k < MaxTerms; k++)
            {
                var location = right ? pole + k : pole - k;
                var sum = location * logZ - HypergeometricGamma.LogGamma(k + 1.0);
                var zero = false;
                if (right)
                {
                    for (var j = 0; j < m; j++) if (j != h) sum += HypergeometricGamma.LogGamma(b[j] - location);
                    for (var i = 0; i < n; i++) sum += HypergeometricGamma.LogGamma(1 - a[i] + location);
                    for (var j = m; j < b.Count; j++) { var x = 1 - b[j] + location; if (HypergeometricGamma.IsPole(x)) { zero = true; break; } sum -= HypergeometricGamma.LogGamma(x); }
                    if (!zero) for (var i = n; i < a.Count; i++) { var x = a[i] - location; if (HypergeometricGamma.IsPole(x)) { zero = true; break; } sum -= HypergeometricGamma.LogGamma(x); }
                }
                else
                {
                    for (var j = 0; j < m; j++) sum += HypergeometricGamma.LogGamma(b[j] - location);
                    for (var i = 0; i < n; i++) if (i != h) sum += HypergeometricGamma.LogGamma(1 - a[i] + location);
                    for (var j = m; j < b.Count; j++) { var x = 1 - b[j] + location; if (HypergeometricGamma.IsPole(x)) { zero = true; break; } sum -= HypergeometricGamma.LogGamma(x); }
                    if (!zero) for (var i = n; i < a.Count; i++) { var x = a[i] - location; if (HypergeometricGamma.IsPole(x)) { zero = true; break; } sum -= HypergeometricGamma.LogGamma(x); }
                }
                Complex term = zero ? Complex.Zero : Complex.Exp(sum) * (k % 2 == 0 ? 1 : -1);
                if (!Complex.IsFinite(term)) return null;
                total += term;
                var size = Complex.Abs(term);
                local = Math.Max(local, size);
                maxTerm = Math.Max(maxTerm, size);
                last = size;
                if (size <= 1e-19 * local && k > 2) quiet++; else quiet = 0;
                if (quiet >= 6) break;
                if (k == MaxTerms - 1) tail += last * 1e3;
            }
        }
        var error = 1e-16 * maxTerm * Math.Sqrt(Math.Max(count, 1)) + tail;
        return (total, error, right ? "residue-sum-right" : "residue-sum-left");
    }

    // Coincident poles: the residue at each pole location is the average of the integrand times (s - s0) over a small circle, which converges geometrically.
    private static (Complex Value, double Error, string Route)? CircleResidues(int m, int n, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b, Complex logZ, bool right, List<string> notes)
    {
        var rightPoles = b.Take(m).ToArray();
        var leftPoles = a.Take(n).Select(static x => x - 1).ToArray();
        var all = rightPoles.Concat(leftPoles).ToArray();
        var radius = 1.0;
        for (var i = 0; i < all.Length; i++)
            for (var j = i + 1; j < all.Length; j++)
            {
                var d = all[i] - all[j];
                var x = d.Real - Math.Round(d.Real);
                var distance = Math.Sqrt(x * x + d.Imaginary * d.Imaginary);
                if (distance > 1e-9) radius = Math.Min(radius, distance);
            }
        radius *= 0.4;
        var classes = new List<Complex>();
        foreach (var pole in right ? rightPoles : leftPoles)
        {
            var index = classes.FindIndex(c => SameClass(c, pole));
            if (index < 0) classes.Add(pole);
            else if ((right && pole.Real < classes[index].Real) || (!right && pole.Real > classes[index].Real)) classes[index] = pole;
        }
        const int points = 96;
        var total = Complex.Zero;
        var maxTerm = 0.0;
        foreach (var origin in classes)
        {
            var quiet = 0;
            var local = 0.0;
            for (var k = 0; k < 4000; k++)
            {
                var center = right ? origin + k : origin - k;
                var mean = Complex.Zero;
                for (var t = 0; t < points; t++)
                {
                    var phase = Complex.FromPolarCoordinates(1, 2 * Math.PI * (t + 0.5) / points);
                    var s = center + radius * phase;
                    var f = Integrand(m, n, a, b, logZ, s);
                    if (f is null || !Complex.IsFinite(f.Value))
                    {
                        notes.Add(HypergeometricCodes.CoincidentPoles);
                        return null;
                    }
                    mean += f.Value * radius * phase;
                }
                mean /= points;
                var term = right ? -mean : mean;
                total += term;
                var size = Complex.Abs(term);
                local = Math.Max(local, size);
                maxTerm = Math.Max(maxTerm, size);
                if (size <= 1e-19 * local && k > 2) quiet++; else quiet = 0;
                if (quiet >= 6) break;
            }
        }
        return (total, 1e-14 * maxTerm * Math.Max(classes.Count, 1), right ? "residue-circles-right" : "residue-circles-left");
    }
}
