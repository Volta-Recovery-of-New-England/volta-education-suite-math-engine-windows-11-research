using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>A zero found inside a region, with its multiplicity and how far it can be trusted.</summary>
internal sealed record LocatedZero(Complex Location, int Multiplicity, double Residual, ApproximationStatus Status, string Note);

/// <summary>The zeros found in a region. <see cref="Count"/> is the winding count of the region; <see cref="Unresolved"/> lists cells that were not separated.</summary>
internal sealed record ZeroSearchResult(string? Refusal, string Message, int Count, IReadOnlyList<LocatedZero> Zeros, ApproximationStatus Status, IReadOnlyList<string> Unresolved)
{
    internal bool IsRefused => Refusal is not null;
}

/// <summary>
/// Zero localization for a function analytic on a region: a quadtree of rectangles whose zero counts come from the phase winding, split until each
/// cell holds no zero or one, then the zero is located by the first moment (1/2πi) ∮ z f′/f dz of its cell and polished by Newton's method. A cell
/// that still holds two or more zeros when it becomes tiny is reported as a cluster rather than guessed at. The Delves–Lyness method recovers all the
/// zeros inside one contour from the moments of f′/f and serves as the cross-check route. Nothing here is certified.
/// </summary>
internal static class ZeroLocalization
{
    /// <summary>The largest number of zeros the Delves–Lyness moments are used for; the Newton identities lose accuracy beyond it.</summary>
    internal const int MaximumMomentZeros = 24;
    private const double MinimumCellFraction = 1e-5;
    private const int MaximumSplitDepth = 40;
    private static readonly double[] SplitFractions = [0.381966011250105, 0.5918, 0.2718, 0.7071];

    private sealed record Cell(double X0, double Y0, double X1, double Y1)
    {
        internal double Size => Math.Max(X1 - X0, Y1 - Y0);
        internal Complex Centre => new((X0 + X1) / 2, (Y0 + Y1) / 2);
        internal string Text => $"[{X0:G6}, {X1:G6}] x [{Y0:G6}, {Y1:G6}]";
    }

    internal static ZeroSearchResult Isolate(Func<Complex, Complex> f, Func<Complex, Complex>? derivative, double x0, double y0, double x1, double y1)
    {
        ArgumentNullException.ThrowIfNull(f);
        var d = derivative ?? (z => ArgumentPrinciple.CauchyDerivative(f, z));
        Contour whole;
        try { whole = Contour.Rectangle(x0, y0, x1, y1); }
        catch (ConformalRefusal r) { return new(r.Code, r.Detail, 0, [], ApproximationStatus.Unverified, []); }
        var top = ArgumentPrinciple.ZerosMinusPoles(f, whole, 0);
        if (top.IsRefused) return new(top.Refusal, top.Message, 0, [], ApproximationStatus.Unverified, []);

        var zeros = new List<LocatedZero>();
        var unresolved = new List<string>();
        var root = new Cell(x0, y0, x1, y1);
        var minimumSize = MinimumCellFraction * root.Size;
        Resolve(root, top.ZerosMinusPoles, 0);
        var found = zeros.Sum(static z => z.Multiplicity);
        var status = ApproximationStatuses.Weakest(zeros.Select(static z => z.Status).Append(ApproximationStatus.Numerical));
        if (unresolved.Count > 0 || found != top.ZerosMinusPoles) status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
        var message = $"{top.ZerosMinusPoles} zero(s) counted with multiplicity by the phase winding of the region boundary; {zeros.Count} location(s) reported" + (unresolved.Count > 0 ? $"; {unresolved.Count} cell(s) were not separated." : ".");
        return new(null, message, top.ZerosMinusPoles, zeros.OrderBy(static z => z.Location.Real).ThenBy(static z => z.Location.Imaginary).ToList(), status, unresolved);

        void Resolve(Cell cell, int count, int depth)
        {
            if (count == 0) return;
            if (count == 1)
            {
                zeros.Add(Refine(f, d, cell));
                return;
            }
            if (cell.Size < minimumSize || depth >= MaximumSplitDepth)
            {
                zeros.Add(Cluster(f, d, cell, count, "cell smaller than the separation floor"));
                return;
            }
            foreach (var fraction in SplitFractions)
            {
                var xm = cell.X0 + fraction * (cell.X1 - cell.X0);
                var ym = cell.Y0 + fraction * (cell.Y1 - cell.Y0);
                Cell[] children = [new(cell.X0, cell.Y0, xm, ym), new(xm, cell.Y0, cell.X1, ym), new(cell.X0, ym, xm, cell.Y1), new(xm, ym, cell.X1, cell.Y1)];
                var counts = children.Select(child => CountIn(f, child)).ToArray();
                if (counts.Any(static c => c is null) || counts.Sum(static c => c!.Value) != count) continue;
                for (var k = 0; k < 4; k++) Resolve(children[k], counts[k]!.Value, depth + 1);
                return;
            }
            unresolved.Add($"{cell.Text} holds {count} zero(s), and every split put a zero on a dividing line");
            zeros.Add(Cluster(f, d, cell, count, "a zero lies on every trial dividing line"));
        }
    }

    private static int? CountIn(Func<Complex, Complex> f, Cell cell)
    {
        var result = ArgumentPrinciple.ZerosMinusPoles(f, Contour.Rectangle(cell.X0, cell.Y0, cell.X1, cell.Y1), 0);
        return result.IsRefused ? null : result.ZerosMinusPoles;
    }

    private static Contour Boundary(Cell cell) => Contour.Rectangle(cell.X0, cell.Y0, cell.X1, cell.Y1);

    private static LocatedZero Refine(Func<Complex, Complex> f, Func<Complex, Complex> d, Cell cell)
    {
        var (moment, _, momentStatus) = ArgumentPrinciple.ContourIntegral(z => z * d(z) / f(z), Boundary(cell), new Complex(0, -1 / (2 * Math.PI)));
        var z0 = double.IsFinite(moment.Real) && double.IsFinite(moment.Imaginary) ? moment : cell.Centre;
        var z = z0;
        var converged = false;
        for (var k = 0; k < 12; k++)
        {
            var slope = d(z);
            if (slope == Complex.Zero) break;
            var step = f(z) / slope;
            var next = z - step;
            if (!double.IsFinite(next.Real) || !double.IsFinite(next.Imaginary) || Complex.Abs(next - z0) > cell.Size) break;
            z = next;
            if (Complex.Abs(step) <= 1e-13 * (1 + Complex.Abs(z))) { converged = true; break; }
        }
        var residual = Complex.Abs(f(z));
        if (!converged)
        {
            z = z0;
            residual = Complex.Abs(f(z));
            return new(z, 1, residual, ApproximationStatus.Estimate, "first moment of the cell boundary; Newton did not converge inside the cell");
        }
        return new(z, 1, residual, momentStatus == ApproximationStatus.Estimate ? ApproximationStatus.Numerical : ApproximationStatus.Estimate, "Newton refinement from the first moment of the cell boundary");
    }

    private static LocatedZero Cluster(Func<Complex, Complex> f, Func<Complex, Complex> d, Cell cell, int count, string why)
    {
        var (moment, _, _) = ArgumentPrinciple.ContourIntegral(z => z * d(z) / f(z), Boundary(cell), new Complex(0, -1 / (2 * Math.PI)));
        var centre = double.IsFinite(moment.Real) && double.IsFinite(moment.Imaginary) ? moment / count : cell.Centre;
        return new(centre, count, Complex.Abs(f(centre)), ApproximationStatus.Estimate, $"cluster of {count} zeros with the mean location shown ({why}); a zero of multiplicity {count} and {count} nearby zeros cannot be told apart here");
    }

    /// <summary>
    /// All zeros of an analytic f inside a contour by the Delves–Lyness method: the count is the integral of f′/f, the power sums are the moments of
    /// z^k f′/f, Newton's identities turn them into a polynomial with those zeros, and its roots are polished against f. A cross-check, never a certificate.
    /// </summary>
    internal static ZeroSearchResult DelvesLyness(Func<Complex, Complex> f, Func<Complex, Complex>? derivative, Contour contour)
    {
        ArgumentNullException.ThrowIfNull(f);
        var d = derivative ?? (z => ArgumentPrinciple.CauchyDerivative(f, z));
        var power = new Complex(0, -1 / (2 * Math.PI));
        var (s0, e0, st0) = ArgumentPrinciple.ContourIntegral(z => d(z) / f(z), contour, power);
        if (st0 == ApproximationStatus.Unverified || !double.IsFinite(s0.Real) || !double.IsFinite(s0.Imaginary))
            return new("inconclusive:zero-near-contour", "The contour integral of f'/f did not evaluate, so a zero or pole is on or near the contour.", 0, [], ApproximationStatus.Unverified, []);
        var n = (int)Math.Round(s0.Real);
        if (Math.Abs(s0.Real - n) > 1e-6 || Math.Abs(s0.Imaginary) > 1e-6)
            return new("inconclusive:non-integer-count", $"The integral of f'/f is {s0.Real:G8} + {s0.Imaginary:G3}i, which is not an integer, so a zero is too close to the contour or f has a pole inside it.", 0, [], ApproximationStatus.Unverified, []);
        if (n == 0) return new(null, "No zeros inside the contour (the integral of f'/f is 0).", 0, [], ApproximationStatus.Estimate, []);
        if (n > MaximumMomentZeros)
            return new("resource-limited:zero-count-too-large", $"{n} zeros are inside the contour; the Delves-Lyness moments are used for at most {MaximumMomentZeros}.", n, [], ApproximationStatus.ResourceLimited, []);

        var power_sums = new Complex[n + 1];
        var worst = e0;
        for (var k = 1; k <= n; k++)
        {
            var kk = k;
            var (sk, ek, _) = ArgumentPrinciple.ContourIntegral(z => Complex.Pow(z, kk) * d(z) / f(z), contour, power);
            power_sums[k] = sk;
            worst = Math.Max(worst, ek);
        }
        var e = new Complex[n + 1];
        e[0] = Complex.One;
        for (var k = 1; k <= n; k++)
        {
            var sum = Complex.Zero;
            for (var i = 1; i <= k; i++) sum += (i % 2 == 1 ? 1 : -1) * e[k - i] * power_sums[i];
            e[k] = sum / k;
        }
        // z^n - e1 z^(n-1) + e2 z^(n-2) - ...
        var coefficients = new Complex[n + 1];
        for (var k = 0; k <= n; k++) coefficients[k] = (k % 2 == 0 ? 1 : -1) * e[k];
        var roots = PolynomialRoots(coefficients);
        var located = new List<LocatedZero>();
        foreach (var root in roots)
        {
            var z = root;
            for (var k = 0; k < 6; k++)
            {
                var slope = d(z);
                if (slope == Complex.Zero) break;
                var next = z - f(z) / slope;
                if (!double.IsFinite(next.Real) || Complex.Abs(next - root) > 1e-6 * (contour.Diameter + 1) || Complex.Abs(f(next)) > Complex.Abs(f(z))) break;
                z = next;
            }
            located.Add(new(z, 1, Complex.Abs(f(z)), ApproximationStatus.Estimate, "root of the Newton-identity polynomial from the power sums, polished against f"));
        }
        var inside = contour.Contains is null || located.All(l => contour.Contains(l.Location));
        var message = $"{n} zero(s) from the power sums of f'/f, quadrature error estimate {worst:G3}. This is a cross-check of the winding count, not a certificate." + (inside ? "" : " A recovered zero lies outside the contour, so the result is unverified.");
        return new(null, message, n, located.OrderBy(static l => l.Location.Real).ThenBy(static l => l.Location.Imaginary).ToList(), inside ? ApproximationStatus.Estimate : ApproximationStatus.Unverified, []);
    }

    /// <summary>All roots of a polynomial (highest degree first) by Durand–Kerner iteration, with a Newton polish.</summary>
    internal static Complex[] PolynomialRoots(Complex[] highestFirst)
    {
        var degree = highestFirst.Length - 1;
        if (degree < 1) return [];
        var monic = highestFirst.Select(c => c / highestFirst[0]).ToArray();
        if (degree == 1) return [-monic[1]];
        var radius = 1 + monic.Skip(1).Max(Complex.Abs);
        var z = Enumerable.Range(0, degree).Select(k => Complex.FromPolarCoordinates(radius, 2 * Math.PI * k / degree + 0.4)).ToArray();
        Complex Horner(Complex[] p, Complex x) { var v = Complex.Zero; foreach (var c in p) v = v * x + c; return v; }
        for (var iteration = 0; iteration < 2000; iteration++)
        {
            var change = 0.0;
            for (var i = 0; i < degree; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < degree; j++) if (j != i) denominator *= z[i] - z[j];
                if (denominator == Complex.Zero) denominator = new Complex(1e-300, 0);
                var step = Horner(monic, z[i]) / denominator;
                z[i] -= step;
                change = Math.Max(change, Complex.Abs(step));
            }
            if (change <= 1e-15 * radius) break;
        }
        var slope = Enumerable.Range(0, degree).Select(k => monic[k] * (degree - k)).ToArray();
        for (var i = 0; i < degree; i++)
            for (var k = 0; k < 3; k++)
            {
                var s = Horner(slope, z[i]);
                if (s == Complex.Zero) break;
                var next = z[i] - Horner(monic, z[i]) / s;
                if (Complex.Abs(Horner(monic, next)) > Complex.Abs(Horner(monic, z[i]))) break;
                z[i] = next;
            }
        return z;
    }
}
