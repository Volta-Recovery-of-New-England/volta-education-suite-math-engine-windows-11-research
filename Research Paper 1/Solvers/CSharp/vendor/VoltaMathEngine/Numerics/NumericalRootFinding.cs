namespace VoltaMathEngine.Numerics;

/// <param name="Multiplicity">
/// A numerical estimate, not a proof: the order m for which |f| grows like |x - X|^m, read from |f| at one and two sample spacings on each side of the
/// root and rounded to the parity that a sign change (or its absence) across the root implies.
/// </param>
public sealed record NumericalRoot(double X, int Multiplicity, bool IsExact, string Provenance);

/// <summary>Bounded numerical root finding shared by graphing and other mathematical consumers.</summary>
public sealed class NumericalRootFindingService
{
    private sealed record Candidate(double X, string Kind, bool SignChange, double Residual);

    /// <summary>
    /// Roots of <paramref name="function"/> on the interval: samples whose value is within <paramref name="tolerance"/> of zero, strict sign changes
    /// refined by bisection, and near-zero samples refined by Newton's method. Every reported root has |f| within the tolerance; nothing looser is accepted.
    /// </summary>
    public IReadOnlyList<NumericalRoot> FindRoots(Func<double, double> function, double minimum, double maximum, int samples = 256, double tolerance = 1e-9)
    {
        ArgumentNullException.ThrowIfNull(function);
        if (!double.IsFinite(minimum) || !double.IsFinite(maximum) || minimum > maximum) throw new ArgumentException("The root interval is invalid.");
        if (samples < 2 || !double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentOutOfRangeException(nameof(samples));
        var spacing = (maximum - minimum) / (samples - 1);
        var found = new List<Candidate>();
        var previousX = minimum;
        var previous = Safe(function, previousX);
        for (var index = 1; index < samples; index++)
        {
            var x = minimum + (maximum - minimum) * index / (samples - 1);
            var value = Safe(function, x);
            if (double.IsFinite(previous) && Math.Abs(previous) <= tolerance) Add(found, function, previousX, index == 1 ? "endpoint" : "sample", false, spacing, tolerance);
            // Only values of strictly opposite sign bracket a root; a sample that is already zero is taken by the sample test.
            if (double.IsFinite(previous) && double.IsFinite(value) && Math.Sign(previous) * Math.Sign(value) < 0)
            {
                var root = Bisect(function, previousX, x, tolerance);
                if (double.IsFinite(root)) Add(found, function, root, "bisect", true, spacing, tolerance);
            }
            if (double.IsFinite(value) && Math.Abs(value) <= Math.Max(tolerance * 100, 1e-4) && Math.Abs(value) <= Math.Abs(previous))
            {
                var candidate = Newton(function, x, spacing, tolerance, minimum, maximum);
                if (double.IsFinite(candidate) && candidate >= minimum && candidate <= maximum && Math.Abs(Safe(function, candidate)) <= tolerance) Add(found, function, candidate, "tangent-refinement", false, spacing, tolerance);
            }
            previousX = x;
            previous = value;
        }
        if (double.IsFinite(previous) && Math.Abs(previous) <= tolerance) Add(found, function, previousX, "endpoint", false, spacing, tolerance);
        return [.. found.Select(root => new NumericalRoot(root.X, EstimateMultiplicity(function, root.X, spacing), false, $"root:{root.Kind}:{root.X:G17}"))];
    }

    /// <summary>
    /// Records a root unless it is one already found. Two candidates are the same root when they are within ten tolerances of each other, or when at
    /// most one of them comes from a sign change and |f| stays within the tolerance everywhere between them (a flat zero, such as x^8 near 0, is within
    /// the tolerance over a band many samples wide). The candidate with the smaller residual is kept. Two sign-change roots are distinct crossings and
    /// are never merged by the band test.
    /// </summary>
    private static void Add(List<Candidate> found, Func<double, double> function, double x, string kind, bool signChange, double spacing, double tolerance)
    {
        var residual = Math.Abs(Safe(function, x));
        for (var index = 0; index < found.Count; index++)
        {
            var existing = found[index];
            var distance = Math.Abs(existing.X - x);
            var same = distance <= tolerance * 10
                || (!(existing.SignChange && signChange) && StaysWithinTolerance(function, existing.X, x, spacing, tolerance));
            if (!same) continue;
            if (residual < existing.Residual) found[index] = new(x, kind, signChange || existing.SignChange, residual);
            return;
        }
        found.Add(new(x, kind, signChange, residual));
    }

    /// <summary>Whether |f| is within the tolerance at the midpoint and at points at least twice as dense as the sample grid strictly between the two candidates.</summary>
    private static bool StaysWithinTolerance(Func<double, double> function, double from, double to, double spacing, double tolerance)
    {
        if (!(Math.Abs(Safe(function, from + (to - from) / 2)) <= tolerance)) return false;
        var pieces = 9 + (spacing > 0 ? 2 * (int)Math.Min(Math.Ceiling(Math.Abs(to - from) / spacing), 1 << 20) : 0);
        for (var k = 1; k < pieces; k++)
            if (!(Math.Abs(Safe(function, from + (to - from) * k / pieces)) <= tolerance)) return false;
        return true;
    }

    /// <summary>
    /// The multiplicity m of a root, estimated from f(x) ≈ c (x - root)^m: log2(|f(root ± 2h)| / |f(root ± h)|) with h the sample spacing, averaged over
    /// the sides where both values are finite and nonzero, then moved to the nearest integer of the right parity (odd when f changes sign across the
    /// root, even when it does not). With no usable values it falls back to 1 for a sign change and 2 for a touching root.
    /// </summary>
    private static int EstimateMultiplicity(Func<double, double> function, double root, double spacing)
    {
        if (!(spacing > 0)) return 1;
        var orders = new List<double>();
        var signs = new List<int>();
        foreach (var direction in new[] { -1.0, 1.0 })
        {
            var near = Safe(function, root + direction * spacing);
            if (!double.IsFinite(near) || near == 0) continue;
            signs.Add(Math.Sign(near));
            var far = Safe(function, root + 2 * direction * spacing);
            if (double.IsFinite(far) && far != 0) orders.Add(Math.Log2(Math.Abs(far) / Math.Abs(near)));
        }
        bool? odd = signs.Count == 2 ? signs[0] != signs[1] : null;
        if (orders.Count == 0) return odd == false ? 2 : 1;
        var order = Math.Clamp(orders.Average(), 0, 64);
        var estimate = Math.Max(1, (int)Math.Round(order, MidpointRounding.AwayFromZero));
        if (odd is { } isOdd && (estimate % 2 == 1) != isOdd) estimate = estimate == 1 ? 2 : order >= estimate ? estimate + 1 : estimate - 1;
        return estimate;
    }

    private static double Safe(Func<double, double> function, double value)
    {
        try { var result = function(value); return double.IsFinite(result) ? result : double.NaN; }
        catch { return double.NaN; }
    }

    /// <summary>
    /// Newton's method with a central-difference derivative, returning the iterate with the smallest |f| it reached inside the interval (NaN when it
    /// reached none). Newton converges only linearly at a multiple root, so the iteration may stop before the step settles; the caller accepts the
    /// returned point only when its residual is within the tolerance.
    /// </summary>
    private static double Newton(Func<double, double> function, double start, double spacing, double tolerance, double minimum, double maximum)
    {
        var current = start;
        var best = double.NaN;
        var bestResidual = double.PositiveInfinity;
        for (var index = 0; index < 100; index++)
        {
            var value = Safe(function, current);
            if (!double.IsFinite(value)) return best;
            if (Math.Abs(value) < bestResidual) { best = current; bestResidual = Math.Abs(value); }
            if (value == 0) return current;
            var step = Math.Min(6.055454452393343e-6 * Math.Max(1, Math.Abs(current)), spacing);
            var derivative = (Safe(function, current + step) - Safe(function, current - step)) / (2 * step);
            if (!double.IsFinite(derivative) || derivative == 0) return best;
            var next = current - value / derivative;
            if (!double.IsFinite(next) || next < minimum || next > maximum) return best;
            if (Math.Abs(next - current) <= tolerance)
            {
                var settled = Math.Abs(Safe(function, next));
                return settled <= bestResidual ? next : best;
            }
            current = next;
        }
        return best;
    }

    private static double Bisect(Func<double, double> function, double left, double right, double tolerance)
    {
        var leftValue = Safe(function, left);
        for (var index = 0; index < 100; index++)
        {
            var middle = (left + right) / 2;
            var value = Safe(function, middle);
            if (!double.IsFinite(value)) return double.NaN;
            if (Math.Abs(value) <= tolerance) return middle;
            if (Math.Sign(leftValue) == Math.Sign(value)) { left = middle; leftValue = value; } else right = middle;
        }
        var candidate = left + (right - left) / 2;
        var residual = Safe(function, candidate);
        return double.IsFinite(residual) && Math.Abs(residual) <= tolerance ? candidate : double.NaN;
    }
}
