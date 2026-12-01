namespace VoltaMathEngine.NumericalMethods;

public enum ExtrapolationPolicy
{
    /// <summary>Outside the data the value is NaN and flagged. This is the default: extrapolation is never silent.</summary>
    Refuse,
    /// <summary>Outside the data the nearest end value is returned, flagged.</summary>
    Clamp,
    /// <summary>The interpolant's own formula is continued past the data, flagged.</summary>
    Extend
}

public readonly record struct InterpolationResult(double Value, bool Extrapolated);

public interface IInterpolant
{
    string Method { get; }
    double Lower { get; }
    double Upper { get; }
    InterpolationResult Evaluate(double x);
}

public enum InterpolationKind { Newton, Barycentric, PiecewiseLinear, NaturalSpline, ClampedSpline, MonotoneCubic }

/// <summary>Interpolation through data points. Nodes must be finite and strictly increasing; duplicates and disorder are refused rather than repaired.</summary>
public static class Interpolation
{
    public static NumericalOutcome<IInterpolant> Create(InterpolationKind kind, IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy = ExtrapolationPolicy.Refuse, double startSlope = 0, double endSlope = 0)
    {
        var method = kind.ToString();
        if (xs.Count != ys.Count) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.InvalidArgument, method, "There must be one value for each node.");
        if (xs.Count < 2) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.InvalidArgument, method, "Interpolation needs at least two points.");
        if (xs.Count > 100_000) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.InvalidArgument, method, "The data set is larger than the supported bound.");
        for (var i = 0; i < xs.Count; i++)
            if (!double.IsFinite(xs[i]) || !double.IsFinite(ys[i])) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.NonFinite, method, $"Point {i} is not finite.");
        for (var i = 1; i < xs.Count; i++)
            if (xs[i] <= xs[i - 1]) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.InvalidArgument, method, xs[i] == xs[i - 1] ? $"Nodes {i - 1} and {i} are equal; a function cannot take two values at one point." : "The nodes must be strictly increasing.");
        if (kind == InterpolationKind.Newton && xs.Count > 40) return NumericalOutcome<IInterpolant>.Refused(NumericalStatus.Unsupported, method, "A single polynomial through more than 40 points is numerically unreliable; use a spline or piecewise interpolation.");
        IInterpolant interpolant = kind switch
        {
            InterpolationKind.Newton => new NewtonPolynomial(xs, ys, policy),
            InterpolationKind.Barycentric => new BarycentricPolynomial(xs, ys, policy),
            InterpolationKind.PiecewiseLinear => new PiecewiseLinear(xs, ys, policy),
            InterpolationKind.NaturalSpline => CubicSpline.Build(xs, ys, policy, null, null),
            InterpolationKind.ClampedSpline => CubicSpline.Build(xs, ys, policy, startSlope, endSlope),
            _ => MonotoneCubic.Build(xs, ys, policy)
        };
        string? note = null;
        if (kind is InterpolationKind.Newton or InterpolationKind.Barycentric && xs.Count >= 9)
        {
            var spacing = Enumerable.Range(1, xs.Count - 1).Select(i => xs[i] - xs[i - 1]).ToArray();
            if (spacing.Max() <= 1.5 * spacing.Min())
                note = $"A single polynomial of degree {xs.Count - 1} through equally spaced nodes can swing far from the data between the nodes near the ends (Runge's phenomenon). Check values there, or use a spline.";
        }
        return new(NumericalStatus.Converged, interpolant, method, 1, 0, double.NaN, NumericalErrorKind.None, 0, [], default, note);
    }

    internal static InterpolationResult Guard(double x, double lower, double upper, ExtrapolationPolicy policy, Func<double, double> inside, Func<double, double> endValue)
    {
        if (double.IsNaN(x)) return new(double.NaN, false);
        if (x >= lower && x <= upper) return new(inside(x), false);
        return policy switch
        {
            ExtrapolationPolicy.Extend => new(inside(x), true),
            ExtrapolationPolicy.Clamp => new(endValue(x < lower ? lower : upper), true),
            _ => new(double.NaN, true)
        };
    }

    /// <summary>
    /// The power of two by which very large data values are divided before slopes and differences are formed, so that a difference of finite values
    /// cannot overflow part-way through. Zero for ordinary magnitudes, which leaves every intermediate result exactly as it would otherwise be.
    /// </summary>
    internal static int ScaleExponent(IReadOnlyList<double> ys)
    {
        var largest = 0.0;
        for (var i = 0; i < ys.Count; i++) largest = Math.Max(largest, Math.Abs(ys[i]));
        return largest > 1e150 ? Math.ILogB(largest) : 0;
    }

    internal static double[] Scaled(IReadOnlyList<double> ys, int exponent)
    {
        var result = new double[ys.Count];
        for (var i = 0; i < result.Length; i++) result[i] = exponent == 0 ? ys[i] : Math.ScaleB(ys[i], -exponent);
        return result;
    }

    /// <summary>The point at fraction <paramref name="t"/> of the way from <paramref name="y0"/> to <paramref name="y1"/>, without forming a difference that can overflow.</summary>
    internal static double Lerp(double y0, double y1, double t)
    {
        var difference = y1 - y0;
        return double.IsFinite(difference) ? y0 + t * difference : (1 - t) * y0 + t * y1;
    }

    internal static int Locate(IReadOnlyList<double> xs, double x)
    {
        int lo = 0, hi = xs.Count - 2;
        while (lo < hi) { var mid = (lo + hi + 1) / 2; if (xs[mid] <= x) lo = mid; else hi = mid - 1; }
        return lo;
    }
}

internal sealed class NewtonPolynomial : IInterpolant
{
    private readonly double[] _xs;
    private readonly double[] _coefficients;
    private readonly double[] _ys;
    private readonly int _exponent;
    private readonly ExtrapolationPolicy _policy;

    public NewtonPolynomial(IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy)
    {
        _xs = [.. xs]; _ys = [.. ys]; _policy = policy;
        // Data near the top of the double range is divided by a power of two while the differences are formed and the result is scaled back at the end.
        _exponent = Interpolation.ScaleExponent(ys);
        _coefficients = Interpolation.Scaled(ys, _exponent);
        for (var level = 1; level < _xs.Length; level++)
            for (var i = _xs.Length - 1; i >= level; i--) _coefficients[i] = (_coefficients[i] - _coefficients[i - 1]) / (_xs[i] - _xs[i - level]);
    }

    public string Method => "newton divided differences";
    public double Lower => _xs[0];
    public double Upper => _xs[^1];
    public IReadOnlyList<double> DividedDifferences => _exponent == 0 ? _coefficients : _coefficients.Select(c => Math.ScaleB(c, _exponent)).ToArray();

    public InterpolationResult Evaluate(double x) => Interpolation.Guard(x, Lower, Upper, _policy, Horner, edge => edge == Lower ? _ys[0] : _ys[^1]);

    private double Horner(double x)
    {
        var value = _coefficients[^1];
        for (var i = _coefficients.Length - 2; i >= 0; i--) value = value * (x - _xs[i]) + _coefficients[i];
        return _exponent == 0 ? value : Math.ScaleB(value, _exponent);
    }
}

internal sealed class BarycentricPolynomial : IInterpolant
{
    private readonly double[] _xs, _ys, _weights;
    private readonly ExtrapolationPolicy _policy;

    private readonly double _capacity;
    private readonly double[] _scaledYs;
    private readonly int _exponent;

    public BarycentricPolynomial(IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy)
    {
        _xs = [.. xs]; _ys = [.. ys]; _policy = policy;
        _exponent = Interpolation.ScaleExponent(ys);
        _scaledYs = Interpolation.Scaled(ys, _exponent);
        _weights = new double[_xs.Length];
        // The weight 1/prod(x_i - x_j) is only ever used in a ratio, so every weight may be multiplied by the same factor. The node differences are
        // measured in units of the interval length, which keeps the products near one for nodes of any magnitude, and each product carries its own
        // binary exponent so that a long product can neither underflow nor overflow. The weights are finally brought to a common exponent.
        _capacity = _xs[^1] - _xs[0];
        var mantissas = new double[_xs.Length];
        var exponents = new int[_xs.Length];
        var largest = int.MinValue;
        for (var i = 0; i < _xs.Length; i++)
        {
            var product = 1.0;
            var exponent = 0;
            for (var j = 0; j < _xs.Length; j++)
            {
                if (j == i) continue;
                product *= (_xs[i] - _xs[j]) / _capacity;
                if (Math.Abs(product) > 1e77 || Math.Abs(product) < 1e-77)
                {
                    var shift = Math.ILogB(product);
                    product = Math.ScaleB(product, -shift);
                    exponent += shift;
                }
            }
            mantissas[i] = 1 / product;
            exponents[i] = -exponent;
            largest = Math.Max(largest, exponents[i] + Math.ILogB(mantissas[i]));
        }
        for (var i = 0; i < _xs.Length; i++) _weights[i] = Math.ScaleB(mantissas[i], exponents[i] - largest);
    }

    public string Method => "barycentric lagrange";
    public double Lower => _xs[0];
    public double Upper => _xs[^1];

    public InterpolationResult Evaluate(double x) => Interpolation.Guard(x, Lower, Upper, _policy, Compute, edge => edge == Lower ? _ys[0] : _ys[^1]);

    private double Compute(double x)
    {
        double numerator = 0, denominator = 0;
        for (var i = 0; i < _xs.Length; i++)
        {
            if (x == _xs[i]) return _ys[i];
            var term = _weights[i] / ((x - _xs[i]) / _capacity);
            numerator += term * _scaledYs[i];
            denominator += term;
        }
        var value = numerator / denominator;
        return _exponent == 0 ? value : Math.ScaleB(value, _exponent);
    }
}

internal sealed class PiecewiseLinear(IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy) : IInterpolant
{
    private readonly double[] _xs = [.. xs], _ys = [.. ys];

    public string Method => "piecewise linear";
    public double Lower => _xs[0];
    public double Upper => _xs[^1];

    public InterpolationResult Evaluate(double x) => Interpolation.Guard(x, Lower, Upper, policy, Compute, edge => edge == Lower ? _ys[0] : _ys[^1]);

    private double Compute(double x)
    {
        var i = x < _xs[0] ? 0 : x > _xs[^1] ? _xs.Length - 2 : Interpolation.Locate(_xs, x);
        var t = (x - _xs[i]) / (_xs[i + 1] - _xs[i]);
        return Interpolation.Lerp(_ys[i], _ys[i + 1], t);
    }
}

/// <summary>A piecewise cubic with continuous first derivative, built from per-node slopes. Both splines below reduce to this form.</summary>
internal class HermitePiecewise(double[] xs, double[] ys, double[] slopes, ExtrapolationPolicy policy, string method, int exponent = 0) : IInterpolant
{
    public string Method => method;
    public double Lower => xs[0];
    public double Upper => xs[^1];
    public double[] Slopes => exponent == 0 ? slopes : slopes.Select(s => Math.ScaleB(s, exponent)).ToArray();

    public InterpolationResult Evaluate(double x) => Interpolation.Guard(x, Lower, Upper, policy, Compute, edge => edge == Lower ? Value(0) : Value(ys.Length - 1));

    private double Value(int index) => exponent == 0 ? ys[index] : Math.ScaleB(ys[index], exponent);

    private double Compute(double x)
    {
        var i = x < xs[0] ? 0 : x > xs[^1] ? xs.Length - 2 : Interpolation.Locate(xs, x);
        var h = xs[i + 1] - xs[i];
        var t = (x - xs[i]) / h;
        var t2 = t * t; var t3 = t2 * t;
        var value = (2 * t3 - 3 * t2 + 1) * ys[i] + (t3 - 2 * t2 + t) * h * slopes[i] + (-2 * t3 + 3 * t2) * ys[i + 1] + (t3 - t2) * h * slopes[i + 1];
        return exponent == 0 ? value : Math.ScaleB(value, exponent);
    }
}

internal static class CubicSpline
{
    /// <summary>Natural when both end slopes are null (second derivative zero at the ends), clamped when they are given. The slope system is tridiagonal.</summary>
    public static IInterpolant Build(IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy, double? startSlope, double? endSlope)
    {
        var x = xs.ToArray();
        // Values near the top of the double range are held divided by a power of two so that secant slopes stay finite; the interpolant scales its result back.
        var exponent = Interpolation.ScaleExponent(ys);
        var y = Interpolation.Scaled(ys, exponent);
        var n = x.Length;
        var h = new double[n - 1]; var delta = new double[n - 1];
        for (var i = 0; i < n - 1; i++) { h[i] = x[i + 1] - x[i]; delta[i] = (y[i + 1] - y[i]) / h[i]; }
        var sub = new double[n]; var diag = new double[n]; var sup = new double[n]; var rhs = new double[n];
        for (var i = 1; i < n - 1; i++)
        {
            sub[i] = h[i]; diag[i] = 2 * (h[i - 1] + h[i]); sup[i] = h[i - 1];
            rhs[i] = 3 * (h[i] * delta[i - 1] + h[i - 1] * delta[i]);
        }
        if (startSlope is { } s0) { diag[0] = 1; sup[0] = 0; rhs[0] = Math.ScaleB(s0, -exponent); }
        else { diag[0] = 2; sup[0] = 1; rhs[0] = 3 * delta[0]; }
        if (endSlope is { } s1) { diag[n - 1] = 1; sub[n - 1] = 0; rhs[n - 1] = Math.ScaleB(s1, -exponent); }
        else { diag[n - 1] = 2; sub[n - 1] = 1; rhs[n - 1] = 3 * delta[n - 2]; }
        for (var i = 1; i < n; i++)
        {
            var m = sub[i] / diag[i - 1];
            diag[i] -= m * sup[i - 1];
            rhs[i] -= m * rhs[i - 1];
        }
        var slopes = new double[n];
        slopes[n - 1] = rhs[n - 1] / diag[n - 1];
        for (var i = n - 2; i >= 0; i--) slopes[i] = (rhs[i] - sup[i] * slopes[i + 1]) / diag[i];
        return new HermitePiecewise(x, y, slopes, policy, startSlope is null ? "natural cubic spline" : "clamped cubic spline", exponent);
    }
}

internal static class MonotoneCubic
{
    /// <summary>Fritsch-Carlson slopes: monotone data gives a monotone interpolant, with no overshoot between nodes.</summary>
    public static IInterpolant Build(IReadOnlyList<double> xs, IReadOnlyList<double> ys, ExtrapolationPolicy policy)
    {
        var x = xs.ToArray();
        var exponent = Interpolation.ScaleExponent(ys);
        var y = Interpolation.Scaled(ys, exponent);
        var n = x.Length;
        var h = new double[n - 1]; var delta = new double[n - 1];
        for (var i = 0; i < n - 1; i++) { h[i] = x[i + 1] - x[i]; delta[i] = (y[i + 1] - y[i]) / h[i]; }
        var d = new double[n];
        if (n == 2) { d[0] = d[1] = delta[0]; }
        else
        {
            for (var i = 1; i < n - 1; i++)
            {
                if (delta[i - 1] * delta[i] <= 0) { d[i] = 0; continue; }
                var w1 = 2 * h[i] + h[i - 1]; var w2 = h[i] + 2 * h[i - 1];
                d[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
            }
            d[0] = EndSlope(h[0], h[1], delta[0], delta[1]);
            d[n - 1] = EndSlope(h[n - 2], h[n - 3], delta[n - 2], delta[n - 3]);
        }
        return new HermitePiecewise(x, y, d, policy, "monotone cubic (pchip)", exponent);
    }

    private static double EndSlope(double h0, double h1, double d0, double d1)
    {
        var slope = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
        if (Math.Sign(slope) != Math.Sign(d0)) return 0;
        if (Math.Sign(d0) != Math.Sign(d1) && Math.Abs(slope) > 3 * Math.Abs(d0)) return 3 * d0;
        return slope;
    }
}
