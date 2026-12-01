using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>
/// What the argument principle gave for one contour. <see cref="Refusal"/> is null when an integer was found. The integer is the number of zeros
/// minus the number of poles inside the contour, counted with multiplicity; zeros alone are reported only when the pole count was stated.
/// </summary>
internal sealed record ArgumentPrincipleResult(
    string? Refusal,
    string Message,
    int ZerosMinusPoles,
    int? PolesStated,
    ApproximationStatus Status,
    int Pieces,
    int DeepestSplit,
    double MinimumModulus,
    Complex? OffendingPoint)
{
    internal bool IsRefused => Refusal is not null;

    /// <summary>The number of zeros, when the number of poles was stated; otherwise null.</summary>
    internal int? Zeros => IsRefused || PolesStated is null ? null : ZerosMinusPoles + PolesStated.Value;
}

/// <summary>
/// The argument principle by tracking the phase of f once around a contour. The contour is cut into pieces until the phase of f moves by less than
/// half a radian between consecutive sample points, the moves are added, and the total divided by 2π must be an integer within 1e-6. This is a
/// floating-point sampling method: a zero that sits closer to the contour than the finest piece can resolve is reported as
/// <c>inconclusive:zero-near-contour</c>, and no result here is certified.
/// </summary>
internal static class ArgumentPrinciple
{
    internal const int InitialPiecesPerArc = 96;
    internal const int MaximumSplitDepth = 30;
    internal const int MaximumEvaluations = 4_000_000;
    private const double StepLimit = 0.5;
    private const double IntegerTolerance = 1e-6;

    /// <summary>Z − P for f inside the contour. The contour must not pass through a zero or pole of f.</summary>
    internal static ArgumentPrincipleResult ZerosMinusPoles(Func<Complex, Complex> f, Contour contour, int? polesStated = null)
    {
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(contour);
        var evaluations = 0;
        var pieces = 0;
        var deepest = 0;
        var minimum = double.PositiveInfinity;
        var maximum = 0.0;
        var total = 0.0;

        ArgumentPrincipleResult Refuse(string code, string message, Complex? at) => new($"{code}", message, 0, polesStated, ApproximationStatus.Unverified, pieces, deepest, minimum, at);

        Complex? Value(ContourArc arc, double s, out Complex point)
        {
            point = arc.Point(s);
            evaluations++;
            var v = f(point);
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return null;
            var m = Complex.Abs(v);
            minimum = Math.Min(minimum, m);
            maximum = Math.Max(maximum, m);
            return v;
        }

        foreach (var arc in contour.Arcs)
        {
            var stack = new Stack<(double A, double B, Complex FA, Complex FB, int Depth)>();
            var cuts = InitialPiecesPerArc;
            Complex? first = Value(arc, 0, out var p0);
            if (first is null || first.Value == Complex.Zero) return Refuse("inconclusive:zero-near-contour", "f is zero or not finite at a point of the contour.", p0);
            var values = new Complex[cuts + 1];
            values[0] = first.Value;
            for (var k = 1; k <= cuts; k++)
            {
                if (Value(arc, (double)k / cuts, out var pk) is not { } v || v == Complex.Zero) return Refuse("inconclusive:zero-near-contour", "f is zero or not finite at a point of the contour.", pk);
                values[k] = v;
            }
            for (var k = cuts - 1; k >= 0; k--) stack.Push(((double)k / cuts, (double)(k + 1) / cuts, values[k], values[k + 1], 0));
            while (stack.Count > 0)
            {
                var (a, b, fa, fb, depth) = stack.Pop();
                deepest = Math.Max(deepest, depth);
                if (evaluations > MaximumEvaluations) return Refuse("resource-limited:evaluation-limit", $"More than {MaximumEvaluations} evaluations of f were needed.", null);
                var samples = new Complex[5];
                samples[0] = fa;
                samples[4] = fb;
                var ok = true;
                for (var q = 1; q <= 3 && ok; q++)
                {
                    var s = a + (b - a) * q / 4;
                    if (Value(arc, s, out var pq) is not { } v) return Refuse("inconclusive:zero-near-contour", "f is not finite at a point of the contour.", pq);
                    if (v == Complex.Zero) return Refuse("inconclusive:zero-near-contour", "f is zero at a point of the contour.", pq);
                    samples[q] = v;
                }
                var step = 0.0;
                var moves = 0.0;
                for (var q = 0; q < 4; q++)
                {
                    var move = Math.Atan2((samples[q + 1] / samples[q]).Imaginary, (samples[q + 1] / samples[q]).Real);
                    step = Math.Max(step, Math.Abs(move));
                    moves += move;
                }
                if (step < StepLimit)
                {
                    total += moves;
                    pieces++;
                    continue;
                }
                if (depth >= MaximumSplitDepth)
                {
                    var middle = arc.Point((a + b) / 2);
                    return Refuse("inconclusive:zero-near-contour",
                        $"The phase of f still moves by {step:G3} radians between nearby points after {MaximumSplitDepth} splits, so a zero or pole lies on or very close to the contour near {middle.Real:G6}{(middle.Imaginary < 0 ? "-" : "+")}{Math.Abs(middle.Imaginary):G6}i.", middle);
                }
                var mid = (a + b) / 2;
                if (Value(arc, mid, out var pm) is not { } fm || fm == Complex.Zero) return Refuse("inconclusive:zero-near-contour", "f is zero or not finite at a point of the contour.", pm);
                stack.Push((mid, b, fm, fb, depth + 1));
                stack.Push((a, mid, fa, fm, depth + 1));
            }
        }

        var turns = total / (2 * Math.PI);
        var count = (int)Math.Round(turns);
        if (Math.Abs(turns - count) > IntegerTolerance)
            return Refuse("inconclusive:non-integer-winding", $"The summed phase change is {turns:G10} turns, which is not an integer, so the contour sampling cannot be trusted.", null);
        var message = $"Winding number {count} of f(C) about 0 on the {contour.Description}: {pieces} pieces, deepest split {deepest}, smallest |f| sampled {minimum:G4}.";
        return new(null, message, count, polesStated, ApproximationStatus.Numerical, pieces, deepest, minimum, null);
    }

    /// <summary>The same count from the contour integral (1/2πi) ∮ f′/f dz, by adaptive Gauss–Kronrod on each arc. An estimate that must agree with the phase count.</summary>
    internal static (Complex Value, double Error, ApproximationStatus Status) CountByIntegral(Func<Complex, Complex> f, Func<Complex, Complex> derivative, Contour contour, int power = 0)
        => ContourIntegral(z => Complex.Pow(z, power) * derivative(z) / f(z), contour, new Complex(0, -1 / (2 * Math.PI)));

    /// <summary>A contour integral ∮ g dz times a constant, by adaptive Gauss–Kronrod on the real and imaginary parts of each arc. The error figure is the sum of the quadrature estimates.</summary>
    internal static (Complex Value, double Error, ApproximationStatus Status) ContourIntegral(Func<Complex, Complex> g, Contour contour, Complex factor)
    {
        var sum = Complex.Zero;
        var error = 0.0;
        var status = ApproximationStatus.Estimate;
        foreach (var arc in contour.Arcs)
        {
            var re = QuadratureRules.Adaptive(s => (g(arc.Point(s)) * arc.Tangent(s)).Real, 0, 1, relativeTolerance: 1e-13, absoluteTolerance: 1e-13, maximumPanels: 4000);
            var im = QuadratureRules.Adaptive(s => (g(arc.Point(s)) * arc.Tangent(s)).Imaginary, 0, 1, relativeTolerance: 1e-13, absoluteTolerance: 1e-13, maximumPanels: 4000);
            sum += new Complex(re.Value, im.Value);
            error += Math.Abs(re.ErrorEstimate) + Math.Abs(im.ErrorEstimate);
            if (re.IsRefused || im.IsRefused || !double.IsFinite(re.Value) || !double.IsFinite(im.Value)) status = ApproximationStatus.Unverified;
            else if (re.Status == ApproximationStatus.ResourceLimited || im.Status == ApproximationStatus.ResourceLimited) status = ApproximationStatuses.Weakest(status, ApproximationStatus.ResourceLimited);
        }
        return (sum * factor, error * factor.Magnitude, status);
    }

    /// <summary>
    /// The derivative of an analytic f at z from its values on a small circle, f′(z) = (1/Nr) Σ f(z + r e^{iθ}) e^{−iθ}, which is spectrally accurate
    /// for a function analytic in the disc. Used where no derivative was supplied; a pole inside the small disc breaks it.
    /// </summary>
    internal static Complex CauchyDerivative(Func<Complex, Complex> f, Complex z)
    {
        const int Points = 32;
        var r = 1e-3 * (1 + Complex.Abs(z));
        var sum = Complex.Zero;
        for (var k = 0; k < Points; k++)
        {
            var unit = Complex.FromPolarCoordinates(1, 2 * Math.PI * k / Points);
            sum += f(z + r * unit) / unit;
        }
        return sum / (Points * r);
    }
}
