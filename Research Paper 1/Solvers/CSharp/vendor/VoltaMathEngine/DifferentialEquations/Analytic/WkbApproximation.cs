using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>An element r(x) + t(x)·s of the field Q(x)[s] with s² = Q(x), the field every WKB coefficient lives in.</summary>
internal readonly struct WkbElement
{
    internal WkbElement(RFunc r, RFunc t)
    {
        R = r;
        T = t;
    }

    internal RFunc R { get; }
    internal RFunc T { get; }
    internal bool IsZero => R.IsZero && T.IsZero;
    internal static WkbElement Zero => new(RFunc.Zero, RFunc.Zero);
    internal WkbElement Conjugate => new(R, -T);
}

/// <summary>Arithmetic in Q(x)[s] with s² = Q for a fixed polynomial Q.</summary>
internal sealed class WkbField
{
    private readonly RFunc _q;
    private readonly RFunc _qPrime;

    internal WkbField(RPoly q)
    {
        _q = RFunc.FromPoly(q);
        _qPrime = _q.Derivative();
    }

    /// <summary>The generator s = √Q.</summary>
    internal static WkbElement S => new(RFunc.Zero, RFunc.One);

    internal WkbElement Add(WkbElement a, WkbElement b) => new(a.R + b.R, a.T + b.T);
    internal WkbElement Negate(WkbElement a) => new(-a.R, -a.T);
    internal WkbElement Subtract(WkbElement a, WkbElement b) => new(a.R - b.R, a.T - b.T);
    internal WkbElement Multiply(WkbElement a, WkbElement b) => new(a.R * b.R + a.T * b.T * _q, a.R * b.T + a.T * b.R);

    /// <summary>d/dx (r + t s) = r′ + (t′ + t Q′/(2Q)) s, since s′ = Q′/(2s) = (Q′/(2Q)) s.</summary>
    internal WkbElement Derivative(WkbElement a) =>
        new(a.R.Derivative(), a.T.Derivative() + a.T * _qPrime / (RFunc.FromRational(new Rational(2, 1)) * _q));

    /// <summary>a / (2s) = t/2 + (r/(2Q)) s.</summary>
    internal WkbElement DivideByTwoS(WkbElement a)
    {
        var half = RFunc.FromRational(new Rational(1, 2));
        return new(a.T * half, a.R * half / _q);
    }

    /// <summary>Q itself as a field element.</summary>
    internal WkbElement Potential => new(_q, RFunc.Zero);
}

internal enum WkbRegion { Oscillatory, Exponential }

/// <summary>A real zero of Q inside the interval, located exactly by an isolating interval (zero width when the root is rational).</summary>
internal sealed record WkbTurningPoint(Rational Low, Rational High, bool Simple, int DerivativeSign)
{
    /// <summary>The midpoint of the isolating interval in double precision.</summary>
    internal double Location => WkbNumerics.ToDouble((Low + High) / new Rational(2, 1));
}

/// <summary>The hypotheses and explicit bound that justify an O-proven claim for the leading Liouville–Green term.</summary>
internal sealed record WkbErrorControl(Rational VariationCoefficient, int Panels, IReadOnlyList<string> Hypotheses)
{
    /// <summary>The total variation of the error-control function over the interval is at most ε times this coefficient.</summary>
    internal string Claim => $"total variation of the error-control function <= eps * {VariationCoefficient}";
}

/// <summary>The WKB expansion of ε² y″ = Q(x) y on an interval free of turning points.</summary>
internal sealed record WkbResult(
    RPoly Q,
    Rational Left,
    Rational Right,
    int Order,
    WkbRegion Region,
    IReadOnlyList<WkbElement> Coefficients,
    PerturbationResidual? Residual,
    AmpStatus Status,
    WkbErrorControl? ErrorControl,
    IReadOnlyList<WkbTurningPoint> TurningPoints,
    string? Refusal,
    IReadOnlyList<string> Derivation)
{
    internal PerturbationDisposition Disposition => Refusal is null ? PerturbationDisposition.Accepted : PerturbationDisposition.Unsupported;

    internal static WkbResult Refuse(string reason, RPoly q, IReadOnlyList<WkbTurningPoint>? turning = null, IReadOnlyList<string>? derivation = null) =>
        new(q, Rational.Zero, Rational.Zero, 0, WkbRegion.Oscillatory, [], null, AmpStatus.Formal, null, turning ?? [], reason, derivation ?? []);

    /// <summary>
    /// The branch solution exp(±(1/ε)∫√Q + Σ_{n=1..N} ε^(n−1)∫w_n) between reference and x, with the sign selecting the exponent branch (+1 or −1).
    /// A numerical view of the formal expansion; the antiderivative of w_1 is taken in closed form and the others by quadrature.
    /// </summary>
    internal Complex Evaluate(int branch, double epsilon, double reference, double x)
    {
        var total = (double)branch / epsilon * WkbNumerics.Integrate(t => WkbNumerics.Sqrt(Q, t), reference, x);
        var qx = WkbNumerics.Polynomial(Q, x);
        var q0 = WkbNumerics.Polynomial(Q, reference);
        // ∫ w_1 = -(1/4) ln Q, giving the amplitude factor Q^(-1/4).
        total += new Complex(-0.25 * Math.Log(Math.Abs(qx / q0)), 0);
        var power = 1.0;
        for (var n = 2; n <= Order; n++)
        {
            power *= epsilon;
            var w = Coefficients[n];
            var element = branch > 0 ? w : w.Conjugate;
            total += power * WkbNumerics.Integrate(t => WkbNumerics.EvaluateElement(Q, element, t), reference, x);
        }
        return Complex.Exp(total);
    }
}

internal static class WkbNumerics
{
    private static readonly (double[] X, double[] W) Gauss = GaussLegendre(12);

    internal static double ToDouble(Rational r)
    {
        var n = (double)r.Numerator;
        var d = (double)r.Denominator;
        if (double.IsFinite(n) && double.IsFinite(d)) return n / d;
        var shift = (int)Math.Max(r.Numerator.GetBitLength(), r.Denominator.GetBitLength()) - 900;
        return (double)(r.Numerator >> shift) / (double)(r.Denominator >> shift);
    }

    internal static double Polynomial(RPoly p, double x)
    {
        var total = 0.0;
        for (var i = p.Degree; i >= 0; i--) total = total * x + ToDouble(p[i]);
        return total;
    }

    internal static Complex Sqrt(RPoly q, double x) => Complex.Sqrt(new Complex(Polynomial(q, x), 0));

    internal static Complex EvaluateElement(RPoly q, WkbElement e, double x)
    {
        Complex Func(RFunc f) => new Complex(Polynomial(f.Num, x) / Polynomial(f.Den, x), 0);
        return Func(e.R) + Func(e.T) * Sqrt(q, x);
    }

    /// <summary>Composite 12-point Gauss–Legendre quadrature of a smooth complex integrand.</summary>
    internal static Complex Integrate(Func<double, Complex> f, double a, double b, int panels = 64)
    {
        var total = Complex.Zero;
        var h = (b - a) / panels;
        for (var p = 0; p < panels; p++)
        {
            var mid = a + (p + 0.5) * h;
            for (var i = 0; i < Gauss.X.Length; i++) total += Gauss.W[i] * f(mid + 0.5 * h * Gauss.X[i]);
        }
        return total * (0.5 * h);
    }

    private static (double[], double[]) GaussLegendre(int n)
    {
        var x = new double[n];
        var w = new double[n];
        for (var i = 0; i < n; i++)
        {
            var z = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
            double derivative;
            for (var iteration = 0; ; iteration++)
            {
                double p1 = 1, p2 = 0;
                for (var j = 0; j < n; j++)
                {
                    var p3 = p2;
                    p2 = p1;
                    p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1);
                }
                derivative = n * (z * p1 - p2) / (z * z - 1);
                var next = z - p1 / derivative;
                if (Math.Abs(next - z) < 1e-15 || iteration >= 100) { z = next; break; }
                z = next;
            }
            x[i] = z;
            w[i] = 2 / ((1 - z * z) * derivative * derivative);
        }
        return (x, w);
    }
}

internal static class WkbApproximation
{
    internal const int MaximumOrder = 8;
    internal const int MaximumPotentialDegree = 16;

    /// <summary>
    /// The real zeros of Q in [left, right], each classified as simple or not: a zero is simple when it is a zero of the square-free part and of no repeated
    /// factor. For simple zeros the sign of Q′ is recorded, which says on which side the classically allowed region lies.
    /// </summary>
    internal static List<WkbTurningPoint> LocateTurningPoints(RPoly q, Rational left, Rational right)
    {
        var result = new List<WkbTurningPoint>();
        if (q.IsZero || q.Degree < 1) return result;
        var repeated = RPoly.Gcd(q, q.Derivative());
        foreach (var (low0, high0) in PerturbationRoots.Isolate(q, left, right))
        {
            var (low, high) = (low0, high0);
            var simple = repeated.Degree < 1 || PerturbationRoots.CountDistinct(repeated, low, high) == 0;
            var sign = 0;
            if (simple)
            {
                var derivative = q.Derivative();
                for (var guard = 0; guard < 200; guard++)
                {
                    if (low == high || PerturbationRoots.CountDistinct(derivative, low, high) == 0) break;
                    (low, high) = PerturbationRoots.Refine(q, (low, high), (high - low) / new Rational(4, 1));
                }
                var probe = derivative.Evaluate((low + high) / new Rational(2, 1));
                sign = probe > Rational.Zero ? 1 : probe < Rational.Zero ? -1 : 0;
            }
            result.Add(new(low, high, simple, sign));
        }
        return result;
    }

    /// <summary>
    /// The WKB expansion y ≈ exp(Σ ε^(n−1) ∫w_n) of ε² y″ = Q y, from the Riccati equation ε²(w′ + w²) = Q for w = y′/y expanded as
    /// w = w_0/ε + w_1 + ε w_2 + …. The orders are w_0² = Q, 2w_0w_1 + w_0′ = 0, and 2w_0w_{n+1} + Σ_{j=1..n} w_j w_{n+1−j} + w_n′ = 0, all exact in Q(x)[√Q].
    /// The interval must be closed, finite and free of zeros of Q; a turning point in it, or one of higher order, is refused.
    /// </summary>
    internal static WkbResult Solve(RPoly q, Rational left, Rational right, int order)
    {
        if (!(left < right)) return WkbResult.Refuse("unsupported:empty-interval", q);
        if (q.IsZero) return WkbResult.Refuse("unsupported:potential-is-zero", q);
        if (q.Degree > MaximumPotentialDegree) return WkbResult.Refuse("unsupported:potential-degree-outside-cap", q);
        if (order < 1 || order > MaximumOrder) return WkbResult.Refuse("unsupported:order-outside-cap", q);
        var turning = LocateTurningPoints(q, left, right);
        if (turning.Count > 0)
        {
            var higher = turning.Any(t => !t.Simple);
            return WkbResult.Refuse(higher ? "unsupported:higher-order-or-coalescing-turning-point" : "unsupported:turning-point-in-interval", q, turning);
        }
        var derivation = new List<string>
        {
            "Riccati: eps^2 (w' + w^2) = Q with w = y'/y = w_0/eps + w_1 + eps w_2 + ...",
            "order 0: w_0^2 = Q, so w_0 = +-sqrt(Q); order 1: w_1 = -w_0'/(2 w_0) = -Q'/(4Q), the amplitude factor Q^(-1/4)",
        };
        var field = new WkbField(q);
        var w = new List<WkbElement> { WkbField.S };
        for (var n = 0; n < order; n++)
        {
            var sum = field.Derivative(w[n]);
            for (var j = 1; j <= n; j++) sum = field.Add(sum, field.Multiply(w[j], w[n + 1 - j]));
            w.Add(field.DivideByTwoS(field.Negate(sum)));
        }
        derivation.Add($"coefficients w_0..w_{order} computed exactly in Q(x)[sqrt Q]");

        var residual = CheckResidual(q, w, order);
        var region = q.Evaluate(left) > Rational.Zero ? WkbRegion.Exponential : WkbRegion.Oscillatory;
        var status = AmpStatus.Formal;
        WkbErrorControl? control = null;
        if (region == WkbRegion.Exponential && order == 1 && TryBoundVariation(q, left, right, out var coefficient, out var panels))
        {
            control = new(coefficient, panels,
            [
                "interval is finite and closed",
                "Q has no zero on the interval (exact root count) and Q > 0 there",
                "f = Q/eps^2 is positive and twice differentiable on the interval",
                "variation of the error-control function bounded explicitly by interval arithmetic",
            ]);
            status = AmpStatus.OProven;
            derivation.Add("leading term upgraded: " + control.Claim);
        }
        return new(q, left, right, order, region, w, residual, status, control, [], null, derivation);
    }

    /// <summary>
    /// Substitutes W = Σ_{n≤N} ε^(n−1) w_n into ε²(W′ + W²) − Q exactly. The result is O(ε^(N+1)) when the coefficients through ε^N vanish identically.
    /// </summary>
    internal static PerturbationResidual CheckResidual(RPoly q, IReadOnlyList<WkbElement> w, int order)
    {
        var field = new WkbField(q);
        var vanishes = -1;
        int? leading = null;
        for (var m = 0; m <= order + 1; m++)
        {
            // Coefficient of eps^m in eps^2 W' is w_{m-1}' (for m >= 1) and in eps^2 W^2 is sum_{i+j=m} w_i w_j, indices 0..N.
            var total = WkbElement.Zero;
            if (m >= 1 && m - 1 <= order) total = field.Add(total, field.Derivative(w[m - 1]));
            for (var i = 0; i <= m; i++)
            {
                var j = m - i;
                if (i <= order && j <= order) total = field.Add(total, field.Multiply(w[i], w[j]));
            }
            if (m == 0) total = field.Subtract(total, field.Potential);
            if (total.IsZero)
            {
                if (leading is null) vanishes = m;
                continue;
            }
            leading ??= m;
        }
        return new(vanishes, leading, true);
    }

    /// <summary>
    /// An explicit rational bound V with the variation of F′ = ε Q^(−1/4)(Q^(−1/4))″ = ε (5Q′² − 4QQ″)/(16 Q^(5/2)) integrated over [left, right] at most εV.
    /// Each of a number of panels is bounded by a rigorous Taylor bound on the numerator and on the distance of Q from zero.
    /// </summary>
    private static bool TryBoundVariation(RPoly q, Rational left, Rational right, out Rational coefficient, out int panelsUsed)
    {
        coefficient = Rational.Zero;
        panelsUsed = 0;
        var qd = q.Derivative();
        var numerator = qd.Mul(qd).Scale(new Rational(5, 1)).Sub(q.Mul(qd.Derivative()).Scale(new Rational(4, 1)));
        for (var panels = 64; panels <= 4096; panels *= 2)
        {
            var width = (right - left) / new Rational(panels, 1);
            var half = width / new Rational(2, 1);
            var total = Rational.Zero;
            var ok = true;
            for (var p = 0; p < panels && ok; p++)
            {
                var center = left + width * new Rational(2 * p + 1, 2);
                var upper = TaylorBound(numerator, center, half);
                var lower = TaylorLower(q, center, half);
                if (lower <= Rational.Zero) { ok = false; break; }
                var rootLower = SqrtLower(lower);
                if (rootLower <= Rational.Zero) { ok = false; break; }
                total = total + width * upper / (new Rational(16, 1) * lower * lower * rootLower);
            }
            if (ok)
            {
                // Rounding up keeps the bound rigorous and keeps its size manageable.
                var scale = new System.Numerics.BigInteger(1_000_000_000_000);
                var scaled = total.Numerator * scale;
                var ceiling = System.Numerics.BigInteger.Divide(scaled + total.Denominator - 1, total.Denominator);
                coefficient = new Rational(ceiling, scale);
                panelsUsed = panels;
                return true;
            }
        }
        return false;
    }

    private static Rational[] Taylor(RPoly p, Rational at)
    {
        var result = PerturbationFill.Rationals(p.Degree + 1);
        var current = p;
        var factorial = Rational.One;
        for (var k = 0; k <= p.Degree; k++)
        {
            result[k] = current.IsZero ? Rational.Zero : current.Evaluate(at) / factorial;
            current = current.Derivative();
            factorial = factorial * new Rational(k + 1, 1);
        }
        return result;
    }

    /// <summary>An upper bound for |P| on [center − h, center + h]: Σ |P^(k)(c)/k!| h^k.</summary>
    private static Rational TaylorBound(RPoly p, Rational center, Rational h)
    {
        if (p.IsZero) return Rational.Zero;
        var t = Taylor(p, center);
        var total = Rational.Zero;
        var power = Rational.One;
        foreach (var c in t)
        {
            total = total + (c < Rational.Zero ? -c : c) * power;
            power = power * h;
        }
        return total;
    }

    /// <summary>A lower bound for |P| on [center − h, center + h] when P(center) is nonzero: |P(c)| minus the higher Taylor terms.</summary>
    private static Rational TaylorLower(RPoly p, Rational center, Rational h)
    {
        var t = Taylor(p, center);
        var value = t[0] < Rational.Zero ? -t[0] : t[0];
        var power = h;
        for (var k = 1; k < t.Length; k++)
        {
            value = value - (t[k] < Rational.Zero ? -t[k] : t[k]) * power;
            power = power * h;
        }
        return value;
    }

    /// <summary>A positive rational that does not exceed √m, or zero when m is too small to resolve.</summary>
    private static Rational SqrtLower(Rational m)
    {
        const long scale = 1_000_000_000_000L;
        var scaled = m.Numerator * scale * scale / m.Denominator;
        var root = (BigInteger)Math.Sqrt((double)scaled);
        while (root * root > scaled) root -= 1;
        while ((root + 1) * (root + 1) <= scaled) root += 1;
        return new Rational(root, scale);
    }
}
