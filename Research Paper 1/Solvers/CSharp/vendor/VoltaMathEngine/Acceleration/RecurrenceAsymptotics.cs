using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Acceleration;

/// <summary>An exact number p + q√r with rational p and q and an integer r that has no square factor (r may be negative).</summary>
public readonly record struct QuadraticNumber(Rational P, Rational Q, BigInteger R)
{
    public static QuadraticNumber Of(Rational value) => new(value, Rational.Zero, BigInteger.One);

    public bool IsRational => Q == Rational.Zero || R.IsOne;

    public Complex ToComplex()
    {
        var root = R.Sign >= 0 ? new Complex(Math.Sqrt((double)R), 0) : new Complex(0, Math.Sqrt(-(double)R));
        return P.ToDouble() + Q.ToDouble() * root;
    }

    public static QuadraticNumber operator +(QuadraticNumber a, QuadraticNumber b) => new(a.P + b.P, a.Q + b.Q, Field(a, b));

    public static QuadraticNumber operator *(QuadraticNumber a, QuadraticNumber b)
    {
        var r = Field(a, b);
        return new(a.P * b.P + a.Q * b.Q * new Rational(r, BigInteger.One), a.P * b.Q + a.Q * b.P, r);
    }

    /// <summary>a/b by the conjugate of b: (a·b̄)/(b·b̄), where b·b̄ = p² − q²r is rational.</summary>
    public static QuadraticNumber operator /(QuadraticNumber a, QuadraticNumber b)
    {
        var r = Field(a, b);
        var conjugate = new QuadraticNumber(b.P, -b.Q, r);
        var norm = b.P * b.P - b.Q * b.Q * new Rational(r, BigInteger.One);
        var top = a * conjugate;
        return new(top.P / norm, top.Q / norm, r);
    }

    private static BigInteger Field(QuadraticNumber a, QuadraticNumber b)
    {
        if (a.Q == Rational.Zero) return b.R;
        if (b.Q == Rational.Zero) return a.R;
        return a.R == b.R ? a.R : throw new InvalidOperationException("The numbers lie in different quadratic fields.");
    }

    /// <summary>√(n/d) as q√r with r free of square factors, so that √1152 is 24√2.</summary>
    public static QuadraticNumber Sqrt(Rational value)
    {
        // √(n/d) = √(n·d)/d.
        var product = value.Numerator * value.Denominator;
        var sign = product.Sign;
        var (square, free) = SquarePart(BigInteger.Abs(product));
        if (sign < 0) free = -free;
        var q = new Rational(square, value.Denominator);
        return free.IsOne ? new(q, Rational.Zero, BigInteger.One) : new(Rational.Zero, q, free);
    }

    /// <summary>n = s²·f with f free of the square factors found by trial division up to 10⁶ (a larger prime square stays in f, which only affects display).</summary>
    private static (BigInteger Square, BigInteger Free) SquarePart(BigInteger n)
    {
        if (n.IsZero) return (BigInteger.Zero, BigInteger.One);
        BigInteger square = BigInteger.One, free = BigInteger.One, rest = n;
        for (BigInteger p = 2; p * p <= rest && p <= 1_000_000; p += p == 2 ? 1 : 2)
        {
            var count = 0;
            while ((rest % p).IsZero) { rest /= p; count++; }
            for (var i = 0; i < count / 2; i++) square *= p;
            if (count % 2 == 1) free *= p;
        }
        return (square, free * rest);
    }

    public ExpressionNode ToExpression()
    {
        var p = Ex.Rat(P);
        if (Q == Rational.Zero) return p;
        var root = R.Sign > 0
            ? Ex.Fn("sqrt", LiteralExpression.Integer(R))
            : R == BigInteger.MinusOne ? (ExpressionNode)new SymbolExpression("i") : Ex.Mul(Ex.Fn("sqrt", LiteralExpression.Integer(-R)), new SymbolExpression("i"));
        var term = Q == Rational.One ? root : Ex.Mul(Ex.Rat(Q), root);
        return P == Rational.Zero ? term : Ex.Add(p, term);
    }

    public override string ToString() => Ui.ReadableMathFormatter.Format(ToExpression());
}

/// <summary>One formal solution w(n) ~ ρⁿ n^α of the recurrence.</summary>
public sealed record FormalSolution(QuadraticNumber Rho, QuadraticNumber Alpha, double Modulus, string Role);

/// <summary>The analysis of p₂(n)w(n+2) + p₁(n)w(n+1) + p₀(n)w(n) = 0.</summary>
/// <param name="F0">f₀ in f(n) = p₁/p₂ = f₀ + f₁/n + O(1/n²).</param>
/// <param name="Solutions">The two formal solutions, dominant first; empty when the case was classified but not computed.</param>
/// <param name="Dominance">How the dominant solution was chosen, or why there is none.</param>
/// <param name="ForwardRatio">w(N)/w(N−1) from the supplied initial values, computed exactly, or NaN.</param>
/// <param name="ForwardUnstable">True when the floating-point forward recursion left the exact one, or moved from the recessive ratio to the dominant one.</param>
public sealed record RecurrenceAnalysis(
    Rational F0,
    Rational F1,
    Rational G0,
    Rational G1,
    ImmutableArray<FormalSolution> Solutions,
    string Dominance,
    double ForwardRatio,
    int ForwardSteps,
    bool ForwardUnstable,
    string? Refusal,
    string Message);

/// <summary>
/// Asymptotics of a second-order linear recurrence p₂(n)w(n+2) + p₁(n)w(n+1) + p₀(n)w(n) = 0 with polynomial coefficients of equal degree (Poincaré–
/// Perron and Birkhoff–Adams). With f = p₁/p₂ = f₀ + f₁/n + … and g = p₀/p₂ = g₀ + g₁/n + …, the characteristic roots solve ρ² + f₀ρ + g₀ = 0 and, for
/// distinct roots, each formal solution is ρⁿn^α(1 + O(1/n)) with α = (f₁ρ + g₁)/(f₀ρ + 2g₀). f₀, f₁, g₀ and g₁ are exact fractions, so the roots and
/// exponents are exact algebraic numbers. Dominance is by |ρ|, with ties broken by Re α. Coincident roots are classified by whether 2g₁ = f₀f₁ but not
/// expanded; g₀ = 0 changes the form and is refused. Shifting n leaves f₁ and g₁ unchanged, as the 1/n terms of p₁/p₂ shift together.
/// </summary>
public static class RecurrenceAsymptotics
{
    /// <summary>The most forward steps taken from initial values.</summary>
    public const int MaximumForwardSteps = 2000;

    public static RecurrenceAnalysis Analyze(IReadOnlyList<ExpressionNode> coefficients, string variable, IReadOnlyList<Rational>? initial = null, int steps = 200, int start = 0)
    {
        if (coefficients.Count != 3)
            return Refused(AccelerationCodes.UnsupportedOrder,
                $"The recurrence has order {coefficients.Count - 1}; this analysis covers order 2, given as vector(p2, p1, p0) for p2(n)w(n+2) + p1(n)w(n+1) + p0(n)w(n) = 0.");
        var polynomials = new RPoly[3];
        for (var i = 0; i < 3; i++)
        {
            if (!RPoly.TryParse(coefficients[i], variable, out polynomials[i]))
                return Refused(AccelerationCodes.InvalidArgument, $"The coefficient {Ui.ReadableMathFormatter.Format(coefficients[i])} is not a polynomial in {variable} with rational coefficients.");
        }
        var (p2, p1, p0) = (polynomials[0], polynomials[1], polynomials[2]);
        if (p2.IsZero) return Refused(AccelerationCodes.InvalidArgument, "The leading coefficient p2 is zero, so the recurrence has order below 2.");
        var d = p2.Degree;
        if (p1.Degree > d || p0.Degree > d)
            return Refused(AccelerationCodes.UnsupportedForm,
                "A lower coefficient has higher degree than p2, so the solutions grow like a power of n! and the characteristic equation of this form does not apply.");

        var lead = p2[d];
        var f0 = p1[d] / lead;
        var g0 = p0[d] / lead;
        var f1 = d == 0 ? Rational.Zero : (p1[d - 1] - f0 * p2[d - 1]) / lead;
        var g1 = d == 0 ? Rational.Zero : (p0[d - 1] - g0 * p2[d - 1]) / lead;

        if (g0 == Rational.Zero)
            return new(f0, f1, g0, g1, [], "", double.NaN, 0, false, AccelerationCodes.G0Zero,
                "g₀ = 0: one characteristic root is 0, so a solution decays faster than any geometric rate and the expansion ρⁿn^α does not describe it.");

        var discriminant = f0 * f0 - new Rational(4, 1) * g0;
        if (discriminant == Rational.Zero)
        {
            var rho = -f0 / new Rational(2, 1);
            var kind = new Rational(2, 1) * g1 == f0 * f1
                ? "2g₁ = f₀f₁: both solutions are ρⁿ times powers of n (possibly with a logarithm), with exponents fixed by the next coefficients f₂ and g₂."
                : "2g₁ ≠ f₀f₁: the solutions carry factors exp(±c√n) with c ≠ 0 besides ρⁿ and a power of n.";
            return new(f0, f1, g0, g1, [], $"The characteristic roots coincide at ρ = {rho}.", double.NaN, 0, false, AccelerationCodes.NotExecuted,
                $"The characteristic roots coincide at ρ = {rho}. {kind} The expansion in this case is classified but not computed in this release.");
        }

        var root = QuadraticNumber.Sqrt(discriminant);
        var half = QuadraticNumber.Of(new Rational(1, 2));
        var minusF0 = QuadraticNumber.Of(-f0);
        var rho1 = (minusF0 + root) * half;
        var rho2 = (minusF0 + root * QuadraticNumber.Of(-Rational.One)) * half;
        QuadraticNumber Alpha(QuadraticNumber rho)
            => (QuadraticNumber.Of(f1) * rho + QuadraticNumber.Of(g1)) / (QuadraticNumber.Of(f0) * rho + QuadraticNumber.Of(new Rational(2, 1) * g0));
        var a1 = Alpha(rho1);
        var a2 = Alpha(rho2);
        var m1 = rho1.ToComplex().Magnitude;
        var m2 = rho2.ToComplex().Magnitude;

        string dominance;
        bool firstDominant;
        // Equal moduli are decided exactly: real roots tie only when f₀ = 0, and complex roots are conjugate and always tie.
        var tie = discriminant < Rational.Zero || f0 == Rational.Zero;
        if (!tie)
        {
            firstDominant = m1 > m2;
            dominance = $"|ρ| decides: {G(Math.Max(m1, m2))} against {G(Math.Min(m1, m2))}.";
        }
        else
        {
            var re1 = a1.ToComplex().Real;
            var re2 = a2.ToComplex().Real;
            if (Math.Abs(re1 - re2) > 1e-12 * Math.Max(1, Math.Abs(re1)))
            {
                firstDominant = re1 > re2;
                dominance = $"The roots have equal modulus {G(m1)}, so Re α decides: {G(Math.Max(re1, re2))} against {G(Math.Min(re1, re2))}.";
            }
            else
            {
                firstDominant = true;
                dominance = $"The roots have equal modulus {G(m1)} and equal Re α, so neither solution dominates: the solutions oscillate with the same growth.";
            }
        }
        var noDominant = dominance.Contains("neither", StringComparison.Ordinal);
        var dominant = firstDominant ? new FormalSolution(rho1, a1, m1, noDominant ? "solution" : "dominant") : new FormalSolution(rho2, a2, m2, noDominant ? "solution" : "dominant");
        var recessive = firstDominant ? new FormalSolution(rho2, a2, m2, noDominant ? "solution" : "recessive") : new FormalSolution(rho1, a1, m1, noDominant ? "solution" : "recessive");

        double ratio = double.NaN;
        var unstable = false;
        var taken = 0;
        string message = "";
        if (initial is not null)
        {
            if (initial.Count != 2)
                return Refused(AccelerationCodes.InvalidArgument, "The initial values are given as vector(w0, w1).");
            steps = Math.Clamp(steps, 2, MaximumForwardSteps);
            var exact = new List<Rational> { initial[0], initial[1] };
            var floating = new List<double> { initial[0].ToDouble(), initial[1].ToDouble() };
            var worst = 0.0;
            for (var k = 0; k + 2 <= steps; k++)
            {
                var n = new Rational(start + k, 1);
                var c2 = Evaluate(p2, n);
                if (c2 == Rational.Zero)
                    return Refused(AccelerationCodes.InvalidArgument, $"p2 vanishes at n = {start + k}, so w({start + k + 2}) is not determined by the recurrence.");
                var next = -(Evaluate(p1, n) * exact[^1] + Evaluate(p0, n) * exact[^2]) / c2;
                exact.Add(next);
                var nd = (double)(start + k);
                var nextFloat = -(EvaluateDouble(p1, nd) * floating[^1] + EvaluateDouble(p0, nd) * floating[^2]) / EvaluateDouble(p2, nd);
                floating.Add(nextFloat);
                var exactValue = next.ToDouble();
                if (exactValue != 0 && double.IsFinite(exactValue) && double.IsFinite(nextFloat))
                    worst = Math.Max(worst, Math.Abs(nextFloat - exactValue) / Math.Abs(exactValue));
                taken = k + 1;
            }
            if (exact[^2] != Rational.Zero) ratio = (exact[^1] / exact[^2]).ToDouble();
            var earlyRatio = exact.Count > 6 && exact[5] != Rational.Zero ? (exact[6] / exact[5]).ToDouble() : double.NaN;
            var followsRecessive = !noDominant && double.IsFinite(earlyRatio) && recessive.Modulus < dominant.Modulus
                && Math.Abs(Math.Abs(earlyRatio) - recessive.Modulus) <= 0.1 * Math.Max(recessive.Modulus, 1e-300)
                && double.IsFinite(ratio) && Math.Abs(Math.Abs(ratio) - dominant.Modulus) <= 0.1 * dominant.Modulus;
            unstable = worst > 1e-6 || followsRecessive;
            message = unstable
                ? $"The initial values follow the recessive solution, which forward recursion loses: {(worst > 1e-6 ? $"the floating-point recursion leaves the exact one by a relative {G(worst)}" : $"the ratio w(n+1)/w(n) moves from {G(earlyRatio)} near the recessive root to {G(ratio)} near the dominant one")}. Miller's backward algorithm computes the recessive solution stably; it is recommended, not run here."
                : $"The exact forward recursion over {taken} steps gives w(N)/w(N−1) = {G(ratio)}, against the dominant root {G(dominant.Modulus)}.";
        }
        else if (!noDominant)
        {
            message = "For the recessive solution, forward recursion is unstable; Miller's backward algorithm computes it stably. It is recommended, not run here.";
        }
        return new(f0, f1, g0, g1, [dominant, recessive], dominance, ratio, taken, unstable, unstable ? AccelerationCodes.UnstableForward : null, message);
    }

    private static Rational Evaluate(RPoly p, Rational x)
    {
        var result = Rational.Zero;
        for (var i = p.Degree; i >= 0; i--) result = result * x + p[i];
        return result;
    }

    private static double EvaluateDouble(RPoly p, double x)
    {
        var result = 0.0;
        for (var i = p.Degree; i >= 0; i--) result = result * x + p[i].ToDouble();
        return result;
    }

    private static RecurrenceAnalysis Refused(string code, string message)
        => new(Rational.Zero, Rational.Zero, Rational.Zero, Rational.Zero, [], "", double.NaN, 0, false, code, message);

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
