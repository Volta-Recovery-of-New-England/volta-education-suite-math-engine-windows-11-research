using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

public static partial class ResidueIntegrals
{
    /// <summary>
    /// The exact value of ∫ P/Q over the real line when the poles are not Gaussian rationals but Q splits over the rationals into factors whose upper
    /// roots can be summed in closed form. Q must be square-free with real rational coefficients and no real zero. Each factor f contributes
    /// −2π Σ Im g(α) over its upper roots α, where g = P·(Q′)⁻¹ mod f is the residue as a polynomial over the rationals:
    /// for x² + bx + c with g = u + vx the upper root is −b/2 + i√(c − b²/4), giving −2πv√(c − b²/4);
    /// for x⁴ + px² + m² with m &gt; 0, p + 2m &gt; 0 and g = u + vx + wx² + zx³ the two upper roots give −2π√(p + 2m)(v − z(p − m)).
    /// The result is π times a sum of rational multiples of square roots of integers. Null when Q does not split that way.
    /// </summary>
    internal static ExpressionNode? AlgebraicRealLineValue(CRat r, double numeric)
    {
        var p = new RPoly(r.Num.Coefficients.Select(c => c.Re));
        var q = new RPoly(r.Den.Coefficients.Select(c => c.Re));
        if (q.Degree < 2 || PolynomialFactoring.SquareFree(q.Monic()) is not [(_, 1)]) return null;
        var factors = RealQuadraticFactors(q);
        if (factors is null) return null;
        var derivative = q.Derivative();
        var terms = new Dictionary<BigInteger, Rational>();
        foreach (var f in factors)
        {
            if (InverseMod(derivative, f) is not { } inverse) return null;
            var g = p.DivRem(f).Remainder.Mul(inverse).DivRem(f).Remainder;
            if (f.Degree == 2)
            {
                var b = f[1];
                var height = f[0] - b * b / new Rational(4, 1);
                if (height <= Rational.Zero) return null;
                AddRoot(terms, new Rational(-2, 1) * g[1], height);
            }
            else
            {
                if (!TryRationalSqrt(f[0], out var m) || m <= Rational.Zero) return null;
                var sum = f[2] + new Rational(2, 1) * m;
                if (sum <= Rational.Zero) return null;
                AddRoot(terms, new Rational(-2, 1) * (g[1] - g[3] * (f[2] - m)), sum);
            }
        }
        var approximate = 0.0;
        ExpressionNode? total = null;
        foreach (var (radicand, coefficient) in terms.OrderBy(t => t.Key))
        {
            if (coefficient == Rational.Zero) continue;
            approximate += coefficient.ToDouble() * Math.Sqrt((double)radicand);
            var term = radicand.IsOne ? Ex.Rat(coefficient) : Ex.Mul(Ex.Rat(coefficient), Ex.Fn("sqrt", Ex.Rat(new Rational(radicand, BigInteger.One))));
            total = total is null ? term : Ex.Add(total, term);
        }
        approximate *= Math.PI;
        // The closed form must reproduce the floating-point residue sum; a mismatch means a hypothesis failed, and no exact value is claimed.
        if (!(Math.Abs(approximate - numeric) <= 1e-9 * (1 + Math.Abs(numeric)))) return null;
        return total is null ? Ex.Int(0) : Ex.Mul(total, Ex.Pi);
    }

    /// <summary>
    /// Splits a square-free real polynomial into monic rational factors of degree two, or even quartics x⁴ + px² + r. Factors the general splitter
    /// leaves whole are tried as polynomials in x²: R(x²) with R split over the rationals. Null when a factor stays unsplit or is linear.
    /// </summary>
    private static List<RPoly>? RealQuadraticFactors(RPoly q)
    {
        var split = PolynomialFactoring.Factor(q);
        var factors = new List<RPoly>();
        foreach (var factor in split.Factors)
        {
            if (factor.Multiplicity != 1 || factor.Poly.Degree != 2) return null;
            factors.Add(factor.Poly.Monic());
        }
        foreach (var whole in split.Unfactored)
        {
            var poly = whole.Poly;
            if (whole.Multiplicity != 1 || Enumerable.Range(0, poly.Degree + 1).Any(k => k % 2 == 1 && poly[k] != Rational.Zero)) return null;
            var inSquare = new RPoly(Enumerable.Range(0, poly.Degree / 2 + 1).Select(k => poly[2 * k]));
            var inner = PolynomialFactoring.Factor(inSquare);
            if (inner.Unfactored.Length > 0) return null;
            foreach (var part in inner.Factors)
            {
                if (part.Multiplicity != 1) return null;
                var monic = part.Poly.Monic();
                if (monic.Degree == 1) factors.Add(new RPoly([monic[0], Rational.Zero, Rational.One]));
                else if (monic.Degree == 2) factors.Add(new RPoly([monic[0], Rational.Zero, monic[1], Rational.Zero, Rational.One]));
                else return null;
            }
        }
        return factors;
    }

    /// <summary>The inverse of a modulo m over the rationals by the extended Euclidean algorithm; null when they share a factor.</summary>
    private static RPoly? InverseMod(RPoly a, RPoly m)
    {
        RPoly r0 = m, r1 = a.DivRem(m).Remainder, s0 = RPoly.Zero, s1 = RPoly.One;
        while (!r1.IsZero)
        {
            var (quotient, remainder) = r0.DivRem(r1);
            (r0, r1) = (r1, remainder);
            (s0, s1) = (s1, s0.Sub(quotient.Mul(s1)));
        }
        if (r0.Degree != 0) return null;
        return s0.Scale(Rational.One / r0[0]).DivRem(m).Remainder;
    }

    /// <summary>Adds coefficient·√value to the sum, with √(a/b) written as (k/b)√d for d free of square factors found by trial division.</summary>
    private static void AddRoot(Dictionary<BigInteger, Rational> terms, Rational coefficient, Rational value)
    {
        var n = value.Numerator * value.Denominator;
        var outside = BigInteger.One;
        for (BigInteger d = 2; d * d <= n && d < 100_000; d++)
            while (n % (d * d) == 0) { n /= d * d; outside *= d; }
        var scaled = coefficient * new Rational(outside, value.Denominator);
        terms[n] = terms.TryGetValue(n, out var existing) ? existing + scaled : scaled;
    }

    private static bool TryRationalSqrt(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (value < Rational.Zero) return false;
        if (!TryIntegerSqrt(value.Numerator, out var top) || !TryIntegerSqrt(value.Denominator, out var bottom)) return false;
        root = new Rational(top, bottom);
        return true;
    }

    private static bool TryIntegerSqrt(BigInteger n, out BigInteger root)
    {
        root = n.IsZero ? BigInteger.Zero : (BigInteger)Math.Sqrt((double)n);
        while (root * root > n) root--;
        while ((root + 1) * (root + 1) <= n) root++;
        return root * root == n;
    }
}
