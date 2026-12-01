using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>Exact division, gcd, derivative and square-free decomposition for polynomials with Gaussian-rational coefficients.</summary>
internal static class ComplexPolyAlgebra
{
    internal static ComplexPoly Scale(ComplexPoly p, ComplexRational factor) => new(p.Coefficients.Select(c => c * factor));

    internal static ComplexPoly Negate(ComplexPoly p) => Scale(p, ComplexRational.Real(-Rational.One));

    internal static ComplexPoly Sub(ComplexPoly a, ComplexPoly b) => a.Add(Negate(b));

    internal static ComplexPoly Derivative(ComplexPoly p)
        => new(p.Coefficients.Skip(1).Select((c, i) => c * ComplexRational.Real(new Rational(i + 1, 1))));

    internal static ComplexPoly Monomial(int power) => new(Enumerable.Repeat(ComplexRational.Zero, power).Append(ComplexRational.Real(Rational.One)));

    internal static (ComplexPoly Quotient, ComplexPoly Remainder) DivRem(ComplexPoly a, ComplexPoly b)
    {
        if (b.IsZero) throw new DivideByZeroException();
        if (a.Degree < b.Degree) return (new ComplexPoly([]), a);
        var remainder = a.Coefficients.ToArray();
        var quotient = new ComplexRational[a.Degree - b.Degree + 1];
        Array.Fill(quotient, ComplexRational.Zero);
        var lead = b[b.Degree];
        for (var k = a.Degree - b.Degree; k >= 0; k--)
        {
            var factor = remainder[k + b.Degree] / lead;
            quotient[k] = factor;
            if (factor == ComplexRational.Zero) continue;
            for (var j = 0; j <= b.Degree; j++) remainder[k + j] -= factor * b[j];
        }
        return (new ComplexPoly(quotient), new ComplexPoly(remainder.Take(b.Degree)));
    }

    /// <summary>The monic greatest common divisor; the zero polynomial when both arguments are zero.</summary>
    internal static ComplexPoly Gcd(ComplexPoly a, ComplexPoly b)
    {
        while (!b.IsZero)
        {
            var r = DivRem(a, b).Remainder;
            a = b;
            b = r;
        }
        return a.IsZero ? a : Scale(a, ComplexRational.Real(Rational.One) / a[a.Degree]);
    }

    /// <summary>
    /// Yun's square-free decomposition: p = lead · ∏ Sᵢ^i with each Sᵢ monic, square-free and pairwise coprime. Returns the factors of degree at least one with their exponents.
    /// </summary>
    internal static List<(ComplexPoly Factor, int Multiplicity)> SquareFreeFactors(ComplexPoly p)
    {
        var result = new List<(ComplexPoly, int)>();
        if (p.Degree < 1) return result;
        var derivative = Derivative(p);
        var c = Gcd(p, derivative);
        var w = DivRem(p, c).Quotient;
        var y = DivRem(derivative, c).Quotient;
        var z = Sub(y, Derivative(w));
        var i = 1;
        while (w.Degree >= 1)
        {
            var g = Gcd(w, z);
            if (g.Degree >= 1) result.Add((g, i));
            w = DivRem(w, g).Quotient;
            y = DivRem(z, g).Quotient;
            z = Sub(y, Derivative(w));
            i++;
        }
        return result;
    }
}
