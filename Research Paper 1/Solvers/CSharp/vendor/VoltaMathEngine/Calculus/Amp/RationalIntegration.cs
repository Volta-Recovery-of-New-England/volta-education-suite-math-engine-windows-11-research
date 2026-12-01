using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// One logarithmic term of a rational-function antiderivative: the sum over every root α of <see cref="Modulus"/> of α·log(V(α, x)),
/// where V(z, x) = Σ Argument[k](z)·x^k. A degree-one modulus is an ordinary rational residue.
/// </summary>
internal sealed record LogTerm(RPoly Modulus, IReadOnlyList<RPoly> Argument);

/// <summary>
/// The antiderivative of A/D as polynomial part + Hermite part C/Dm + logarithmic part, together with the canonical (monic-denominator) input.
/// The status is <c>exact</c>: every quantity is a rational number or a residue-class polynomial over the rationals.
/// </summary>
internal sealed record RationalAntiderivative(
    RPoly InputNumerator,
    RPoly InputDenominator,
    RPoly Polynomial,
    RPoly HermiteNumerator,
    RPoly HermiteDenominator,
    IReadOnlyList<LogTerm> Logs);

internal static class AmpResultant
{
    /// <summary>The resultant of two rational polynomials by the Euclidean recurrence res(a,b) = (-1)^(deg a·deg b)·lc(b)^(deg a - deg r)·res(b, a mod b).</summary>
    internal static Rational Of(RPoly a, RPoly b)
    {
        if (a.IsZero || b.IsZero) return Rational.Zero;
        var sign = 1;
        var factor = Rational.One;
        while (true)
        {
            if (b.Degree == 0) return factor * PowerOf(b[0], a.Degree) * (sign < 0 ? -Rational.One : Rational.One);
            var remainder = a.DivRem(b).Remainder;
            if (remainder.IsZero) return Rational.Zero;
            if ((a.Degree * b.Degree) % 2 != 0) sign = -sign;
            factor *= PowerOf(b.Lead, a.Degree - remainder.Degree);
            (a, b) = (b, remainder);
        }
    }

    private static Rational PowerOf(Rational value, int exponent)
    {
        var result = Rational.One;
        for (var i = 0; i < exponent; i++) result *= value;
        return result;
    }
}

internal static class RationalIntegrator
{
    /// <summary>Integrates numerator/denominator by Hermite (Horowitz–Ostrogradsky) reduction and the Rothstein–Trager log part, computed over residue algebras.</summary>
    internal static RationalAntiderivative Integrate(RPoly numerator, RPoly denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException();
        var lead = denominator.Lead;
        var a = numerator.Scale(Rational.One / lead);
        var d = denominator.Monic();
        var inputA = a;
        var (q, r) = a.DivRem(d);

        var polynomial = new RPoly(new[] { Rational.Zero }.Concat(q.Coefficients.Select((c, k) => c / new Rational(k + 1, 1))));

        var dMinus = RPoly.Gcd(d, d.Derivative());
        var dStar = AmpPoly.ExactDivide(d, dMinus);
        RPoly hermiteNumerator = RPoly.Zero;
        RPoly logNumerator;
        if (dMinus.Degree == 0)
        {
            logNumerator = r;
            dMinus = RPoly.One;
        }
        else
        {
            (hermiteNumerator, logNumerator) = HermiteReduce(r, d, dMinus, dStar);
        }

        var logs = new List<LogTerm>();
        if (!logNumerator.IsZero && dStar.Degree > 0)
        {
            var g = RPoly.Gcd(logNumerator, dStar);
            var e = AmpPoly.ExactDivide(logNumerator, g);
            var s = AmpPoly.ExactDivide(dStar, g);
            if (s.Degree > 0) logs.AddRange(LogPart(e, s));
        }
        return new(inputA, d, polynomial, hermiteNumerator, dMinus, logs);
    }

    private static (RPoly C, RPoly E) HermiteReduce(RPoly r, RPoly d, RPoly dMinus, RPoly dStar)
    {
        var m = dMinus.Degree;
        var s = dStar.Degree;
        var n = m + s;
        var h = AmpPoly.ExactDivide(dStar.Mul(dMinus.Derivative()), dMinus);
        var matrix = new Rational[n, n];
        for (var j = 0; j < m; j++)
        {
            var basis = new RPoly(Enumerable.Repeat(Rational.Zero, j).Append(Rational.One));
            var column = basis.Derivative().Mul(dStar).Sub(basis.Mul(h));
            for (var i = 0; i < n; i++) matrix[i, j] = column[i];
        }
        for (var j = 0; j < s; j++)
        {
            var basis = new RPoly(Enumerable.Repeat(Rational.Zero, j).Append(Rational.One));
            var column = basis.Mul(dMinus);
            for (var i = 0; i < n; i++) matrix[i, m + j] = column[i];
        }
        var rhs = Enumerable.Range(0, n).Select(i => r[i]).ToArray();
        if (!RationalLinearSystem.TrySolve(matrix, rhs, out var solution))
            throw new InvalidOperationException("The Hermite linear system was singular, which cannot happen for a nonzero denominator.");
        return (new RPoly(solution.Take(m)), new RPoly(solution.Skip(m)));
    }

    /// <summary>The Rothstein–Trager log part of e/s for coprime e, s with s monic squarefree and deg e &lt; deg s.</summary>
    private static List<LogTerm> LogPart(RPoly e, RPoly s)
    {
        var n = s.Degree;
        var sPrime = s.Derivative();
        var xs = new List<Rational>();
        var ys = new List<Rational>();
        for (var k = 0; k <= n; k++)
        {
            var z = new Rational(k, 1);
            xs.Add(z);
            ys.Add(AmpResultant.Of(s, e.Sub(sPrime.Scale(z))));
        }
        var resultant = AmpPoly.Interpolate(xs, ys);
        if (resultant.IsZero) throw new InvalidOperationException("The Rothstein–Trager resultant vanished identically for coprime input.");

        var sBi = BiPoly.FromConstants(s);
        var tBi = new BiPoly(Enumerable.Range(0, Math.Max(e.Coefficients.Count, sPrime.Coefficients.Count)).Select(k => new RPoly([e[k], -sPrime[k]])));

        var logs = new List<LogTerm>();
        var covered = 0;
        foreach (var (part, multiplicity) in PolynomialFactoring.SquareFree(resultant.Monic()))
        {
            if (part.Degree == 0) continue;
            foreach (var (modulus, gcd) in ResidueGcd.Compute(part, sBi, tBi))
            {
                if (gcd.Count == 0 || gcd.Count - 1 != multiplicity)
                    throw new InvalidOperationException($"Residue multiplicity {multiplicity} disagrees with the gcd degree {gcd.Count - 1}.");
                logs.Add(new(modulus, gcd));
                covered += modulus.Degree * multiplicity;
            }
        }
        if (covered != n) throw new InvalidOperationException("The log terms do not account for the full squarefree denominator.");
        return logs;
    }
}

/// <summary>The result of an independent check.</summary>
internal enum VerificationVerdict { Valid, Invalid, VerificationResourceLimited }

internal sealed record VerificationResult(VerificationVerdict Verdict, string Reason);

/// <summary>
/// Checks an antiderivative certificate by differentiating the claimed antiderivative and comparing with the integrand, using exact arithmetic on the data in the certificate.
/// It never calls the Hermite or Rothstein–Trager code that produced the certificate; it shares only the rational polynomial and residue-algebra arithmetic types.
/// </summary>
internal static class RationalAntiderivativeVerifier
{
    internal static VerificationResult Verify(RationalAntiderivative cert)
    {
        var d = cert.InputDenominator;
        var dm = cert.HermiteDenominator;
        if (d.IsZero || d.Lead != Rational.One) return Bad("The input denominator is not monic.");
        if (dm.IsZero || dm.Lead != Rational.One) return Bad("The Hermite denominator is not monic.");
        var (dStar, rem) = d.DivRem(dm);
        if (!rem.IsZero) return Bad("The Hermite denominator does not divide the input denominator.");
        if (cert.HermiteNumerator.Degree >= dm.Degree && !cert.HermiteNumerator.IsZero) return Bad("The Hermite numerator degree is not below its denominator's.");

        var logNumerator = RPoly.Zero;
        foreach (var term in cert.Logs)
        {
            if (term.Modulus.IsZero || term.Modulus.Lead != Rational.One || term.Modulus.Degree < 1) return Bad("A residue modulus is not monic of positive degree.");
            if (RPoly.Gcd(term.Modulus, term.Modulus.Derivative()).Degree != 0) return Bad("A residue modulus is not squarefree.");
            var algebra = new ResidueAlgebra(term.Modulus);
            var v = new AlgebraPolynomial(algebra, term.Argument);
            if (v.IsZero || v.Degree < 1) return Bad("A log argument is constant or zero.");
            var target = new AlgebraPolynomial(algebra, dStar.Coefficients.Select(RPoly.Const));
            if (!target.TryDivRem(v, out var w, out var r, out _)) return Bad("A log argument has a leading coefficient that is a zero divisor.");
            if (!r.IsZero) return Bad("A log argument does not divide the squarefree part of the denominator.");
            var z = new AlgebraPolynomial(algebra, [RPoly.X]);
            var t = v.Derivative().Mul(w).Mul(z);
            var traces = Enumerable.Range(0, Math.Max(t.Degree + 1, 0)).Select(k => algebra.Trace(t[k]));
            logNumerator = logNumerator.Add(new RPoly(traces));
        }

        var c = cert.HermiteNumerator;
        var hermite = c.Derivative().Mul(dm).Sub(c.Mul(dm.Derivative()));
        var dm2 = dm.Mul(dm);
        var left = cert.InputNumerator.Mul(dm);
        var right = cert.Polynomial.Derivative().Mul(dm2).Mul(dStar)
            .Add(hermite.Mul(dStar))
            .Add(logNumerator.Mul(dm2));
        return left.SameAs(right) ? new(VerificationVerdict.Valid, "The derivative of the claimed antiderivative equals the integrand exactly.") : Bad("The derivative of the claimed antiderivative does not equal the integrand.");
    }

    private static VerificationResult Bad(string reason) => new(VerificationVerdict.Invalid, reason);
}
