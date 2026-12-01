using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

internal enum MonomialKind { Exponential, Logarithm }

/// <summary>
/// A single transcendental monomial θ over Q(x): θ = exp(G) with G a nonconstant polynomial, or θ = log(U) with U a nonconstant rational function.
/// </summary>
internal sealed record RischMonomial(MonomialKind Kind, RPoly? ExponentG, RFunc? LogArgument)
{
    internal static RischMonomial Exp(RPoly g)
    {
        if (g.Degree < 1) throw new ArgumentException("The exponent must be a nonconstant polynomial.");
        return new(MonomialKind.Exponential, g, null);
    }

    internal static RischMonomial Log(RFunc u)
    {
        if (u.IsZero || (u.Den.Degree == 0 && u.Num.Degree <= 0)) throw new ArgumentException("The logarithm argument must be a nonconstant rational function.");
        return new(MonomialKind.Logarithm, null, u);
    }

    /// <summary>The coefficient w with θ' = w·θ (exponential) or θ' = w (logarithm).</summary>
    internal RFunc Derivation => Kind == MonomialKind.Exponential ? RFunc.FromPoly(ExponentG!.Derivative()) : LogArgument!.Value.Derivative() / LogArgument.Value;
}

internal enum RischOutcome { Elementary, NonElementary, Unsupported }

/// <summary>
/// Σ Terms[i]·θ^i (i ≠ 0) + (antiderivative of ResidualIntegrand, with logarithms) + LogThetaCoefficient·log θ (logarithm monomials only).
/// </summary>
internal sealed record LaurentAntiderivative(
    RischMonomial Monomial,
    IReadOnlyDictionary<int, RFunc> Terms,
    RFunc ResidualIntegrand,
    RationalAntiderivative ResidualAntiderivative,
    Rational LogThetaCoefficient);

/// <summary>Why no elementary antiderivative exists. Reason codes are stable identifiers.</summary>
internal sealed record NonElementaryWitness(
    string Reason,
    int Power,
    RFunc Coefficient,
    RPoly? Factor,
    int? DegreeBound,
    Rational[]? Fredholm,
    string Note);

internal sealed record RischResult(RischOutcome Outcome, LaurentAntiderivative? Antiderivative, NonElementaryWitness? Witness, string? Refusal, AmpStatus Status);

internal static class TranscendentalRisch
{
    private static bool IsConstant(RFunc f, out Rational value)
    {
        value = Rational.Zero;
        if (f.IsZero) return true;
        if (f.Den.Degree != 0 || f.Num.Degree > 0) return false;
        value = f.Num[0] / f.Den[0];
        return true;
    }

    private static RFunc Constant(Rational r) => RFunc.FromRational(r);

    internal static RFunc RationalPart(RationalAntiderivative a)
    {
        var polynomial = RFunc.FromPoly(a.Polynomial);
        if (a.HermiteNumerator.IsZero) return polynomial;
        return polynomial + new RFunc(a.HermiteNumerator, a.HermiteDenominator);
    }

    /// <summary>Integrates Σ c[i]·θ^i (a Laurent polynomial in θ with coefficients in Q(x)) in the field Q(x)(θ).</summary>
    internal static RischResult Integrate(RischMonomial monomial, IReadOnlyDictionary<int, RFunc> coefficients)
    {
        var c = coefficients.Where(p => !p.Value.IsZero).ToDictionary(p => p.Key, p => p.Value);
        if (c.Count == 0)
        {
            var zero = RationalIntegrator.Integrate(RPoly.Zero, RPoly.One);
            return Elementary(new(monomial, new Dictionary<int, RFunc>(), RFunc.Zero, zero, Rational.Zero));
        }
        var result = monomial.Kind == MonomialKind.Exponential ? IntegrateExponential(monomial, c) : IntegrateLogarithm(monomial, c);
        return Promote(result, monomial, c);
    }

    /// <summary>
    /// An elementary antiderivative whose exact differentiation, replayed by the independent verifier from the certificate data alone, reproduces the integrand
    /// is Exact. Anything the verifier does not accept stays Formal. A non-elementary or unsupported outcome is never promoted.
    /// </summary>
    private static RischResult Promote(RischResult result, RischMonomial monomial, IReadOnlyDictionary<int, RFunc> integrand)
    {
        if (result.Outcome != RischOutcome.Elementary || result.Antiderivative is null) return result;
        var replay = RischVerifier.VerifyAntiderivative(monomial, integrand, result.Antiderivative);
        return replay.Verdict == VerificationVerdict.Valid ? result with { Status = AmpStatus.Exact } : result;
    }

    private static RischResult Elementary(LaurentAntiderivative a) => new(RischOutcome.Elementary, a, null, null, AmpStatus.Formal);

    private static RischResult NonElementary(NonElementaryWitness w) => new(RischOutcome.NonElementary, null, w, null, AmpStatus.Formal);

    private static RischResult Unsupported(string reason) => new(RischOutcome.Unsupported, null, null, reason, AmpStatus.Formal);

    // ---- exponential monomial: y' + i·G'·y = c_i for each power i ≠ 0 ----

    private static RischResult IntegrateExponential(RischMonomial monomial, Dictionary<int, RFunc> c)
    {
        var gPrime = monomial.ExponentG!.Derivative();
        var terms = new Dictionary<int, RFunc>();
        foreach (var (power, coefficient) in c.OrderBy(p => p.Key))
        {
            if (power == 0) continue;
            var h = gPrime.Scale(new Rational(power, 1));
            var (y, witness) = ExponentialRde.Solve(h, coefficient, power);
            if (witness is not null) return NonElementary(witness);
            terms[power] = y!.Value;
        }
        var residual = c.TryGetValue(0, out var c0) ? c0 : RFunc.Zero;
        var antiderivative = RationalIntegrator.Integrate(residual.Num, residual.Den);
        return Elementary(new(monomial, terms, residual, antiderivative, Rational.Zero));
    }

    // ---- logarithmic monomial: polynomial part by descending levels, negative powers by Hermite reduction ----

    private static RischResult IntegrateLogarithm(RischMonomial monomial, Dictionary<int, RFunc> input)
    {
        var w = monomial.Derivation;
        var c = new Dictionary<int, RFunc>(input);
        RFunc C(int i) => c.TryGetValue(i, out var v) ? v : RFunc.Zero;
        var terms = new Dictionary<int, RFunc>();
        var logTheta = Rational.Zero;

        // Negative powers: Hermite reduction toward θ^-1, then the residue test c_{-1} = s·w.
        var lowest = c.Keys.Min();
        for (var k = -lowest; k >= 2; k--)
        {
            var ck = C(-k);
            if (ck.IsZero) continue;
            var q = ck / (Constant(new Rational(1 - k, 1)) * w);
            terms[1 - k] = q;
            c[1 - k] = C(1 - k) - q.Derivative();
        }
        var cm1 = C(-1);
        if (!cm1.IsZero)
        {
            var ratio = cm1 / w;
            if (!IsConstant(ratio, out logTheta))
                return NonElementary(new("log-negative-power-residue", -1, cm1, null, null, null, "After Hermite reduction the θ^-1 coefficient is not a constant multiple of θ'; the residue at θ is not a constant."));
        }

        // Positive powers.
        var top = c.Keys.Where(k => k >= 1).DefaultIfEmpty(0).Max();
        var fixedAbove = RFunc.Zero; // Q_{i+1}, the rational antiderivative chosen at the level above
        var constantAbove = Rational.Zero; // b_{i+1}, fixed once its level is solved
        var stored = new Dictionary<int, RFunc>();
        for (var i = top; i >= 1; i--)
        {
            var e = C(i) - Constant(new Rational(i + 1, 1)) * fixedAbove * w;
            var found = FindLogConstant(e, w);
            if (found.Refusal is not null) return Unsupported(found.Refusal);
            if (found.Constant is null)
                return NonElementary(new("log-level-residue-obstruction", i, e, null, null, null,
                    "No rational constant s makes the integrand at this level free of logarithms after subtracting s·θ'; the antiderivative would need log terms over the base field that the structure theorem forbids at positive powers."));
            var s = found.Constant.Value;
            var b = s / new Rational(i + 1, 1);
            // q_{i+1} = Q_{i+1} + b
            if (i == top)
            {
                if (b != Rational.Zero) stored[i + 1] = Constant(b);
            }
            else stored[i + 1] = fixedAbove + Constant(b);
            var remainder = e - Constant(s) * w;
            var integral = RationalIntegrator.Integrate(remainder.Num, remainder.Den);
            fixedAbove = RationalPart(integral);
            constantAbove = b;
        }
        _ = constantAbove;
        if (top >= 1) stored[1] = fixedAbove; // b_1 is free; zero is chosen
        foreach (var (power, q) in stored) if (!q.IsZero) terms[power] = q;

        var q1 = top >= 1 ? fixedAbove : RFunc.Zero;
        var residual = C(0) - q1 * w;
        var antiderivative = RationalIntegrator.Integrate(residual.Num, residual.Den);
        return Elementary(new(monomial, terms, residual, antiderivative, logTheta));
    }

    private sealed record LogConstant(Rational? Constant, string? Refusal);

    /// <summary>Finds a rational s such that e − s·w has no logarithmic part, or reports that none exists.</summary>
    private static LogConstant FindLogConstant(RFunc e, RFunc w)
    {
        bool LogFree(RFunc f) => RationalIntegrator.Integrate(f.Num, f.Den).Logs.Count == 0;
        if (LogFree(e)) return new(Rational.Zero, null);

        var orders = new HashSet<int>();
        var wDen = w.Den;
        foreach (var (_, multiplicity) in PolynomialFactoring.SquareFree(wDen.Monic())) orders.Add(multiplicity);
        // Residues of w are the integer orders of U's zeros and poles; the squarefree multiplicities of w's numerator/denominator give them up to sign.
        foreach (var (_, multiplicity) in PolynomialFactoring.SquareFree(w.Num.Monic())) _ = multiplicity;
        var multiplicities = new HashSet<Rational>();
        foreach (var m in orders) { multiplicities.Add(new Rational(m, 1)); multiplicities.Add(new Rational(-m, 1)); }
        multiplicities.Add(Rational.One);
        multiplicities.Add(-Rational.One);

        var roots = new HashSet<Rational>();
        var factoringIncomplete = false;
        var integral = RationalIntegrator.Integrate(e.Num, e.Den);
        foreach (var log in integral.Logs)
        {
            var factored = PolynomialFactoring.Factor(log.Modulus);
            if (!factored.Unfactored.IsEmpty) factoringIncomplete = true;
            foreach (var factor in factored.Factors)
                if (factor.Poly.Degree == 1) roots.Add(-factor.Poly[0] / factor.Poly[1]);
        }
        foreach (var root in roots)
            foreach (var m in multiplicities)
            {
                var s = root / m;
                if (s == Rational.Zero) continue;
                if (LogFree(e - Constant(s) * w)) return new(s, null);
            }
        return factoringIncomplete ? new(null, "unsupported:residue-factorization-incomplete") : new(null, null);
    }
}

/// <summary>Solves y' + h·y = c in Q(x) for a polynomial h ≠ 0, with a certificate of unsolvability.</summary>
internal static class ExponentialRde
{
    internal static (RFunc? Y, NonElementaryWitness? Witness) Solve(RPoly h, RFunc c, int power)
    {
        if (c.IsZero) return (RFunc.Zero, null);
        var squarefree = PolynomialFactoring.SquareFree(c.Den.Monic());
        foreach (var (part, multiplicity) in squarefree)
            if (part.Degree > 0 && multiplicity == 1)
                return (null, new("exp-simple-pole", power, c, part, null, null,
                    "The integrand coefficient has a simple pole, but y' + h·y has a pole of order at least two wherever y has a pole and none where y is regular."));
        var (denominatorY, numeratorFactor) = Factors(squarefree);
        var r = c.Num.Mul(numeratorFactor);
        var degreeBound = r.Degree - h.Degree - denominatorY.Degree;
        if (degreeBound < 0)
            return (null, new("exp-degree-bound", power, c, null, degreeBound, null,
                "Comparing degrees, y' + h·y has numerator degree deg(h) + deg(Y) + deg(Dy) which exceeds the integrand's numerator degree for every polynomial Y."));
        var (a, rows) = SystemMatrix(h, denominatorY, degreeBound, r);
        var columns = degreeBound + 1;
        var augmented = FieldLinearAlgebra.NewMatrix(rows, columns + 1);
        for (var i = 0; i < rows; i++)
        {
            for (var j = 0; j < columns; j++) augmented[i, j] = a[i, j];
            augmented[i, columns] = -r[i];
        }
        foreach (var vector in FieldLinearAlgebra.Nullspace(augmented))
        {
            var scale = vector[columns];
            if (scale == Rational.Zero) continue;
            var y = new RPoly(Enumerable.Range(0, columns).Select(j => vector[j] / scale));
            return (new RFunc(y, denominatorY), null);
        }
        var transpose = FieldLinearAlgebra.NewMatrix(columns, rows);
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) transpose[j, i] = a[i, j];
        foreach (var lambda in FieldLinearAlgebra.Nullspace(transpose))
        {
            var dot = Rational.Zero;
            for (var i = 0; i < rows; i++) dot += lambda[i] * r[i];
            if (dot != Rational.Zero)
                return (null, new("exp-fredholm", power, c, null, degreeBound, lambda,
                    "The linear system for the coefficients of Y has no solution: a left null vector λ with λ·A = 0 has λ·b ≠ 0."));
        }
        throw new InvalidOperationException("An inconsistent linear system must have a Fredholm witness.");
    }

    internal static (RPoly Dy, RPoly NumeratorFactor) Factors(IEnumerable<(RPoly Part, int Multiplicity)> squarefree)
    {
        var dy = RPoly.One;
        var factor = RPoly.One;
        foreach (var (part, multiplicity) in squarefree)
        {
            if (part.Degree == 0) continue;
            dy = dy.Mul(part.Pow(multiplicity - 1));
            factor = factor.Mul(part.Pow(multiplicity - 2));
        }
        return (dy, factor);
    }

    /// <summary>The matrix of Y ↦ Y'·Dy − Y·Dy' + h·Y·Dy on polynomials of degree ≤ degreeBound, and its row count.</summary>
    internal static (Rational[,] Matrix, int Rows) SystemMatrix(RPoly h, RPoly dy, int degreeBound, RPoly r)
    {
        var columns = new List<RPoly>();
        for (var j = 0; j <= degreeBound; j++)
        {
            var xj = new RPoly(Enumerable.Repeat(Rational.Zero, j).Append(Rational.One));
            columns.Add(xj.Derivative().Mul(dy).Sub(xj.Mul(dy.Derivative())).Add(h.Mul(xj).Mul(dy)));
        }
        var rows = Math.Max(r.Degree + 1, columns.Max(col => col.Degree + 1));
        var a = FieldLinearAlgebra.NewMatrix(rows, degreeBound + 1);
        for (var j = 0; j <= degreeBound; j++) for (var i = 0; i < rows; i++) a[i, j] = columns[j][i];
        return (a, rows);
    }
}

/// <summary>
/// Replays a Risch result without calling the code that produced it: it differentiates the claimed antiderivative using only the certificate data,
/// and for non-elementarity it re-derives the obstruction (simple pole, degree bound, or Fredholm witness) from the integrand.
/// It shares the rational-function arithmetic types and the squarefree factorization of a denominator with the solver.
/// </summary>
internal static class RischVerifier
{
    internal static VerificationResult VerifyAntiderivative(RischMonomial monomial, IReadOnlyDictionary<int, RFunc> integrand, LaurentAntiderivative claim)
    {
        var w = monomial.Derivation;
        RFunc Integrand(int i) => integrand.TryGetValue(i, out var v) ? v : RFunc.Zero;
        RFunc Term(int i) => claim.Terms.TryGetValue(i, out var v) ? v : RFunc.Zero;
        var powers = integrand.Keys.Concat(claim.Terms.Keys).Concat(claim.Terms.Keys.Select(k => k - 1)).Append(0).Append(-1).Distinct().ToList();
        foreach (var i in powers)
        {
            if (i == 0) continue;
            RFunc derivative;
            if (monomial.Kind == MonomialKind.Exponential) derivative = Term(i).Derivative() + Constant(new Rational(i, 1)) * w * Term(i);
            else
            {
                derivative = Term(i).Derivative() + Constant(new Rational(i + 1, 1)) * Term(i + 1) * w;
                if (i == -1) derivative += Constant(claim.LogThetaCoefficient) * w;
            }
            if (!derivative.SameAs(Integrand(i)))
                return new(VerificationVerdict.Invalid, $"The θ^{i} coefficient of the derivative disagrees with the integrand.");
        }
        // θ^0: the rational part must integrate the freshly recomputed residual.
        var expected = monomial.Kind == MonomialKind.Exponential ? Integrand(0) : Integrand(0) - Term(1) * w;
        var supplied = claim.ResidualIntegrand;
        if (!supplied.SameAs(expected)) return new(VerificationVerdict.Invalid, "The residual integrand is not the integrand's θ^0 coefficient minus the θ^1 term's contribution.");
        var antiderivative = claim.ResidualAntiderivative;
        var inputMatches = new RFunc(antiderivative.InputNumerator, antiderivative.InputDenominator).SameAs(expected);
        if (!inputMatches) return new(VerificationVerdict.Invalid, "The rational antiderivative was computed for a different integrand.");
        return RationalAntiderivativeVerifier.Verify(antiderivative);
    }

    private static RFunc Constant(Rational r) => RFunc.FromRational(r);

    internal static VerificationResult VerifyNonElementary(RischMonomial monomial, IReadOnlyDictionary<int, RFunc> integrand, NonElementaryWitness witness)
    {
        if (!integrand.TryGetValue(witness.Power, out var c) || !c.SameAs(witness.Coefficient))
        {
            // Hermite reduction changes the θ^-1 coefficient of a logarithmic integrand; those witnesses are checked in reduced form below.
            if (!(monomial.Kind == MonomialKind.Logarithm && witness.Reason.StartsWith("log-", StringComparison.Ordinal)))
                return new(VerificationVerdict.Invalid, "The witness coefficient is not the integrand's coefficient at that power.");
        }
        switch (witness.Reason)
        {
            case "exp-simple-pole":
            {
                if (monomial.Kind != MonomialKind.Exponential || witness.Factor is null || witness.Factor.Degree < 1) return new(VerificationVerdict.Invalid, "A simple-pole witness needs a nonconstant factor.");
                var den = witness.Coefficient.Den;
                var (quotient, remainder) = den.DivRem(witness.Factor);
                if (!remainder.IsZero) return new(VerificationVerdict.Invalid, "The claimed factor does not divide the denominator.");
                if (quotient.DivRem(witness.Factor).Remainder.IsZero) return new(VerificationVerdict.Invalid, "The claimed factor divides the denominator more than once.");
                // gcd(factor, factor') must be 1 for the pole to be a genuine simple pole of each root.
                if (RPoly.Gcd(witness.Factor, witness.Factor.Derivative()).Degree > 0) return new(VerificationVerdict.Invalid, "The claimed factor is not squarefree.");
                return new(VerificationVerdict.Valid, "The coefficient has a simple pole, so y' + h·y = c has no solution in Q(x).");
            }
            case "exp-degree-bound":
            case "exp-fredholm":
            {
                if (monomial.Kind != MonomialKind.Exponential) return new(VerificationVerdict.Invalid, "Degree-bound witnesses apply to exponential monomials.");
                var h = monomial.ExponentG!.Derivative().Scale(new Rational(witness.Power, 1));
                var sf = PolynomialFactoring.SquareFree(witness.Coefficient.Den.Monic());
                if (sf.Any(p => p.Part.Degree > 0 && p.Multiplicity == 1)) return new(VerificationVerdict.Invalid, "A simple pole should have produced a simple-pole witness.");
                var (dy, factor) = ExponentialRde.Factors(sf);
                var r = witness.Coefficient.Num.Mul(factor);
                var bound = r.Degree - h.Degree - dy.Degree;
                if (witness.DegreeBound != bound) return new(VerificationVerdict.Invalid, "The recorded degree bound differs from the recomputed one.");
                if (witness.Reason == "exp-degree-bound")
                    return bound < 0 ? new(VerificationVerdict.Valid, "The degree bound is negative for a nonzero right-hand side.") : new(VerificationVerdict.Invalid, "The degree bound is not negative.");
                if (bound < 0 || witness.Fredholm is null) return new(VerificationVerdict.Invalid, "A Fredholm witness needs a nonnegative degree bound and a vector.");
                var (a, rows) = ExponentialRde.SystemMatrix(h, dy, bound, r);
                if (witness.Fredholm.Length != rows) return new(VerificationVerdict.Invalid, "The Fredholm vector has the wrong length.");
                for (var j = 0; j <= bound; j++)
                {
                    var dot = Rational.Zero;
                    for (var i = 0; i < rows; i++) dot += witness.Fredholm[i] * a[i, j];
                    if (dot != Rational.Zero) return new(VerificationVerdict.Invalid, "The vector does not annihilate the system matrix from the left.");
                }
                var rhs = Rational.Zero;
                for (var i = 0; i < rows; i++) rhs += witness.Fredholm[i] * r[i];
                return rhs != Rational.Zero ? new(VerificationVerdict.Valid, "The Fredholm alternative shows the linear system is inconsistent.") : new(VerificationVerdict.Invalid, "The vector is orthogonal to the right-hand side, so it proves nothing.");
            }
            case "log-negative-power-residue":
            {
                if (monomial.Kind != MonomialKind.Logarithm) return new(VerificationVerdict.Invalid, "Logarithmic witnesses apply to logarithmic monomials.");
                var ratio = witness.Coefficient / monomial.Derivation;
                if (ratio.IsZero || (ratio.Den.Degree == 0 && ratio.Num.Degree <= 0)) return new(VerificationVerdict.Invalid, "The reduced coefficient is a constant multiple of θ'.");
                // Recompute the Hermite-reduced θ^-1 coefficient from the integrand.
                var reduced = ReduceNegative(monomial, integrand);
                if (!reduced.SameAs(witness.Coefficient)) return new(VerificationVerdict.Invalid, "The reduced coefficient differs from the recomputed Hermite remainder.");
                return new(VerificationVerdict.Valid, "After Hermite reduction the θ^-1 coefficient divided by θ' is not constant, so it has a nonconstant residue.");
            }
            case "log-level-residue-obstruction":
                return new(VerificationVerdict.VerificationResourceLimited, "The positive-power residue obstruction is replayed only by the producing algorithm; no independent check is implemented.");
            default:
                return new(VerificationVerdict.Invalid, $"Unknown witness reason {witness.Reason}.");
        }
    }

    private static RFunc ReduceNegative(RischMonomial monomial, IReadOnlyDictionary<int, RFunc> integrand)
    {
        var w = monomial.Derivation;
        var c = new Dictionary<int, RFunc>(integrand);
        RFunc C(int i) => c.TryGetValue(i, out var v) ? v : RFunc.Zero;
        for (var k = -c.Keys.Min(); k >= 2; k--)
        {
            var q = C(-k) / (Constant(new Rational(1 - k, 1)) * w);
            c[1 - k] = C(1 - k) - q.Derivative();
        }
        return C(-1);
    }
}
