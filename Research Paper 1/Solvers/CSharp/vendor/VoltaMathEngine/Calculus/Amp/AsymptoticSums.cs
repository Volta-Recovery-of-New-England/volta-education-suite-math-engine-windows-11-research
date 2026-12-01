using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>One term c·k^α of a summand.</summary>
internal readonly record struct PowerTerm(Rational Coefficient, Rational Exponent);

/// <summary>
/// The Euler–Maclaurin expansion of S(n) = Σ_{k=1}^{n} f(k) as n → +∞. <see cref="Expansion"/> holds every term that grows or decays with n. When the
/// summation constant is known exactly it is included in <see cref="Expansion"/> and repeated in <see cref="Constant"/>; when it is not, it is left out of
/// the expansion, <see cref="Constant"/> is null and <see cref="ConstantNote"/> names it, so S(n) = C + Expansion with C stated but not evaluated.
/// <see cref="Bound"/> is the explicit remainder bound behind the expansion's <see cref="RemainderStatus.Bounded"/> status.
/// </summary>
internal sealed record EulerMaclaurinResult(AsymptoticExpansion? Expansion, AConst? Constant, string ConstantNote, string? Refusal, EulerMaclaurinRemainderBound? Bound = null)
{
    internal static EulerMaclaurinResult Refuse(string reason) => new(null, null, "", reason);
}

/// <summary>
/// |S(n) − C − Expansion(n)| ≤ <see cref="Constant"/> · n^<see cref="Scale"/> for every integer n ≥ <see cref="ValidFrom"/>, with C the summation constant
/// (included in the expansion when it is exact). A zero constant means the expansion is exact.
/// </summary>
internal sealed record EulerMaclaurinRemainderBound(Rational Constant, AScale Scale, int ValidFrom);

/// <summary>The exact Bernoulli numbers from <see cref="BernoulliNumbers"/>, offered as the provider Euler–Maclaurin requires.</summary>
internal sealed class RegisteredBernoulliProvider : AsymptoticIntegrals.IBernoulliProvider
{
    internal static RegisteredBernoulliProvider Instance { get; } = new();

    public Rational Bernoulli(int n) => BernoulliNumbers.Exact(n) ?? throw new ArgumentOutOfRangeException(nameof(n), $"Bernoulli numbers are provided up to index {BernoulliNumbers.MaximumIndex}.");
}

/// <summary>
/// Euler–Maclaurin summation for summands that are finite sums of real powers c·k^α with rational c and α. In the form
/// S(n) = C + F(n) + f(n)/2 + Σ_{j=1}^{m} B_{2j}/(2j)! · f^{(2j−1)}(n) + R_m(n), with F the antiderivative without constant (n^{α+1}/(α+1), or log n for α = −1),
/// the remainder is R_m(n) = O(n^{α−2m−1}) for each non-polynomial term once 2m + 1 &gt; α, because one further integration by parts writes R_m as the next
/// correction term plus an absolutely convergent tail integral of order n^{α−2m−1}. A polynomial term contributes no remainder once 2m &gt; α, so a polynomial
/// summand gives Faulhaber's formula exactly.
/// The remainder is also bounded explicitly (DLMF 2.10.1 with 24.9.2 and §24.12(i), and the argument after DLMF 2.10.5): for f = c·x^α every derivative keeps
/// one sign on x &gt; 0 and tends to zero at infinity, and f^{(2m+2)}, f^{(2m+4)} have the same sign because (α − 2m − 2)(α − 2m − 3) &gt; 0 when α &lt; 2m + 1.
/// So R_m(n) lies between zero and the first neglected term, |R_m(n)| ≤ |c · B_{2m+2}/(2m+2)! · α(α−1)…(α−2m)| · n^{α−2m−1} for every n ≥ 1. Summing those
/// constants over the terms, and adding the absolute coefficients of terms at or below the remainder scale that the expansion absorbs (each at most its
/// coefficient times n^{scale} for n ≥ 1), gives one explicit bound valid from n = 1.
/// The constant is ζ(−α) for α ≠ −1 and Euler's constant γ for α = −1. It is exact for α a nonnegative integer (ζ(0) = −1/2, ζ(−p) = −B_{p+1}/(p+1)) and for
/// α a negative even integer (ζ(2j) = (−1)^{j+1} B_{2j} (2π)^{2j} / (2 (2j)!)); every other constant is named and not evaluated.
/// </summary>
internal static class AsymptoticSums
{
    private const string Direction = "x→+∞";
    internal const int MaximumCorrections = 40;

    internal static EulerMaclaurinResult EulerMaclaurin(IReadOnlyList<PowerTerm> summand, int corrections, AsymptoticIntegrals.IBernoulliProvider? provider)
    {
        if (AsymptoticIntegrals.EulerMaclaurinUnavailable(provider) is { } missing) return EulerMaclaurinResult.Refuse(missing);
        if (summand.Count == 0) return EulerMaclaurinResult.Refuse("unsupported:empty-summand");
        if (corrections < 0 || corrections > MaximumCorrections) return EulerMaclaurinResult.Refuse("unsupported:correction-count");
        var m = corrections;

        var terms = new List<(AScale, AConst)>();
        var constant = AConst.Zero;
        var unknown = new List<string>();
        AScale? remainder = null;
        var neglected = new List<(AScale Scale, Rational Bound)>();
        var absorbable = new List<(AScale Scale, Rational Coefficient)>();

        foreach (var (c, alpha) in summand.Where(t => t.Coefficient != Rational.Zero))
        {
            var polynomial = alpha.Denominator.IsOne && alpha >= Rational.Zero;
            if (polynomial ? new Rational(2 * m, 1) <= alpha : new Rational(2 * m + 1, 1) <= alpha)
                return EulerMaclaurinResult.Refuse($"unsupported:euler-maclaurin-needs-more-corrections (k^{alpha} needs 2m {(polynomial ? ">" : "+ 1 >")} {alpha})");

            // F(n)
            if (alpha == -Rational.One) terms.Add((new AScale(Rational.Zero, 1), AConst.Of(c)));
            else Power(alpha + Rational.One, c / (alpha + Rational.One));
            // f(n)/2
            Power(alpha, c / new Rational(2, 1));
            // B_{2j}/(2j)! f^{(2j−1)}(n), with f^{(r)}(n) = α(α−1)…(α−r+1) n^{α−r}
            for (var j = 1; j <= m; j++)
            {
                var r = 2 * j - 1;
                var falling = Rational.One;
                for (var i = 0; i < r; i++) falling *= alpha - new Rational(i, 1);
                if (falling == Rational.Zero) continue;
                Power(alpha - new Rational(r, 1), c * provider!.Bernoulli(2 * j) / Factorial(2 * j) * falling);
            }
            if (!polynomial)
            {
                var scale = new AScale(alpha - new Rational(2 * m + 1, 1), 0);
                remainder = remainder is { } current && current >= scale ? current : scale;
                // The first neglected term B_{2m+2}/(2m+2)! · f^{(2m+1)}(n) bounds R_m(n); its falling factorial is nonzero because α is not an integer in [0, 2m].
                var next = Rational.One;
                for (var i = 0; i <= 2 * m; i++) next *= alpha - new Rational(i, 1);
                neglected.Add((scale, Abs(c * provider!.Bernoulli(2 * m + 2) / Factorial(2 * m + 2) * next)));
            }

            if (ZetaConstant(alpha, provider!) is { } zeta) constant = constant.Add(zeta.Scale(c));
            else unknown.Add(Scaled(c, alpha == -Rational.One ? "γ (Euler's constant)" : $"ζ({-alpha})"));
        }

        var known = unknown.Count == 0;
        if (known) terms.Add((AScale.One, constant));
        var exact = remainder is null;
        var floor = remainder ?? new AScale(new Rational(-1000, 1), 0);
        // For n ≥ 1, n^s ≤ n^floor whenever s ≤ floor, so each neglected-term bound and each absorbed term is at most its constant times n^floor.
        var bound = neglected.Aggregate(Rational.Zero, (sum, t) => sum + t.Bound)
            + absorbable.Where(t => t.Scale <= floor).Aggregate(Rational.Zero, (sum, t) => sum + Abs(t.Coefficient));
        var expansion = AsymptoticExpansion.Create(terms, floor, RemainderStatus.Bounded, Direction,
            exact ? "Euler–Maclaurin (Faulhaber, exact)" : $"Euler–Maclaurin with {m} Bernoulli correction(s), remainder bounded by the first neglected term");
        var note = known ? "the summation constant is exact and included" : "S(n) = C + expansion, with C = " + string.Join(" + ", unknown) + " (not evaluated)"
            + (constant.IsZero ? "" : "; the exactly known part of C is " + constant);
        return new(expansion, known ? constant : null, note, null, new EulerMaclaurinRemainderBound(bound, floor, 1));

        void Power(Rational exponent, Rational coefficient)
        {
            var scale = new AScale(exponent, 0);
            terms.Add((scale, AConst.Of(coefficient)));
            absorbable.Add((scale, coefficient));
        }
    }

    /// <summary>c·name, written without a unit coefficient: ζ(1/2) rather than 1·ζ(1/2), and −ζ(1/2) for c = −1.</summary>
    private static string Scaled(Rational c, string name)
        => c == Rational.One ? name : c == -Rational.One ? "−" + name : $"{c}·{name}";

    private static Rational Abs(Rational value) => value < Rational.Zero ? -value : value;

    /// <summary>ζ(−α) when it is exactly representable: α a nonnegative integer, or α a negative even integer.</summary>
    private static AConst? ZetaConstant(Rational alpha, AsymptoticIntegrals.IBernoulliProvider provider)
    {
        if (!alpha.Denominator.IsOne || alpha == -Rational.One) return null;
        var a = (int)alpha.Numerator;
        if (a == 0) return AConst.Of(new Rational(-1, 2));
        if (a > 0) return AConst.Of(-provider.Bernoulli(a + 1) / new Rational(a + 1, 1));
        if (a % 2 != 0) return null;
        var j = -a / 2;
        // ζ(2j) = (−1)^{j+1} B_{2j} (2π)^{2j} / (2 (2j)!)
        var rational = provider.Bernoulli(2 * j) * Pow2(2 * j) / (new Rational(2, 1) * Factorial(2 * j));
        if (j % 2 == 0) rational = -rational;
        var piPower = AConst.One;
        for (var i = 0; i < 2 * j; i++) piPower = piPower.Multiply(AConst.Pi);
        return piPower.Scale(rational);
    }

    private static Rational Factorial(int n)
    {
        System.Numerics.BigInteger f = 1;
        for (var i = 2; i <= n; i++) f *= i;
        return new Rational(f, 1);
    }

    private static Rational Pow2(int n) => new(System.Numerics.BigInteger.Pow(2, n), 1);
}
