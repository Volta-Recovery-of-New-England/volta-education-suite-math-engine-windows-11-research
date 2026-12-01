using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions.Products;

/// <summary>The stable convergence statuses of an infinite product, written as they appear in a result.</summary>
internal static class ProductStatuses
{
    internal const string ConvergesNonzero = "converges:nonzero";
    internal const string ConvergesZeroFactor = "converges:zero-factor";
    internal const string DivergesToZero = "diverges:to-zero";
    internal const string DivergesInfinitelyManyZeroFactors = "diverges:infinitely-many-zero-factors";
    internal const string DivergesOther = "diverges:other";
    internal const string Unresolved = "unresolved";
    internal const string PoleFactor = "domain:pole-factor";
}

/// <summary>
/// The capability that decides convergence of a product whose factors are not rational functions of the index: tests on the series of ln(1 + a_n). It belongs
/// to the series group, which is not registered, so a product outside the rational class is unresolved and says so with a provider-missing code.
/// </summary>
internal static class SeriesConvergenceTests
{
    internal const string Capability = "series-convergence-tests";

    /// <summary>The registered provider, or null while none is registered. Given the factor, the index name and the start, it returns a status.</summary>
    internal static Func<ExpressionNode, string, long, string?>? Provider { get; set; }

    internal static string Refusal(string detail) => $"provider-missing:{Capability}: {detail}";
}

/// <summary>The outcome of classifying one product. The value is exact (a rational number), numerical (gamma functions), an extrapolated estimate, or absent.</summary>
internal sealed record ProductVerdict(
    string Status,
    bool? Absolute,
    Rational? ExactValue,
    double? NumericValue,
    ApproximationStatus ValueEvidence,
    double ErrorEstimate,
    IReadOnlyList<long> ZeroFactors,
    IReadOnlyList<string> Notes);

/// <summary>
/// Convergence of ∏_{n≥start} f(n) for f a rational function of n, or a rational function of n and (−1)^n. A rational factor is decided exactly: zero factors are
/// the integer zeros of the numerator, f → 1 is needed, and a_n = f − 1 behaves like c/n^s, so s ≥ 2 converges absolutely, s = 1 gives partial products like n^c
/// (divergent), and a limit other than 1 diverges. With (−1)^n the even and odd factors are paired, and the paired factor is again rational.
/// </summary>
internal static class ProductClassifier
{
    private static readonly BigInteger MaxStart = 1_000_000;

    internal static ProductVerdict Classify(ExpressionNode factor, string n, long start)
    {
        if (start < 0 || start > (long)MaxStart) throw new DistributionRefusal("unsupported:start-index", "The start index must be an integer from 0 to 1000000.");
        if (HasParity(factor, n))
        {
            if (TryParity(factor, n, 0, out var even) && TryParity(factor, n, 1, out var odd)
                && RationalFunction.TryParse(even, n, out var fe) && RationalFunction.TryParse(odd, n, out var fo))
                return Alternating(fe, fo, start);
            return Unresolved(factor, n, start);
        }
        return RationalFunction.TryParse(factor, n, out var f) ? Single(f, start) : Unresolved(factor, n, start);
    }

    // ---- shapes outside the rational class -------------------------------------------------------------------------------------------

    private static ProductVerdict Unresolved(ExpressionNode factor, string n, long start)
    {
        var notes = new List<string> { SeriesConvergenceTests.Refusal("the factor is not a rational function of the index (or of the index and (−1)^n), so deciding Σ ln(1 + aₙ) needs the series convergence tests.") };
        double? value = null;
        var error = 0.0;
        if (SeriesConvergenceTests.Provider?.Invoke(factor, n, start) is { } provided) notes.Add($"The registered series tests answered: {provided}");
        else if (DoubleFunction.TryCompile(factor, n, out var f, out _))
        {
            var (v, e) = Extrapolate(m => PartialProduct(f, start, m), 1.0);
            if (double.IsFinite(v)) { value = v; error = e; notes.Add("Only numerical partial products are given, extrapolated in the truncation length; nothing is claimed about convergence."); }
        }
        return new(ProductStatuses.Unresolved, null, null, value, ApproximationStatus.Estimate, error, [], notes);
    }

    // ---- (−1)^n -------------------------------------------------------------------------------------------------------------------

    private static bool IsMinusOne(ExpressionNode node) => Ex.TryRational(node, out var v) && v == -Rational.One;

    private static bool HasParity(ExpressionNode node, string n)
        => node.TraversePreOrder().Any(x => x is BinaryExpression { Operator: "^" } b && IsMinusOne(b.Left) && Ex.Mentions(b.Right, n));

    /// <summary>Replaces each (−1)^R by the sign it takes on indices of the given parity, when R is an integer polynomial in n.</summary>
    private static bool TryParity(ExpressionNode node, string n, int parity, out ExpressionNode result)
    {
        try { result = Rewrite(node, n, parity); return true; }
        catch (InvalidOperationException) { result = node; return false; }
    }

    private static ExpressionNode Rewrite(ExpressionNode node, string n, int parity)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "^" } b when IsMinusOne(b.Left) && Ex.Mentions(b.Right, n):
            {
                Rational At(int k) => Ex.TryRational(Ex.Substitute(b.Right, n, Ex.Int(k)), out var v) && v.Denominator.IsOne ? v : throw new InvalidOperationException();
                var e0 = At(parity);
                if ((At(parity + 2) - e0).Numerator % 2 != 0) throw new InvalidOperationException();
                return Ex.Int(e0.Numerator.IsEven ? 1 : -1);
            }
            case BinaryExpression b:
                var left = Rewrite(b.Left, n, parity);
                var right = Rewrite(b.Right, n, parity);
                return b.Operator switch
                {
                    "+" => Ex.Add(left, right), "-" => Ex.Sub(left, right), "*" => Ex.Mul(left, right), "/" => Ex.Div(left, right), "^" => Ex.Pow(left, right),
                    _ => throw new InvalidOperationException(),
                };
            case UnaryExpression { Operator: "-" } u: return Ex.Neg(Rewrite(u.Operand, n, parity));
            case UnaryExpression { Operator: "+" } u: return Rewrite(u.Operand, n, parity);
            case FunctionExpression f: return Ex.Fn(f.Name, [.. f.Arguments.Select(a => Rewrite(a, n, parity))]);
            default: return node;
        }
    }

    // ---- rational factors ---------------------------------------------------------------------------------------------------------

    private enum TailKind { Identity, ToOne, ToZero, Other }

    private readonly record struct Tail(TailKind Kind, int S, Rational C);

    private static Tail TailOf(RPoly numerator, RPoly denominator)
    {
        int dn = numerator.Degree, dd = denominator.Degree;
        if (dn < dd) return new(TailKind.ToZero, 0, Rational.Zero);
        if (dn > dd) return new(TailKind.Other, 0, Rational.Zero);
        var lead = numerator.Lead / denominator.Lead;
        if (lead != Rational.One)
        {
            var magnitude = lead < Rational.Zero ? -lead : lead;
            return new(magnitude < Rational.One ? TailKind.ToZero : TailKind.Other, 0, Rational.Zero);
        }
        var e = numerator.Sub(denominator);
        if (e.IsZero) return new(TailKind.Identity, 0, Rational.Zero);
        return new(TailKind.ToOne, denominator.Degree - e.Degree, e.Lead / denominator.Lead);
    }

    private static bool Converges(Tail t) => t.Kind == TailKind.Identity || t is { Kind: TailKind.ToOne, S: >= 2 };

    private static string DivergentStatus(Tail t) => t.Kind switch
    {
        TailKind.ToZero => ProductStatuses.DivergesToZero,
        TailKind.Other => ProductStatuses.DivergesOther,
        _ => t.C < Rational.Zero ? ProductStatuses.DivergesToZero : ProductStatuses.DivergesOther,
    };

    private static IEnumerable<long> IntegerRoots(RPoly p, long from, Func<long, bool> keep)
        => Distribution.RationalRoots(p).Where(r => r.Denominator.IsOne && r.Numerator >= from && r.Numerator <= long.MaxValue / 4).Select(r => (long)r.Numerator).Where(keep).OrderBy(r => r);

    private static ProductVerdict Single(RationalFunction f, long start)
    {
        var (num, den) = (f.Numerator, f.Denominator);
        if (num.IsZero) return new(ProductStatuses.DivergesInfinitelyManyZeroFactors, null, null, null, ApproximationStatus.Exact, 0, [], ["Every factor is 0."]);
        var pole = IntegerRoots(den, start, _ => true).FirstOrDefault(-1);
        if (pole >= 0) throw new DistributionRefusal(ProductStatuses.PoleFactor, $"The factor has a pole at n = {pole}, which is at or after the start index, so the product is not defined.");
        var zeros = IntegerRoots(num, start, _ => true).ToList();
        var k = zeros.Count > 0 ? zeros[^1] + 1 : start;
        var tail = TailOf(num, den);
        var notes = new List<string>();
        if (zeros.Count > 0) notes.Add($"Zero factors at n = {string.Join(", ", zeros)}; the tail is taken from n = {k}.");
        if (!Converges(tail))
        {
            notes.Add(TailText(tail));
            return new(DivergentStatus(tail), null, null, null, ApproximationStatus.Exact, 0, zeros, notes);
        }
        notes.Add(TailText(tail));
        var absolute = true;
        if (zeros.Count > 0)
            return new(ProductStatuses.ConvergesZeroFactor, absolute, Rational.Zero, 0, ApproximationStatus.Exact, 0, zeros, notes);
        var value = ValueFrom(num, den, k, tail, notes);
        return value with { Status = ProductStatuses.ConvergesNonzero, Absolute = absolute, ZeroFactors = [], Notes = notes };
    }

    private static string TailText(Tail t) => t.Kind switch
    {
        TailKind.Identity => "Every factor from the tail start is 1.",
        TailKind.ToOne => t.S >= 2
            ? $"aₙ = f(n) − 1 behaves like c/n^{t.S}, so Σ|aₙ| converges."
            : $"aₙ behaves like ({t.C})/n, so the partial products behave like n^({t.C}) and do not converge.",
        TailKind.ToZero => "The factors tend to 0, so the partial products tend to 0.",
        _ => "The factors do not tend to 1 (or grow), so the partial products do not converge.",
    };

    private static ProductVerdict Empty() => new(ProductStatuses.ConvergesNonzero, null, null, null, ApproximationStatus.Exact, 0, [], []);

    /// <summary>∏_{n≥k} N(n)/D(n) for monic N, D of equal degree whose difference has degree at most deg − 2: a ratio of gamma functions at the roots.</summary>
    private static ProductVerdict ValueFrom(RPoly num, RPoly den, long k, Tail tail, List<string> notes)
    {
        if (tail.Kind == TailKind.Identity) return Empty() with { ExactValue = Rational.One, NumericValue = 1, ValueEvidence = ApproximationStatus.Exact };
        if (TrySplit(num, out var rn) && TrySplit(den, out var rd))
        {
            if (rn.All(r => r.Denominator.IsOne) && rd.All(r => r.Denominator.IsOne))
            {
                var value = Rational.One;
                foreach (var s in rd) value *= new Rational(Factorial((long)(k - s.Numerator - 1)), BigInteger.One);
                foreach (var r in rn) value /= new Rational(Factorial((long)(k - r.Numerator - 1)), BigInteger.One);
                notes.Add($"The value is ∏ Γ(k − sⱼ) / ∏ Γ(k − rᵢ) at k = {k}, with integer zeros rᵢ of the numerator and sⱼ of the denominator, so it is exact.");
                return Empty() with { ExactValue = value, NumericValue = value.ToDouble(), ValueEvidence = ApproximationStatus.Exact };
            }
            var numeric = Complex.One;
            foreach (var s in rd) numeric *= ComplexSpecialFunctions.Gamma(new Complex(Convert(k) - Convert(s), 0));
            foreach (var r in rn) numeric /= ComplexSpecialFunctions.Gamma(new Complex(Convert(k) - Convert(r), 0));
            notes.Add($"The value is ∏ Γ(k − sⱼ) / ∏ Γ(k − rᵢ) at k = {k} with rational zeros, evaluated in floating point.");
            return Empty() with { NumericValue = numeric.Real, ValueEvidence = ApproximationStatus.Numerical };
        }
        var fn = (Func<double, double>)(x => Horner(num, x) / Horner(den, x));
        var (v, e) = Extrapolate(m => PartialProduct(fn, k, m), Math.Max(1, tail.S - 1));
        notes.Add("A zero of the numerator or denominator is irrational or complex, so the value is a Richardson extrapolation of partial products, not a closed form.");
        return Empty() with { NumericValue = v, ErrorEstimate = e, ValueEvidence = ApproximationStatus.Estimate };
    }

    private static double Convert(Rational r) => r.ToDouble();
    private static double Convert(long k) => k;

    private static BigInteger Factorial(long n)
    {
        var r = BigInteger.One;
        for (var i = 2; i <= n; i++) r *= i;
        return r;
    }

    /// <summary>All zeros of a rational polynomial when every one of them is rational, with multiplicity.</summary>
    private static bool TrySplit(RPoly p, out List<Rational> roots)
    {
        roots = [];
        var work = p;
        while (work.Degree >= 1)
        {
            var found = Distribution.RationalRoots(work).Select(r => (Rational?)r).FirstOrDefault();
            if (found is not { } root || work.Evaluate(root) != Rational.Zero) return false;
            roots.Add(root);
            work = work.DivRem(new RPoly([-root, Rational.One])).Quotient;
        }
        return true;
    }

    private static double Horner(RPoly p, double x)
    {
        var r = 0.0;
        for (var i = p.Degree; i >= 0; i--) r = r * x + Convert(p[i]);
        return r;
    }

    private static double PartialProduct(Func<double, double> f, long from, long to)
    {
        var p = 1.0;
        for (var i = from; i <= to; i++) p *= f(i);
        return p;
    }

    /// <summary>
    /// Richardson extrapolation of a truncated product P(M) whose error expands in powers M^−γ, M^−(γ+1), ...: the value at M = 1000·2^j for j = 0..4 and the
    /// disagreement of the last two levels as the error figure. An estimate, never a bound.
    /// </summary>
    internal static (double Value, double Error) Extrapolate(Func<long, double> partial, double gamma, long baseLength = 1000)
    {
        var table = Enumerable.Range(0, 5).Select(j => partial(baseLength << j)).ToArray();
        var previous = table[^1];
        for (var level = 0; level < 4; level++)
        {
            var factor = Math.Pow(2, gamma + level);
            for (var j = 0; j < table.Length - level - 1; j++) table[j] = (factor * table[j + 1] - table[j]) / (factor - 1);
            if (level == 2) previous = table[1];
        }
        return (table[0], Math.Abs(table[0] - previous));
    }

    // ---- alternating factors ----------------------------------------------------------------------------------------------------

    /// <summary>The polynomial p(a m + b) in m.</summary>
    private static RPoly Compose(RPoly p, Rational a, Rational b)
    {
        var step = new RPoly([b, a]);
        var result = RPoly.Zero;
        for (var i = p.Degree; i >= 0; i--) result = result.Mul(step).Add(RPoly.Const(p[i]));
        return result;
    }

    private static ProductVerdict Alternating(RationalFunction fe, RationalFunction fo, long start)
    {
        if (fe.Numerator.IsZero || fo.Numerator.IsZero)
            return new(ProductStatuses.DivergesInfinitelyManyZeroFactors, null, null, null, ApproximationStatus.Exact, 0, [], ["Every factor of one parity is 0."]);
        var pole = IntegerRoots(fe.Denominator, start, r => r % 2 == 0).Concat(IntegerRoots(fo.Denominator, start, r => r % 2 != 0)).FirstOrDefault(-1);
        if (pole >= 0) throw new DistributionRefusal(ProductStatuses.PoleFactor, $"The factor has a pole at n = {pole}, which is at or after the start index, so the product is not defined.");
        var zeros = IntegerRoots(fe.Numerator, start, r => r % 2 == 0).Concat(IntegerRoots(fo.Numerator, start, r => r % 2 != 0)).Order().ToList();
        var k = zeros.Count > 0 ? zeros[^1] + 1 : start;
        var notes = new List<string>();
        if (zeros.Count > 0) notes.Add($"Zero factors at n = {string.Join(", ", zeros)}; the tail is taken from n = {k}.");

        var te = TailOf(fe.Numerator, fe.Denominator);
        var to = TailOf(fo.Numerator, fo.Denominator);
        // Pair the odd index 2m − 1 with the even index 2m: g(m) = fo(2m − 1) · fe(2m), again a rational function.
        var g = new RationalFunction(
            Compose(fo.Numerator, new Rational(2, 1), -Rational.One).Mul(Compose(fe.Numerator, new Rational(2, 1), Rational.Zero)),
            Compose(fo.Denominator, new Rational(2, 1), -Rational.One).Mul(Compose(fe.Denominator, new Rational(2, 1), Rational.Zero)));
        var bothLimitOne = te.Kind is TailKind.Identity or TailKind.ToOne && to.Kind is TailKind.Identity or TailKind.ToOne;
        var bounded = BoundedAwayFromZero(fe) && BoundedAwayFromZero(fo);
        if (!bounded)
        {
            notes.Add(SeriesConvergenceTests.Refusal("on one parity the factors tend to 0 or infinity, and deciding the partial products needs the series convergence tests."));
            return new(ProductStatuses.Unresolved, null, null, null, ApproximationStatus.Estimate, 0, zeros, notes);
        }
        var tg = TailOf(g.Numerator, g.Denominator);
        if (tg.Kind is TailKind.ToZero or TailKind.Other)
        {
            notes.Add("The product of an even and an odd factor does not tend to 1, so the partial products tend to 0 or are unbounded.");
            return new(DivergentStatus(tg), null, null, null, ApproximationStatus.Exact, 0, zeros, notes);
        }
        if (!bothLimitOne)
        {
            // The pair tends to 1 but the factors themselves do not, so the even and odd partial products have different limits unless both are 0 or unbounded.
            if (Converges(tg))
            {
                notes.Add("The even and odd factors tend to different limits, so the even and odd partial products have different limits.");
                return new(ProductStatuses.DivergesOther, null, null, null, ApproximationStatus.Exact, 0, zeros, notes);
            }
            notes.Add(TailText(tg));
            return new(DivergentStatus(tg), null, null, null, ApproximationStatus.Exact, 0, zeros, notes);
        }
        if (!Converges(tg))
        {
            notes.Add("Paired, " + TailText(tg));
            return new(DivergentStatus(tg), null, null, null, ApproximationStatus.Exact, 0, zeros, notes);
        }
        var absolute = (te.Kind == TailKind.Identity || te.S >= 2) && (to.Kind == TailKind.Identity || to.S >= 2);
        notes.Add(absolute
            ? "Each parity has aₙ like c/n^s with s ≥ 2, so Σ|aₙ| converges."
            : "Σ|aₙ| diverges (a parity has aₙ like c/n), but the product of each odd factor with the next even factor converges, so the product converges conditionally.");
        if (zeros.Count > 0) return new(ProductStatuses.ConvergesZeroFactor, absolute, Rational.Zero, 0, ApproximationStatus.Exact, 0, zeros, notes);

        // From k the first full pair starts at the odd index j0; when k is even the single factor f(k) comes first.
        var j0 = k % 2 != 0 ? k : k + 1;
        var leading = Rational.One;
        if (j0 != k) leading = fe.Numerator.Evaluate(new Rational(k, 1)) / fe.Denominator.Evaluate(new Rational(k, 1));
        var pairs = ValueFrom(g.Numerator, g.Denominator, (j0 + 1) / 2, tg, notes);
        var exact = pairs.ExactValue is { } pv ? pv * leading : (Rational?)null;
        var numericValue = pairs.NumericValue is { } nv ? nv * Convert(leading) : (double?)null;
        return new(ProductStatuses.ConvergesNonzero, absolute, exact, numericValue, pairs.ValueEvidence, pairs.ErrorEstimate, [], notes);
    }

    private static bool BoundedAwayFromZero(RationalFunction f) => f.Numerator.Degree == f.Denominator.Degree;
}
