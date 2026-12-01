using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using AmpStatus = VoltaMathEngine.Calculus.Amp.AmpStatus;
using AmpStatusRules = VoltaMathEngine.Calculus.Amp.AmpStatusRules;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Optimization.Convex;

internal enum SignOutcome { Proven, Refuted, Unknown }

/// <summary>
/// A decision of g ≥ 0 (or g &gt; 0) on a domain. A refutation carries a point of the domain where g &lt; 0 (or g ≤ 0); an unknown never means the sign
/// fails. <see cref="Status"/> is exact for exact routes and certified for interval enclosures.
/// </summary>
internal sealed record SignProof(SignOutcome Outcome, AmpStatus Status, string Method, ImmutableDictionary<string, Rational>? Witness, string Detail, string? Straddle = null)
{
    internal static SignProof Unknown(string detail) => new(SignOutcome.Unknown, AmpStatus.Formal, "none", null, detail);

    internal bool Proven => Outcome == SignOutcome.Proven;

    internal bool Refuted => Outcome == SignOutcome.Refuted;
}

/// <summary>
/// Proves an expression nonnegative or positive on a declared domain. The routes, in order: a constant; identically zero; the sign rules of the disciplined
/// derivation; a rational function, or a rational function of one square root √u with u a polynomial, reduced to polynomial signs, decided exactly in one
/// variable by Sturm sequences on an interval with rational or infinite ends and in several variables by the exact and sum-of-squares routes of
/// <see cref="ExactSign"/> on sign-restricted regions; certified interval bisection on a bounded box; and a search for a counterexample at rational points,
/// each checked exactly or by an enclosure. Proofs on the bounding box of the variable ranges hold on the domain, which lies inside it; a counterexample is
/// accepted only at a point inside the domain.
/// </summary>
internal static class SignProver
{
    internal const int MaximumBoxes = 2048;
    private const string Root = "zz_sign_root";

    internal static SignProof Prove(ExpressionNode g, ConvexDomain domain, bool strict)
    {
        var relation = strict ? "positive" : "nonnegative";
        var variables = domain.Variables.Where(v => Ex.Mentions(g, v)).ToList();
        if (variables.Count == 0)
        {
            var (sign, status) = DisciplinedConvexity.ConstantSign(g);
            if (sign == Sign.Unknown) return SignProof.Unknown($"the sign of the constant {VariationalAlgebra.Text(g)} is not decided");
            if (strict ? sign.IsPositive : sign.IsNonNegative) return new(SignOutcome.Proven, status, "constant", null, $"{VariationalAlgebra.Text(g)} is {sign.Word}");
            return InteriorPoint(domain) is { } p
                ? new(SignOutcome.Refuted, status, "constant", p, $"{VariationalAlgebra.Text(g)} is {sign.Word}")
                : SignProof.Unknown("no rational point inside the domain was found");
        }

        var zero = VariationalAlgebra.DecideZero(g);
        if (zero.Value == true)
        {
            if (!strict) return new(SignOutcome.Proven, zero.Status, "identically zero", null, $"{VariationalAlgebra.Text(g)} is identically zero");
            return InteriorPoint(domain) is { } p
                ? new(SignOutcome.Refuted, zero.Status, "identically zero", p, "it is identically zero")
                : SignProof.Unknown("no rational point inside the domain was found");
        }

        var derivation = DisciplinedConvexity.Derive(g, domain);
        if (strict ? derivation.Sign.IsPositive : derivation.Sign.IsNonNegative)
            return new(SignOutcome.Proven, derivation.Status, "sign rules", null, $"{VariationalAlgebra.Text(g)} is {derivation.Sign.Word} by the sign rules");

        var hints = new List<ImmutableDictionary<string, Rational>>();
        var algebraic = Algebraic(g, domain, strict, hints);
        if (algebraic.Proven) return algebraic;

        string? straddle = null;
        if (domain.ClosedBox() is { } box)
        {
            var result = BoxSign.Prove(g, box, strict ? SignTarget.Positive : SignTarget.NonNegative, MaximumBoxes);
            if (result.Outcome == BoxSignOutcome.Proven)
                return new(SignOutcome.Proven, AmpStatus.Certified, "interval bisection", null, $"{VariationalAlgebra.Text(g)} is {relation} on the closed box ({result.BoxesExamined} boxes)");
            if (result.Witness is { } w) hints.Add(Complete(domain, w));
            if (result is { Straddle: { } sub, StraddleEnclosure: { } enclosure })
                straddle = $"after {result.BoxesExamined} boxes, the enclosure of {VariationalAlgebra.Text(g)} on the box {BoxText(domain, sub)} is about [{Approximate(enclosure.Lower)}, {Approximate(enclosure.Upper)}], which straddles 0";
        }

        if (Counterexample(g, domain, strict, hints) is { } counterexample) return counterexample;
        var undecided = algebraic.Outcome == SignOutcome.Unknown && algebraic.Detail.Length > 0 ? algebraic : SignProof.Unknown($"no route proves {VariationalAlgebra.Text(g)} {relation} on the domain");
        return straddle is null ? undecided : undecided with { Detail = $"{undecided.Detail}; {straddle}", Straddle = straddle };
    }

    // ---- rational functions and one square root ---------------------------------------------------------------------------------------------

    private static SignProof Algebraic(ExpressionNode g, ConvexDomain domain, bool strict, List<ImmutableDictionary<string, Rational>> hints)
    {
        var roots = new HashSet<string>(StringComparer.Ordinal);
        ExpressionNode? radicand = null;
        Collect(g);
        if (roots.Count > 1) return SignProof.Unknown("");
        SparsePolynomial? u = null;
        if (radicand is not null && !SparsePolynomial.TryFromExpression(Ex.Tidy(radicand), out u)) return SignProof.Unknown("");
        var replaced = radicand is null ? g : Replace(g, radicand.CanonicalForm);
        if (RationalForm.TryFrom(replaced) is not { } form) return SignProof.Unknown("");
        // Where the denominator D is nonzero, N/D has the sign of N·D. The domain was checked to keep every denominator of f away from zero.
        var product = form.Numerator.Multiply(form.DenominatorProduct);
        if (u is null) return PolynomialSign(product, domain, strict, hints);

        // With s = √u > 0 (and s ≥ 0 where u = 0), reduce N·D modulo s² − u to A + B·s.
        var (a, b) = (SparsePolynomial.Zero, SparsePolynomial.Zero);
        for (var k = 0; k <= Math.Max(0, product.DegreeIn(Root)); k++)
        {
            var c = product.CoefficientOf(Root, k);
            if (k % 2 == 0) a = a.Add(c.Multiply(u.Power(k / 2)));
            else b = b.Add(c.Multiply(u.Power(k / 2)));
        }
        var none = new List<ImmutableDictionary<string, Rational>>();
        if (b.IsZero) return PolynomialSign(a, domain, strict, hints);
        var bNonNegative = PolynomialSign(b, domain, false, none);
        if (!bNonNegative.Proven) return SignProof.Unknown("");
        if (a.IsZero)
        {
            if (!strict) return Lift(bNonNegative, "√u ≥ 0");
            var bPositive = PolynomialSign(b, domain, true, none);
            var uPositive = PolynomialSign(u!, domain, true, none);
            return bPositive.Proven && uPositive.Proven ? Lift(Weaker(bPositive, uPositive), "√u > 0") : SignProof.Unknown("");
        }
        var aNonNegative = PolynomialSign(a, domain, false, none);
        if (!aNonNegative.Proven) return SignProof.Unknown("");
        if (!strict) return Lift(Weaker(aNonNegative, bNonNegative), "A + B√u with A ≥ 0 and B ≥ 0");
        var aPositive = PolynomialSign(a, domain, true, none);
        if (aPositive.Proven) return Lift(Weaker(aPositive, bNonNegative), "A + B√u with A > 0 and B ≥ 0");
        var bStrict = PolynomialSign(b, domain, true, none);
        var uStrict = PolynomialSign(u!, domain, true, none);
        return bStrict.Proven && uStrict.Proven ? Lift(Weaker(Weaker(aNonNegative, bStrict), uStrict), "A + B√u with A ≥ 0, B > 0 and u > 0") : SignProof.Unknown("");

        void Collect(ExpressionNode node)
        {
            if (node is FunctionExpression { Name: "sqrt", Arguments: [var inner] }) { roots.Add(inner.CanonicalForm); radicand ??= inner; }
            else if (node is BinaryExpression { Operator: "^", Left: var b2, Right: var e } && Ex.TryRational(e, out var q) && q.Denominator == 2) { roots.Add(b2.CanonicalForm); radicand ??= b2; }
            foreach (var child in node.Children) Collect(child);
        }

        static SignProof Lift(SignProof proof, string how) => proof with { Method = "one square root", Detail = how };

        static SignProof Weaker(SignProof x, SignProof y) => x with { Status = AmpStatusRules.Weakest(x.Status, y.Status) };
    }

    /// <summary>True when g(x) → 0 as x → ∞ and as x → −∞, by <see cref="LimitAtInfinity"/>.</summary>
    internal static bool VanishesAtInfinity(ExpressionNode g, string x) =>
        LimitAtInfinity(g, x, 1) is (0, { } up) && up == Rational.Zero && LimitAtInfinity(g, x, -1) is (0, { } down) && down == Rational.Zero;

    /// <summary>
    /// The limit of g as x → ±∞ (sign = ±1) when g is a rational function of x and at most one √u with u a polynomial: +1 or −1 for an infinite limit,
    /// or 0 with a rational value. g is written as (A + B√u)/E with polynomials, and each part grows like c |x|^k with k a whole or half number. When the
    /// leading terms of the numerator cancel, it is multiplied by its conjugate once, (A + B√u) = (A² − B²u)/(A − B√u). Null when the limit is not shown,
    /// including when a leading coefficient would be irrational.
    /// </summary>
    internal static (int Infinite, Rational? Value)? LimitAtInfinity(ExpressionNode g, string x, int sign)
    {
        if (Ex.FreeSymbols(g).Any(s => s != x)) return null;
        ExpressionNode? radicand = null;
        var several = false;
        void Collect(ExpressionNode node)
        {
            ExpressionNode? inner = node switch
            {
                FunctionExpression { Name: "sqrt", Arguments: [var a] } => a,
                BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var q) && q.Denominator == 2 => b,
                _ => null,
            };
            if (inner is not null)
            {
                if (radicand is null) radicand = inner;
                else if (radicand.CanonicalForm != inner.CanonicalForm) several = true;
            }
            foreach (var child in node.Children) Collect(child);
        }
        Collect(g);
        if (several) return null;
        var u = SparsePolynomial.Zero;
        if (radicand is not null && (!SparsePolynomial.TryFromExpression(Ex.Tidy(radicand), out u) || u.IsZero)) return null;
        var replaced = radicand is null ? g : Replace(g, radicand.CanonicalForm);
        if (RationalForm.TryFrom(replaced) is not { } form) return null;
        var (na, nb) = Split(form.Numerator);
        var (da, db) = Split(form.DenominatorProduct);
        // (na + nb s)(da − db s) = (na da − nb db u) + (nb da − na db) s, over da² − db² u.
        var a = na.Multiply(da).Subtract(nb.Multiply(db).Multiply(u));
        var b = nb.Multiply(da).Subtract(na.Multiply(db));
        var e = da.Multiply(da).Subtract(db.Multiply(db).Multiply(u));
        if (e.IsZero) return null;
        // √u ~ r |x|^(deg u / 2), with r² the leading coefficient of u at this end.
        Rational? root = null;
        if (!u.IsZero && !(b.IsZero))
        {
            var lead = Lead(u);
            if (u.DegreeIn(x) % 2 == 1 && sign < 0) lead = -lead;
            if (lead <= Rational.Zero || !PolynomialFactoring.TryIntegerSquareRoot(lead.Numerator, out var top) || !PolynomialFactoring.TryIntegerSquareRoot(lead.Denominator, out var bottom)) return null;
            root = new Rational(top, bottom);
        }
        var numerator = Growth(a, b);
        if (numerator is { } leading && leading.Coefficient == Rational.Zero)
        {
            // The leading terms cancel: (A + B√u)/E = (A² − B²u) / (E (A − B√u)).
            numerator = Growth(a.Multiply(a).Subtract(b.Multiply(b).Multiply(u)), SparsePolynomial.Zero);
            var denominator = Growth(e.Multiply(a), e.Multiply(b).Scale(-Rational.One));
            return numerator is { } n && denominator is { } d && d.Coefficient != Rational.Zero ? Ratio(n, d) : null;
        }
        return numerator is { } m && Growth(e, SparsePolynomial.Zero) is { } f && f.Coefficient != Rational.Zero ? Ratio(m, f) : null;

        // The leading exponent (doubled, to stay whole) and coefficient of C + D√u at this end; null when C + D√u is identically zero.
        (int Exponent, Rational Coefficient)? Growth(SparsePolynomial c, SparsePolynomial d)
        {
            if (c.IsZero && d.IsZero) return null;
            var terms = new List<(int, Rational)>();
            if (!c.IsZero) terms.Add((2 * c.DegreeIn(x), Lead(c) * Power(c.DegreeIn(x))));
            if (!d.IsZero) terms.Add((2 * d.DegreeIn(x) + u.DegreeIn(x), Lead(d) * Power(d.DegreeIn(x)) * root!.Value));
            var top = terms.Max(static t => t.Item1);
            return (top, terms.Where(t => t.Item1 == top).Aggregate(Rational.Zero, static (sum, t) => sum + t.Item2));
        }

        Rational Power(int k) => sign < 0 && k % 2 == 1 ? -Rational.One : Rational.One;

        static (int, Rational?)? Ratio((int Exponent, Rational Coefficient) n, (int Exponent, Rational Coefficient) d)
        {
            if (n.Coefficient == Rational.Zero) return null;
            if (n.Exponent < d.Exponent) return (0, Rational.Zero);
            if (n.Exponent == d.Exponent) return (0, n.Coefficient / d.Coefficient);
            return ((n.Coefficient / d.Coefficient) > Rational.Zero ? 1 : -1, null);
        }

        Rational Lead(SparsePolynomial q) => q.CoefficientOf(x, q.DegreeIn(x)).Terms.Values.FirstOrDefault();

        (SparsePolynomial A, SparsePolynomial B) Split(SparsePolynomial q)
        {
            var (even, odd) = (SparsePolynomial.Zero, SparsePolynomial.Zero);
            for (var k = 0; k <= Math.Max(0, q.DegreeIn(Root)); k++)
            {
                var c = q.CoefficientOf(Root, k);
                if (k % 2 == 0) even = even.Add(c.Multiply(u.Power(k / 2)));
                else odd = odd.Add(c.Multiply(u.Power(k / 2)));
            }
            return (even, odd);
        }
    }

    private static ExpressionNode Replace(ExpressionNode node, string radicand)
    {
        var s = Ex.Sym(Root);
        return Walk(node);
        ExpressionNode Walk(ExpressionNode n)
        {
            if (n is FunctionExpression { Name: "sqrt", Arguments: [var inner] } && inner.CanonicalForm == radicand) return s;
            if (n is BinaryExpression { Operator: "^", Left: var b, Right: var e } && b.CanonicalForm == radicand && Ex.TryRational(e, out var q) && q.Denominator == 2
                && BigInteger.Abs(q.Numerator) <= 64)
                return Ex.Pow(s, Ex.Int((int)q.Numerator));
            return n switch
            {
                UnaryExpression unary => new UnaryExpression(unary.Operator, Walk(unary.Operand)),
                BinaryExpression binary => new BinaryExpression(binary.Operator, Walk(binary.Left), Walk(binary.Right)),
                FunctionExpression call => new FunctionExpression(call.Name, [.. call.Arguments.Select(Walk)]),
                _ => n,
            };
        }
    }

    /// <summary>The sign of a polynomial on the domain: exact in one variable on its interval, and by <see cref="ExactSign"/> on a sign-restricted region.</summary>
    private static SignProof PolynomialSign(SparsePolynomial p, ConvexDomain domain, bool strict, List<ImmutableDictionary<string, Rational>> hints)
    {
        if (p.IsZero) return strict ? SignProof.Unknown("") : new(SignOutcome.Proven, AmpStatus.Exact, "polynomial", null, "identically zero");
        var variables = domain.Variables.Where(v => p.DegreeIn(v) > 0).ToList();
        if (variables.Count == 0)
        {
            var c = p.Terms.Values.Single();
            return (strict ? c > Rational.Zero : c >= Rational.Zero) ? new(SignOutcome.Proven, AmpStatus.Exact, "polynomial", null, "a positive constant") : SignProof.Unknown("");
        }
        if (variables.Count == 1)
        {
            var v = variables[0];
            var poly = new RPoly(p.CoefficientList(v).Reverse());
            var (holds, witness) = Univariate(poly, domain.Range(v), strict);
            if (witness is { } t) hints.Add(Complete(domain, ImmutableDictionary<string, Rational>.Empty.Add(v, t)));
            return holds == true
                ? new(SignOutcome.Proven, AmpStatus.Exact, "Sturm sequence", null, $"the polynomial {VariationalAlgebra.Text(p.ToExpression())} is {(strict ? "positive" : "nonnegative")} on {domain.Range(v).Text}")
                : SignProof.Unknown("");
        }
        if (Orthant(domain, variables) is not { } region) return SignProof.Unknown("");
        var decision = ExactSign.DecideOrCertify(p, region, strict ? static c => c == SignClass.Positive : static c => c is SignClass.Zero or SignClass.Positive or SignClass.NonNegative);
        return (strict ? decision.Class == SignClass.Positive : decision.IsNonNegative)
            ? new(SignOutcome.Proven, decision.Status, decision.Route, null, decision.Detail)
            : SignProof.Unknown("");
    }

    private static SignDomain? Orthant(ConvexDomain domain, IEnumerable<string> variables)
    {
        var signs = new Dictionary<string, VariableSign>(StringComparer.Ordinal);
        foreach (var v in variables)
        {
            var r = domain.Range(v);
            VariableSign? sign = (r.Lower, r.Upper) switch
            {
                (null, null) => VariableSign.Any,
                ({ } lo, null) when lo == Rational.Zero => r.LowerClosed ? VariableSign.NonNegative : VariableSign.Positive,
                (null, { } hi) when hi == Rational.Zero => r.UpperClosed ? VariableSign.NonPositive : VariableSign.Negative,
                _ => null,
            };
            if (sign is null) return null;
            signs[v] = sign.Value;
        }
        return new SignDomain(signs);
    }

    // ---- one variable: Sturm sequences on an interval -----------------------------------------------------------------------------------------

    /// <summary>
    /// Whether p ≥ 0 (or p &gt; 0) on the range, decided exactly, and a point of the range's interior where it fails when one is found. A sign change inside
    /// the range happens exactly at a root of odd multiplicity, counted by a Sturm sequence of the odd part with roots at the ends divided out.
    /// </summary>
    internal static (bool? Holds, Rational? Witness) Univariate(RPoly p, VariableRange range, bool strict)
    {
        if (p.IsZero) return (!strict, strict ? range.InteriorPoint() : null);
        if (p.IsConstant) return (strict ? p.Lead > Rational.Zero : p.Lead >= Rational.Zero, null);
        var parts = PolynomialFactoring.SquareFree(p.Monic());
        var odd = parts.Where(static q => q.Multiplicity % 2 == 1).Aggregate(RPoly.One, static (acc, q) => acc.Mul(q.Part));
        var all = parts.Aggregate(RPoly.One, static (acc, q) => acc.Mul(q.Part));
        odd = WithoutEndRoots(odd, range);
        all = WithoutEndRoots(all, range);
        if (CountRoots(odd, range.Lower, range.Upper) > 0)
            return (false, Search(p, range, strict, odd));
        Rational? found = null;
        foreach (var t in Candidates(range)) if (p.Evaluate(t) != Rational.Zero) { found = t; break; }
        if (found is not { } sample) return (null, null);
        var value = p.Evaluate(sample);
        if (value < Rational.Zero) return (false, sample);
        if (value == Rational.Zero) return (null, null);
        if (!strict) return (true, null);
        if (CountRoots(all, range.Lower, range.Upper) > 0) return (false, null);
        if (range is { Lower: { } lo, LowerClosed: true } && p.Evaluate(lo) == Rational.Zero) return (false, null);
        if (range is { Upper: { } hi, UpperClosed: true } && p.Evaluate(hi) == Rational.Zero) return (false, null);
        return (true, null);
    }

    private static RPoly WithoutEndRoots(RPoly q, VariableRange range)
    {
        foreach (var end in new[] { range.Lower, range.Upper })
            while (end is { } e && q.Degree > 0 && q.Evaluate(e) == Rational.Zero)
                q = q.DivRem(new RPoly([-e, Rational.One])).Quotient;
        return q;
    }

    /// <summary>The number of distinct real roots of a square-free q in the open interval, whose finite ends are not roots; a null end is infinite.</summary>
    internal static int CountRoots(RPoly q, Rational? lower, Rational? upper)
    {
        if (q.Degree < 1) return 0;
        var chain = new List<RPoly> { q, q.Derivative() };
        while (!chain[^1].IsZero && chain[^1].Degree > 0)
        {
            var remainder = chain[^2].DivRem(chain[^1]).Remainder;
            if (remainder.IsZero) break;
            chain.Add(remainder.Neg());
        }
        return Changes(chain, lower, negativeInfinity: true) - Changes(chain, upper, negativeInfinity: false);
    }

    private static int Changes(List<RPoly> chain, Rational? at, bool negativeInfinity)
    {
        var signs = chain.Select(poly => at is { } t
                ? poly.Evaluate(t).Numerator.Sign
                : poly.Lead.Numerator.Sign * (negativeInfinity && poly.Degree % 2 == 1 ? -1 : 1))
            .Where(static s => s != 0).ToList();
        var changes = 0;
        for (var i = 1; i < signs.Count; i++) if (signs[i] != signs[i - 1]) changes++;
        return changes;
    }

    /// <summary>A point inside the range where p &lt; 0 (or p ≤ 0), from small rationals and then refining grids over the part of the range holding the roots.</summary>
    private static Rational? Search(RPoly p, VariableRange range, bool strict, RPoly odd)
    {
        bool Fails(Rational t) => range.ContainsInterior(t) && (strict ? p.Evaluate(t) <= Rational.Zero : p.Evaluate(t) < Rational.Zero);
        foreach (var t in Candidates(range)) if (Fails(t)) return t;
        var bound = Rational.One + odd.Coefficients.Take(odd.Degree).Select(c => Abs(c / odd.Lead)).DefaultIfEmpty(Rational.Zero).Max();
        var lo = range.Lower ?? -bound - Rational.One;
        var hi = range.Upper ?? bound + Rational.One;
        for (var k = 3; k <= 14; k++)
        {
            var n = 1 << k;
            for (var i = 1; i < n; i++)
            {
                var t = lo + (hi - lo) * new Rational(i, n);
                if (Fails(t)) return t;
            }
        }
        return null;
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static string Approximate(Rational value) => (value.ToDouble()).ToString("G3", System.Globalization.CultureInfo.InvariantCulture);

    /// <summary>A box as "x ∈ [a, b], y ∈ [c, d]", in the order of the variables.</summary>
    internal static string BoxText(ConvexDomain domain, RationalBox box) =>
        string.Join(", ", domain.Variables.Where(box.Ranges.ContainsKey).Select(v => $"{v} ∈ [{ConvexText.Number(box.Ranges[v].Lower)}, {ConvexText.Number(box.Ranges[v].Upper)}]"));

    internal static IEnumerable<Rational> Candidates(VariableRange range)
    {
        var seen = new HashSet<Rational>();
        foreach (var (n, d) in new (long, long)[] { (0, 1), (-1, 1), (1, 1), (-2, 1), (2, 1), (-1, 2), (1, 2), (-3, 1), (3, 1), (-10, 1), (10, 1), (-1, 10), (1, 10), (-100, 1), (100, 1) })
        {
            var t = new Rational(n, d);
            if (range.ContainsInterior(t) && seen.Add(t)) yield return t;
        }
        foreach (var t in Near(range))
            if (range.ContainsInterior(t) && seen.Add(t)) yield return t;
    }

    private static IEnumerable<Rational> Near(VariableRange range)
    {
        if (range is { Lower: { } lo, Upper: { } hi })
            for (var i = 1; i < 8; i++) yield return lo + (hi - lo) * new Rational(i, 8);
        for (var k = 0; k <= 6; k++)
        {
            var step = new Rational(1, 1L << k);
            if (range.Lower is { } a) yield return a + step;
            if (range.Upper is { } b) yield return b - step;
        }
    }

    // ---- points of the domain ---------------------------------------------------------------------------------------------------------------

    private static ImmutableDictionary<string, Rational> Complete(ConvexDomain domain, IReadOnlyDictionary<string, Rational> partial)
    {
        var builder = ImmutableDictionary.CreateBuilder<string, Rational>(StringComparer.Ordinal);
        foreach (var v in domain.Variables) builder[v] = partial.TryGetValue(v, out var value) ? value : domain.Range(v).InteriorPoint();
        return builder.ToImmutable();
    }

    /// <summary>Rational points inside the domain: products of candidate values, kept when every constraint holds strictly and every declared matrix is positive definite.</summary>
    internal static IEnumerable<ImmutableDictionary<string, Rational>> InteriorPoints(ConvexDomain domain, int perVariable = 7, int maximum = 400)
    {
        var lists = domain.Variables.Select(v => Candidates(domain.Range(v)).Take(perVariable).ToList()).ToList();
        if (lists.Any(static l => l.Count == 0)) yield break;
        var produced = 0;
        foreach (var point in Product(lists))
        {
            if (produced >= maximum) yield break;
            var map = domain.Variables.Select((v, i) => (v, point[i])).ToImmutableDictionary(static p => p.v, static p => p.Item2, StringComparer.Ordinal);
            produced++;
            if (Inside(domain, map)) yield return map;
        }
    }

    internal static ImmutableDictionary<string, Rational>? InteriorPoint(ConvexDomain domain) => InteriorPoints(domain).FirstOrDefault();

    private static IEnumerable<Rational[]> Product(List<List<Rational>> lists)
    {
        var index = new int[lists.Count];
        while (true)
        {
            yield return [.. index.Select((k, i) => lists[i][k])];
            var j = lists.Count - 1;
            while (j >= 0 && ++index[j] == lists[j].Count) { index[j] = 0; j--; }
            if (j < 0) yield break;
        }
    }

    /// <summary>Whether a point lies inside the domain: strictly inside every range, every constraint g &lt; 0, and every declared matrix positive definite.</summary>
    internal static bool Inside(ConvexDomain domain, IReadOnlyDictionary<string, Rational> point)
    {
        if (domain.Ranges.Any(r => !r.ContainsInterior(point[r.Name]))) return false;
        foreach (var constraint in domain.Constraints)
            if (Evaluate(constraint.G, domain, point) is not ({ IsNegative: true }, _)) return false;
        foreach (var matrix in domain.PositiveDefinite)
        {
            var entries = new List<Rational>();
            for (var i = 0; i < matrix.Rows; i++)
                for (var j = 0; j < matrix.Columns; j++)
                {
                    if (!Ex.TryRational(VariationalAlgebra.Simplify(Substitute(matrix[i, j], domain, point)), out var value)) return false;
                    entries.Add(value);
                }
            if (QuadraticForms.Diagonalize(new ExactMatrix(matrix.Rows, matrix.Columns, entries)) is not { } diagonal || diagonal.Inertia.Positive != matrix.Rows) return false;

        }
        return true;
    }

    internal static ExpressionNode Substitute(ExpressionNode node, ConvexDomain domain, IReadOnlyDictionary<string, Rational> point) =>
        VariationalAlgebra.Substitute(node, domain.Variables, [.. domain.Variables.Select(v => (ExpressionNode)Ex.Rat(point[v]))]);

    /// <summary>The sign of an expression at a rational point: exact when it evaluates to a rational, otherwise from a certified enclosure; null when undecided.</summary>
    internal static (Sign? Sign, AmpStatus Status) Evaluate(ExpressionNode node, ConvexDomain domain, IReadOnlyDictionary<string, Rational> point)
    {
        var value = VariationalAlgebra.Simplify(Substitute(node, domain, point));
        if (Ex.TryRational(value, out var exact)) return (Sign.Of(exact), AmpStatus.Exact);
        var (sign, status) = DisciplinedConvexity.ConstantSign(value);
        return sign == Sign.Unknown ? (null, AmpStatus.Formal) : (sign, status);
    }

    private static SignProof? Counterexample(ExpressionNode g, ConvexDomain domain, bool strict, IEnumerable<ImmutableDictionary<string, Rational>> hints)
    {
        foreach (var point in hints.Concat(InteriorPoints(domain)))
        {
            if (!Inside(domain, point)) continue;
            if (Evaluate(g, domain, point) is not ({ } sign, var status)) continue;
            if (strict ? sign.IsNonPositive : sign.IsNegative)
                return new(SignOutcome.Refuted, status, "counterexample", point, $"{VariationalAlgebra.Text(g)} is {sign.Word} at {ConvexText.Point(domain.Variables, point)}");
        }
        return null;
    }
}
