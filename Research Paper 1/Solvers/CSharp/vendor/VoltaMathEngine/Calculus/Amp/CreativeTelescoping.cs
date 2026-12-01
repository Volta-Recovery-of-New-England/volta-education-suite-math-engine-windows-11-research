using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>A sparse bivariate polynomial with rational coefficients, keyed by (power of the first variable, power of the second).</summary>
internal sealed class Poly2
{
    private readonly Dictionary<(int, int), Rational> _t = [];

    internal static Poly2 One => Const(Rational.One);
    internal static Poly2 Const(Rational c) { var p = new Poly2(); if (c != Rational.Zero) p._t[(0, 0)] = c; return p; }
    internal static Poly2 Monomial(int a, int b, Rational c) { var p = new Poly2(); if (c != Rational.Zero) p._t[(a, b)] = c; return p; }
    internal static Poly2 Linear(long a, long b, long c) => Monomial(1, 0, new Rational(a, 1)).Add(Monomial(0, 1, new Rational(b, 1))).Add(Const(new Rational(c, 1)));

    internal IEnumerable<KeyValuePair<(int, int), Rational>> Terms => _t;
    internal bool IsZero => _t.Count == 0;
    internal Rational this[int a, int b] => _t.TryGetValue((a, b), out var v) ? v : Rational.Zero;

    internal Poly2 Add(Poly2 o)
    {
        var r = new Poly2();
        foreach (var (k, v) in _t) r._t[k] = v;
        foreach (var (k, v) in o._t)
        {
            var s = (r._t.TryGetValue(k, out var e) ? e : Rational.Zero) + v;
            if (s == Rational.Zero) r._t.Remove(k); else r._t[k] = s;
        }
        return r;
    }

    internal Poly2 Scale(Rational c)
    {
        var r = new Poly2();
        if (c == Rational.Zero) return r;
        foreach (var (k, v) in _t) r._t[k] = v * c;
        return r;
    }

    internal Poly2 Mul(Poly2 o)
    {
        var r = new Poly2();
        foreach (var (k1, v1) in _t)
            foreach (var (k2, v2) in o._t)
            {
                var k = (k1.Item1 + k2.Item1, k1.Item2 + k2.Item2);
                var s = (r._t.TryGetValue(k, out var e) ? e : Rational.Zero) + v1 * v2;
                if (s == Rational.Zero) r._t.Remove(k); else r._t[k] = s;
            }
        return r;
    }

    internal Poly2 Pow(int e) { var r = One; for (var i = 0; i < e; i++) r = r.Mul(this); return r; }

    internal Poly2 D1() { var r = new Poly2(); foreach (var (k, v) in _t) if (k.Item1 > 0) r._t[(k.Item1 - 1, k.Item2)] = v * new Rational(k.Item1, 1); return r; }
    internal Poly2 D2() { var r = new Poly2(); foreach (var (k, v) in _t) if (k.Item2 > 0) r._t[(k.Item1, k.Item2 - 1)] = v * new Rational(k.Item2, 1); return r; }

    /// <summary>p(first, second + 1).</summary>
    internal Poly2 ShiftSecond()
    {
        var r = new Poly2();
        foreach (var (k, v) in _t)
        {
            BigInteger binom = 1;
            for (var i = 0; i <= k.Item2; i++)
            {
                if (i > 0) binom = binom * (k.Item2 - i + 1) / i;
                r = r.Add(Monomial(k.Item1, k.Item2 - i, v * new Rational(binom, BigInteger.One)));
            }
        }
        return r;
    }

    internal int DegreeIn1 => _t.Count == 0 ? -1 : _t.Keys.Max(k => k.Item1);
}

/// <summary>A linear form a·n + b·k + c with integer coefficients.</summary>
internal readonly record struct Form(int A, int B, int C)
{
    internal Poly2 ToPoly() => Poly2.Linear(A, B, C);
}

/// <summary>
/// A hypergeometric term F(n, k) = ∏ (A·n + B·k + C)!^E with integer exponents, using the binomial convention that F is 0 where a denominator factorial has a negative argument.
/// Binomial coefficients and their products are of this form.
/// </summary>
internal sealed record HypTerm(IReadOnlyList<(Form Form, int Exponent)> Factors)
{
    /// <summary>F(n+du, k+dv)/F(n, k) as a map from linear forms to integer exponents.</summary>
    internal Dictionary<Form, int> Ratio(int du, int dv)
    {
        var map = new Dictionary<Form, int>();
        foreach (var (f, e) in Factors)
        {
            var delta = f.A * du + f.B * dv;
            if (delta > 0)
                for (var i = 1; i <= delta; i++) Bump(map, new Form(f.A, f.B, f.C + i), e);
            else if (delta < 0)
                for (var i = delta + 1; i <= 0; i++) Bump(map, new Form(f.A, f.B, f.C + i), -e);
        }
        return map;
    }

    internal static void Bump(Dictionary<Form, int> map, Form f, int e)
    {
        var v = (map.TryGetValue(f, out var x) ? x : 0) + e;
        if (v == 0) map.Remove(f); else map[f] = v;
    }

    /// <summary>The exact value at integer (n, k), or null when a numerator factorial has a negative argument. Zero where a denominator argument is negative.</summary>
    internal Rational? Evaluate(long n, long k)
    {
        var value = Rational.One;
        foreach (var (f, e) in Factors)
        {
            var arg = f.A * n + f.B * k + f.C;
            if (e < 0 && arg < 0) return Rational.Zero;
        }
        foreach (var (f, e) in Factors)
        {
            var arg = f.A * n + f.B * k + f.C;
            if (arg < 0) return null;
            BigInteger fact = 1;
            for (var i = 2; i <= arg; i++) fact *= i;
            var factor = new Rational(fact, BigInteger.One);
            for (var i = 0; i < Math.Abs(e); i++) value = e > 0 ? value * factor : value / factor;
        }
        return value;
    }
}

/// <summary>A recurrence Σ_j A[j](n)·S(n+j) = 0 for S(n) = Σ_k F(n, k), with the rational certificate G(n, k) = N(n, k)·F(n+u, k+v).</summary>
internal sealed record SumRecurrence(
    IReadOnlyList<RPoly> A,
    Poly2 CertificateNumerator,
    int ShiftN,
    int ShiftK,
    bool BoundariesProvenToVanish,
    bool DirectEvaluationAgrees,
    IReadOnlyList<(Form Form, int Exponent)>? ExtraFactor = null);

internal static class ZeilbergerAnsatz
{
    /// <summary>
    /// Searches for a telescoping relation Σ_j a_j(n) F(n+j, k) = G(n, k+1) − G(n, k) with G = N(n, k)·F(n+u, k+v) by linear algebra over Q.
    /// An empty result means the search bounds were exhausted (resource-limited), never that no recurrence exists.
    /// </summary>
    internal static SumRecurrence? Find(HypTerm f, int maxOrder = 3, int maxDegreeA = 4, int maxDegreeN = 10, int shiftRange = 2, bool allowExtraDenominator = true)
    {
        for (var order = 1; order <= maxOrder; order++)
        {
            // Phase 1: find any feasible certificate shift at the largest bounds (the nullspace there contains every smaller solution).
            foreach (var u in Enumerable.Range(0, 2 * shiftRange + 1).Select(i => (i + 1) / 2 * (i % 2 == 1 ? 1 : -1)))
                foreach (var v in Enumerable.Range(0, 2 * shiftRange + 1).Select(i => (i + 1) / 2 * (i % 2 == 1 ? -1 : 1)))
                {
                    if (Attempt(f, order, maxDegreeA, u, v, maxDegreeN) is null) continue;
                    // Phase 2: shrink the degree bounds for this order and shift to get the smallest relation.
                    for (var degreeA = 0; degreeA <= maxDegreeA; degreeA++)
                        for (var degreeN = 0; degreeN <= maxDegreeN; degreeN++)
                        {
                            var smaller = Attempt(f, order, degreeA, u, v, degreeN);
                            if (smaller is not null) return smaller;
                        }
                }
            // Plain shifted-term certificates carry a boundary proof, so they win at equal order; the forced-denominator certificate is tried next at the same order.
            if (allowExtraDenominator && FindWithFullDenominator(f, order, order, deep: false) is { } gosper) return gosper;
        }
        if (!allowExtraDenominator) return null;
        return FindWithFullDenominator(f, 1, maxOrder, deep: true) ?? FindWithExtraDenominator(f, maxOrder, maxDegreeA, maxDegreeN);
    }

    /// <summary>
    /// Gosper-style tier: the certificate is G = N(n, k)·F(n, k) / D(n, k) where D is the least common multiple of the denominators of F(n+j, k)/F(n, k) for j = 0..order.
    /// That is the denominator the combined sum Σ a_j F(n+j, k) forces, so no shift or single guessed factor is needed; only the numerator degrees grow.
    /// The bounds ramp up because the larger ones are slow; the result is still replayed by the independent certificate verifier.
    /// </summary>
    private static SumRecurrence? FindWithFullDenominator(HypTerm f, int fromOrder, int toOrder, bool deep)
    {
        for (var order = fromOrder; order <= toOrder; order++)
        {
            var denominator = new Dictionary<Form, int>();
            for (var j = 0; j <= order; j++)
                foreach (var (form, e) in f.Ratio(j, 0))
                    if (e < 0) denominator[form] = Math.Max(denominator.GetValueOrDefault(form), -e);
            if (denominator.Count == 0) continue;
            IReadOnlyList<(Form, int)> extra = denominator.OrderBy(kv => kv.Key.A).ThenBy(kv => kv.Key.B).ThenBy(kv => kv.Key.C).Select(kv => (kv.Key, -kv.Value)).ToList();
            foreach (var (degreeA, degreeN) in deep ? new[] { (8, 14) } : new[] { (4, 8), (6, 10) })
            {
                var found = Attempt(f, order, degreeA, 0, 0, degreeN, true, extra);
                if (found is not null) return found;
            }
        }
        return null;
    }

    /// <summary>
    /// Last-resort tier: the certificate may carry one extra linear-form denominator beyond the shifted term (as Gosper certificates often do).
    /// Candidates are the linear forms the term's unit shifts produce, each tried at the largest bounds; the shifts stay within one step to keep the search small.
    /// </summary>
    private static SumRecurrence? FindWithExtraDenominator(HypTerm f, int maxOrder, int maxDegreeA, int maxDegreeN)
    {
        var candidates = new HashSet<Form>();
        foreach (var (du, dv) in new[] { (1, 0), (-1, 0), (0, 1), (0, -1), (2, 0), (0, 2), (1, 1), (1, -1), (-1, 1), (-1, -1) })
            foreach (var form in f.Ratio(du, dv).Keys) { candidates.Add(form); candidates.Add(new Form(form.A, form.B, form.C + 1)); candidates.Add(new Form(form.A, form.B, form.C - 1)); }
        var ordered = candidates.OrderBy(c => c.A).ThenBy(c => c.B).ThenBy(c => c.C).ToList();
        for (var order = 1; order <= maxOrder; order++)
            foreach (var form in ordered)
                foreach (var (u, v) in new[] { (0, 0), (0, 1), (1, 0), (-1, 0), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1) })
                {
                    IReadOnlyList<(Form, int)> extra = [(form, -1)];
                    if (Attempt(f, order, maxDegreeA, u, v, maxDegreeN, true, extra) is null) continue;
                    for (var degreeA = 0; degreeA <= maxDegreeA; degreeA++)
                        for (var degreeN = 0; degreeN <= maxDegreeN; degreeN++)
                        {
                            var smaller = Attempt(f, order, degreeA, u, v, degreeN, true, extra);
                            if (smaller is not null) return smaller;
                        }
                }
        return null;
    }

    internal static SumRecurrence? Attempt(HypTerm f, int order, int degreeA, int u, int v, int degreeN, bool strict = true, IReadOnlyList<(Form Form, int Exponent)>? extra = null)
    {
        var extraNow = new Dictionary<Form, int>();
        var extraNext = new Dictionary<Form, int>();
        foreach (var (form, e) in extra ?? []) { HypTerm.Bump(extraNow, form, e); HypTerm.Bump(extraNext, new Form(form.A, form.B, form.C + form.B), e); }
        var baseRatio = Combine(f.Ratio(u, v), extraNow);
        var terms = new List<Dictionary<Form, int>>();
        for (var j = 0; j <= order; j++) terms.Add(Subtract(f.Ratio(j, 0), baseRatio));
        var s = Subtract(Combine(f.Ratio(u, v + 1), extraNext), baseRatio);
        var one = new Dictionary<Form, int>();
        var all = terms.Append(s).Append(one).ToList();

        var shifts = new Dictionary<Form, int>();
        foreach (var m in all) foreach (var (form, e) in m) shifts[form] = Math.Max(shifts.TryGetValue(form, out var x) ? x : 0, -e);
        Poly2 Polynomial(Dictionary<Form, int> m)
        {
            var p = Poly2.One;
            foreach (var (form, shift) in shifts)
            {
                var exponent = (m.TryGetValue(form, out var e) ? e : 0) + shift;
                if (exponent > 0) p = p.Mul(form.ToPoly().Pow(exponent));
            }
            return p;
        }

        var columns = new List<Poly2>();
        for (var j = 0; j <= order; j++)
        {
            var pj = Polynomial(terms[j]);
            for (var t = 0; t <= degreeA; t++) columns.Add(pj.Mul(Poly2.Monomial(t, 0, Rational.One)));
        }
        var aColumns = columns.Count;
        var ps = Polynomial(s);
        var p1 = Polynomial(one);
        for (var a = 0; a <= degreeN; a++)
            for (var b = 0; a + b <= degreeN; b++)
            {
                var shifted = Poly2.Monomial(a, b, Rational.One).ShiftSecond();
                columns.Add(shifted.Mul(ps).Scale(-Rational.One).Add(Poly2.Monomial(a, b, Rational.One).Mul(p1)));
            }

        var rowIndex = new Dictionary<(int, int), int>();
        foreach (var c in columns) foreach (var (key, _) in c.Terms) if (!rowIndex.ContainsKey(key)) rowIndex[key] = rowIndex.Count;
        var matrix = FieldLinearAlgebra.NewMatrix(rowIndex.Count, columns.Count);
        for (var col = 0; col < columns.Count; col++)
            foreach (var (key, value) in columns[col].Terms) matrix[rowIndex[key], col] = value;
        if (FieldLinearAlgebra.NullityModPrime(matrix) == 0) return null;
        var nullspace = FieldLinearAlgebra.Nullspace(matrix);
        foreach (var vector in nullspace)
        {
            var coefficients = new List<RPoly>();
            for (var j = 0; j <= order; j++) coefficients.Add(new RPoly(Enumerable.Range(0, degreeA + 1).Select(t => vector[j * (degreeA + 1) + t])));
            if (coefficients[^1].IsZero || coefficients[0].IsZero) continue;
            var numerator = Poly2.Const(Rational.Zero);
            var index = aColumns;
            for (var a = 0; a <= degreeN; a++)
                for (var b = 0; a + b <= degreeN; b++)
                    numerator = numerator.Add(Poly2.Monomial(a, b, vector[index++]));
            var proven = extra is null && SupportProof.VanishesAtBothEnds(f, u, v);
            var agrees = DirectCheck(f, coefficients);
            if (strict && !agrees) continue;
            return new(coefficients, numerator, u, v, proven, agrees, extra);
        }
        return null;
    }

    private static Dictionary<Form, int> Combine(Dictionary<Form, int> a, Dictionary<Form, int> b)
    {
        var r = new Dictionary<Form, int>(a);
        foreach (var (f, e) in b) HypTerm.Bump(r, f, e);
        return r;
    }

    private static Dictionary<Form, int> Subtract(Dictionary<Form, int> a, Dictionary<Form, int> b)
    {
        var r = new Dictionary<Form, int>(a);
        foreach (var (f, e) in b) HypTerm.Bump(r, f, -e);
        return r;
    }

    /// <summary>Checks Σ a_j(n)·S(n+j) = 0 against exact direct summation for 0 ≤ n ≤ 30. This catches boundary failures; it is evidence, not the proof.</summary>
    internal static bool DirectCheck(HypTerm f, IReadOnlyList<RPoly> a, int upTo = 30)
    {
        Rational? Sum(long n)
        {
            var total = Rational.Zero;
            for (long k = -2; k <= 4 * n + 6; k++)
            {
                var value = f.Evaluate(n, k);
                if (value is null) continue;
                total += value.Value;
            }
            return total;
        }
        var order = a.Count - 1;
        for (long n = 0; n + order <= upTo; n++)
        {
            var total = Rational.Zero;
            for (var j = 0; j <= order; j++) total += a[j].Evaluate(new Rational(n, 1)) * Sum(n + j)!.Value;
            if (total != Rational.Zero) return false;
        }
        return true;
    }
}

internal static class SupportProof
{
    /// <summary>
    /// Proves that G(n, k) = N·F(n+u, k+v) has finite support in k (the term has a denominator factorial whose argument tends to −∞ as k → +∞ and another as k → −∞),
    /// and that every numerator factorial argument is a nonnegative combination of denominator arguments plus a nonnegative constant, so it is defined on that support.
    /// </summary>
    internal static bool VanishesAtBothEnds(HypTerm f, int u, int v)
    {
        var shifted = f.Factors.Select(x => (Form: new Form(x.Form.A, x.Form.B, x.Form.C + x.Form.A * u + x.Form.B * v), x.Exponent)).ToList();
        var denominators = shifted.Where(x => x.Exponent < 0).Select(x => x.Form).ToList();
        var numerators = shifted.Where(x => x.Exponent > 0).Select(x => x.Form).ToList();
        if (!denominators.Any(d => d.B > 0) || !denominators.Any(d => d.B < 0)) return false;
        return numerators.All(n => IsNonnegativeCombination(n, denominators));
    }

    private static bool IsNonnegativeCombination(Form target, List<Form> basis)
    {
        var count = basis.Count;
        var limit = 4;
        var coefficients = new int[count];
        bool Recurse(int i)
        {
            if (i == count)
            {
                int a = 0, b = 0, c = 0;
                for (var j = 0; j < count; j++) { a += coefficients[j] * basis[j].A; b += coefficients[j] * basis[j].B; c += coefficients[j] * basis[j].C; }
                return a == target.A && b == target.B && target.C - c >= 0;
            }
            for (var m = 0; m <= limit; m++) { coefficients[i] = m; if (Recurse(i + 1)) return true; }
            return false;
        }
        return Recurse(0);
    }
}

/// <summary>The result of integral creative telescoping for g = p(x, t)·exp(φ(x, t)).</summary>
internal sealed record IntegralTelescoping(DOperator Principal, Poly2 CertificateNumerator, bool NaturalBoundaries, string BoundaryNote);

internal static class AlmkvistZeilbergerPolynomialExponential
{
    /// <summary>
    /// Finds Σ a_j(x)·∂ₓ^j g = ∂ₜ(N·e^φ) for g = p·e^φ, with polynomials p, φ, N. Over the whole real line the boundary terms vanish exactly when the top t-term
    /// of φ is a negative constant times an even power of t; otherwise the relation is reported as inhomogeneous.
    /// </summary>
    internal static IntegralTelescoping? Find(Poly2 p, Poly2 phi, int maxOrder = 4, int maxDegreeA = 4, int maxDegreeN = 6)
    {
        var phiX = phi.D1();
        var phiT = phi.D2();
        var derivatives = new List<Poly2> { p };
        for (var j = 1; j <= maxOrder; j++) derivatives.Add(derivatives[^1].D1().Add(derivatives[^1].Mul(phiX)));

        for (var order = 0; order <= maxOrder; order++)
            for (var degreeA = 0; degreeA <= maxDegreeA; degreeA++)
                for (var degreeN = 0; degreeN <= maxDegreeN; degreeN++)
                {
                    var columns = new List<Poly2>();
                    for (var j = 0; j <= order; j++)
                        for (var t = 0; t <= degreeA; t++) columns.Add(derivatives[j].Mul(Poly2.Monomial(t, 0, Rational.One)));
                    var aColumns = columns.Count;
                    for (var a = 0; a <= degreeN; a++)
                        for (var b = 0; a + b <= degreeN; b++)
                        {
                            var m = Poly2.Monomial(a, b, Rational.One);
                            columns.Add(m.D2().Add(m.Mul(phiT)).Scale(-Rational.One));
                        }
                    var rowIndex = new Dictionary<(int, int), int>();
                    foreach (var c in columns) foreach (var (key, _) in c.Terms) if (!rowIndex.ContainsKey(key)) rowIndex[key] = rowIndex.Count;
                    var matrix = FieldLinearAlgebra.NewMatrix(rowIndex.Count, columns.Count);
                    for (var col = 0; col < columns.Count; col++)
                        foreach (var (key, value) in columns[col].Terms) matrix[rowIndex[key], col] = value;
                    foreach (var vector in FieldLinearAlgebra.Nullspace(matrix))
                    {
                        var coefficients = new List<RPoly>();
                        for (var j = 0; j <= order; j++) coefficients.Add(new RPoly(Enumerable.Range(0, degreeA + 1).Select(t => vector[j * (degreeA + 1) + t])));
                        if (coefficients[^1].IsZero) continue;
                        var numerator = Poly2.Const(Rational.Zero);
                        var index = aColumns;
                        for (var a = 0; a <= degreeN; a++)
                            for (var b = 0; a + b <= degreeN; b++) numerator = numerator.Add(Poly2.Monomial(a, b, vector[index++]));
                        var natural = TopTermDecays(phi);
                        return new(DOperator.From(coefficients), numerator, natural,
                            natural ? "The integrand's exponential decays faster than any polynomial in t at ±∞, so the boundary terms of the certificate vanish."
                                    : "Boundary terms are not proven to vanish; the relation is inhomogeneous: P(F) = [N·e^φ] evaluated between the limits.");
                    }
                }
        return null;
    }

    private static bool TopTermDecays(Poly2 phi)
    {
        var top = phi.Terms.Select(k => k.Key.Item2).DefaultIfEmpty(0).Max();
        if (top < 2 || top % 2 != 0) return false;
        var topTerms = phi.Terms.Where(k => k.Key.Item2 == top).ToList();
        return topTerms.Count == 1 && topTerms[0].Key.Item1 == 0 && topTerms[0].Value < Rational.Zero;
    }
}
