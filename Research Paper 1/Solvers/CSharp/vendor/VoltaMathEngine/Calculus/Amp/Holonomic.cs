using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>A linear differential operator Σ C[k]·∂^k with polynomial coefficients; operators act on the left.</summary>
internal sealed record DOperator(IReadOnlyList<RPoly> C)
{
    internal int Order => C.Count - 1;

    /// <summary>Builds an operator, trims zero leading coefficients, and divides out the common content so coefficients are primitive.</summary>
    internal static DOperator From(IEnumerable<RPoly> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        if (list.Count == 0) throw new ArgumentException("The zero operator has no order.");
        var g = list.Where(c => !c.IsZero).Aggregate((a, b) => RPoly.Gcd(a, b));
        if (g.Degree > 0) list = list.Select(c => c.IsZero ? c : AmpPoly.ExactDivide(c, g)).ToList();
        var denominators = list.SelectMany(c => c.Coefficients).Select(r => r.Denominator).Aggregate(System.Numerics.BigInteger.One, (a, b) => a * b / System.Numerics.BigInteger.GreatestCommonDivisor(a, b));
        list = list.Select(c => c.Scale(new Rational(denominators, System.Numerics.BigInteger.One))).ToList();
        var lead = list[^1].Lead;
        return new(list.Select(c => c.Scale(Rational.One / lead)).ToList());
    }
}

/// <summary>Either a D-finite function or the reason an operation could not return one.</summary>
internal sealed record HolonomicOutcome(DFinite? Value, string? Refusal)
{
    internal static HolonomicOutcome Ok(DFinite v) => new(v, null);
    internal static HolonomicOutcome Fail(string reason) => new(null, reason);
}

/// <summary>
/// A D-finite function stored exactly as an annihilating operator plus initial conditions (the first Order derivatives) at a rational ordinary point.
/// </summary>
internal sealed class DFinite
{
    private readonly List<RFunc[]> _vectors = [];

    internal DFinite(DOperator annihilator, Rational basePoint, IReadOnlyList<Rational> initial)
    {
        Operator = annihilator;
        BasePoint = basePoint;
        Initial = initial;
        if (initial.Count != annihilator.Order) throw new ArgumentException("Initial conditions must have one value per order.");
        if (annihilator.C[^1].Evaluate(basePoint) == Rational.Zero)
            throw new ArgumentException("The base point is singular; generalized initial conditions are required and a plain value vector is rejected.");
        _vectors.Add(Unit(0));
    }

    internal DOperator Operator { get; }
    internal Rational BasePoint { get; }
    internal IReadOnlyList<Rational> Initial { get; }
    internal int Order => Operator.Order;

    private RFunc[] Unit(int i)
    {
        var v = Enumerable.Repeat(RFunc.Zero, Order).ToArray();
        v[i] = RFunc.One;
        return v;
    }

    /// <summary>The vector v with ∂^k f = Σ v[i]·f^(i), for i below the order.</summary>
    internal RFunc[] Vector(int k)
    {
        while (_vectors.Count <= k) _vectors.Add(Differentiate(_vectors[^1]));
        return _vectors[k];
    }

    internal RFunc[] Differentiate(RFunc[] v)
    {
        var r = Order;
        var w = new RFunc[r];
        for (var i = 0; i < r; i++) w[i] = v[i].Derivative() + (i > 0 ? v[i - 1] : RFunc.Zero);
        var top = v[r - 1];
        if (!top.IsZero)
            for (var i = 0; i < r; i++) w[i] = w[i] - top * new RFunc(Operator.C[i], Operator.C[r]);
        return w;
    }

    /// <summary>The exact k-th derivative at the base point.</summary>
    internal Rational Jet(int k)
    {
        var v = Vector(k);
        var total = Rational.Zero;
        for (var i = 0; i < Order; i++)
        {
            if (!v[i].TryEvaluate(BasePoint, out var value)) throw new InvalidOperationException("A derived coefficient is singular at the base point.");
            total += value * Initial[i];
        }
        return total;
    }

    /// <summary>
    /// Taylor coefficients about the base point from the series recurrence of the ODE shifted to the base point, in exact rational arithmetic.
    /// This avoids repeated differentiation of rational-function vectors, whose degrees and coefficients grow quickly, and is used by Taylor; Jet remains the independent route.
    /// </summary>
    internal Rational[] Taylor(int terms)
    {
        var r = Order;
        var shift = new RPoly([BasePoint, Rational.One]);
        var d = new List<RPoly>();
        foreach (var c in Operator.C)
        {
            var acc = RPoly.Zero;
            var power = RPoly.One;
            for (var i = 0; i <= c.Degree; i++) { acc = acc.Add(power.Scale(c[i])); power = power.Mul(shift); }
            d.Add(acc);
        }
        var a = new Rational[Math.Max(terms, r)];
        var factorial = Rational.One;
        for (var i = 0; i < a.Length; i++)
        {
            if (i > 0) factorial *= new Rational(i, 1);
            a[i] = i < r ? Initial[i] / factorial : Rational.Zero;
        }
        for (var n = 0; n + r < a.Length; n++)
        {
            var sum = Rational.Zero;
            for (var k = 0; k <= r; k++)
                for (var j = 0; j <= d[k].Degree; j++)
                {
                    var m = n + k - j;
                    if (m < 0 || (k == r && j == 0) || d[k][j] == Rational.Zero) continue;
                    var falling = Rational.One;
                    for (var t = 0; t < k; t++) falling *= new Rational(m - t, 1);
                    if (m >= a.Length) continue;
                    sum += d[k][j] * falling * a[m];
                }
            var lead = d[r][0] * RisingLead(n + r, r);
            a[n + r] = -sum / lead;
        }
        return a.Take(terms).ToArray();
    }

    private static Rational RisingLead(int m, int k)
    {
        var falling = Rational.One;
        for (var t = 0; t < k; t++) falling *= new Rational(m - t, 1);
        return falling;
    }

    internal Rational[] TaylorByJets(int terms)
    {
        var result = new Rational[terms];
        var factorial = Rational.One;
        for (var k = 0; k < terms; k++)
        {
            if (k > 0) factorial *= new Rational(k, 1);
            result[k] = Jet(k) / factorial;
        }
        return result;
    }
}

internal static class HolonomicClosure
{
    private const string NotClosed = "unsupported:not-closed-under-operation";

    private static HolonomicOutcome Finish(IReadOnlyList<RFunc[]> vectors, RFunc[] dependency, Rational x0, Func<RFunc[], Rational?> evaluate)
    {
        var order = vectors.Count - 1;
        var op = DOperator.From(ClearDenominators(dependency));
        var ordinary = op.C[^1].Evaluate(x0);
        if (ordinary == Rational.Zero) return HolonomicOutcome.Fail("unsupported:singular-base-point-after-closure");
        var initial = new List<Rational>();
        for (var k = 0; k < op.Order; k++)
        {
            var value = evaluate(vectors[k]);
            if (value is null) return HolonomicOutcome.Fail("unsupported:singular-base-point-after-closure");
            initial.Add(value.Value);
        }
        return HolonomicOutcome.Ok(new DFinite(op, x0, initial));
    }

    private static List<RPoly> ClearDenominators(RFunc[] c)
    {
        var lcm = c.Select(e => e.Den).Aggregate(RPoly.One, (a, b) => AmpPoly.ExactDivide(a.Mul(b), RPoly.Gcd(a, b)));
        return c.Select(e => e.Num.Mul(AmpPoly.ExactDivide(lcm, e.Den))).ToList();
    }

    internal static HolonomicOutcome Add(DFinite f, DFinite g)
    {
        if (f.BasePoint != g.BasePoint) return HolonomicOutcome.Fail("unsupported:base-points-differ");
        int r1 = f.Order, r2 = g.Order;
        var finder = new FieldLinearAlgebra.DependencyFinder();
        var vectors = new List<RFunc[]>();
        var current = Pack(f.Vector(0), g.Vector(0));
        RFunc[]? dependency;
        var k = 0;
        while (true)
        {
            vectors.Add(current);
            dependency = finder.Add(current);
            if (dependency is not null) break;
            k++;
            current = Pack(f.Vector(k), g.Vector(k));
        }
        var basis = f.Initial.Concat(g.Initial).ToArray();
        return Finish(vectors, dependency, f.BasePoint, v => Dot(v, basis, f.BasePoint));

        RFunc[] Pack(RFunc[] a, RFunc[] b) => [.. a, .. b];
    }

    internal static HolonomicOutcome Multiply(DFinite f, DFinite g)
    {
        if (f.BasePoint != g.BasePoint) return HolonomicOutcome.Fail("unsupported:base-points-differ");
        if (IsZeroFunction(f) || IsZeroFunction(g)) return Zero(f.BasePoint);
        int r1 = f.Order, r2 = g.Order;
        var finder = new FieldLinearAlgebra.DependencyFinder();
        var vectors = new List<RFunc[]>();
        var current = Enumerable.Repeat(RFunc.Zero, r1 * r2).ToArray();
        current[0] = RFunc.One;
        RFunc[]? dependency;
        while (true)
        {
            vectors.Add(current);
            dependency = finder.Add(current);
            if (dependency is not null) break;
            current = Leibniz(current);
        }
        var basis = new Rational[r1 * r2];
        for (var i = 0; i < r1; i++) for (var j = 0; j < r2; j++) basis[i * r2 + j] = f.Initial[i] * g.Initial[j];
        return Finish(vectors, dependency, f.BasePoint, v => Dot(v, basis, f.BasePoint));

        RFunc[] Leibniz(RFunc[] v)
        {
            var w = Enumerable.Repeat(RFunc.Zero, r1 * r2).ToArray();
            for (var i = 0; i < r1; i++)
                for (var j = 0; j < r2; j++)
                {
                    var c = v[i * r2 + j];
                    if (c.IsZero) continue;
                    w[i * r2 + j] = w[i * r2 + j] + c.Derivative();
                    if (i + 1 < r1) w[(i + 1) * r2 + j] = w[(i + 1) * r2 + j] + c;
                    else for (var t = 0; t < r1; t++) w[t * r2 + j] = w[t * r2 + j] - c * new RFunc(f.Operator.C[t], f.Operator.C[r1]);
                    if (j + 1 < r2) w[i * r2 + j + 1] = w[i * r2 + j + 1] + c;
                    else for (var t = 0; t < r2; t++) w[i * r2 + t] = w[i * r2 + t] - c * new RFunc(g.Operator.C[t], g.Operator.C[r2]);
                }
            return w;
        }
    }

    /// <summary>The identically zero function: all initial conditions at an ordinary point vanish, so the solution is zero.</summary>
    private static bool IsZeroFunction(DFinite f) => f.Initial.All(v => v == Rational.Zero);

    private static HolonomicOutcome Zero(Rational basePoint) =>
        HolonomicOutcome.Ok(new DFinite(DOperator.From([RPoly.Zero, RPoly.One]), basePoint, [Rational.Zero]));

    internal static HolonomicOutcome Derivative(DFinite f)
    {
        if (IsZeroFunction(f)) return Zero(f.BasePoint);
        var finder = new FieldLinearAlgebra.DependencyFinder();
        var vectors = new List<RFunc[]>();
        var k = 1;
        RFunc[]? dependency;
        while (true)
        {
            var v = f.Vector(k);
            vectors.Add(v);
            dependency = finder.Add(v);
            if (dependency is not null) break;
            k++;
        }
        var minimal = DOperator.From(ClearDenominators(dependency));
        if (minimal.C[^1].Evaluate(f.BasePoint) == Rational.Zero)
        {
            // The derivative of a function analytic at the base point is analytic there, so a vanishing leading coefficient is an apparent singularity of the minimal
            // operator. A left multiple of higher order can remove it, and the initial values come from the jets of f itself.
            var removed = RemoveApparentSingularity(minimal, f.BasePoint);
            if (removed is null) return HolonomicOutcome.Fail("unsupported:singular-base-point-after-closure");
            var jets = new List<Rational>();
            for (var j = 0; j < removed.Order; j++) jets.Add(f.Jet(j + 1));
            return HolonomicOutcome.Ok(new DFinite(removed, f.BasePoint, jets));
        }
        return Finish(vectors, dependency, f.BasePoint, v => Dot(v, f.Initial.ToArray(), f.BasePoint));
    }

    /// <summary>
    /// A left multiple (Σ A_j ∂^j)·L whose leading coefficient does not vanish at x0, found by requiring every coefficient of the product to vanish to the order of L's leading
    /// coefficient at x0 (so the common factor divides out). Returns null when no multiple exists inside the bounds.
    /// </summary>
    private static DOperator? RemoveApparentSingularity(DOperator l, Rational x0)
    {
        var lead = l.C[^1];
        var e = 0;
        for (var p = lead; !p.IsZero && p.Evaluate(x0) == Rational.Zero; p = p.Derivative()) e++;
        if (e == 0) return l;
        for (var maxJ = 1; maxJ <= 3; maxJ++)
        {
            // P[j] holds the coefficients of ∂^j∘L.
            var products = new List<List<RPoly>> { l.C.ToList() };
            for (var j = 1; j <= maxJ; j++)
            {
                var prev = products[^1];
                var next = new List<RPoly>();
                for (var i = 0; i <= prev.Count; i++)
                {
                    var below = i > 0 ? prev[i - 1] : RPoly.Zero;
                    var same = i < prev.Count ? prev[i].Derivative() : RPoly.Zero;
                    next.Add(below.Add(same));
                }
                products.Add(next);
            }
            var rowsPerCoefficient = e;
            var coefficientCount = l.Order + maxJ + 1;
            for (var degree = 0; degree <= l.Order + e + 3; degree++)
            {
                var columns = (maxJ + 1) * (degree + 1);
                var matrix = FieldLinearAlgebra.NewMatrix(coefficientCount * rowsPerCoefficient, columns);
                for (var j = 0; j <= maxJ; j++)
                    for (var d = 0; d <= degree; d++)
                    {
                        var column = j * (degree + 1) + d;
                        for (var i = 0; i < products[j].Count; i++)
                        {
                            var term = RPoly.X.Pow(d).Mul(products[j][i]);
                            for (var t = 0; t < rowsPerCoefficient; t++)
                            {
                                matrix[i * rowsPerCoefficient + t, column] = term.Evaluate(x0) / Factorial(t);
                                term = term.Derivative();
                            }
                        }
                    }
                foreach (var solution in FieldLinearAlgebra.Nullspace(matrix))
                {
                    var coefficients = Enumerable.Repeat(RPoly.Zero, coefficientCount).ToArray();
                    for (var j = 0; j <= maxJ; j++)
                    {
                        var a = new RPoly(Enumerable.Range(0, degree + 1).Select(d => solution[j * (degree + 1) + d]));
                        for (var i = 0; i < products[j].Count; i++) coefficients[i] = coefficients[i].Add(a.Mul(products[j][i]));
                    }
                    if (coefficients.All(c => c.IsZero)) continue;
                    DOperator candidate;
                    try { candidate = DOperator.From(coefficients); } catch (ArgumentException) { continue; }
                    if (candidate.C[^1].Evaluate(x0) != Rational.Zero) return candidate;
                }
            }
        }
        return null;
    }

    private static Rational Factorial(int n)
    {
        var f = Rational.One;
        for (var i = 2; i <= n; i++) f *= new Rational(i, 1);
        return f;
    }

    /// <summary>An antiderivative F with F(base point) = constant. The annihilator is L·∂, which annihilates F but need not be minimal.</summary>
    internal static HolonomicOutcome Integral(DFinite f, Rational constant)
    {
        var coefficients = new List<RPoly> { RPoly.Zero };
        coefficients.AddRange(f.Operator.C);
        var op = DOperator.From(coefficients);
        var initial = new List<Rational> { constant };
        for (var k = 0; k < f.Order; k++) initial.Add(f.Jet(k));
        if (op.Order != initial.Count) return HolonomicOutcome.Fail("unsupported:internal-order-mismatch");
        return HolonomicOutcome.Ok(new DFinite(op, f.BasePoint, initial));
    }

    /// <summary>The composition f(a(x)) for a rational function a, with a(newBase) equal to f's base point.</summary>
    internal static HolonomicOutcome ComposeRational(DFinite f, RFunc a, Rational newBase)
    {
        if (!a.TryEvaluate(newBase, out var image) || image != f.BasePoint) return HolonomicOutcome.Fail("unsupported:inner-function-misses-base-point");
        var r = f.Order;
        var aPrime = a.Derivative();
        var coefficients = f.Operator.C.Select(c => new RFunc(c, RPoly.One).Compose(a)).ToArray();
        var finder = new FieldLinearAlgebra.DependencyFinder();
        var vectors = new List<RFunc[]>();
        var current = Enumerable.Repeat(RFunc.Zero, r).ToArray();
        current[0] = RFunc.One;
        RFunc[]? dependency;
        while (true)
        {
            vectors.Add(current);
            dependency = finder.Add(current);
            if (dependency is not null) break;
            var w = new RFunc[r];
            for (var i = 0; i < r; i++) w[i] = current[i].Derivative() + (i > 0 ? current[i - 1] * aPrime : RFunc.Zero);
            var top = current[r - 1] * aPrime;
            if (!top.IsZero)
            {
                if (coefficients[r].IsZero) return HolonomicOutcome.Fail("unsupported:inner-function-hits-singularity");
                for (var i = 0; i < r; i++) w[i] = w[i] - top * (coefficients[i] / coefficients[r]);
            }
            current = w;
        }
        return Finish(vectors, dependency, newBase, v => Dot(v, f.Initial.ToArray(), newBase));
    }

    /// <summary>Reciprocals and quotients of D-finite functions are not D-finite in general (1/cos x, tan x).</summary>
    internal static HolonomicOutcome Reciprocal(DFinite f) => HolonomicOutcome.Fail(NotClosed);
    internal static HolonomicOutcome Quotient(DFinite f, DFinite g) => HolonomicOutcome.Fail(NotClosed);
    /// <summary>Composition with a non-algebraic D-finite function (for example sin∘exp) is not D-finite.</summary>
    internal static HolonomicOutcome ComposeNonAlgebraic(DFinite outer, DFinite inner) => HolonomicOutcome.Fail(NotClosed);

    private static Rational? Dot(RFunc[] v, Rational[] basis, Rational x0)
    {
        var total = Rational.Zero;
        for (var i = 0; i < v.Length; i++)
        {
            if (!v[i].TryEvaluate(x0, out var value)) return null;
            total += value * basis[i];
        }
        return total;
    }
}

/// <summary>A P-recursive recurrence Σ_{i=0..R} P[i](n)·a(n+i) = 0 for the Taylor coefficients at 0.</summary>
internal sealed record PRecursive(IReadOnlyList<RPoly> P)
{
    internal int Order => P.Count - 1;
}

internal static class HolonomicSequences
{
    /// <summary>Converts an annihilating operator (expanded about x = 0) into the recurrence its Taylor coefficients satisfy.</summary>
    internal static PRecursive ToRecurrence(DOperator op)
    {
        var byShift = new Dictionary<int, RPoly>();
        for (var k = 0; k <= op.Order; k++)
        {
            var coefficient = op.C[k];
            for (var j = 0; j <= coefficient.Degree; j++)
            {
                if (coefficient[j] == Rational.Zero) continue;
                // x^j ∂^k x^(m+k-j+... ) contributes c_kj · (m+s)^(falling k) · a_(m+s) to the coefficient of x^m, with s = k − j.
                var s = k - j;
                var falling = RPoly.One;
                for (var t = 0; t < k; t++) falling = falling.Mul(new RPoly([new Rational(s - t, 1), Rational.One]));
                var term = falling.Scale(coefficient[j]);
                byShift[s] = byShift.TryGetValue(s, out var existing) ? existing.Add(term) : term;
            }
        }
        var low = byShift.Keys.Min();
        var high = byShift.Keys.Max();
        var list = new List<RPoly>();
        for (var s = low; s <= high; s++)
        {
            var p = byShift.TryGetValue(s, out var q) ? q : RPoly.Zero;
            // Re-index n = m + low so the lowest shift sits at i = 0.
            list.Add(Translate(p, low));
        }
        return new(list);
    }

    /// <summary>The polynomial p(m) rewritten in n where m = n − offset.</summary>
    private static RPoly Translate(RPoly p, int offset)
    {
        var result = RPoly.Zero;
        var shifted = new RPoly([new Rational(-offset, 1), Rational.One]);
        var power = RPoly.One;
        for (var k = 0; k <= p.Degree; k++)
        {
            result = result.Add(power.Scale(p[k]));
            power = power.Mul(shifted);
        }
        return result;
    }

    /// <summary>The first terms of the sequence from a recurrence and its initial values, solving each step exactly; returns null if a leading coefficient vanishes.</summary>
    internal static Rational[]? Terms(PRecursive recurrence, IReadOnlyList<Rational> initial, int count)
    {
        var a = new Rational[count];
        for (var i = 0; i < Math.Min(initial.Count, count); i++) a[i] = initial[i];
        for (var n = 0; n + recurrence.Order < count; n++)
        {
            var target = n + recurrence.Order;
            if (target < initial.Count) continue;
            var lead = recurrence.P[^1].Evaluate(new Rational(n, 1));
            if (lead == Rational.Zero) return null;
            var sum = Rational.Zero;
            for (var i = 0; i < recurrence.Order; i++) sum += recurrence.P[i].Evaluate(new Rational(n, 1)) * a[n + i];
            a[target] = -sum / lead;
        }
        return a;
    }
}
