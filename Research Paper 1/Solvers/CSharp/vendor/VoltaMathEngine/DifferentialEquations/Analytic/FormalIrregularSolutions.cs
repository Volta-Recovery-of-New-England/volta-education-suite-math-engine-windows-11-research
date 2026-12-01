using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>One term c·x^e of the exponent polynomial Q, written in the original variable (e is a positive rational).</summary>
internal sealed record ExponentialTerm(Rational XExponent, QNum Coefficient);

/// <summary>
/// exp(Q)·x^ρ·Σ_k a_k·x^(−k/p) at infinity. The series is formal: it generally diverges and is never presented as a convergent solution.
/// <see cref="Terminating"/> is true only when every computed coefficient beyond a_0 is exactly zero, in which case the series is a finite sum.
/// </summary>
internal sealed record FormalExponentialSolution(
    ImmutableArray<ExponentialTerm> Exponent,
    QNum Rho,
    int Ramification,
    ImmutableArray<QNum> SeriesCoefficients,
    bool Terminating);

internal sealed record PolygonSlope(Rational Slope, int Length);

internal sealed record FormalSolutionsResult(
    bool Succeeded,
    string? Refusal,
    SingularLocation Location,
    Rational? FieldDiscriminant,
    ImmutableArray<FormalExponentialSolution> Solutions,
    ImmutableArray<PolygonSlope> PolygonSlopes,
    bool RoutesAgree,
    bool ResidualVerified,
    AmpStatus Status);

/// <summary>A formal particular solution Σ c_k·x^(−k) of y′ + a·y = b at infinity, in ascending k starting at <see cref="FirstPower"/>.</summary>
internal sealed record FirstOrderFormalSeries(bool Succeeded, string? Refusal, int FirstPower, ImmutableArray<Rational> Coefficients, bool GrowsFactorially, AmpStatus Status);

/// <summary>
/// Formal exponential-series solutions of second-order equations at infinity (or at a finite irregular point after the substitution x → x0 + 1/t).
/// The route is the Riccati equation u′ + u² + f·u + g = 0 for u = y′/y, peeled term by term in s = x^(−1/p) with the ramification index p grown
/// whenever a dominant balance needs a fractional exponent. Each solution is cross-checked against the slopes of the Newton polygon of the
/// operator, and every result is substituted back into the Riccati equation.
/// </summary>
internal static class FormalIrregularSolutions
{
    private const int MaximumRamification = 32;

    internal static FormalSolutionsResult AtPoint(LinearOde ode, Rational x0, int terms)
    {
        var inverted = ode.Compose(new RFunc(new RPoly([Rational.One, x0]), RPoly.X));
        return AtInfinityCore(inverted, SingularLocation.Finite(x0), terms);
    }

    internal static FormalSolutionsResult AtInfinity(LinearOde ode, int terms) => AtInfinityCore(ode, SingularLocation.Infinity, terms);

    private static FormalSolutionsResult Refused(SingularLocation location, string reason) =>
        new(false, reason, location, null, [], [], false, false, AmpStatus.Formal);

    private static FormalSolutionsResult AtInfinityCore(LinearOde ode, SingularLocation location, int terms)
    {
        if (terms < 1) throw new ArgumentOutOfRangeException(nameof(terms));
        if (ode.Order != 2) return Refused(location, "Only second-order equations are handled; the order of this equation is different.");
        var normalized = ode.Normalized();
        var f = normalized.P(1);
        var g = normalized.P(2);
        var field = new QuadraticField();
        var degreeBound = Math.Abs(Math.Max(RationalFunctionTools.DegreeAtInfinity(f), -1000)) + Math.Abs(Math.Max(RationalFunctionTools.DegreeAtInfinity(g), -1000));
        var margin = 12 + 2 * degreeBound;

        var start = new Branch(field, 1, Expand(field, f, 1, terms + margin), Expand(field, g, 1, terms + margin), [], terms);
        List<Branch> finished;
        try
        {
            finished = Solve(start, null, 2, new FailureBox());
        }
        catch (FormalFailure failure)
        {
            return Refused(location, failure.Message);
        }
        if (finished.Count != 2)
            return Refused(location, "The dominant-balance construction did not produce two solutions.");

        var solutions = new List<FormalExponentialSolution>();
        var verified = true;
        foreach (var branch in finished)
        {
            verified &= Verify(field, f, g, branch, terms, margin);
            solutions.Add(Convert(field, branch, terms));
        }
        var slopes = PolygonSlopes(ode);
        var agree = Agrees(slopes, solutions, ode.Order);
        return new(true, null, location, field.D, [.. solutions], slopes, agree, verified, AmpStatus.Formal);
    }

    private sealed class FailureBox { }

    private sealed class FormalFailure(string message) : Exception(message);

    private sealed class Branch(QuadraticField field, int p, LaurentSeries f, LaurentSeries g, Dictionary<int, QNum> u, int tau)
    {
        internal QuadraticField Field { get; } = field;
        internal int P { get; set; } = p;
        internal LaurentSeries F { get; set; } = f;
        internal LaurentSeries G { get; set; } = g;
        internal Dictionary<int, QNum> U { get; set; } = u;
        internal int Tau { get; } = tau;
        internal int Needed => P * Tau + P;

        internal Branch Clone() => new(Field, P, F, G, new Dictionary<int, QNum>(U), Tau);

        internal void Ramify(int factor)
        {
            P *= factor;
            F = F.Ramify(factor);
            G = G.Ramify(factor);
            U = U.ToDictionary(kv => kv.Key * factor, kv => kv.Value);
        }
    }

    private static List<Branch> Solve(Branch branch, int? minimumOrder, int multiplicity, FailureBox box)
    {
        while (true)
        {
            var candidates = Candidates(branch, minimumOrder, out var needsRamification);
            if (needsRamification)
            {
                if (branch.P * 2 > MaximumRamification) throw new FormalFailure("The ramification index exceeds the supported bound.");
                branch.Ramify(2);
                minimumOrder = minimumOrder is null ? null : minimumOrder * 2;
                continue;
            }

            var results = new List<Branch>();
            var covered = 0;
            foreach (var (order, root, count) in candidates)
            {
                covered += count;
                if (order > branch.Needed)
                {
                    for (var i = 0; i < count; i++) results.Add(branch.Clone());
                    continue;
                }
                var next = branch.Clone();
                Peel(next, order, root);
                results.AddRange(Solve(next, order, count, box));
            }
            var remaining = multiplicity - covered;
            if (remaining < 0) throw new FormalFailure("More dominant balances than the multiplicity allows.");
            if (remaining > 0)
            {
                if (branch.G.Valuation is not null || branch.G.Cap < branch.Needed + 2)
                    throw new FormalFailure("A dominant balance required for the remaining solutions was not found (the solution may not be a Puiseux series).");
                for (var i = 0; i < remaining; i++) results.Add(branch.Clone());
            }
            return results;
        }
    }

    /// <summary>Peels u ← u + λ·s^m0: the remainder satisfies the Riccati equation with f + 2λ·s^m0 and g + λ·s^m0·f + λ²·s^(2·m0) − (m0·λ/p)·s^(m0+p).</summary>
    private static void Peel(Branch b, int m0, QNum lambda)
    {
        var field = b.Field;
        var monomial = new LaurentSeries(field, new() { [m0] = lambda }, LaurentSeries.Exact);
        var square = new LaurentSeries(field, new() { [2 * m0] = field.Mul(lambda, lambda) }, LaurentSeries.Exact);
        var derivative = new LaurentSeries(field, new() { [m0 + b.P] = field.Scale(lambda, -new Rational(m0, b.P)) }, LaurentSeries.Exact);
        b.G = b.G.Add(monomial.Multiply(b.F)).Add(square).Add(derivative);
        b.F = b.F.Add(monomial.Scale(QNum.FromRational(new Rational(2, 1))));
        b.U[m0] = b.U.TryGetValue(m0, out var existing) ? field.Add(existing, lambda) : lambda;
    }

    private static List<(int Order, QNum Root, int Count)> Candidates(Branch b, int? minimumOrder, out bool needsRamification)
    {
        needsRamification = false;
        var field = b.Field;
        var ordF = b.F.Valuation;
        var ordG = b.G.Valuation;
        var orders = new List<Rational>();
        if (ordG is { } og) orders.Add(new Rational(og, 2));
        if (ordF is { } of) orders.Add(new Rational(of, 1));
        if (ordF is { } of2 && ordG is { } og2) orders.Add(new Rational(og2 - of2, 1));
        orders.Add(new Rational(b.P, 1));
        var result = new List<(int, QNum, int)>();
        foreach (var m in orders.Distinct())
        {
            if (minimumOrder is { } lowest && m <= new Rational(lowest, 1)) continue;
            if (!m.Denominator.IsOne)
            {
                // Ramify only when this balance is genuine: the terms of the indicial relation at the minimal order must admit a nonzero leading
                // coefficient. Two terms tying is not enough: when both are linear in the coefficient (the derivative and f terms) and their sum is
                // nonzero, the only root is zero, and ramifying would only interleave exact zeros into a series that needs no fractional powers.
                var r1 = m * new Rational(2, 1);
                var r2 = ordF is { } fo ? new Rational(fo, 1) + m : (Rational?)null;
                var r3 = ordG is { } go ? new Rational(go, 1) : (Rational?)null;
                var r4 = m + new Rational(b.P, 1);
                var least = new[] { r1, r2, r3, r4 }.Where(t => t.HasValue).Select(t => t!.Value).Min();
                var fractionalQuadratic = r1 == least ? QNum.One : QNum.Zero;
                var fractionalLinear = QNum.Zero;
                if (r2 == least) fractionalLinear = field.Add(fractionalLinear, b.F.Coefficient(ordF!.Value));
                if (r4 == least) fractionalLinear = field.Add(fractionalLinear, QNum.FromRational(-m / new Rational(b.P, 1)));
                var fractionalConstant = r3 == least ? b.G.Coefficient(ordG!.Value) : QNum.Zero;
                bool genuine;
                try { genuine = NonzeroRoots(field, fractionalQuadratic, fractionalLinear, fractionalConstant).Any(); }
                catch (FormalFailure) { genuine = true; } // a root outside the field is still a balance; the ramified pass reports it
                if (genuine) { needsRamification = true; return []; }
                continue;
            }
            var m0 = (int)m.Numerator;
            if (minimumOrder is { } min && m0 <= min) continue;
            long? Min(params long?[] values) => values.Where(v => v.HasValue).DefaultIfEmpty(null).Min();
            var t1 = 2L * m0;
            long? t2 = ordF is { } a ? a + m0 : null;
            long? t3 = ordG;
            long t4 = m0 + b.P;
            var top = Min(t1, t2, t3, t4)!.Value;
            var quadratic = t1 == top ? QNum.One : QNum.Zero;
            var linear = QNum.Zero;
            if (t2 == top) linear = field.Add(linear, b.F.Coefficient(ordF!.Value));
            if (t4 == top) linear = field.Add(linear, QNum.FromRational(-new Rational(m0, b.P)));
            var constant = t3 == top ? b.G.Coefficient(ordG!.Value) : QNum.Zero;
            foreach (var (root, count) in NonzeroRoots(field, quadratic, linear, constant))
                result.Add((m0, root, count));
        }
        return result;
    }

    private static IEnumerable<(QNum Root, int Count)> NonzeroRoots(QuadraticField field, QNum a, QNum b, QNum c)
    {
        if (!a.IsZero)
        {
            if (c.IsZero)
            {
                if (!b.IsZero) yield return (field.Neg(field.Div(b, a)), 1);
                yield break;
            }
            var discriminant = field.Sub(field.Mul(b, b), field.Scale(field.Mul(a, c), new Rational(4, 1)));
            if (discriminant.IsZero)
            {
                yield return (field.Neg(field.Div(b, field.Scale(a, new Rational(2, 1)))), 2);
                yield break;
            }
            if (!field.TrySqrt(discriminant, out var root))
                throw new FormalFailure("A leading coefficient is a root of a quadratic that needs a second field extension, which is not supported.");
            var twoA = field.Scale(a, new Rational(2, 1));
            yield return (field.Div(field.Add(field.Neg(b), root), twoA), 1);
            yield return (field.Div(field.Sub(field.Neg(b), root), twoA), 1);
            yield break;
        }
        if (!b.IsZero && !c.IsZero) yield return (field.Neg(field.Div(c, b)), 1);
    }

    /// <summary>The Riccati residual u′ + u² + f·u + g, written in s, must vanish far enough that the next term would exceed the requested depth.</summary>
    private static bool Verify(QuadraticField field, RFunc f, RFunc g, Branch branch, int terms, int margin)
    {
        var p = branch.P;
        var fs = Expand(field, f, p, terms + margin);
        var gs = Expand(field, g, p, terms + margin);
        var u = new LaurentSeries(field, branch.U, LaurentSeries.Exact);
        var derivative = new LaurentSeries(field, branch.U.ToDictionary(kv => kv.Key + p, kv => field.Scale(kv.Value, -new Rational(kv.Key, p))), LaurentSeries.Exact);
        var residual = derivative.Add(u.Multiply(u)).Add(fs.Multiply(u)).Add(gs);
        var linear = fs.Add(u.Scale(QNum.FromRational(new Rational(2, 1))));
        var w0 = linear.Valuation ?? 0;
        var bound = branch.Needed + w0;
        if (residual.Cap < bound) return false;
        return residual.Valuation is null || residual.Valuation.Value > bound;
    }

    private static FormalExponentialSolution Convert(QuadraticField field, Branch branch, int terms)
    {
        var p = branch.P;
        var exponent = new List<ExponentialTerm>();
        var rho = QNum.Zero;
        var v = new Dictionary<int, QNum>();
        foreach (var (m, c) in branch.U)
        {
            if (m < p) exponent.Add(new(new Rational(p - m, p), field.Scale(c, new Rational(p, p - m))));
            else if (m == p) rho = c;
            else v[m - p] = field.Scale(c, -new Rational(p, m - p));
        }
        exponent.Sort((x, y) => y.XExponent.CompareTo(x.XExponent));
        var depth = p * terms;
        var a = new QNum[depth + 1];
        a[0] = QNum.One;
        for (var k = 1; k <= depth; k++)
        {
            var sum = QNum.Zero;
            for (var j = 1; j <= k; j++)
                if (v.TryGetValue(j, out var vj)) sum = field.Add(sum, field.Scale(field.Mul(vj, a[k - j]), new Rational(j, 1)));
            a[k] = field.Scale(sum, new Rational(1, k));
        }
        var terminating = a.Skip(1).All(x => x.IsZero);
        return new([.. exponent], rho, p, [.. a], terminating);
    }

    private static LaurentSeries Expand(QuadraticField field, RFunc function, int p, int capZ)
    {
        if (function.IsZero) return LaurentSeries.Zero(field);
        var inverted = function.Compose(new RFunc(RPoly.One, RPoly.X));
        var num = inverted.Num;
        var den = inverted.Den;
        var vn = Valuation(num);
        var vd = Valuation(den);
        var lead = vn - vd;
        var length = capZ - lead + 1;
        var terms = new Dictionary<int, QNum>();
        var q = new Rational[Math.Max(length, 0)];
        for (var k = 0; k < q.Length; k++)
        {
            var sum = vn + k <= num.Degree ? num[vn + k] : Rational.Zero;
            for (var l = 1; l <= k && vd + l <= den.Degree; l++) sum -= den[vd + l] * q[k - l];
            q[k] = sum / den[vd];
            if (q[k] != Rational.Zero) terms[p * (lead + k)] = QNum.FromRational(q[k]);
        }
        return new(field, terms, p * capZ + (p - 1));
    }

    private static int Valuation(RPoly poly)
    {
        var v = 0;
        while (poly[v] == Rational.Zero) v++;
        return v;
    }

    /// <summary>
    /// Newton polygon of the operator written in θ = x·d/dx: the upper convex hull of the points (i, deg N_i), where N_i is the polynomial
    /// coefficient of θ^i after clearing x^n. A hull edge of slope s &gt; 0 and length ℓ means ℓ solutions whose exponent has degree s.
    /// </summary>
    internal static ImmutableArray<PolygonSlope> PolygonSlopes(LinearOde ode)
    {
        var n = ode.Order;
        var (a, _) = ode.ToPolynomial();
        var points = new List<(int I, int D)>();
        for (var i = 0; i <= n; i++)
        {
            var sum = RPoly.Zero;
            for (var j = i; j <= n; j++)
            {
                var stirling = SingularPointClassifier.FallingFactorial(j)[i];
                if (stirling == Rational.Zero || a[j].IsZero) continue;
                var shifted = a[j].Mul(MonomialX(n - j)).Scale(stirling);
                sum = sum.Add(shifted);
            }
            if (!sum.IsZero) points.Add((i, sum.Degree));
        }
        var hull = new List<(int I, int D)>();
        foreach (var point in points)
        {
            while (hull.Count >= 2)
            {
                var (i1, d1) = hull[^2];
                var (i2, d2) = hull[^1];
                // drop the middle point if it lies on or below the chord from hull[^2] to the new point
                var cross = (long)(i2 - i1) * (point.D - d1) - (long)(d2 - d1) * (point.I - i1);
                if (cross >= 0) hull.RemoveAt(hull.Count - 1);
                else break;
            }
            hull.Add(point);
        }
        var slopes = new Dictionary<Rational, int>();
        for (var k = 0; k + 1 < hull.Count; k++)
        {
            var di = hull[k + 1].I - hull[k].I;
            var dd = hull[k + 1].D - hull[k].D;
            var slope = -new Rational(dd, di);
            slopes[slope] = slopes.GetValueOrDefault(slope) + di;
        }
        return [.. slopes.OrderByDescending(kv => kv.Key).Select(kv => new PolygonSlope(kv.Key, kv.Value))];
    }

    private static RPoly MonomialX(int k)
    {
        var c = new Rational[k + 1];
        for (var i = 0; i < k; i++) c[i] = Rational.Zero;
        c[k] = Rational.One;
        return new RPoly(c);
    }

    private static bool Agrees(ImmutableArray<PolygonSlope> slopes, List<FormalExponentialSolution> solutions, int order)
    {
        var degrees = solutions.Select(s => s.Exponent.Length == 0 ? Rational.Zero : s.Exponent[0].XExponent).ToList();
        var positive = slopes.Where(s => s.Slope > Rational.Zero).ToList();
        foreach (var slope in positive)
            if (degrees.Count(d => d == slope.Slope) != slope.Length) return false;
        var exponential = positive.Sum(s => s.Length);
        return degrees.Count(d => d > Rational.Zero) == exponential && solutions.Count == order;
    }

    /// <summary>
    /// The formal particular solution of y′ + a(x)·y = b(x) at infinity when a has a nonzero finite limit, by the iteration y ← (b − y′)/a.
    /// For Euler's equation y′ + y = 1/x the coefficients are k! at x^(−k−1), which grow factorially, so the series diverges.
    /// </summary>
    internal static FirstOrderFormalSeries FirstOrderParticular(RFunc a, RFunc b, int terms)
    {
        if (terms < 1) throw new ArgumentOutOfRangeException(nameof(terms));
        if (a.IsZero || RationalFunctionTools.DegreeAtInfinity(a) != 0)
            return new(false, "The coefficient of y must have a nonzero finite limit at infinity.", 0, [], false, AmpStatus.Formal);
        if (b.IsZero) return new(true, null, 0, [Rational.Zero], false, AmpStatus.Formal);
        var field = new QuadraticField();
        var capZ = terms + 4 + Math.Max(0, -RationalFunctionTools.DegreeAtInfinity(b));
        var aSeries = Expand(field, a, 1, capZ + 2);
        var bSeries = Expand(field, b, 1, capZ + 2);
        var inverse = Invert(field, aSeries, capZ + 2);
        var y = bSeries.Multiply(inverse);
        for (var i = 0; i < capZ + 2; i++)
        {
            var derivative = new LaurentSeries(field, y.Terms.ToDictionary(kv => kv.Key + 1, kv => field.Neg(field.Scale(kv.Value, new Rational(kv.Key, 1)))), y.Cap == LaurentSeries.Exact ? LaurentSeries.Exact : y.Cap + 1);
            y = bSeries.Add(derivative.Scale(QNum.FromRational(-Rational.One))).Multiply(inverse);
        }
        var first = y.Valuation ?? 0;
        var last = first + terms - 1;
        var coefficients = new List<Rational>();
        for (var k = first; k <= last; k++) coefficients.Add(y.Coefficient(k).A);
        var grows = coefficients.Count >= 6 && GrowsFactorially(coefficients);
        return new(true, null, first, [.. coefficients], grows, AmpStatus.Formal);
    }

    private static LaurentSeries Invert(QuadraticField field, LaurentSeries series, int cap)
    {
        var v = series.Valuation!.Value;
        var lead = field.Inverse(series.Coefficient(v));
        var terms = new Dictionary<int, QNum> { [-v] = lead };
        for (var k = 1; k <= cap; k++)
        {
            var sum = QNum.Zero;
            for (var l = 1; l <= k; l++)
                sum = field.Add(sum, field.Mul(series.Coefficient(v + l), terms.TryGetValue(-v + k - l, out var t) ? t : QNum.Zero));
            terms[-v + k] = field.Neg(field.Mul(sum, lead));
        }
        return new(field, terms, -v + cap);
    }

    private static bool GrowsFactorially(List<Rational> c)
    {
        // heuristic: successive absolute ratios keep increasing
        var ratios = new List<double>();
        for (var i = 1; i < c.Count; i++)
        {
            if (c[i - 1] == Rational.Zero) continue;
            var r = (double)(c[i].Numerator * c[i - 1].Denominator) / (double)(c[i].Denominator * c[i - 1].Numerator);
            ratios.Add(Math.Abs(r));
        }
        return ratios.Count >= 4 && ratios.Zip(ratios.Skip(1), (x, y) => y > x).Count(b => b) >= ratios.Count - 2;
    }
}
