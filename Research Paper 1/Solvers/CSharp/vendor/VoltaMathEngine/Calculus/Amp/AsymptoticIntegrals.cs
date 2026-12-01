using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>An asymptotic amplitude multiplying a stated exponential factor, e^{x·Exponent} for Laplace-type or e^{i·x·Exponent} for oscillatory integrals.</summary>
internal sealed record ExponentialAsymptotics(Rational Exponent, bool Oscillatory, AsymptoticExpansion Amplitude);

internal sealed record IntegralAsymptotics(ExponentialAsymptotics? Value, string? Refusal)
{
    internal static IntegralAsymptotics Ok(ExponentialAsymptotics v) => new(v, null);
    internal static IntegralAsymptotics Refuse(string r) => new(null, r);
}

internal enum LaplaceKind
{
    /// <summary>Maximum at an interior point, h'(t0) = 0, h''(t0) &lt; 0.</summary>
    Interior,
    /// <summary>Maximum at the left end of the interval with h' &lt; 0 there (a nonzero-slope endpoint).</summary>
    SlopedEndpoint,
    /// <summary>Maximum at an endpoint with h' = 0 and h'' &lt; 0 (half Gaussian).</summary>
    DegenerateEndpoint,
}

/// <summary>Watson's lemma, Laplace's method (with a certified separation condition) and stationary phase, over exact coefficients.</summary>
internal static class AsymptoticIntegrals
{
    private const string Direction = "x→+∞";

    // ---------------------------------------------------------------- Watson

    /// <summary>
    /// ∫_0^T t^λ (Σ_k a_k t^{kβ}) e^{−x t} dt ~ Σ_k a_k Γ(λ + kβ + 1) x^{−(λ+kβ+1)}. Needs λ &gt; −1, β &gt; 0, and the remainder function must be of at most
    /// exponential growth for the tail to the upper limit to be negligible; the caller states that hypothesis explicitly.
    /// </summary>
    internal static AsymResult Watson(Rational lambda, Rational beta, Rational[] coefficients, bool remainderOfAtMostExponentialGrowth)
    {
        if (lambda <= -Rational.One) return AsymResult.Refuse("unsupported:watson-needs-lambda-greater-than-minus-one");
        if (beta <= Rational.Zero) return AsymResult.Refuse("unsupported:watson-needs-positive-beta");
        if (!remainderOfAtMostExponentialGrowth) return AsymResult.Refuse("unsupported:watson-growth-hypothesis-not-supplied");
        var terms = new List<(AScale, AConst)>();
        for (var k = 0; k < coefficients.Length; k++)
        {
            var arg = lambda + beta * new Rational(k, 1) + Rational.One;
            var gamma = AConst.Gamma(arg);
            if (gamma is null) return AsymResult.Refuse("unsupported:gamma-argument");
            terms.Add((new AScale(-arg, 0), gamma.Multiply(AConst.Of(coefficients[k]))));
        }
        var next = lambda + beta * new Rational(coefficients.Length, 1) + Rational.One;
        return AsymResult.Ok(AsymptoticExpansion.Create(terms, new AScale(-next, 0), RemainderStatus.OProven, Direction, "Watson's lemma"));
    }

    // ---------------------------------------------------------------- Laplace

    /// <summary>
    /// Local expansion of ∫ g(s) e^{x (h(s) − h0)} ds around s = 0, where g and h are given by Taylor coefficients (h[0] is ignored). Exact in coefficients; the
    /// returned amplitude multiplies e^{x h0}, which the caller carries as <see cref="ExponentialAsymptotics.Exponent"/>.
    /// </summary>
    internal static AsymResult LaplaceLocal(Rational[] g, Rational[] h, LaplaceKind kind, int terms)
    {
        if (terms < 1 || terms > 24) return AsymResult.Refuse("unsupported:term-count");
        var length = Math.Max(terms * 2 + 4, 8);
        Rational H(int k) => k < h.Length ? h[k] : Rational.Zero;
        Rational Gc(int k) => k < g.Length ? g[k] : Rational.Zero;
        var gs = Enumerable.Range(0, length).Select(Gc).ToArray();
        if (kind == LaplaceKind.SlopedEndpoint)
        {
            if (!(H(1) < Rational.Zero)) return AsymResult.Refuse("unsupported:sloped-endpoint-needs-negative-slope");
            // τ = −Σ h_k s^k, reversed to s(τ), then ∫_0^∞ g(s(τ)) s'(τ) e^{−xτ} dτ is Watson with λ = 0, β = 1.
            var tau = new Rational[length];
            tau[0] = Rational.Zero;
            for (var k = 1; k < length; k++) tau[k] = -H(k);
            var s = PowerSeriesToolkit.Reversion(tau, length);
            if (s is null) return AsymResult.Refuse("unsupported:reversion");
            var gs2 = PowerSeriesToolkit.Compose(gs, s, length);
            var ds = Derivative(s, length);
            var G = PowerSeriesToolkit.Multiply(gs2, ds, length);
            return Watson(Rational.Zero, Rational.One, G.Take(terms).ToArray(), true);
        }
        if (!(H(1) == Rational.Zero && H(2) < Rational.Zero)) return AsymResult.Refuse("unsupported:quadratic-maximum-needs-h1-zero-h2-negative");
        var c = -H(2);
        var eps = new Rational[length];
        for (var k = 0; k < length; k++) eps[k] = k == 0 ? Rational.Zero : -H(k + 2) / c;
        // v = s (1+ε)^{1/2}; invert to s(v).
        var root = PowerSeriesToolkit.BinomialPower(eps, new Rational(1, 2), length);
        var v = new Rational[length];
        v[0] = Rational.Zero;
        for (var k = 1; k < length; k++) v[k] = root[k - 1];
        var sv = PowerSeriesToolkit.Reversion(v, length);
        if (sv is null) return AsymResult.Refuse("unsupported:reversion");
        var Gv = PowerSeriesToolkit.Multiply(PowerSeriesToolkit.Compose(gs, sv, length), Derivative(sv, length), length);
        var outTerms = new List<(AScale, AConst)>();
        var cInv = AConst.Of(c).Power(new Rational(-1, 2));
        if (cInv is null) return AsymResult.Refuse("unsupported:constant-power");
        if (kind == LaplaceKind.Interior)
        {
            // ∫_{−∞}^{∞} Σ G_j v^j e^{−x c v²} dv = Σ_k G_{2k} Γ(k+1/2) (c x)^{−(k+1/2)}
            for (var k = 0; k < terms; k++)
            {
                var gamma = AConst.Gamma(new Rational(2 * k + 1, 2))!;
                var cPow = AConst.Of(c).Power(new Rational(-(2 * k + 1), 2));
                if (cPow is null) return AsymResult.Refuse("unsupported:constant-power");
                outTerms.Add((new AScale(new Rational(-(2 * k + 1), 2), 0), gamma.Multiply(cPow).Scale(Gv[2 * k])));
            }
            return AsymResult.Ok(AsymptoticExpansion.Create(outTerms, new AScale(new Rational(-(2 * terms + 1), 2), 0), RemainderStatus.OProven, Direction, "Laplace interior"));
        }
        // Degenerate endpoint: ∫_0^∞ Σ G_j v^j e^{−x c v²} dv = Σ_j G_j Γ((j+1)/2)/2 · (c x)^{−(j+1)/2}
        for (var j = 0; j < terms; j++)
        {
            var arg = new Rational(j + 1, 2);
            var gamma = AConst.Gamma(arg)!;
            var cPow = AConst.Of(c).Power(-arg);
            if (cPow is null) return AsymResult.Refuse("unsupported:constant-power");
            outTerms.Add((new AScale(-arg, 0), gamma.Multiply(cPow).Scale(Gv[j] / new Rational(2, 1))));
        }
        return AsymResult.Ok(AsymptoticExpansion.Create(outTerms, new AScale(new Rational(-(terms + 1), 2), 0), RemainderStatus.OProven, Direction, "Laplace degenerate endpoint"));
    }

    private static Rational[] Derivative(Rational[] a, int length)
    {
        var d = new Rational[length];
        for (var i = 0; i < length; i++) d[i] = i + 1 < a.Length ? a[i + 1] * new Rational(i + 1, 1) : Rational.Zero;
        return d;
    }

    /// <summary>A rational function h = P/Q on t ≥ 0 whose denominator has nonnegative coefficients and a positive constant term, so that Q ≥ Q(0) &gt; 0 there.</summary>
    internal sealed record SeparationFunction(RPoly P, RPoly Q)
    {
        internal static SeparationFunction Polynomial(RPoly p) => new(p, RPoly.One);

        internal Rational Value(Rational t) => P.Evaluate(t) / Q.Evaluate(t);

        /// <summary>
        /// A rigorous upper bound for h on [l, r]. For a polynomial h it is the centred Taylor majorant h(m) + Σ_{k≥1} |h^{(k)}(m)/k!| (w/2)^k, which is exact up to
        /// the interval width and so converges quadratically near critical points. A rational h uses the Lipschitz bound h(m) + sup|h'|·w/2.
        /// </summary>
        internal Rational UpperBound(Rational l, Rational r)
        {
            var m = (l + r) / new Rational(2, 1);
            var halfWidth = (r - l) / new Rational(2, 1);
            if (Q.Degree == 0)
            {
                var c = Taylor(P, m);
                var total = c.Length > 0 ? c[0] / Q.Lead : Rational.Zero;
                var power = Rational.One;
                for (var k = 1; k < c.Length; k++)
                {
                    power *= halfWidth;
                    total += (c[k] < Rational.Zero ? -c[k] : c[k]) / (Q.Lead < Rational.Zero ? -Q.Lead : Q.Lead) * power;
                }
                return total;
            }
            return Value(m) + DerivativeBound(r) * halfWidth;
        }

        /// <summary>An upper bound for |h'| on [0, r], r ≥ 0, using absolute-coefficient majorants and Q ≥ Q(0).</summary>
        internal Rational DerivativeBound(Rational r)
        {
            var q0 = Q.Evaluate(Rational.Zero);
            var pAbs = new RPoly(P.Coefficients.Select(c => c < Rational.Zero ? -c : c));
            var qAbs = new RPoly(Q.Coefficients.Select(c => c < Rational.Zero ? -c : c));
            var numerator = pAbs.Derivative().Evaluate(r) * qAbs.Evaluate(r) + pAbs.Evaluate(r) * qAbs.Derivative().Evaluate(r);
            return numerator / (q0 * q0);
        }
    }

    /// <summary>
    /// Certifies sup_{t in [a,b], |t−t0|≥δ} h(t) &lt; h(t0) with exact rational arithmetic and a Lipschitz bound on each subinterval (adaptive bisection, depth capped).
    /// A false result is a refusal to certify, not a proof of failure; for h whose supremum equals h(t0) it can never succeed.
    /// </summary>
    internal static bool CertifySeparation(SeparationFunction h, Rational a, Rational b, Rational t0, Rational delta)
    {
        if (a < Rational.Zero || delta <= Rational.Zero) return false;
        var v0 = h.Value(t0);
        var pieces = new List<(Rational L, Rational R)>();
        if (t0 - delta > a) pieces.Add((a, t0 - delta));
        if (t0 + delta < b) pieces.Add((t0 + delta, b));
        var visited = 0;
        var stack = new Stack<(Rational L, Rational R, int Depth)>(pieces.Select(p => (p.L, p.R, 0)));
        while (stack.Count > 0)
        {
            var (l, r, depth) = stack.Pop();
            if (++visited > 200_000) return false;
            if (h.UpperBound(l, r) < v0) continue;
            if (depth >= 40) return false;
            var m = (l + r) / new Rational(2, 1);
            stack.Push((l, m, depth + 1));
            stack.Push((m, r, depth + 1));
        }
        return true;
    }

    /// <summary>
    /// The separation condition for an unbounded interval [0, ∞): the limit of h at infinity must lie strictly below h(t0). Returns a refusal reason when it
    /// does not (a limit equal to h(t0) is the classic failure: the contribution from infinity is not exponentially smaller), or when the limit is below
    /// h(t0) but this routine has no certified bound for the tail, and null never.
    /// </summary>
    internal static string SeparationAtInfinity(SeparationFunction h, Rational t0)
    {
        var v0 = h.Value(t0);
        Rational limit;
        if (h.P.IsZero) limit = Rational.Zero;
        else if (h.P.Degree < h.Q.Degree) limit = Rational.Zero;
        else if (h.P.Degree == h.Q.Degree) limit = h.P.Lead / h.Q.Lead;
        else return h.P.Lead / h.Q.Lead < Rational.Zero ? "unsupported:infinite-interval-tail-not-certified" : "unsupported:separation-fails-h-unbounded-above";
        return limit >= v0 ? "unsupported:separation-fails-at-infinity" : "unsupported:infinite-interval-tail-not-certified";
    }

    /// <summary>
    /// ∫_a^b g(t) e^{x h(t)} dt for polynomial g and h on a finite interval with the maximum at t0 (interior, or the left/right endpoint). The separation condition
    /// (sup of h over |t−t0| ≥ δ below h(t0)) is certified exactly or the call is refused.
    /// </summary>
    internal static IntegralAsymptotics Laplace(RPoly g, RPoly h, Rational a, Rational b, Rational t0, Rational delta, int terms)
    {
        if (b <= a) return IntegralAsymptotics.Refuse("unsupported:empty-interval");
        if (t0 < a || t0 > b) return IntegralAsymptotics.Refuse("unsupported:maximum-outside-interval");
        // The certifier works on t ≥ 0; shift so the interval starts at 0.
        var shift = a;
        var hz = Shift(h, shift);
        if (!CertifySeparation(SeparationFunction.Polynomial(hz), Rational.Zero, b - a, t0 - a, delta))
            return IntegralAsymptotics.Refuse("unsupported:separation-condition-not-certified");
        var h0 = h.Evaluate(t0);
        var gt = Taylor(g, t0);
        var ht = Taylor(h, t0);
        if (t0 == a || t0 == b)
        {
            if (t0 == b) { gt = Flip(gt); ht = Flip(ht); }
            var order = LeadingOrder(ht);
            if (order >= 3) return PowerMaximum(gt, ht, order, false, terms, h0);
            var kind = ht.Length > 1 && ht[1] != Rational.Zero ? LaplaceKind.SlopedEndpoint : LaplaceKind.DegenerateEndpoint;
            if (kind == LaplaceKind.SlopedEndpoint && !(ht[1] < Rational.Zero)) return IntegralAsymptotics.Refuse("unsupported:h-increases-away-from-the-endpoint");
            var r = LaplaceLocal(gt, ht, kind, terms);
            return r.Value is null ? IntegralAsymptotics.Refuse(r.Refusal!) : IntegralAsymptotics.Ok(new(h0, false, r.Value));
        }
        var interiorOrder = LeadingOrder(ht);
        if (interiorOrder >= 3)
        {
            if (interiorOrder % 2 == 1) return IntegralAsymptotics.Refuse("unsupported:odd-order-critical-point-is-not-a-maximum");
            return PowerMaximum(gt, ht, interiorOrder, true, terms, h0);
        }
        var inner = LaplaceLocal(gt, ht, LaplaceKind.Interior, terms);
        return inner.Value is null ? IntegralAsymptotics.Refuse(inner.Refusal!) : IntegralAsymptotics.Ok(new(h0, false, inner.Value));
    }

    /// <summary>The order p of the first nonzero Taylor coefficient of h beyond the value, or 0 when h is constant.</summary>
    private static int LeadingOrder(Rational[] h)
    {
        for (var k = 1; k < h.Length; k++) if (h[k] != Rational.Zero) return k;
        return 0;
    }

    /// <summary>
    /// A maximum of order p ≥ 3 (h = h0 − c s^p (1 + ε(s)) with c &gt; 0), at an endpoint (s ≥ 0) or, for even p, in the interior. With v = s (1+ε)^{1/p} the integral is
    /// Σ_j G_j ∫ v^j e^{−x c v^p} dv, and ∫_0^∞ v^j e^{−x c v^p} dv = Γ((j+1)/p)/p · (c x)^{−(j+1)/p}. Both sides of an interior point double the even terms and drop the odd ones.
    /// </summary>
    private static IntegralAsymptotics PowerMaximum(Rational[] g, Rational[] h, int p, bool bothSides, int terms, Rational h0)
    {
        if (terms < 1 || terms > 24) return IntegralAsymptotics.Refuse("unsupported:term-count");
        Rational H(int k) => k < h.Length ? h[k] : Rational.Zero;
        if (!(H(p) < Rational.Zero)) return IntegralAsymptotics.Refuse("unsupported:maximum-needs-negative-leading-coefficient");
        var length = Math.Max(terms * 2 + 4, 8) + p;
        var c = -H(p);
        var gs = Enumerable.Range(0, length).Select(k => k < g.Length ? g[k] : Rational.Zero).ToArray();
        var eps = new Rational[length];
        for (var k = 0; k < length; k++) eps[k] = k == 0 ? Rational.Zero : -H(k + p) / c;
        var root = PowerSeriesToolkit.BinomialPower(eps, new Rational(1, p), length);
        var v = new Rational[length];
        v[0] = Rational.Zero;
        for (var k = 1; k < length; k++) v[k] = root[k - 1];
        var sv = PowerSeriesToolkit.Reversion(v, length);
        if (sv is null) return IntegralAsymptotics.Refuse("unsupported:reversion");
        var Gv = PowerSeriesToolkit.Multiply(PowerSeriesToolkit.Compose(gs, sv, length), Derivative(sv, length), length);
        var outTerms = new List<(AScale, AConst)>();
        var j = 0;
        var emitted = 0;
        while (emitted < terms)
        {
            if (bothSides && j % 2 == 1) { j++; continue; }
            var arg = new Rational(j + 1, p);
            var gamma = AConst.Gamma(arg);
            var cPow = AConst.Of(c).Power(-arg);
            if (gamma is null || cPow is null) return IntegralAsymptotics.Refuse("unsupported:constant-power");
            var weight = Gv[j] / new Rational(p, 1) * (bothSides ? new Rational(2, 1) : Rational.One);
            outTerms.Add((new AScale(-arg, 0), gamma.Multiply(cPow).Scale(weight)));
            emitted++;
            j++;
        }
        while (bothSides && j % 2 == 1) j++;
        var remainder = new AScale(-new Rational(j + 1, p), 0);
        var label = bothSides ? $"Laplace interior maximum of order {p}" : $"Laplace endpoint maximum of order {p}";
        return IntegralAsymptotics.Ok(new(h0, false, AsymptoticExpansion.Create(outTerms, remainder, RemainderStatus.OProven, Direction, label)));
    }

    private static RPoly Shift(RPoly p, Rational by)
    {
        // p(t + by) as a polynomial in t.
        var result = RPoly.Zero;
        var x = RPoly.X.Add(RPoly.Const(by));
        var power = RPoly.One;
        for (var k = 0; k <= p.Degree; k++)
        {
            result = result.Add(power.Scale(p[k]));
            power = power.Mul(x);
        }
        return result;
    }

    private static Rational[] Taylor(RPoly p, Rational at)
    {
        var s = Shift(p, at);
        return Enumerable.Range(0, Math.Max(s.Degree + 1, 1)).Select(k => s[k]).ToArray();
    }

    private static Rational[] Flip(Rational[] c) => c.Select((v, k) => k % 2 == 0 ? v : -v).ToArray();

    // ---------------------------------------------------------------- Stationary phase

    /// <summary>The hypotheses behind the error term; each is a stated condition, not something the routine can discover.</summary>
    internal sealed record PhaseHypotheses(bool AmplitudeSmoothWithCompactSupport, bool NoOtherCriticalPointsOrEndpoints);

    /// <summary>
    /// ∫ g(t) e^{i x φ(t)} dt near a stationary point t0 of a polynomial phase. Nondegenerate (φ'' ≠ 0): g(t0)·√(π/(x|p2|))·e^{iπ sgn(p2)/4} with p2 = φ''/2.
    /// Cubic (φ'' = 0, φ''' ≠ 0): g(t0)·Γ(1/3)/(√3 (x|p3|)^{1/3}) with p3 = φ'''/6. Coalescing stationary points are refused. The error is measured against
    /// the amplitude envelope at the stated order; with unchecked hypotheses the claim stays Formal.
    /// </summary>
    internal static IntegralAsymptotics StationaryPhase(RPoly g, RPoly phi, Rational t0, PhaseHypotheses hypotheses)
    {
        var p = Taylor(phi, t0);
        Rational P(int k) => k < p.Length ? p[k] : Rational.Zero;
        if (P(1) != Rational.Zero) return IntegralAsymptotics.Refuse("unsupported:point-is-not-stationary");
        var g0 = g.Evaluate(t0);
        var status = hypotheses.AmplitudeSmoothWithCompactSupport && hypotheses.NoOtherCriticalPointsOrEndpoints ? RemainderStatus.OProven : RemainderStatus.Formal;
        var provenance = status == RemainderStatus.OProven ? "stationary phase (hypotheses declared)" : "stationary phase (hypotheses not declared)";
        if (P(2) != Rational.Zero)
        {
            var p2 = P(2);
            var absP2 = p2 < Rational.Zero ? -p2 : p2;
            var inv = AConst.Of(absP2).Power(new Rational(-1, 2));
            if (inv is null) return IntegralAsymptotics.Refuse("unsupported:constant-power");
            var phase = AConst.Phase(new Rational(p2 < Rational.Zero ? -1 : 1, 4));
            var lead = AConst.SqrtPi.Multiply(inv).Multiply(phase).Scale(g0);
            var amplitude = AsymptoticExpansion.Create([(new AScale(new Rational(-1, 2), 0), lead)], new AScale(new Rational(-3, 2), 0), status, Direction, provenance);
            return IntegralAsymptotics.Ok(new(P(0), true, amplitude));
        }
        if (P(3) == Rational.Zero)
        {
            // Degeneracy of order m ≥ 4: ∫ e^{i x p t^m} dt over the real line is 2Γ(1/m)/m · (x|p|)^{-1/m} times e^{±iπ/2m} (m even, sign of p)
            // or cos(π/2m) (m odd). The leading term is exact; the next-order terms are not derived, so the claim is Formal.
            var m = 4;
            while (m < p.Length && P(m) == Rational.Zero) m++;
            if (m >= p.Length) return IntegralAsymptotics.Refuse("unsupported:phase-is-constant");
            var pm = P(m);
            var absPm = pm < Rational.Zero ? -pm : pm;
            var invM = AConst.Of(absPm).Power(new Rational(-1, m));
            var gammaM = AConst.Gamma(new Rational(1, m));
            if (invM is null || gammaM is null) return IntegralAsymptotics.Refuse("unsupported:constant-power");
            AConst factor;
            if (m % 2 == 0) factor = AConst.Phase(new Rational(pm < Rational.Zero ? -1 : 1, 2 * m));
            else factor = AConst.Phase(new Rational(1, 2 * m)).Add(AConst.Phase(new Rational(-1, 2 * m))).Scale(new Rational(1, 2));
            var higherLead = gammaM.Multiply(invM).Multiply(factor).Scale(g0 * new Rational(2, m));
            var higher = AsymptoticExpansion.Create([(new AScale(new Rational(-1, m), 0), higherLead)], new AScale(new Rational(-2, m), 0), RemainderStatus.Formal, Direction,
                $"stationary phase, degeneracy order {m} (leading term only; next-order terms not derived)");
            return IntegralAsymptotics.Ok(new(P(0), true, higher));
        }
        var p3 = P(3);
        var absP3 = p3 < Rational.Zero ? -p3 : p3;
        var inv3 = AConst.Of(absP3).Power(new Rational(-1, 3));
        var gamma = AConst.Gamma(new Rational(1, 3));
        var sqrt3Inv = AConst.Of(3).Power(new Rational(-1, 2));
        if (inv3 is null || gamma is null || sqrt3Inv is null) return IntegralAsymptotics.Refuse("unsupported:constant-power");
        var cubicLead = gamma.Multiply(sqrt3Inv).Multiply(inv3).Scale(g0);
        var cubic = AsymptoticExpansion.Create([(new AScale(new Rational(-1, 3), 0), cubicLead)], new AScale(new Rational(-2, 3), 0), status, Direction, provenance);
        return IntegralAsymptotics.Ok(new(P(0), true, cubic));
    }

    // ---------------------------------------------------------------- Euler–Maclaurin (capability gated)

    /// <summary>The Bernoulli-number capability Euler–Maclaurin needs. The registered provider is <see cref="RegisteredBernoulliProvider"/> over the exact
    /// <see cref="Numerics.BernoulliNumbers"/>; the numbers are never computed privately here.</summary>
    internal interface IBernoulliProvider
    {
        Rational Bernoulli(int n);
    }

    /// <summary>
    /// The gate for an Euler–Maclaurin expansion of Σ_{k=a}^{n} f(k) (<see cref="AsymptoticSums"/>). It needs exact Bernoulli numbers from a provider. Called
    /// without one, the result is a structured provider-missing diagnostic and nothing is substituted.
    /// </summary>
    internal static string? EulerMaclaurinUnavailable(IBernoulliProvider? provider)
        => provider is null ? "provider-missing:bernoulli-numbers (Euler–Maclaurin is capability-gated)" : null;

    // ---------------------------------------------------------------- Saddle point

    /// <summary>
    /// Saddle-point expansion of ∫_C g(z) e^{x f(z)} dz along a deformation to steepest-descent paths, with a replayed deformation certificate and Stokes-line
    /// reporting (see <see cref="AsymptoticSaddlePoint"/>). Poles of g swept by the deformation add residue terms; see <see cref="SaddlePointPoles"/>.
    /// </summary>
    internal static SaddlePointResult SaddlePoint(SaddlePointProblem problem) => AsymptoticSaddlePoint.Expand(problem);

    /// <summary>The same expansion for a rational amplitude g = numerator/denominator; a denominator with a root puts poles in the integrand, handled as residue terms.</summary>
    internal static SaddlePointResult SaddlePoint(RPoly phase, RPoly numerator, RPoly denominator, ContourEnd start, ContourEnd end, int terms = 1)
        => AsymptoticSaddlePoint.ExpandRational(phase, numerator, denominator, start, end, Rational.Zero, terms);

    /// <summary>
    /// The same expansion for an amplitude s·P/D·∏(z − b_k)^{α_k} (<see cref="SaddleAmplitudeParser"/>). Branch points the deformation sweeps across add cut
    /// terms (see <see cref="SaddlePointBranches"/>); the result then states each cut and is numerical, never certified.
    /// </summary>
    internal static SaddlePointResult SaddlePoint(RPoly phase, SaddleAmplitudeForm amplitude, ContourEnd start, ContourEnd end, int terms = 1)
    {
        if (amplitude.Factors.Count == 0 && amplitude.Scale == Complex.One)
            return SaddlePoint(phase, amplitude.Numerator, amplitude.Denominator, start, end, terms);
        return AsymptoticSaddlePoint.Expand(new SaddlePointProblem(phase, amplitude.Numerator, start, end)
        {
            Terms = terms,
            Denominator = amplitude.Denominator,
            BranchFactors = amplitude.Factors,
            AmplitudeScale = amplitude.Scale,
        });
    }
}
