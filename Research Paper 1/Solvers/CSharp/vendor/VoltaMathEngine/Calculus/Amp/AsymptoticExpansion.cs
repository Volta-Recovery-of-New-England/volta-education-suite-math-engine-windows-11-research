using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// How far an expansion's remainder claim is justified. Weakest wins under every operation, and an operation keeps <see cref="Bounded"/> only when its
/// result is exact: an explicit bound belongs to the route that proved it and is not carried through arithmetic, so a derived expansion that truncates
/// or combines a bounded but inexact remainder is <see cref="OProven"/>.
/// </summary>
internal enum RemainderStatus
{
    /// <summary>Explicit bound with constants.</summary>
    Bounded = 0,
    /// <summary>The remainder is O(scale) with an unspecified constant, proven from a theorem whose hypotheses were checked.</summary>
    OProven = 1,
    /// <summary>Formal series only; no remainder claim has been proven.</summary>
    Formal = 2,
    /// <summary>Formal and known to diverge (no remainder claim possible beyond the optimal truncation).</summary>
    DivergentFormal = 3,
}

/// <summary>A scale x^a (log x)^b as x tends to the stated infinity. Larger compares as dominant.</summary>
internal readonly record struct AScale(Rational A, int B) : IComparable<AScale>
{
    internal static AScale One => new(Rational.Zero, 0);
    internal AScale Times(AScale o) => new(A + o.A, B + o.B);

    public int CompareTo(AScale other)
    {
        if (A < other.A) return -1;
        if (A > other.A) return 1;
        return B.CompareTo(other.B);
    }

    public static bool operator <(AScale l, AScale r) => l.CompareTo(r) < 0;
    public static bool operator >(AScale l, AScale r) => l.CompareTo(r) > 0;
    public static bool operator <=(AScale l, AScale r) => l.CompareTo(r) <= 0;
    public static bool operator >=(AScale l, AScale r) => l.CompareTo(r) >= 0;
    public override string ToString() => (B == 0 ? "x^" + A : "x^" + A + "*(log x)^" + B);
}

internal sealed record AsymResult(AsymptoticExpansion? Value, string? Refusal)
{
    internal static AsymResult Ok(AsymptoticExpansion v) => new(v, null);
    internal static AsymResult Refuse(string reason) => new(null, reason);
}

/// <summary>
/// Σ c_i · x^{a_i} (log x)^{b_i} + O(remainder) as x → +∞ along a stated direction, with exact coefficients. The object carries its truncation scale,
/// its remainder status and the reason differentiation is or is not justified. It is never an equality: it represents an asymptotic relation only.
/// </summary>
internal sealed class AsymptoticExpansion
{
    private readonly List<(AScale Scale, AConst Coefficient)> _terms;

    internal IReadOnlyList<(AScale Scale, AConst Coefficient)> Terms => _terms;
    internal AScale Remainder { get; }
    internal RemainderStatus Status { get; }
    internal string Direction { get; }
    internal string Provenance { get; }
    internal bool DifferentiationJustified { get; }
    /// <summary>True when the terms equal the function exactly, so the remainder is zero.</summary>
    internal bool Exact { get; }

    private AsymptoticExpansion(List<(AScale, AConst)> terms, AScale remainder, RemainderStatus status, string direction, string provenance, bool diff, bool exact = false)
    {
        // Normalise: drop zero coefficients and anything not strictly above the remainder (it is absorbed by it), sort dominant first.
        var merged = new List<(AScale Scale, AConst Coefficient)>();
        foreach (var (s, c) in terms)
        {
            if (c.IsZero || s <= remainder) continue;
            var idx = merged.FindIndex(t => t.Scale.CompareTo(s) == 0);
            if (idx >= 0)
            {
                var sum = merged[idx].Coefficient.Add(c);
                if (sum.IsZero) merged.RemoveAt(idx); else merged[idx] = (s, sum);
            }
            else merged.Add((s, c));
        }
        merged.Sort((l, r) => r.Scale.CompareTo(l.Scale));
        _terms = merged;
        Remainder = remainder;
        Status = status;
        Direction = direction;
        Provenance = provenance;
        DifferentiationJustified = diff;
        Exact = exact;
    }

    /// <summary>The result of an operation: a bounded status survives only an exact result.</summary>
    private static AsymptoticExpansion Derived(List<(AScale, AConst)> terms, AScale remainder, RemainderStatus status, string direction, string provenance, bool diff, bool exact)
        => new(terms, remainder, status == RemainderStatus.Bounded && !exact ? RemainderStatus.OProven : status, direction, provenance, diff, exact);

    /// <summary>The remainder scale used for an expansion with no remainder.</summary>
    private static readonly AScale NoRemainder = new(new Rational(-1000, 1), 0);

    /// <summary>An expansion as a route proved it. A bounded status with the remainder at x^−1000 means the terms are exact.</summary>
    internal static AsymptoticExpansion Create(IEnumerable<(AScale, AConst)> terms, AScale remainder, RemainderStatus status, string direction, string provenance, bool differentiationJustified = false)
        => new(terms.ToList(), remainder, status, direction, provenance, differentiationJustified, status == RemainderStatus.Bounded && remainder <= NoRemainder);

    /// <summary>The expansion of Σ_{k≥0} c_k x^{-(shift+k)} (one coefficient per integer power of 1/x) with the remainder O(x^{-(shift+c.Length)}).</summary>
    internal static AsymptoticExpansion FromInverseSeries(Rational[] c, int shift, string direction, string provenance, RemainderStatus status, bool differentiationJustified = false)
        => new(c.Select((v, k) => (new AScale(new Rational(-(shift + k), 1), 0), AConst.Of(v))).ToList(), new AScale(new Rational(-(shift + c.Length), 1), 0), status, direction, provenance, differentiationJustified);

    internal static AsymptoticExpansion Constant(AConst c, string direction) => new([(AScale.One, c)], new AScale(new Rational(-1000, 1), 0), RemainderStatus.Bounded, direction, "exact constant", true, true);

    internal static AsymptoticExpansion Identity(string direction) => new([(new AScale(Rational.One, 0), AConst.One)], new AScale(new Rational(-1000, 1), 0), RemainderStatus.Bounded, direction, "x", true, true);

    internal static AsymptoticExpansion LogX(string direction) => new([(new AScale(Rational.Zero, 1), AConst.One)], new AScale(new Rational(-1000, 1), 0), RemainderStatus.Bounded, direction, "log x", true, true);

    internal AsymptoticExpansion WithFloor(AScale floor) => floor <= Remainder ? this
        : Derived(_terms.ToList(), floor, Status, Direction, Provenance, DifferentiationJustified, Exact && _terms.All(t => t.Scale > floor));

    internal AScale? Leading => _terms.Count == 0 ? null : _terms[0].Scale;

    private static RemainderStatus Weakest(RemainderStatus a, RemainderStatus b) => (RemainderStatus)Math.Max((int)a, (int)b);

    private static AScale MinScale(AScale a, AScale b) => a <= b ? a : b;
    private static AScale MaxScale(AScale a, AScale b) => a >= b ? a : b;

    private string? Incompatible(AsymptoticExpansion o) => Direction != o.Direction ? "unsupported:direction-mismatch" : null;

    internal AsymResult Add(AsymptoticExpansion o)
    {
        if (Incompatible(o) is { } r) return AsymResult.Refuse(r);
        return AsymResult.Ok(Derived([.. _terms, .. o._terms], MaxScale(Remainder, o.Remainder), Weakest(Status, o.Status), Direction, Provenance + " + " + o.Provenance, DifferentiationJustified && o.DifferentiationJustified, Exact && o.Exact));
    }

    internal AsymResult Negate() => AsymResult.Ok(new(_terms.Select(t => (t.Scale, t.Coefficient.Negate())).ToList(), Remainder, Status, Direction, Provenance, DifferentiationJustified, Exact));

    internal AsymResult Subtract(AsymptoticExpansion o) => o.Negate().Value!.Let(n => Add(n));

    internal AsymResult ScaleBy(AConst k) => AsymResult.Ok(Derived(_terms.Select(t => (t.Scale, t.Coefficient.Multiply(k))).ToList(), Remainder, Status, Direction, Provenance, DifferentiationJustified, Exact));

    internal AsymResult Multiply(AsymptoticExpansion o)
    {
        if (Incompatible(o) is { } r) return AsymResult.Refuse(r);
        var terms = new List<(AScale, AConst)>();
        foreach (var (s1, c1) in _terms)
            foreach (var (s2, c2) in o._terms)
                terms.Add((s1.Times(s2), c1.Multiply(c2)));
        // Remainder: (A + RA)(B + RB) − AB = A·RB + B·RA + RA·RB, dominated by the largest of those scales.
        var candidates = new List<AScale> { Remainder.Times(o.Remainder) };
        if (o.Leading is { } lo) candidates.Add(lo.Times(Remainder));
        if (Leading is { } l1) candidates.Add(l1.Times(o.Remainder));
        var remainder = candidates.Aggregate(MaxScale);
        return AsymResult.Ok(Derived(terms, remainder, Weakest(Status, o.Status), Direction, "(" + Provenance + ")(" + o.Provenance + ")", DifferentiationJustified && o.DifferentiationJustified, Exact && o.Exact));
    }

    /// <summary>The leading monomial c·x^a·(log x)^b, with b required to be 0 for the operations below that need a pure power.</summary>
    private (AConst Coefficient, AScale Scale)? PurePowerLead => _terms.Count > 0 && _terms[0].Scale.B == 0 ? (_terms[0].Coefficient, _terms[0].Scale) : null;

    /// <summary>The relative correction ε with this = lead·(1 + ε); ε has strictly negative exponents. Requires a single-monomial leading coefficient.</summary>
    private AsymResult? RelativeCorrection(out AConst? leadCoefficient, out AScale leadScale)
    {
        leadCoefficient = null;
        leadScale = AScale.One;
        if (PurePowerLead is not { } lead) return AsymResult.Refuse("unsupported:leading-term-not-a-pure-power");
        leadCoefficient = lead.Coefficient;
        leadScale = lead.Scale;
        var inv = lead.Coefficient.Reciprocal();
        if (inv is null) return AsymResult.Refuse("unsupported:leading-coefficient-is-a-sum");
        var shifted = new List<(AScale, AConst)>();
        foreach (var (s, c) in _terms.Skip(1)) shifted.Add((new AScale(s.A - lead.Scale.A, s.B - lead.Scale.B), c.Multiply(inv)));
        var rel = new AsymptoticExpansion(shifted, new AScale(Remainder.A - lead.Scale.A, Remainder.B - lead.Scale.B), Status, Direction, Provenance, DifferentiationJustified, Exact);
        if (rel.Leading is { } l && l.A >= Rational.Zero && !(l.A == Rational.Zero && l.B < 0)) return AsymResult.Refuse("unsupported:correction-not-small");
        return AsymResult.Ok(rel);
    }

    /// <summary>this^q for rational q: lead^q · (1+ε)^q, with the remainder carried through exactly as ε's remainder scaled by the leading power.</summary>
    internal AsymResult Power(Rational q, AScale floor)
    {
        if (RelativeCorrection(out var lc, out var ls) is { } rc)
        {
            if (rc.Value is null) return rc;
            var eps = rc.Value.WithFloor(new AScale(floor.A - ls.A, floor.B - ls.B));
            if (eps.Remainder.A >= Rational.Zero) return AsymResult.Refuse("unsupported:floor-not-below-leading-term");
            var leadPower = lc!.Power(q);
            if (leadPower is null) return AsymResult.Refuse("unsupported:power-of-leading-coefficient");
            if (ls.B != 0) return AsymResult.Refuse("unsupported:log-power-leading-term");
            var leadScale = new AScale(ls.A * q, 0);
            // (1+ε)^q = Σ binom(q,k) ε^k until the scale of ε^k falls to the remainder.
            var one = Constant(AConst.One, Direction);
            var sum = new List<(AScale, AConst)> { (AScale.One, AConst.One) };
            var epsPower = one;
            var coefficient = Rational.One;
            var remainder = eps.Remainder;
            var terminated = false;
            for (var k = 1; k <= 64; k++)
            {
                var next = epsPower.Multiply(eps);
                if (next.Value is null) return next;
                epsPower = next.Value;
                coefficient = coefficient * (q - new Rational(k - 1, 1)) / new Rational(k, 1);
                terminated = epsPower.Leading is null;
                if (epsPower.Leading is not { } top || top <= eps.Remainder) { remainder = MaxScale(remainder, epsPower.Remainder); break; }
                foreach (var (s, c) in epsPower._terms) sum.Add((s, c.Scale(coefficient)));
                remainder = MaxScale(remainder, epsPower.Remainder);
                if (k == 64) return AsymResult.Refuse("unsupported:binomial-truncation-did-not-converge");
            }
            var series = Derived(sum, remainder, eps.Status, Direction, "(" + Provenance + ")^" + q, false, eps.Exact && terminated);
            var shifted = new AsymptoticExpansion(series._terms.Select(t => (t.Scale.Times(leadScale), t.Coefficient.Multiply(leadPower))).ToList(), new AScale(series.Remainder.A + leadScale.A, series.Remainder.B), series.Status, Direction, series.Provenance, false, series.Exact);
            return AsymResult.Ok(shifted);
        }
        return AsymResult.Refuse("unsupported:power");
    }

    internal AsymResult Reciprocal(AScale floor) => Power(-Rational.One, floor);

    internal AsymResult Divide(AsymptoticExpansion o, AScale floor)
    {
        var inv = o.Reciprocal(new AScale(floor.A - (Leading?.A ?? Rational.Zero), floor.B));
        return inv.Value is null ? inv : Multiply(inv.Value);
    }

    /// <summary>
    /// exp(this). The leading term must be a rational constant (it becomes the factor e^c) plus terms that are strictly smaller than a constant;
    /// terms that grow would require an exponential scale outside this object, so they are refused rather than approximated.
    /// </summary>
    internal AsymResult Exp(AScale floor)
    {
        var constant = Rational.Zero;
        var rest = new List<(AScale, AConst)>();
        foreach (var (s, c) in _terms)
        {
            if (s.CompareTo(AScale.One) == 0)
            {
                if (!c.IsRational) return AsymResult.Refuse("unsupported:exp-of-irrational-constant");
                constant = c.RationalValue;
            }
            else if (s > AScale.One) return AsymResult.Refuse("unsupported:exp-of-growing-argument");
            else rest.Add((s, c));
        }
        if (Remainder >= AScale.One || floor >= AScale.One) return AsymResult.Refuse("unsupported:remainder-not-small");
        var epsFloor = MaxScale(Remainder, floor);
        var eps = Derived(rest, epsFloor, Status, Direction, Provenance, false, Exact && rest.All(t => t.Item1 > epsFloor));
        // exp(ε) = Σ ε^k / k!
        var sum = new List<(AScale, AConst)> { (AScale.One, AConst.One) };
        var power = Constant(AConst.One, Direction);
        var factorial = Rational.One;
        var remainder = eps.Remainder;
        var terminated = false;
        for (var k = 1; k <= 64; k++)
        {
            var next = power.Multiply(eps);
            if (next.Value is null) return next;
            power = next.Value;
            factorial *= new Rational(k, 1);
            terminated = power.Leading is null;
            if (power.Leading is not { } top || top <= eps.Remainder) { remainder = MaxScale(remainder, power.Remainder); break; }
            foreach (var (s, c) in power._terms) sum.Add((s, c.Scale(Rational.One / factorial)));
            remainder = MaxScale(remainder, power.Remainder);
            if (k == 64) return AsymResult.Refuse("unsupported:exp-truncation-did-not-converge");
        }
        var scale = AConst.E(constant);
        return AsymResult.Ok(Derived(sum.Select(t => (t.Item1, t.Item2.Multiply(scale))).ToList(), remainder, eps.Status, Direction, "exp(" + Provenance + ")", false, eps.Exact && terminated));
    }

    /// <summary>log(this) for a leading term c·x^a with c = 1 (any other constant would add log c, which is outside the exact symbol set).</summary>
    internal AsymResult Log(AScale floor)
    {
        if (RelativeCorrection(out var lc, out var ls) is not { } rc) return AsymResult.Refuse("unsupported:log");
        if (rc.Value is null) return rc;
        if (!(lc!.IsRational && lc.RationalValue == Rational.One)) return AsymResult.Refuse("unsupported:log-of-leading-constant");
        var eps = rc.Value.WithFloor(new AScale(floor.A - ls.A, floor.B - ls.B));
        if (eps.Remainder.A >= Rational.Zero) return AsymResult.Refuse("unsupported:floor-not-below-leading-term");
        var sum = new List<(AScale, AConst)>();
        if (ls.A != Rational.Zero) sum.Add((new AScale(Rational.Zero, 1), AConst.Of(ls.A)));
        var power = Constant(AConst.One, Direction);
        var remainder = eps.Remainder;
        var terminated = false;
        for (var k = 1; k <= 64; k++)
        {
            var next = power.Multiply(eps);
            if (next.Value is null) return next;
            power = next.Value;
            terminated = power.Leading is null;
            if (power.Leading is not { } top || top <= eps.Remainder) { remainder = MaxScale(remainder, power.Remainder); break; }
            var sign = k % 2 == 1 ? Rational.One : -Rational.One;
            foreach (var (s, c) in power._terms) sum.Add((s, c.Scale(sign / new Rational(k, 1))));
            remainder = MaxScale(remainder, power.Remainder);
            if (k == 64) return AsymResult.Refuse("unsupported:log-truncation-did-not-converge");
        }
        return AsymResult.Ok(Derived(sum, remainder, eps.Status, Direction, "log(" + Provenance + ")", false, eps.Exact && terminated));
    }

    /// <summary>
    /// ∫_x^∞ f(t) dt. Every exponent, and the remainder, must be strictly below −1 or the tail integral does not converge and the call is refused.
    /// The result's remainder is the integrated remainder scale (exponent raised by one).
    /// </summary>
    internal AsymResult IntegrateTail()
    {
        if (Remainder.A >= new Rational(-1, 1)) return AsymResult.Refuse("unsupported:tail-integral-needs-remainder-below-x^-1");
        var terms = new List<(AScale, AConst)>();
        foreach (var (s, c) in _terms)
        {
            if (s.A >= new Rational(-1, 1)) return AsymResult.Refuse("unsupported:tail-integral-diverges");
            var cexp = s.A + Rational.One; // negative
            // I_b = -x^c L^b / c - (b/c) I_{b-1}
            var coefficient = c;
            var factor = AConst.Of(-Rational.One / cexp);
            var bFactor = Rational.One;
            for (var k = 0; k <= s.B; k++)
            {
                // Coefficient of x^c L^(b-k): (-1/c)·(b!/(b-k)!)·(-1/c)^k ... accumulate multiplicatively.
                terms.Add((new AScale(cexp, s.B - k), coefficient.Multiply(factor).Scale(bFactor)));
                bFactor *= new Rational(s.B - k, 1);
                factor = factor.Multiply(AConst.Of(-Rational.One / cexp));
            }
        }
        return AsymResult.Ok(Derived(terms, new AScale(Remainder.A + Rational.One, Remainder.B), Status, Direction, "∫tail(" + Provenance + ")", DifferentiationJustified, Exact));
    }

    /// <summary>d/dx, valid only when the expansion's provenance justifies term-by-term differentiation (an analytic sector or a derivative expansion proven independently).</summary>
    internal AsymResult Differentiate()
    {
        if (!DifferentiationJustified) return AsymResult.Refuse("unsupported:differentiation-not-justified-by-provenance");
        var terms = new List<(AScale, AConst)>();
        foreach (var (s, c) in _terms)
        {
            if (s.A != Rational.Zero) terms.Add((new AScale(s.A - Rational.One, s.B), c.Scale(s.A)));
            if (s.B > 0) terms.Add((new AScale(s.A - Rational.One, s.B - 1), c.Scale(new Rational(s.B, 1))));
        }
        return AsymResult.Ok(Derived(terms, new AScale(Remainder.A - Rational.One, Remainder.B), Status, Direction, "d(" + Provenance + ")", true, Exact));
    }

    public override string ToString()
    {
        var body = _terms.Count == 0 ? "0" : string.Join(" + ", _terms.Select(t => "(" + t.Coefficient + ")*" + t.Scale));
        return body + " + O(" + Remainder + ") [" + Status + ", " + Direction + "]";
    }
}

internal static class AsymExtensions
{
    internal static R Let<T, R>(this T value, Func<T, R> f) => f(value);
}
