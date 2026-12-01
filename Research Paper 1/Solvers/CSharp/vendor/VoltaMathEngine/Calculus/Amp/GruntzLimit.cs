using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

internal enum LimitStatus { Proven, Conditional, Defer, DomainFailure, ResourceLimited }

internal enum LimitValueKind { Finite, PositiveInfinity, NegativeInfinity, None }

/// <summary>The outcome of a limit at +∞. <see cref="Decisions"/> is the replayable record of every comparison, rewriting and leading-term decision.</summary>
internal sealed record LimitResult(
    LimitStatus Status,
    LimitValueKind Kind,
    XL? Value,
    IReadOnlyList<string> Unresolved,
    IReadOnlyList<string> Decisions,
    AmpStatus Evidence,
    string? Message);

internal sealed class GruntzStop(LimitStatus status, string message, string? unresolved = null) : Exception(message)
{
    internal LimitStatus Status { get; } = status;
    internal string? Unresolved { get; } = unresolved;
}

internal sealed class GruntzNeedDeeper : Exception;

/// <summary>An exponent of w: an exact constant expression with a floating approximation used only to order terms.</summary>
internal sealed class Ex
{
    internal Ex(XL value)
    {
        Value = value;
        Key = value is XConst c ? c.Value.ToString() : Canon.From(value).ToString();
        Approx = ConstantEvaluator.Evaluate(value);
    }

    internal XL Value { get; }
    internal string Key { get; }
    internal double Approx { get; }
    internal bool IsRational => Value is XConst;
    internal static Ex Of(Rational r) => new(XB.C(r));
    internal Ex Add(Ex other) => new(XB.Add(Value, other.Value));
    internal Ex Neg() => new(XB.Neg(Value));
    internal Ex Scale(Rational r) => new(XB.Mul(XB.C(r), Value));
    internal bool IsZeroKey => Key == "0";

    internal static int Compare(Ex a, Ex b)
    {
        if (a.Key == b.Key) return 0;
        var d = a.Approx - b.Approx;
        if (Math.Abs(d) < 1e-9) throw new GruntzStop(LimitStatus.Conditional, "Two exponents could not be ordered.", $"{a.Value.Key} versus {b.Value.Key}");
        return d < 0 ? -1 : 1;
    }
}

internal static class ConstantEvaluator
{
    internal static double Evaluate(XL e) => e switch
    {
        XConst c => c.Value.ToDouble(),
        XAdd a => a.Terms.Sum(Evaluate),
        XMul m => m.Factors.Aggregate(1.0, (acc, f) => acc * Evaluate(f)),
        XPow p => Math.Pow(Evaluate(p.Base), p.Exponent.ToDouble()),
        XExp x => Math.Exp(Evaluate(x.Arg)),
        XLog l => Math.Log(Evaluate(l.Arg)),
        _ => throw new GruntzStop(LimitStatus.ResourceLimited, "A non-constant expression reached a constant evaluation."),
    };
}

/// <summary>A truncated generalized power series Σ c_k·w^{e_k} in w → 0+, exact up to (not including) <see cref="Bound"/>; coefficients are expressions free of w.</summary>
internal sealed class WSeries
{
    internal readonly List<(Ex E, XL C)> Terms = [];
    internal Ex? Bound; // null means exact

    internal static WSeries Single(Ex e, XL c) { var s = new WSeries(); s.Terms.Add((e, c)); return s; }

    internal double LowestApprox => Terms.Count > 0 ? Terms[0].E.Approx : Bound?.Approx ?? double.PositiveInfinity;

    internal void Insert(Ex e, XL c)
    {
        var index = Terms.FindIndex(t => t.E.Key == e.Key);
        if (index >= 0)
        {
            var sum = XB.Add(Terms[index].C, c);
            if (sum is XConst z && z.Value == Rational.Zero) Terms.RemoveAt(index); else Terms[index] = (Terms[index].E, sum);
            return;
        }
        if (c is XConst k && k.Value == Rational.Zero) return;
        var pos = Terms.FindIndex(t => Ex.Compare(e, t.E) < 0);
        if (pos < 0) Terms.Add((e, c)); else Terms.Insert(pos, (e, c));
    }

    internal void TruncateTo(Ex? cap)
    {
        if (cap is null) return;
        if (Bound is null || Ex.Compare(cap, Bound) < 0) Bound = cap;
        Terms.RemoveAll(t => Ex.Compare(t.E, Bound!) >= 0);
    }
}

/// <summary>
/// Gruntz's most-rapidly-varying-subexpression algorithm for lim x→+∞ of an exp-log expression, with exact constants, a replayable decision record,
/// and zero tests that are exact in the zero direction only. Where a needed zero test cannot be settled the result is conditional and names the constant.
/// </summary>
internal sealed class GruntzEngine
{
    private readonly List<string> _decisions = [];
    private readonly List<string> _unresolved = [];
    private AmpStatus _evidence = AmpStatus.Exact;
    private int _depth;
    private int _work;
    private const int MaxDepth = 40;
    private const int MaxWork = 400_000;
    private static readonly double[] Caps = [3, 7, 15, 31];
    private double _cap = Caps[0];

    private readonly record struct Lim(int Kind, XL? Value);

    internal static LimitResult Compute(XL e)
    {
        var engine = new GruntzEngine();
        try
        {
            engine.CheckDomain(e);
            var lim = engine.Limit(e);
            var kind = lim.Kind == 0 ? LimitValueKind.Finite : lim.Kind > 0 ? LimitValueKind.PositiveInfinity : LimitValueKind.NegativeInfinity;
            var status = engine._unresolved.Count > 0 ? LimitStatus.Conditional : LimitStatus.Proven;
            return new(status, kind, lim.Value, engine._unresolved, engine._decisions, engine._evidence, null);
        }
        catch (GruntzStop stop)
        {
            if (stop.Unresolved is not null) engine._unresolved.Add(stop.Unresolved);
            return new(stop.Status, LimitValueKind.None, null, engine._unresolved, engine._decisions, engine._evidence, stop.Message);
        }
    }

    private void Note(string text) => _decisions.Add(new string(' ', _depth) + text);

    private void Spend()
    {
        if (++_work > MaxWork) throw new GruntzStop(LimitStatus.ResourceLimited, "The work budget was exhausted.");
    }

    // ---- domain ----

    private void CheckDomain(XL e)
    {
        switch (e)
        {
            case XAdd a: foreach (var t in a.Terms) CheckDomain(t); break;
            case XMul m: foreach (var t in m.Factors) CheckDomain(t); break;
            case XPow p:
                CheckDomain(p.Base);
                if (p.Exponent.Denominator != BigInteger.One) RequirePositive(p.Base, "real power base");
                break;
            case XExp x: CheckDomain(x.Arg); break;
            case XLog l:
                CheckDomain(l.Arg);
                RequirePositive(l.Arg, "logarithm argument");
                break;
        }
    }

    private void RequirePositive(XL e, string what)
    {
        if (!XB.HasX(e))
        {
            if (SignConstant(e) <= 0) throw new GruntzStop(LimitStatus.DomainFailure, $"A {what} is not positive.");
            return;
        }
        var sign = Sign(e);
        if (sign <= 0) throw new GruntzStop(LimitStatus.DomainFailure, $"A {what} is not eventually positive.");
    }

    // ---- constants and signs ----

    private int SignConstant(XL c)
    {
        var canon = Canon.From(c);
        if (canon.IsZero) return 0;
        if (canon.TryExactSign(out var exact)) return exact;
        // A constant outside the canonical form is decided by numeric evaluation, which caps the evidence at Numerical (and refuses when it is within 1e-9 of zero).
        var v = ConstantEvaluator.Evaluate(c);
        if (double.IsNaN(v) || Math.Abs(v) < 1e-9) throw new GruntzStop(LimitStatus.Conditional, "A constant is numerically indistinguishable from zero.", c.Key);
        _evidence = AmpStatusRules.Weakest(_evidence, AmpStatus.Numerical);
        Note($"sign of constant {c.Key} decided numerically as {(v > 0 ? "+" : "-")}");
        return v > 0 ? 1 : -1;
    }

    /// <summary>Classifies an x-dependent coefficient as provably zero, provably nonzero, or unresolved (which stops with a conditional result).</summary>
    private bool ProvablyZero(XL c)
    {
        if (c is XConst k) return k.Value == Rational.Zero;
        var canon = Canon.From(c);
        if (canon.IsZero) return true;
        if (canon.HasOpaque)
        {
            // A coefficient whose canonical form is not decidable is still provably not identically zero when its own limit is nonzero.
            if (XB.HasX(c) && _depth < MaxDepth - 4)
            {
                var lim = Limit(c);
                if (lim.Kind != 0) { Note($"coefficient {c.Key} is nonzero: its limit is infinite"); return false; }
                if (lim.Value is not null && SignConstant(lim.Value) != 0) { Note($"coefficient {c.Key} is nonzero: its limit is nonzero"); return false; }
            }
            // A pure constant is classified by its numeric sign (labelled Numerical); it stops as conditional only when it is indistinguishable from zero.
            if (!XB.HasX(c))
            {
                var numeric = ConstantEvaluator.Evaluate(c);
                if (double.IsNaN(numeric) || Math.Abs(numeric) < 1e-9) throw new GruntzStop(LimitStatus.Conditional, "A constant coefficient is numerically indistinguishable from zero.", c.Key);
                _evidence = AmpStatusRules.Weakest(_evidence, AmpStatus.Numerical);
                Note($"constant coefficient {c.Key} is nonzero by numeric evaluation ({numeric})");
                return false;
            }
            throw new GruntzStop(LimitStatus.Conditional, "A coefficient could not be proven zero or nonzero.", c.Key);
        }
        if (canon.TermCount > 1 && !NonzeroByItsLimit(c)) _evidence = AmpStatusRules.Weakest(_evidence, AmpStatus.Formal);
        return false;
    }

    /// <summary>
    /// A sum whose canonical form does not vanish is nonzero only formally, since the canonical form is not proven to be a normal form. It is
    /// proven nonzero when its own limit is infinite or a nonzero constant: a function with a nonzero limit is not identically zero. A failed
    /// attempt leaves the evidence and the decision list as they were.
    /// </summary>
    private bool NonzeroByItsLimit(XL c)
    {
        if (!XB.HasX(c) || _depth >= MaxDepth - 4) return false;
        var evidence = _evidence;
        var decisions = _decisions.Count;
        try
        {
            var lim = Limit(c);
            if (lim.Kind != 0) { Note($"coefficient {c.Key} is nonzero: its limit is infinite"); return true; }
            if (lim.Value is not null && SignConstant(lim.Value) != 0) { Note($"coefficient {c.Key} is nonzero: its limit is nonzero"); return true; }
        }
        catch (GruntzStop)
        {
        }
        _evidence = evidence;
        _decisions.RemoveRange(decisions, _decisions.Count - decisions);
        return false;
    }

    private int Sign(XL e)
    {
        Spend();
        if (!XB.HasX(e)) return SignConstant(e);
        switch (e)
        {
            case XVar: return 1;
            case XExp: return 1;
            case XMul m:
            {
                var s = 1;
                foreach (var f in m.Factors) s *= Sign(f);
                return s;
            }
            case XPow p:
            {
                var s = Sign(p.Base);
                if (s > 0) return 1;
                if (p.Exponent.Denominator != BigInteger.One) throw new GruntzStop(LimitStatus.DomainFailure, "A real power has a negative base.");
                return (p.Exponent.Numerator % 2 == 0) ? 1 : -1;
            }
        }
        var (c0, _) = LeadTerm(e);
        return Sign(c0);
    }

    // ---- limit ----

    private Lim Limit(XL e)
    {
        Spend();
        if (++_depth > MaxDepth) throw new GruntzStop(LimitStatus.ResourceLimited, "The recursion depth limit was reached.");
        try
        {
            if (!XB.HasX(e)) return new(0, e);
            if (e is XVar) return new(1, null);
            var (c0, e0) = LeadTerm(e);
            var s = SignConstant(e0.Value);
            Note($"leading term exponent {e0.Value.Key} (sign {s})");
            if (s > 0) return new(0, XB.Zero);
            if (s < 0) return new(Sign(c0), null);
            return Limit(c0);
        }
        finally { _depth--; }
    }

    // ---- most rapidly varying set ----

    private List<XL> Mrv(XL e)
    {
        Spend();
        switch (e)
        {
            case XConst: return [];
            case XVar: return [XB.X];
            case XAdd a: return a.Terms.Select(Mrv).Aggregate(MaxSet);
            case XMul m: return m.Factors.Select(Mrv).Aggregate(MaxSet);
            case XPow p: return Mrv(p.Base);
            case XLog l: return Mrv(l.Arg);
            case XExp x:
            {
                if (!XB.HasX(x.Arg)) return [];
                var inner = Mrv(x.Arg);
                var lim = Limit(x.Arg);
                return lim.Kind != 0 ? MaxSet(inner, [e]) : inner;
            }
        }
        throw new GruntzStop(LimitStatus.ResourceLimited, "Unexpected node in the most rapidly varying set.");
    }

    private List<XL> MaxSet(List<XL> f, List<XL> g)
    {
        if (f.Count == 0) return g;
        if (g.Count == 0) return f;
        var la = LogOf(f[0]);
        var lb = LogOf(g[0]);
        if (f[0].Key == g[0].Key) { var merged = new List<XL>(f); foreach (var t in g) if (merged.All(u => u.Key != t.Key)) merged.Add(t); return merged; }
        var c = Limit(XB.Div(la, lb));
        if (c.Kind == 0 && c.Value is not null && SignConstantZero(c.Value)) { Note($"compare {f[0].Key} < {g[0].Key}"); return g; }
        if (c.Kind != 0) { Note($"compare {f[0].Key} > {g[0].Key}"); return f; }
        Note($"compare {f[0].Key} ~ {g[0].Key}");
        var union = new List<XL>(f);
        foreach (var t in g) if (union.All(u => u.Key != t.Key)) union.Add(t);
        return union;
    }

    private bool SignConstantZero(XL c) => Canon.From(c).IsZero;

    private static XL LogOf(XL e) => e is XExp x ? x.Arg : XB.Log(e);

    // ---- leading term via rewriting and series ----

    private (XL Coefficient, Ex Exponent) LeadTerm(XL e)
    {
        Spend();
        var omega = Mrv(e);
        if (omega.Count == 0) return (e, Ex.Of(Rational.Zero));
        if (omega.Any(o => o is XVar))
        {
            Note("move up: x -> exp(x)");
            e = XB.Substitute(e, n => n is XVar ? XB.Exp(XB.X) : null);
            // The set is not recomputed after the shift (that would compare x with exp(-x) again and loop): the class is exactly {exp(r*x)}.
            omega = [XB.Exp(XB.X)];
            CollectLinearExps(e, omega);
        }
        var g = (XExp)omega.OrderBy(o => o.Key.Length).ThenBy(o => o.Key, StringComparer.Ordinal).First();
        var h = g.Arg;
        var limH = Limit(h);
        var sigma = limH.Kind > 0 ? 1 : -1;
        var logW = XB.Mul(XB.C(-sigma), h);
        var replacements = new Dictionary<string, (XL Residual, XL W)>();
        foreach (var o in omega)
        {
            if (o is not XExp ox) throw new GruntzStop(LimitStatus.ResourceLimited, "A non-exponential element reached the rewrite.");
            var ratio = Limit(XB.Div(ox.Arg, h));
            if (ratio.Kind != 0 || ratio.Value is null) throw new GruntzStop(LimitStatus.ResourceLimited, "Elements of one class had an infinite ratio.");
            var c = ratio.Value;
            replacements[o.Key] = (XB.Sub(ox.Arg, XB.Mul(c, h)), new XWPow(XB.Mul(XB.C(-sigma), c)));
        }
        Note($"rewrite in w = exp({logW.Key}) over {omega.Count} element(s)");
        XL Rewrite(XL t, int guard) => XB.Substitute(t, n =>
        {
            if (n is not XExp || !replacements.TryGetValue(n.Key, out var r)) return null;
            if (guard > 6) throw new GruntzStop(LimitStatus.ResourceLimited, "The rewrite of residual exponentials did not settle.");
            // The residual of an element is re-expressed in w; the base element itself has residual 0.
            return XB.Mul(XB.Exp(Rewrite(r.Residual, guard + 1)), r.W);
        });
        var f = Rewrite(e, 0);

        foreach (var cap in Caps)
        {
            _cap = cap;
            try
            {
                var series = BuildSeries(f, logW);
                var leading = Leading(series);
                Note($"series leading exponent {leading.E.Value.Key}");
                return (leading.C, leading.E);
            }
            catch (GruntzNeedDeeper) { Note($"deepen series cap beyond {cap}"); }
        }
        throw new GruntzStop(LimitStatus.ResourceLimited, "The series order budget was exhausted before a leading term was found.");
    }

    private static void CollectLinearExps(XL e, List<XL> into)
    {
        switch (e)
        {
            case XExp x when x.Arg is XVar || (x.Arg is XMul { Factors: [XConst, XVar] }):
                if (into.All(o => o.Key != e.Key)) into.Add(e);
                break;
            case XExp x: CollectLinearExps(x.Arg, into); break;
            case XAdd a: foreach (var t in a.Terms) CollectLinearExps(t, into); break;
            case XMul m: foreach (var t in m.Factors) CollectLinearExps(t, into); break;
            case XPow p: CollectLinearExps(p.Base, into); break;
            case XLog l: CollectLinearExps(l.Arg, into); break;
        }
    }

    private (Ex E, XL C) Leading(WSeries s)
    {
        foreach (var (e, c) in s.Terms.ToList())
        {
            if (s.Bound is not null && Ex.Compare(e, s.Bound) >= 0) break;
            if (ProvablyZero(c)) { Note($"coefficient at exponent {e.Value.Key} is exactly zero"); continue; }
            return (e, c);
        }
        throw new GruntzNeedDeeper();
    }

    // ---- series construction ----

    private WSeries BuildSeries(XL e, XL logW)
    {
        Spend();
        if (!XB.HasW(e)) return WSeries.Single(Ex.Of(Rational.Zero), e);
        switch (e)
        {
            case XWPow w: return WSeries.Single(new Ex(w.Exponent), XB.One);
            case XAdd a:
            {
                var result = new WSeries();
                var first = true;
                foreach (var t in a.Terms) { var s = BuildSeries(t, logW); result = first ? s : AddSeries(result, s); first = false; }
                return result;
            }
            case XMul m:
            {
                WSeries? result = null;
                foreach (var t in m.Factors) { var s = BuildSeries(t, logW); result = result is null ? s : Multiply(result, s); }
                return result!;
            }
            case XPow p:
            {
                var s = BuildSeries(p.Base, logW);
                if (p.Exponent.Denominator == BigInteger.One && p.Exponent.Numerator >= 0)
                {
                    var result = WSeries.Single(Ex.Of(Rational.Zero), XB.One);
                    for (var i = 0; i < (int)p.Exponent.Numerator; i++) result = Multiply(result, s);
                    return result;
                }
                return PowerSeries(s, p.Exponent);
            }
            case XExp x: return ExpSeries(BuildSeries(x.Arg, logW));
            case XLog l: return LogSeries(BuildSeries(l.Arg, logW), logW);
        }
        throw new GruntzStop(LimitStatus.ResourceLimited, "Unsupported node in series construction.");
    }

    private Ex CapEx => Ex.Of(new Rational((long)_cap, 1));

    private static Ex MinEx(Ex? a, Ex? b)
    {
        if (a is null) return b!;
        if (b is null) return a;
        return Ex.Compare(a, b) <= 0 ? a : b;
    }

    private WSeries AddSeries(WSeries a, WSeries b)
    {
        var r = new WSeries();
        r.Bound = a.Bound is null ? b.Bound : b.Bound is null ? a.Bound : MinEx(a.Bound, b.Bound);
        foreach (var (e, c) in a.Terms) r.Insert(e, c);
        foreach (var (e, c) in b.Terms) r.Insert(e, c);
        r.TruncateTo(r.Bound);
        return r;
    }

    private WSeries Multiply(WSeries a, WSeries b)
    {
        Spend();
        var r = new WSeries();
        var lowA = a.Terms.Count > 0 ? a.Terms[0].E : a.Bound;
        var lowB = b.Terms.Count > 0 ? b.Terms[0].E : b.Bound;
        Ex? bound = null;
        if (a.Bound is not null && lowB is not null) bound = a.Bound.Add(lowB);
        if (b.Bound is not null && lowA is not null) { var alt = b.Bound.Add(lowA); bound = bound is null ? alt : MinEx(bound, alt); }
        r.Bound = bound;
        foreach (var (ea, ca) in a.Terms)
            foreach (var (eb, cb) in b.Terms)
            {
                var e = ea.Add(eb);
                if (bound is not null && Ex.Compare(e, bound) >= 0) continue;
                r.Insert(e, XB.Mul(ca, cb));
            }
        return r;
    }

    private (Ex E, XL C) LeadingNonzero(WSeries s)
    {
        foreach (var (e, c) in s.Terms.ToList())
        {
            if (s.Bound is not null && Ex.Compare(e, s.Bound) >= 0) break;
            if (ProvablyZero(c)) continue;
            return (e, c);
        }
        throw new GruntzNeedDeeper();
    }

    /// <summary>s = c·w^e·(1 + t); returns c, e and t as a series of strictly positive exponents with its own bound.</summary>
    private (XL C, Ex E, WSeries T) Factor(WSeries s)
    {
        var (e, c) = LeadingNonzero(s);
        var t = new WSeries { Bound = s.Bound is null ? null : s.Bound.Add(e.Neg()) };
        foreach (var (ek, ck) in s.Terms)
        {
            if (ek.Key == e.Key) continue;
            if (Ex.Compare(ek, e) < 0) continue; // provably zero terms below the leading one were dropped by LeadingNonzero's pruning
            t.Insert(ek.Add(e.Neg()), XB.Div(ck, c));
        }
        return (c, e, t);
    }

    private static WSeries Shift(WSeries s, Ex by, XL scale)
    {
        var r = new WSeries { Bound = s.Bound?.Add(by) };
        foreach (var (e, c) in s.Terms) r.Insert(e.Add(by), XB.Mul(scale, c));
        return r;
    }

    private WSeries SeriesOfOnePlus(WSeries t, Func<int, XL> coefficient)
    {
        // Σ_{k≥0} coefficient(k)·t^k, truncated at the series cap.
        var capRel = t.Bound is null ? CapEx : MinEx(t.Bound, CapEx);
        var result = WSeries.Single(Ex.Of(Rational.Zero), coefficient(0));
        var power = WSeries.Single(Ex.Of(Rational.Zero), XB.One);
        for (var k = 1; k <= 60; k++)
        {
            power = Multiply(power, t);
            power.TruncateTo(capRel);
            if (power.Terms.Count == 0) break;
            var term = new WSeries { Bound = power.Bound };
            foreach (var (e, c) in power.Terms) term.Insert(e, XB.Mul(coefficient(k), c));
            result = AddSeries(result, term);
            if (k == 60) throw new GruntzStop(LimitStatus.ResourceLimited, "The series expansion needed more terms than the budget allows.");
        }
        result.TruncateTo(capRel);
        return result;
    }

    private WSeries ExpSeries(WSeries s)
    {
        var s0 = XB.Zero;
        var positive = new WSeries { Bound = s.Bound };
        foreach (var (e, c) in s.Terms)
        {
            if (e.IsZeroKey) { s0 = c; continue; }
            if (e.Approx < 0) throw new GruntzStop(LimitStatus.ResourceLimited, "The argument of an exponential still has a negative power of w.");
            positive.Insert(e, c);
        }
        if (positive.Terms.Count == 0 && s.Bound is not null && s.Bound.Approx <= 0) throw new GruntzNeedDeeper();
        var factor = XB.Exp(s0);
        var factorial = BigInteger.One;
        var series = SeriesOfOnePlus(positive, k =>
        {
            if (k > 1) factorial *= k;
            return XB.C(new Rational(BigInteger.One, factorial));
        });
        return Shift(series, Ex.Of(Rational.Zero), factor);
    }

    private WSeries LogSeries(WSeries s, XL logW)
    {
        var (c, e, t) = Factor(s);
        var constant = XB.Add(XB.Log(c), XB.Mul(e.Value, logW));
        var tail = new WSeries { Bound = t.Bound };
        var capRel = t.Bound is null ? CapEx : MinEx(t.Bound, CapEx);
        var power = WSeries.Single(Ex.Of(Rational.Zero), XB.One);
        for (var k = 1; k <= 60; k++)
        {
            power = Multiply(power, t);
            power.TruncateTo(capRel);
            if (power.Terms.Count == 0) break;
            var coefficient = XB.C(new Rational(k % 2 == 1 ? 1 : -1, k));
            foreach (var (ek, ck) in power.Terms) tail.Insert(ek, XB.Mul(coefficient, ck));
            if (k == 60) throw new GruntzStop(LimitStatus.ResourceLimited, "The logarithm series needed more terms than the budget allows.");
        }
        tail.TruncateTo(capRel);
        var result = new WSeries { Bound = tail.Bound };
        result.Insert(Ex.Of(Rational.Zero), constant);
        foreach (var (ek, ck) in tail.Terms) result.Insert(ek, ck);
        return result;
    }

    private WSeries PowerSeries(WSeries s, Rational p)
    {
        var (c, e, t) = Factor(s);
        var binomial = Rational.One;
        var series = SeriesOfOnePlus(t, k =>
        {
            if (k > 0) binomial = binomial * (p - new Rational(k - 1, 1)) / new Rational(k, 1);
            return XB.C(binomial);
        });
        return Shift(series, e.Scale(p), XB.Pow(c, p));
    }
}
