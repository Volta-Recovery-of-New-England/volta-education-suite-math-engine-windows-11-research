using System.Numerics;
using System.Text;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// An exp-log expression in one variable x with exactly represented constants. Nodes are immutable and compared by a canonical key.
/// Build them through <see cref="XB"/>, which applies only identities that hold wherever the expression is defined.
/// </summary>
internal abstract class XL
{
    protected XL(string key) { Key = key; }
    internal string Key { get; }
    public override bool Equals(object? obj) => obj is XL other && other.Key == Key;
    public override int GetHashCode() => Key.GetHashCode();
    public override string ToString() => Key;
}

internal sealed class XConst : XL
{
    internal XConst(Rational value) : base($"{value}") { Value = value; }
    internal Rational Value { get; }
}

internal sealed class XVar : XL { internal static readonly XVar Instance = new(); private XVar() : base("x") { } }

/// <summary>An internal symbol w^exponent, with w → 0+ and a constant exponent. Only appears during series expansion.</summary>
internal sealed class XWPow : XL
{
    internal XWPow(XL exponent) : base($"w^({exponent.Key})") { Exponent = exponent; }
    internal XL Exponent { get; }
}

internal sealed class XAdd : XL
{
    internal XAdd(IReadOnlyList<XL> terms) : base("+(" + string.Join(",", terms.Select(t => t.Key)) + ")") { Terms = terms; }
    internal IReadOnlyList<XL> Terms { get; }
}

internal sealed class XMul : XL
{
    internal XMul(IReadOnlyList<XL> factors) : base("*(" + string.Join(",", factors.Select(t => t.Key)) + ")") { Factors = factors; }
    internal IReadOnlyList<XL> Factors { get; }
}

internal sealed class XPow : XL
{
    internal XPow(XL @base, Rational exponent) : base($"^({@base.Key},{exponent})") { Base = @base; Exponent = exponent; }
    internal XL Base { get; }
    internal Rational Exponent { get; }
}

internal sealed class XExp : XL
{
    internal XExp(XL arg) : base($"exp({arg.Key})") { Arg = arg; }
    internal XL Arg { get; }
}

internal sealed class XLog : XL
{
    internal XLog(XL arg) : base($"log({arg.Key})") { Arg = arg; }
    internal XL Arg { get; }
}

internal static class XB
{
    internal static readonly XL Zero = new XConst(Rational.Zero);
    internal static readonly XL One = new XConst(Rational.One);
    internal static readonly XL X = XVar.Instance;

    internal static XL C(long n, long d = 1) => new XConst(new Rational(n, d));
    internal static XL C(Rational r) => new XConst(r);
    internal static bool IsConst(XL e, out Rational value)
    {
        if (e is XConst c) { value = c.Value; return true; }
        value = Rational.Zero;
        return false;
    }

    private static (Rational Coefficient, XL Remainder) SplitCoefficient(XL e)
    {
        if (e is XMul m && m.Factors[0] is XConst c) return (c.Value, m.Factors.Count == 2 ? m.Factors[1] : new XMul(m.Factors.Skip(1).ToList()));
        return (Rational.One, e);
    }

    internal static XL Add(params XL[] terms) => Add((IEnumerable<XL>)terms);

    internal static XL Add(IEnumerable<XL> terms)
    {
        var flat = new List<XL>();
        void Collect(XL t) { if (t is XAdd a) foreach (var u in a.Terms) Collect(u); else flat.Add(t); }
        foreach (var t in terms) Collect(t);
        var constant = Rational.Zero;
        var groups = new Dictionary<string, (Rational Coef, XL Remainder)>();
        foreach (var t in flat)
        {
            if (t is XConst c) { constant += c.Value; continue; }
            var (coefficient, rest) = SplitCoefficient(t);
            groups[rest.Key] = groups.TryGetValue(rest.Key, out var g) ? (g.Coef + coefficient, rest) : (coefficient, rest);
        }
        var result = new List<XL>();
        foreach (var (_, (coefficient, rest)) in groups.OrderBy(p => p.Key, StringComparer.Ordinal))
        {
            if (coefficient == Rational.Zero) continue;
            result.Add(coefficient == Rational.One ? rest : Mul(C(coefficient), rest));
        }
        if (constant != Rational.Zero) result.Insert(0, C(constant));
        if (result.Count == 0) return Zero;
        return result.Count == 1 ? result[0] : new XAdd(result);
    }

    internal static XL Neg(XL a) => Mul(C(-1), a);
    internal static XL Sub(XL a, XL b) => Add(a, Neg(b));
    internal static XL Div(XL a, XL b) => Mul(a, Pow(b, -Rational.One));

    internal static XL Mul(params XL[] factors) => Mul((IEnumerable<XL>)factors);

    internal static XL Mul(IEnumerable<XL> factors)
    {
        var flat = new List<XL>();
        void Collect(XL t) { if (t is XMul m) foreach (var u in m.Factors) Collect(u); else flat.Add(t); }
        foreach (var t in factors) Collect(t);
        var constant = Rational.One;
        var powers = new Dictionary<string, (XL Base, Rational Exponent)>();
        var exponentials = new List<XL>();
        var wExponents = new List<XL>();
        foreach (var t in flat)
        {
            switch (t)
            {
                case XConst c:
                    if (c.Value == Rational.Zero) return Zero;
                    constant *= c.Value;
                    break;
                case XExp e: exponentials.Add(e.Arg); break;
                case XWPow w: wExponents.Add(w.Exponent); break;
                default:
                {
                    var (b, ex) = t is XPow p ? (p.Base, p.Exponent) : (t, Rational.One);
                    powers[b.Key] = powers.TryGetValue(b.Key, out var g) ? (b, g.Exponent + ex) : (b, ex);
                    break;
                }
            }
        }
        var result = new List<XL>();
        foreach (var (_, (b, ex)) in powers.OrderBy(p => p.Key, StringComparer.Ordinal))
        {
            if (ex == Rational.Zero) continue;
            result.Add(ex == Rational.One ? b : Pow(b, ex));
        }
        if (exponentials.Count > 0)
        {
            var merged = Exp(Add(exponentials));
            if (!(merged is XConst mc && mc.Value == Rational.One)) result.Add(merged);
            if (merged is XConst k) constant *= k.Value;
        }
        if (wExponents.Count > 0)
        {
            var total = Add(wExponents);
            if (total is XConst tc && tc.Value == Rational.Zero) { }
            else result.Add(new XWPow(total));
        }
        result = result.OrderBy(r => r.Key, StringComparer.Ordinal).ToList();
        if (constant != Rational.One || result.Count == 0) result.Insert(0, C(constant));
        return result.Count == 1 ? result[0] : new XMul(result);
    }

    internal static XL Pow(XL b, Rational exponent)
    {
        if (exponent == Rational.Zero) return One;
        if (exponent == Rational.One) return b;
        if (b is XConst c)
        {
            if (c.Value == Rational.One) return One;
            if (exponent.Denominator == BigInteger.One && Math.Abs((long)exponent.Numerator) <= 64 && c.Value != Rational.Zero)
            {
                var n = (long)exponent.Numerator;
                var r = Rational.One;
                for (var i = 0; i < Math.Abs(n); i++) r *= c.Value;
                return C(n >= 0 ? r : Rational.One / r);
            }
        }
        if (b is XPow p) return Pow(p.Base, p.Exponent * exponent);
        if (b is XExp e) return Exp(Mul(C(exponent), e.Arg));
        if (b is XMul m && exponent.Denominator == BigInteger.One) return Mul(m.Factors.Select(f => Pow(f, exponent)));
        if (b is XWPow w) return new XWPow(Mul(C(exponent), w.Exponent));
        return new XPow(b, exponent);
    }

    internal static XL Exp(XL a)
    {
        if (a is XConst c && c.Value == Rational.Zero) return One;
        if (a is XLog l) return l.Arg;
        if (a is XMul m && m.Factors.Count == 2 && m.Factors[0] is XConst k && m.Factors[1] is XLog ll) return Pow(ll.Arg, k.Value);
        return new XExp(a);
    }

    internal static XL Log(XL a)
    {
        if (a is XConst c && c.Value == Rational.One) return Zero;
        if (a is XExp e) return e.Arg;
        return new XLog(a);
    }

    internal static bool HasX(XL e) => e switch
    {
        XVar => true,
        XConst => false,
        XWPow w => HasX(w.Exponent),
        XAdd a => a.Terms.Any(HasX),
        XMul m => m.Factors.Any(HasX),
        XPow p => HasX(p.Base),
        XExp x => HasX(x.Arg),
        XLog l => HasX(l.Arg),
        _ => false,
    };

    internal static bool HasW(XL e) => e switch
    {
        XWPow => true,
        XAdd a => a.Terms.Any(HasW),
        XMul m => m.Factors.Any(HasW),
        XPow p => HasW(p.Base),
        XExp x => HasW(x.Arg),
        XLog l => HasW(l.Arg),
        _ => false,
    };

    /// <summary>Replaces every node for which the selector returns a value, bottom-up, rebuilding through the simplifying constructors.</summary>
    internal static XL Substitute(XL e, Func<XL, XL?> selector)
    {
        var direct = selector(e);
        if (direct is not null) return direct;
        return e switch
        {
            XAdd a => Add(a.Terms.Select(t => Substitute(t, selector))),
            XMul m => Mul(m.Factors.Select(t => Substitute(t, selector))),
            XPow p => Pow(Substitute(p.Base, selector), p.Exponent),
            XExp x => Exp(Substitute(x.Arg, selector)),
            XLog l => Log(Substitute(l.Arg, selector)),
            XWPow w => new XWPow(Substitute(w.Exponent, selector)),
            _ => e,
        };
    }

    /// <summary>a^b for an x-dependent real exponent, as exp(b·log a); the caller is responsible for the domain condition a &gt; 0.</summary>
    internal static XL RealPow(XL a, XL b) => Exp(Mul(b, Log(a)));
}
