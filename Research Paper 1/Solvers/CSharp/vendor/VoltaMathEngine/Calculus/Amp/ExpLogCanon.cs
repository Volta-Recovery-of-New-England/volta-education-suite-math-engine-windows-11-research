using System.Numerics;
using System.Text;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// A canonical form for exp-log expressions used only for exact zero tests: a sum of terms c(x)·exp(Σ r_κ(x)·κ)·∏ atom^k with c, r_κ in Q(x),
/// κ ∈ {1} ∪ {log p : p prime}, and atoms the logarithms of irreducible polynomials or primes (or opaque atoms for anything else).
/// Two expressions with equal canonical forms are equal as functions (an exact identity). A nonzero canonical form proves nonzero only when it has no opaque atoms,
/// and a form with several terms relies on the independence of the atoms, which is labeled <c>formal</c>.
/// </summary>
internal sealed class Canon
{
    private sealed class Term
    {
        internal RFunc Coef;
        internal SortedDictionary<string, RFunc> Exp = new(StringComparer.Ordinal);
        internal SortedDictionary<string, int> Atoms = new(StringComparer.Ordinal);
        internal string Key => string.Join(";", Exp.Select(p => $"{p.Key}:{Str(p.Value)}")) + "|" + string.Join(";", Atoms.Select(p => $"{p.Key}^{p.Value}"));
    }

    private readonly Dictionary<string, Term> _terms = new(StringComparer.Ordinal);

    internal bool IsZero => _terms.Count == 0;
    internal int TermCount => _terms.Count;
    internal bool HasOpaque => _terms.Values.Any(t => t.Atoms.Keys.Any(a => a.StartsWith("opaque:", StringComparison.Ordinal)));

    internal static string Str(RFunc f) => $"[{string.Join(",", f.Num.Coefficients)}]/[{string.Join(",", f.Den.Coefficients)}]";

    public override string ToString() => string.Join(" + ", _terms.OrderBy(p => p.Key, StringComparer.Ordinal).Select(p => $"{Str(p.Value.Coef)}·{p.Key}"));

    /// <summary>The single rational constant this form equals, if it is a pure rational number.</summary>
    internal bool TryRational(out Rational value)
    {
        value = Rational.Zero;
        if (IsZero) return true;
        if (_terms.Count != 1) return false;
        var t = _terms.Values.First();
        if (t.Exp.Count > 0 || t.Atoms.Count > 0 || t.Coef.Den.Degree != 0 || t.Coef.Num.Degree > 0) return false;
        value = t.Coef.Num[0] / t.Coef.Den[0];
        return true;
    }

    /// <summary>True when the form is a single term whose sign is that of a rational constant times positive factors (exponentials with no logarithm exponent).</summary>
    internal bool TryExactSign(out int sign)
    {
        sign = 0;
        if (_terms.Count != 1) return false;
        var t = _terms.Values.First();
        if (t.Atoms.Count > 0 || t.Coef.Den.Degree != 0 || t.Coef.Num.Degree > 0) return false;
        if (t.Exp.Keys.Any(k => k != "1") || t.Exp.Values.Any(v => v.Den.Degree != 0 || v.Num.Degree > 0)) return false;
        var c = t.Coef.Num[0] / t.Coef.Den[0];
        sign = c > Rational.Zero ? 1 : -1;
        return true;
    }

    private static Canon FromTerm(Term t)
    {
        var c = new Canon();
        if (!t.Coef.IsZero) c._terms[t.Key] = t;
        return c;
    }

    private static Term Clone(Term t) => new() { Coef = t.Coef, Exp = new(t.Exp, StringComparer.Ordinal), Atoms = new(t.Atoms, StringComparer.Ordinal) };

    private static Canon Constant(Rational r) => FromTerm(new Term { Coef = RFunc.FromRational(r) });

    private static Canon Atom(string key, int power = 1) { var t = new Term { Coef = RFunc.One }; t.Atoms[key] = power; return FromTerm(t); }

    private Canon Add(Canon other)
    {
        var result = new Canon();
        foreach (var (k, t) in _terms) result._terms[k] = Clone(t);
        foreach (var (k, t) in other._terms)
        {
            if (result._terms.TryGetValue(k, out var e))
            {
                e.Coef = e.Coef + t.Coef;
                if (e.Coef.IsZero) result._terms.Remove(k);
            }
            else result._terms[k] = Clone(t);
        }
        return result;
    }

    private Canon Scale(RFunc f)
    {
        var result = new Canon();
        if (f.IsZero) return result;
        foreach (var (k, t) in _terms) { var c = Clone(t); c.Coef = c.Coef * f; result._terms[k] = c; }
        return result;
    }

    private Canon Multiply(Canon other)
    {
        var result = new Canon();
        foreach (var a in _terms.Values)
            foreach (var b in other._terms.Values)
            {
                var t = Clone(a);
                t.Coef = a.Coef * b.Coef;
                foreach (var (k, v) in b.Exp)
                {
                    var sum = t.Exp.TryGetValue(k, out var e) ? e + v : v;
                    if (sum.IsZero) t.Exp.Remove(k); else t.Exp[k] = sum;
                }
                foreach (var (k, v) in b.Atoms)
                {
                    var sum = (t.Atoms.TryGetValue(k, out var e) ? e : 0) + v;
                    if (sum == 0) t.Atoms.Remove(k); else t.Atoms[k] = sum;
                }
                var key = t.Key;
                if (result._terms.TryGetValue(key, out var existing))
                {
                    existing.Coef = existing.Coef + t.Coef;
                    if (existing.Coef.IsZero) result._terms.Remove(key);
                }
                else result._terms[key] = t;
            }
        return result;
    }

    private Canon Inverse()
    {
        if (_terms.Count == 1)
        {
            var a = _terms.Values.First();
            var t = new Term { Coef = RFunc.One / a.Coef };
            foreach (var (k, v) in a.Exp) t.Exp[k] = -v;
            foreach (var (k, v) in a.Atoms) t.Atoms[k] = -v;
            return FromTerm(t);
        }
        return Atom($"opaque:inv({this})");
    }

    private Canon Power(int n)
    {
        if (n == 0) return Constant(Rational.One);
        var baseForm = n < 0 ? Inverse() : this;
        var result = Constant(Rational.One);
        for (var i = 0; i < Math.Abs(n); i++) result = result.Multiply(baseForm);
        return result;
    }

    internal static Canon From(XL e) => e switch
    {
        XConst c => Constant(c.Value),
        XVar => FromTerm(new Term { Coef = RFunc.FromPoly(RPoly.X) }),
        XAdd a => a.Terms.Select(From).Aggregate((x, y) => x.Add(y)),
        XMul m => m.Factors.Select(From).Aggregate((x, y) => x.Multiply(y)),
        XPow p => PowerOf(From(p.Base), p.Exponent),
        XExp x => ExpOf(From(x.Arg)),
        XLog l => LogOf(From(l.Arg)),
        XWPow w => Atom($"opaque:w^({w.Exponent.Key})"),
        _ => throw new InvalidOperationException("Unknown node."),
    };

    private static Canon PowerOf(Canon b, Rational exponent)
    {
        if (exponent.Denominator == BigInteger.One && BigInteger.Abs(exponent.Numerator) <= 64) return b.Power((int)exponent.Numerator);
        return Atom($"opaque:pow({b},{exponent})");
    }

    private static Canon ExpOf(Canon arg)
    {
        var result = Constant(Rational.One);
        foreach (var t in arg._terms.Values)
        {
            Term piece;
            if (t.Atoms.Count == 0 && t.Exp.Count == 0) { piece = new Term { Coef = RFunc.One }; piece.Exp["1"] = t.Coef; }
            else if (t.Exp.Count == 0 && t.Atoms.Count == 1 && t.Atoms.First() is { Value: 1 } single && single.Key.StartsWith("logp:", StringComparison.Ordinal))
            { piece = new Term { Coef = RFunc.One }; piece.Exp[single.Key] = t.Coef; }
            else { piece = new Term { Coef = RFunc.One }; piece.Atoms[$"opaque:exp({FromTerm(t)})"] = 1; }
            result = result.Multiply(FromTerm(piece));
        }
        return result;
    }

    private static Canon LogOf(Canon arg)
    {
        if (arg._terms.Count != 1) return arg.IsZero ? Atom("opaque:log(0)") : Atom($"opaque:log({arg})");
        var t = arg._terms.Values.First();
        var result = new Canon();
        // Rational function coefficient.
        result = result.Add(LogOfRationalFunction(t.Coef));
        foreach (var (k, v) in t.Exp)
        {
            if (k == "1") result = result.Add(FromTerm(new Term { Coef = v }));
            else
            {
                var piece = new Term { Coef = v };
                piece.Atoms[k] = 1;
                result = result.Add(FromTerm(piece));
            }
        }
        foreach (var (k, v) in t.Atoms)
        {
            var piece = new Term { Coef = RFunc.FromRational(new Rational(v, 1)) };
            piece.Atoms[$"opaque:log({k})"] = 1;
            result = result.Add(FromTerm(piece));
        }
        return result;
    }

    private static Canon LogOfRationalFunction(RFunc f)
    {
        var result = new Canon();
        var numerator = PolynomialFactoring.Factor(f.Num);
        var denominator = PolynomialFactoring.Factor(f.Den);
        var lead = numerator.Lead / denominator.Lead;
        if (lead <= Rational.Zero) return Atom($"opaque:log({Str(f)})");
        result = result.Add(LogOfPositiveRational(lead));
        foreach (var factor in numerator.Factors) result = result.Add(LogPolyAtom(factor, 1));
        foreach (var factor in denominator.Factors) result = result.Add(LogPolyAtom(factor, -1));
        if (!numerator.Unfactored.IsEmpty || !denominator.Unfactored.IsEmpty) result = result.Add(Atom($"opaque:logunfactored({Str(f)})"));
        return result;
    }

    private static Canon LogPolyAtom(PolyFactor factor, int sign)
    {
        var term = new Term { Coef = RFunc.FromRational(new Rational(sign * factor.Multiplicity, 1)) };
        term.Atoms[$"logpoly:[{string.Join(",", factor.Poly.Coefficients)}]"] = 1;
        return FromTerm(term);
    }

    private static Canon LogOfPositiveRational(Rational r)
    {
        var result = new Canon();
        void Add(BigInteger n, int sign)
        {
            if (n <= 1) return;
            var m = n;
            for (BigInteger p = 2; p < 1_000_000 && p * p <= m; p++)
            {
                var count = 0;
                while (m % p == 0) { m /= p; count++; }
                if (count > 0)
                {
                    var t = new Term { Coef = RFunc.FromRational(new Rational(sign * count, 1)) };
                    t.Atoms[$"logp:{p}"] = 1;
                    result = result.Add(FromTerm(t));
                }
            }
            if (m > 1)
            {
                var t = new Term { Coef = RFunc.FromRational(new Rational(sign, 1)) };
                t.Atoms[m < 1_000_000_000_000 ? $"logp:{m}" : $"opaque:logp:{m}"] = 1;
                result = result.Add(FromTerm(t));
            }
        }
        Add(r.Numerator, 1);
        Add(r.Denominator, -1);
        return result;
    }

    internal static Canon Difference(XL a, XL b) => From(a).Add(From(b).Scale(RFunc.FromRational(-Rational.One)));
}
