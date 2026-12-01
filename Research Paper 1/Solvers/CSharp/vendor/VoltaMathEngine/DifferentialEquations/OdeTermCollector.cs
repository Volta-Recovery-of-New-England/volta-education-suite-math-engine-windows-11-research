using System.Numerics;
using System.Text.RegularExpressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Presentation clean-up for ode results: combines like terms across any number of variables and opaque factors (exp(x), sin(y), a sum in a denominator), so that
/// -6*x^3/3*y^2/2 + 2*x^3*y^2/2 + 3*y^2*x^3/3 + e^x*y + e^x*y - y*e^x is shown as x^3*y^2 + y*e^x. The rewrite is exact algebra over the rationals; it is adopted
/// only when it is strictly smaller than what the solver produced, and anything it cannot read is left untouched.
/// </summary>
internal static partial class OdeTermCollector
{
    private const int TermBudget = 400;
    private const int MaximumPower = 8;
    private static readonly string ImaginaryUnit = new SymbolExpression("i").CanonicalForm;

    [GeneratedRegex(@"^C\d*$")]
    private static partial Regex ConstantName();

    /// <summary>Each factor is an atom keyed by its canonical form, with an integer exponent.</summary>
    private sealed record Term(Rational Coefficient, SortedDictionary<string, int> Exponents);

    private sealed class Atoms
    {
        internal Dictionary<string, ExpressionNode> ByKey { get; } = new(StringComparer.Ordinal);
        internal string Key(ExpressionNode node) { var key = node.CanonicalForm; ByKey.TryAdd(key, node); return key; }
    }

    internal static ExpressionNode Collect(ExpressionNode node)
    {
        try
        {
            return CollectRoot(node, true);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or OverflowException or KeyNotFoundException or DivideByZeroException)
        {
            return node;
        }
    }

    /// <summary>The same expression with its terms put in reading order (polynomial part by descending degree, then the rest), coefficients kept as fractions. Always adopted when readable.</summary>
    internal static ExpressionNode Ordered(ExpressionNode node)
    {
        try
        {
            if (!IsArithmetic(node)) return node;
            var atoms = new Atoms();
            return Parse(node, atoms) is { } poly ? Render(poly, atoms, true) : node;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or OverflowException or KeyNotFoundException or DivideByZeroException)
        {
            return node;
        }
    }

    private static ExpressionNode CollectRoot(ExpressionNode node, bool top = false)
    {
        if (!IsArithmetic(node)) return node is FunctionExpression f && f.Arguments.Length > 0 ? new FunctionExpression(f.Name, [.. f.Arguments.Select(a => CollectRoot(a))]) : node;
        var atoms = new Atoms();
        var poly = Parse(node, atoms);
        if (poly is null) return node;
        var candidate = Render(poly, atoms, false, top);
        return Size(candidate) <= Size(node) ? candidate : node;
    }

    /// <summary>Nodes in the expression, with e^u counted as the same size as exp(u), and a minus sign as no size, so that writing an exponential the usual way is never judged longer.</summary>
    private static int Size(ExpressionNode node) => node.TraversePreOrder().Count(static n => n is not NamedConstantExpression { Name: "e" } and not UnaryExpression { Operator: "-" });

    private static bool IsArithmetic(ExpressionNode node) => node is BinaryExpression { Operator: "+" or "-" or "*" or "/" or "^" } or UnaryExpression { Operator: "-" };

    // ---- reading -----------------------------------------------------------------------------------------------------------------

    private static Dictionary<string, Term>? Parse(ExpressionNode node, Atoms atoms)
        => ParseCore(node, atoms) is { } poly ? MergeExponentials(poly, atoms) : null;

    /// <summary>
    /// exp(a) * exp(b) is exp(a + b) and exp(a) over exp(a) is 1, so the exponential factors of every term are folded into one, and e^u is read as exp(u).
    /// Without this a quotient by an integrating factor leaves e^(2x) / exp(2x) unreduced.
    /// </summary>
    private static Dictionary<string, Term> MergeExponentials(Dictionary<string, Term> poly, Atoms atoms)
    {
        var merged = new Dictionary<string, Term>();
        foreach (var term in poly.Values)
        {
            var exponentials = term.Exponents.Where(p => atoms.ByKey[p.Key] is FunctionExpression { Name: "exp", Arguments.Length: 1 }).ToList();
            if (exponentials.Count == 0) { merged = Add(merged, Single(term)); continue; }
            var exponents = new SortedDictionary<string, int>(term.Exponents.Where(p => !exponentials.Contains(p)).ToDictionary(p => p.Key, p => p.Value), StringComparer.Ordinal);
            ExpressionNode? total = null;
            foreach (var (key, power) in exponentials)
            {
                var argument = ((FunctionExpression)atoms.ByKey[key]).Arguments[0];
                var scaled = power == 1 ? argument : Ex.Mul(Ex.Int(power), argument);
                total = total is null ? scaled : Ex.Add(total, scaled);
            }
            var folded = CollectRoot(total!);
            if (!Ex.TryRational(folded, out var zero) || zero != Rational.Zero) exponents[atoms.Key(new FunctionExpression("exp", [folded]))] = 1;
            merged = Add(merged, Single(term with { Exponents = exponents }));
        }
        return merged;
    }

    private static Dictionary<string, Term>? ParseCore(ExpressionNode node, Atoms atoms)
    {
        if (Ex.TryRational(node, out var number)) return number == Rational.Zero ? [] : Single(new Term(number, []));
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Parse(operand, atoms) is { } inner ? Scale(inner, -Rational.One) : null;
            case BinaryExpression { Operator: "+" or "-" } sum:
            {
                if (Parse(sum.Left, atoms) is not { } left || Parse(sum.Right, atoms) is not { } right) return null;
                return Add(left, sum.Operator == "+" ? right : Scale(right, -Rational.One));
            }
            case BinaryExpression { Operator: "*" } product:
            {
                if (Parse(product.Left, atoms) is not { } left || Parse(product.Right, atoms) is not { } right) return null;
                return Multiply(left, right);
            }
            case BinaryExpression { Operator: "/" } quotient:
            {
                if (Parse(quotient.Left, atoms) is not { } top || Parse(quotient.Right, atoms) is not { } bottom) return null;
                if (bottom.Count == 0) return null;
                if (bottom.Count == 1) return Multiply(top, Single(Invert(bottom.Values.Single())));
                var denominator = Render(bottom, atoms);
                return Multiply(top, Single(new Term(Rational.One, new() { [atoms.Key(denominator)] = -1 })));
            }
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } natural:
                return Single(new Term(Rational.One, new() { [atoms.Key(new FunctionExpression("exp", [CollectRoot(natural.Right)]))] = 1 }));
            case BinaryExpression { Operator: "^" } power:
            {
                if (Parse(power.Left, atoms) is not { } baseTerms) return null;
                if (!Ex.TryRational(power.Right, out var exponent) || !exponent.Denominator.IsOne || BigInteger.Abs(exponent.Numerator) > MaximumPower)
                    return Single(new Term(Rational.One, new() { [atoms.Key(Rebuild(power, baseTerms, atoms))] = 1 }));
                var n = (int)exponent.Numerator;
                if (n >= 0)
                {
                    if (baseTerms.Count > 1 && n > 4 || baseTerms.Count == 0 && n == 0) return null;
                    var result = Single(new Term(Rational.One, []));
                    for (var i = 0; i < n; i++) result = Multiply(result, baseTerms);
                    return result;
                }
                if (baseTerms.Count == 1) return Single(PowerOfTerm(baseTerms.Values.Single(), n));
                var rendered = Render(baseTerms, atoms);
                return Single(new Term(Rational.One, new() { [atoms.Key(rendered)] = n }));
            }
            case SymbolExpression symbol:
                return Single(new Term(Rational.One, new() { [atoms.Key(symbol)] = 1 }));
            case FunctionExpression function:
                return Single(new Term(Rational.One, new() { [atoms.Key(new FunctionExpression(function.Name, [.. function.Arguments.Select(a => CollectRoot(a))]))] = 1 }));
            default:
                return Single(new Term(Rational.One, new() { [atoms.Key(node)] = 1 }));
        }
    }

    private static ExpressionNode Rebuild(BinaryExpression power, Dictionary<string, Term> baseTerms, Atoms atoms)
        => new BinaryExpression("^", baseTerms.Count == 0 ? power.Left : Render(baseTerms, atoms), power.Right);

    private static Term PowerOfTerm(Term term, int n)
    {
        var coefficient = Rational.One;
        for (var i = 0; i < Math.Abs(n); i++) coefficient *= term.Coefficient;
        if (n < 0) coefficient = Rational.One / coefficient;
        return new Term(coefficient, new(term.Exponents.ToDictionary(p => p.Key, p => p.Value * n)));
    }

    private static Term Invert(Term term) => PowerOfTerm(term, -1);

    private static string Signature(Term term) => string.Join("|", term.Exponents.Where(p => p.Value != 0).Select(p => p.Key + "^" + p.Value));

    private static Dictionary<string, Term> Single(Term term) => new() { [Signature(term)] = term };

    private static Dictionary<string, Term> Scale(Dictionary<string, Term> poly, Rational factor)
        => poly.ToDictionary(p => p.Key, p => p.Value with { Coefficient = p.Value.Coefficient * factor });

    private static Dictionary<string, Term> Add(Dictionary<string, Term> a, Dictionary<string, Term> b)
    {
        var result = new Dictionary<string, Term>(a);
        foreach (var (key, term) in b)
        {
            if (!result.TryGetValue(key, out var existing)) { result[key] = term; continue; }
            var sum = existing.Coefficient + term.Coefficient;
            if (sum == Rational.Zero) result.Remove(key); else result[key] = existing with { Coefficient = sum };
        }
        return result;
    }

    private static Dictionary<string, Term> Multiply(Dictionary<string, Term> a, Dictionary<string, Term> b)
    {
        if (a.Count * b.Count > TermBudget) throw new InvalidOperationException("Term budget exhausted.");
        var result = new Dictionary<string, Term>();
        foreach (var x in a.Values)
            foreach (var y in b.Values)
            {
                var exponents = new SortedDictionary<string, int>(x.Exponents, StringComparer.Ordinal);
                foreach (var (key, e) in y.Exponents) exponents[key] = exponents.GetValueOrDefault(key) + e;
                foreach (var key in exponents.Where(p => p.Value == 0).Select(p => p.Key).ToList()) exponents.Remove(key);
                var term = new Term(x.Coefficient * y.Coefficient, exponents);
                result = Add(result, Single(term));
            }
        return result;
    }

    // ---- writing -----------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Render(Dictionary<string, Term> poly, Atoms atoms, bool fractions = false, bool relabel = false)
    {
        if (poly.Count == 0) return Ex.Int(0);
        if (relabel) poly = RelabelConstants(poly, atoms);
        // with two or more constants of integration (a second-order solution) the homogeneous part, the terms that carry a constant, comes first, in the order its constants are named
        var constants = poly.Values.SelectMany(t => t.Exponents.Keys).Where(k => IsPlainSymbol(k, atoms) && IsConstant(k, atoms)).Distinct().Count();
        bool Carries(Term t) => constants >= 2 && t.Exponents.Keys.Any(k => IsPlainSymbol(k, atoms) && IsConstant(k, atoms));
        var basisOrder = !poly.Values.Any(t => Carries(t) && t.Exponents.Any(p => p.Value < 0 && !(IsPlainSymbol(p.Key, atoms) && IsConstant(p.Key, atoms))));
        int Degree(Term t) => t.Exponents.Where(p => IsPlainSymbol(p.Key, atoms) && !IsConstant(p.Key, atoms) && p.Key != ImaginaryUnit).Sum(p => p.Value);
        var ordered = poly.Values.OrderBy(t => Carries(t) ? 0 : 1)
            .ThenBy(t => Carries(t) && basisOrder ? ExponentialRate(t, atoms) : 0)
            .ThenBy(t => Carries(t) && basisOrder ? Degree(t) : 0)
            .ThenBy(t => Carries(t) && basisOrder ? t.Exponents.Keys.Count(k => !IsPlainSymbol(k, atoms) && atoms.ByKey[k] is not FunctionExpression { Name: "exp" }) : 0)
            .ThenBy(t => t.Exponents.Keys.Any(k => !IsPlainSymbol(k, atoms)) ? 1 : 0)
            .ThenBy(t => t.Exponents.ContainsKey(ImaginaryUnit) ? 1 : 0)
            .ThenByDescending(t => Carries(t) && basisOrder ? 0 : Degree(t))
            .ThenBy(t => ExponentialRate(t, atoms))
            .ThenBy(Signature, StringComparer.Ordinal)
            .ToList();
        if (!fractions && poly.Count >= 2 && CommonExponential(poly, atoms) is { } shared)
        {
            var stripped = new Dictionary<string, Term>();
            foreach (var term in poly.Values)
            {
                var exponents = new SortedDictionary<string, int>(term.Exponents, StringComparer.Ordinal);
                if (--exponents[shared] == 0) exponents.Remove(shared);
                stripped = Add(stripped, Single(term with { Exponents = exponents }));
            }
            var rest = Render(stripped, atoms, false, false);
            var factor = RenderTerm(new Term(Rational.One, new() { [shared] = 1 }), atoms);
            return ExponentialRate(new Term(Rational.One, new() { [shared] = 1 }), atoms) < 0 ? Ex.Mul(rest, factor) : Ex.Mul(factor, rest);
        }
        ExpressionNode? sum = null;
        foreach (var term in ordered)
        {
            var negative = term.Coefficient < Rational.Zero;
            var body = RenderTerm(term with { Coefficient = negative ? -term.Coefficient : term.Coefficient }, atoms, fractions);
            sum = sum is null ? (negative ? Ex.Neg(body) : body) : negative ? Ex.Sub(sum, body) : Ex.Add(sum, body);
        }
        return sum!;
    }

    /// <summary>
    /// The constants of integration are named in basis order: the slowest exponential first, then the lowest power of x, then the terms in alphabetical order (cos before sin).
    /// So C1 e^x + C2 e^(2x) and C1 + C2 x are what a solver writes whatever order it built the terms in. Left alone unless every constant stands alone in its own term.
    /// </summary>
    private static Dictionary<string, Term> RelabelConstants(Dictionary<string, Term> poly, Atoms atoms)
    {
        var carriers = poly.Values.Where(t => t.Exponents.Keys.Any(k => IsPlainSymbol(k, atoms) && IsConstant(k, atoms))).ToList();
        if (carriers.Count < 2) return poly;
        var names = new List<string>();
        // powers of x with a negative exponent (an Euler equation) keep the solver's order, roots from the largest down, which is how those solutions are written
        if (carriers.Any(t => t.Exponents.Any(p => p.Value < 0 && !(IsPlainSymbol(p.Key, atoms) && IsConstant(p.Key, atoms))))) return poly;
        foreach (var term in carriers)
        {
            var own = term.Exponents.Where(p => IsPlainSymbol(p.Key, atoms) && IsConstant(p.Key, atoms)).ToList();
            if (own.Count != 1 || own[0].Value != 1 || names.Contains(own[0].Key)) return poly;
            names.Add(own[0].Key);
        }
        string Rest(Term t) => string.Join("|", t.Exponents.Where(p => !(IsPlainSymbol(p.Key, atoms) && IsConstant(p.Key, atoms)) && p.Value != 0).Select(p => p.Key + "^" + p.Value));
        int Degree(Term t) => t.Exponents.Where(p => IsPlainSymbol(p.Key, atoms) && !IsConstant(p.Key, atoms) && p.Key != ImaginaryUnit).Sum(p => p.Value);
        var ranked = carriers.OrderBy(t => ExponentialRate(t, atoms)).ThenBy(Degree).ThenBy(t => t.Exponents.Keys.Count(k => !IsPlainSymbol(k, atoms) && atoms.ByKey[k] is not FunctionExpression { Name: "exp" })).ThenBy(Rest, StringComparer.Ordinal).ToList();
        var renamed = new Dictionary<string, Term>();
        for (var i = 0; i < ranked.Count; i++)
        {
            var term = ranked[i];
            var old = term.Exponents.Keys.First(k => IsPlainSymbol(k, atoms) && IsConstant(k, atoms));
            var exponents = new SortedDictionary<string, int>(term.Exponents, StringComparer.Ordinal);
            exponents.Remove(old);
            exponents[atoms.Key(new SymbolExpression("C" + (i + 1)))] = 1;
            renamed = Add(renamed, Single(term with { Exponents = exponents }));
        }
        foreach (var term in poly.Values.Where(t => !carriers.Contains(t))) renamed = Add(renamed, Single(term));
        return renamed;
    }

    /// <summary>The growth rate of a term's exponential factor, exp(2x) giving 2, so that e^(-x), e^x, e^(2x) read in increasing order; terms without one sort first.</summary>
    private static double ExponentialRate(Term term, Atoms atoms)
    {
        foreach (var key in term.Exponents.Keys)
        {
            if (atoms.ByKey[key] is not FunctionExpression { Name: "exp", Arguments.Length: 1 } exponential) continue;
            var free = Ex.FreeSymbols(exponential.Arguments[0]).ToList();
            if (free.Count == 1 && OdeOperations.TryNumber(Ex.Substitute(exponential.Arguments[0], free[0], Ex.Int(1)), out var rate)) return rate;
        }
        return 0;
    }

    /// <summary>An exponential that every term carries, so that e^(2x) cos(3x) - 2/3 e^(2x) sin(3x) is written e^(2x) (cos(3x) - 2/3 sin(3x)).</summary>
    private static string? CommonExponential(Dictionary<string, Term> poly, Atoms atoms)
        => poly.Values.First().Exponents.Where(p => p.Value > 0 && atoms.ByKey[p.Key] is FunctionExpression { Name: "exp", Arguments.Length: 1 })
            .Select(static p => p.Key).FirstOrDefault(key => poly.Values.All(t => t.Exponents.TryGetValue(key, out var power) && power > 0));

    private static bool IsConstant(string key, Atoms atoms) => atoms.ByKey[key] is SymbolExpression symbol && ConstantName().IsMatch(symbol.Name);

    private static bool IsPlainSymbol(string key, Atoms atoms) => atoms.ByKey[key] is SymbolExpression;

    private static ExpressionNode RenderTerm(Term term, Atoms atoms, bool fractions = false)
    {
        var factors = term.Exponents.Where(p => p.Value != 0)
            .OrderBy(p => IsPlainSymbol(p.Key, atoms) ? (IsConstant(p.Key, atoms) ? 0 : 1) : atoms.ByKey[p.Key] is FunctionExpression { Name: "exp" } ? 2 : 3)
            .ThenBy(p => p.Key, StringComparer.Ordinal).ToList();
        ExpressionNode? numerator = null, denominator = null;
        foreach (var (key, exponent) in factors)
        {
            var atom = atoms.ByKey[key] is FunctionExpression { Name: "exp", Arguments.Length: 1 } exponential ? new BinaryExpression("^", Ex.E, exponential.Arguments[0]) : atoms.ByKey[key];
            var magnitude = Math.Abs(exponent);
            var factor = magnitude == 1 ? atom : Ex.Pow(atom, magnitude);
            if (exponent > 0) numerator = numerator is null ? factor : Ex.Mul(numerator, factor);
            else denominator = denominator is null ? factor : Ex.Mul(denominator, factor);
        }
        if (fractions && denominator is null)
            return numerator is null ? Ex.Rat(term.Coefficient) : term.Coefficient == Rational.One ? numerator : Ex.Mul(Ex.Rat(term.Coefficient), numerator);
        var p = new Rational(term.Coefficient.Numerator, BigInteger.One);
        var q = term.Coefficient.Denominator;
        var top = numerator is null ? Ex.Rat(p) : Ex.IsOne(Ex.Rat(p)) ? numerator : Ex.Mul(Ex.Rat(p), numerator);
        var bottom = denominator is null ? (q.IsOne ? null : (ExpressionNode)Ex.Rat(new Rational(q, BigInteger.One))) : q.IsOne ? denominator : Ex.Mul(Ex.Rat(new Rational(q, BigInteger.One)), denominator);
        return bottom is null ? top : Ex.Div(top, bottom);
    }
}
