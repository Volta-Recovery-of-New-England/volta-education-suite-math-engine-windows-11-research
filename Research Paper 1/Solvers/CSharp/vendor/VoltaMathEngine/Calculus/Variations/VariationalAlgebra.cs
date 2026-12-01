using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// The exact operations every route here shares: differentiation that refuses rather than guesses, substitution, a three-valued identity test and a
/// readable form. An identity test answers true or false only when the decision is exact; null means undecided, and no caller may read null as
/// either answer.
/// </summary>
internal static class VariationalAlgebra
{
    private static readonly CalculusDifferentiator Differentiator = new();

    /// <summary>Differentiating a larger expression that is not a rational function takes too long to stay interactive, so it stops as resource-limited.</summary>
    internal const int MaximumDerivativeInput = 600;

    /// <summary>The exact partial derivative, or a stop when no exact rule applies or the result is too large.</summary>
    internal static ExpressionNode D(ExpressionNode expression, string variable)
    {
        if (RationalForm.TryFrom(expression) is { } rational) return rational.Derivative(variable).ToExpression();
        if (Ex.NodeCount(expression) > MaximumDerivativeInput)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the expression to differentiate with respect to {variable} has grown past {MaximumDerivativeInput} nodes");
        DerivativeResult result;
        try { result = Differentiator.Differentiate(expression, variable); }
        catch (InvalidOperationException ex) { throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the derivative with respect to {variable} grew too large ({ex.Message})"); }
        if (!result.IsExact || result.Expression is null)
            throw new VariationsStop(VariationsDisposition.Refused, $"no exact derivative of {ReadableMathFormatter.Format(expression)} with respect to {variable} is available{(result.Diagnostic is { } d ? $" ({d})" : "")}");
        // Repeated derivatives grow quickly unless each one is simplified before the next is taken, so the smaller of the two forms is kept.
        var tidy = Ex.Tidy(result.Expression);
        var simplified = Simplify(tidy);
        return Ex.NodeCount(simplified) <= Ex.NodeCount(tidy) ? simplified : tidy;
    }

    internal static ExpressionNode Substitute(ExpressionNode expression, IReadOnlyList<string> names, IReadOnlyList<ExpressionNode> values)
    {
        // Simultaneous substitution through fresh placeholders, so a value that mentions another name is not substituted again.
        var current = expression;
        var placeholders = names.Select((_, i) => $"zz_substitution_placeholder_{i}").ToArray();
        for (var i = 0; i < names.Count; i++) current = Ex.Substitute(current, names[i], Ex.Sym(placeholders[i]));
        for (var i = 0; i < names.Count; i++) current = Ex.Substitute(current, placeholders[i], values[i]);
        return current;
    }

    /// <summary>True or false when the expression is decided to be identically zero or not; null when it is undecided.</summary>
    internal static bool? IsIdenticallyZero(ExpressionNode expression) => DecideZero(expression).Value;

    /// <summary>True when the two expressions are decided equal, false when decided different, null when undecided.</summary>
    internal static bool? AreEqual(ExpressionNode left, ExpressionNode right) => IsIdenticallyZero(Ex.Sub(left, right));

    /// <summary>The same decision as <see cref="AreEqual"/>, with how it was reached.</summary>
    internal static ZeroDecision DecideEqual(ExpressionNode left, ExpressionNode right) => DecideZero(Ex.Sub(left, right));

    /// <summary>
    /// Decides whether an expression is identically zero. Zero is decided exactly: as a rational function (with at most one square root), or as a rational
    /// function once every transcendental subexpression is replaced by an independent symbol, which can only lose identities and never invent one.
    /// Nonzero is decided exactly for rational functions, and otherwise only by a certified enclosure at a rational point that excludes zero.
    /// Anything else is undecided.
    /// </summary>
    internal static ZeroDecision DecideZero(ExpressionNode expression)
    {
        var simplified = Simplify(expression);
        if (Ex.IsZero(simplified)) return new(true, AmpStatus.Exact);
        if (Ex.TryRational(simplified, out _)) return new(false, AmpStatus.Exact);
        var direct = RationalFunctionIdentity.IsIdenticallyZero(simplified);
        if (direct is not null) return new(direct, AmpStatus.Exact);
        if (Abstract(simplified) is { } abstracted && RationalFunctionIdentity.IsIdenticallyZero(abstracted) == true) return new(true, AmpStatus.Exact);
        if (RadicalIdentity(Abstract(simplified) ?? simplified) == true) return new(true, AmpStatus.Exact);
        return CertifiedNonzero(simplified) ? new(false, AmpStatus.Certified) : new(null, AmpStatus.Formal);
    }

    /// <summary>Folds special values such as sin(0) or ln(1) and simplifies through the shared simplifier, which never changes the value where it is defined.</summary>
    internal static ExpressionNode Simplify(ExpressionNode expression)
    {
        try { return Ex.SimplifyKeeping(expression, []); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return Ex.Tidy(expression); }
    }

    private static readonly HashSet<string> Algebraic = new(StringComparer.Ordinal) { "sqrt" };

    /// <summary>
    /// The expression as a reduced rational function in its transcendental subexpressions, each treated as an independent symbol and put back afterwards, so
    /// p/exp(x) − p/(2 exp(x)) becomes p/(2 exp(x)). Only identities that hold for every value of those symbols are used. Null when it does not apply.
    /// </summary>
    internal static ExpressionNode? RationalOverAtoms(ExpressionNode expression)
    {
        if (Abstract(expression, out var nodes) is not { } abstracted || RationalForm.TryFrom(abstracted) is not { } form) return null;
        var result = form.CancelSymbolFactors().ToExpression();
        foreach (var (name, node) in nodes) result = Ex.Substitute(result, name, node);
        return Ex.Tidy(result);
    }

    /// <summary>The smaller of an expression and its form from <see cref="RationalOverAtoms"/>.</summary>
    internal static ExpressionNode Smaller(ExpressionNode expression) =>
        RationalOverAtoms(expression) is { } rational && Ex.NodeCount(rational) < Ex.NodeCount(expression) ? rational : expression;

    private static ExpressionNode? Abstract(ExpressionNode expression) => Abstract(expression, out _);

    /// <summary>Every outermost transcendental subexpression (a function other than a square root, or a power with a non-rational exponent) as a fresh symbol.</summary>
    private static ExpressionNode? Abstract(ExpressionNode expression, out Dictionary<string, ExpressionNode> nodes) => Abstract(expression, false, out nodes);

    /// <summary>As above; with <paramref name="roots"/> every outermost square root is also a fresh symbol.</summary>
    private static ExpressionNode? Abstract(ExpressionNode expression, bool roots, out Dictionary<string, ExpressionNode> nodes)
    {
        var atoms = new Dictionary<string, string>(StringComparer.Ordinal);
        var named = nodes = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        var changed = false;
        var result = Walk(expression);
        return changed ? result : null;

        ExpressionNode Walk(ExpressionNode node)
        {
            var transcendental = node is FunctionExpression f && (roots || !Algebraic.Contains(f.Name))
                || node is BinaryExpression { Operator: "^" } power && !Ex.TryRational(power.Right, out _)
                || node is NamedConstantExpression;
            if (transcendental)
            {
                var key = node.CanonicalForm;
                if (!atoms.TryGetValue(key, out var name)) { atoms[key] = name = $"zz_transcendental_atom_{atoms.Count}"; named[name] = node; }
                changed = true;
                return Ex.Sym(name);
            }
            if (node.Children.IsDefaultOrEmpty) return node;
            return SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Walk)]);
        }
    }

    /// <summary>
    /// Zero for an expression with several square roots: each distinct root becomes a symbol s with s² = its radicand, the numerator of the resulting rational
    /// function is reduced so every root appears to at most the first power, and a reduced numerator that is the zero polynomial proves the expression zero
    /// wherever it is defined. A root whose radicand, reduced the same way, is c² times a product of earlier radicands to the powers ±1 is written as that
    /// product of earlier roots, which holds for real values because principal roots are not negative; this covers √(4y) = 2√y and a root of an expression in other roots,
    /// such as √(1 + x²/(1 − x²)) = 1/√(1 − x²). A nonzero reduced numerator decides nothing, because roots can still be dependent, so the answer is then null.
    /// </summary>
    private static bool? RadicalIdentity(ExpressionNode expression)
    {
        if (Radicals(expression) is not { } radicals || RationalForm.TryFrom(radicals.Rebuilt) is not { } form) return null;
        if (form.Numerator.IsZero) return true;
        return RationalForm.TryFrom(radicals.Reduce(form.Numerator)) is { } reduced && reduced.Numerator.IsZero ? true : null;
    }

    /// <summary>
    /// The expression with its square roots reduced as <see cref="RadicalIdentity"/> reduces them, with each remaining root written back as √ of its
    /// radicand, and the radicands of those roots. When <paramref name="positive"/> is given, a remaining root of a rational function N/D with a
    /// nonconstant denominator is split as √N/√D, or as √(−N)/√(−D), when the predicate accepts both parts, and a part that is the square of a rational
    /// number is taken out; √(1 + x²/(1 − x²)) becomes 1/√(1 − x²). The rewrite uses that principal roots of positive values are positive, so it equals
    /// the expression wherever every radicand returned is positive; a caller must establish that before using it. Null when there is no square root,
    /// when a root would need a tower of extensions, or when a power has a denominator other than 2.
    /// </summary>
    internal static (ExpressionNode Reduced, IReadOnlyList<ExpressionNode> Radicands)? ReduceRadicals(ExpressionNode expression, Func<ExpressionNode, bool>? positive = null)
    {
        if (Radicals(expression) is not { } radicals) return null;
        var reduced = RationalForm.TryFrom(radicals.Rebuilt) is { } form
            ? Ex.Div(radicals.Reduce(form.Numerator), radicals.Reduce(form.DenominatorProduct))
            : radicals.Rebuilt;
        var radicands = new List<ExpressionNode>();
        foreach (var (name, radicand) in radicals.Roots) reduced = Ex.Substitute(reduced, name, SplitRoot(radicand, positive, radicands));
        IReadOnlyList<ExpressionNode> found = radicands;
        return (Ex.Tidy(reduced), found);
    }

    /// <summary>√R, or √N/√D for R = N/D when both parts are accepted as positive, which makes the split exact; each root left is added to the radicands.</summary>
    private static ExpressionNode SplitRoot(ExpressionNode radicand, Func<ExpressionNode, bool>? positive, List<ExpressionNode> radicands)
    {
        if (positive is not null && RationalForm.TryFrom(radicand) is { } form && !Ex.TryRational(form.DenominatorProduct.ToExpression(), out _))
        {
            var numerator = form.Numerator.ToExpression();
            var denominator = form.DenominatorProduct.ToExpression();
            foreach (var (n, d) in new[] { (numerator, denominator), (Ex.Tidy(Ex.Neg(numerator)), Ex.Tidy(Ex.Neg(denominator))) })
                if (positive(n) && positive(d)) return Ex.Div(PrincipalRoot(n, radicands), PrincipalRoot(d, radicands));
        }
        return PrincipalRoot(radicand, radicands);
    }

    /// <summary>The rational root of a positive rational square, or √R with R added to the radicands.</summary>
    private static ExpressionNode PrincipalRoot(ExpressionNode radicand, List<ExpressionNode> radicands)
    {
        if (Ex.TryRational(radicand, out var c) && c > Rational.Zero && SquareRoot(c.Numerator, out var p) && SquareRoot(c.Denominator, out var q))
            return Ex.Rat(new Rational(p, q));
        radicands.Add(radicand);
        return Ex.Fn("sqrt", radicand);
    }

    /// <summary>The expression with every square root replaced by a root symbol, the roots with their radicands, and the reduction of even powers of them.</summary>
    private sealed record RadicalForm(ExpressionNode Rebuilt, IReadOnlyList<(string Name, ExpressionNode Radicand)> Roots, Func<SparsePolynomial, ExpressionNode> Reduce);

    private static RadicalForm? Radicals(ExpressionNode expression)
    {
        const int MatchedRoots = 4;
        var roots = new List<(string Name, ExpressionNode Radicand)>();
        var byKey = new Dictionary<string, int>(StringComparer.Ordinal);
        var rebuilt = Walk(expression);
        if (rebuilt is null || roots.Count == 0) return null;
        return new(rebuilt, roots, Reduce);

        // Every even power of a root symbol replaced by the power of its radicand, so each root is left to at most the first power.
        ExpressionNode Reduce(SparsePolynomial polynomial)
        {
            ExpressionNode sum = Ex.Int(0);
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                ExpressionNode term = Ex.Rat(coefficient);
                foreach (var (symbol, power) in monomial.Exponents)
                {
                    var root = roots.FindIndex(r => r.Name == symbol);
                    if (root < 0) { term = Ex.Mul(term, Ex.Pow(Ex.Sym(symbol), power)); continue; }
                    if (power % 2 == 1) term = Ex.Mul(term, Ex.Sym(symbol));
                    if (power / 2 > 0) term = Ex.Mul(term, Ex.Pow(roots[root].Radicand, power / 2));
                }
                sum = Ex.Add(sum, term);
            }
            return sum;
        }

        ExpressionNode? Walk(ExpressionNode node)
        {
            if (node is FunctionExpression { Name: "sqrt", Arguments: [var argument] })
                return Walk(argument) is { } inner ? Root(inner) : null;
            if (node is BinaryExpression { Operator: "^", Left: var b, Right: var e } && Ex.TryRational(e, out var q) && !q.Denominator.IsOne)
            {
                if (q.Denominator != 2 || Walk(b) is not { } inner || Root(inner) is not { } root) return null;
                return Ex.Pow(root, (int)q.Numerator);
            }
            if (node.Children.IsDefaultOrEmpty) return node;
            var children = new List<ExpressionNode>();
            foreach (var child in node.Children)
            {
                if (Walk(child) is not { } walked) return null;
                children.Add(walked);
            }
            return SymbolicTraversal.Rebuild(node, [.. children]);
        }

        ExpressionNode? Root(ExpressionNode radicand)
        {
            if (roots.Count > 0 && RationalForm.TryFrom(radicand) is { } radicandForm)
            {
                radicand = Ex.Div(Reduce(radicandForm.Numerator), Reduce(radicandForm.DenominatorProduct));
                if (Match(radicand) is { } matched) return matched;
            }
            // A root left inside a radicand after the reduction would need a tower of extensions, which is not attempted.
            if (roots.Any(r => Ex.Mentions(radicand, r.Name))) return null;
            var key = Ex.Tidy(radicand).CanonicalForm;
            if (!byKey.TryGetValue(key, out var index))
            {
                index = roots.Count;
                byKey[key] = index;
                roots.Add(($"zz_square_root_{index}", radicand));
            }
            return Ex.Sym(roots[index].Name);
        }

        // √R = c Π s_j^(e_j) when R / Π r_j^(e_j) is the constant c² with c > 0, for exponents e_j in {−1, 0, 1} on up to the first few roots.
        ExpressionNode? Match(ExpressionNode radicand)
        {
            var count = Math.Min(roots.Count, MatchedRoots);
            var exponents = new int[count];
            for (var code = 0; code < (int)Math.Pow(3, count); code++)
            {
                var rest = code;
                ExpressionNode quotient = radicand;
                for (var j = 0; j < count; j++)
                {
                    exponents[j] = rest % 3 - 1;
                    rest /= 3;
                    if (exponents[j] != 0) quotient = Ex.Mul(quotient, Ex.Pow(roots[j].Radicand, -exponents[j]));
                }
                if (RationalForm.TryFrom(quotient) is not { } q || q.Numerator.IsZero) continue;
                if (Ex.FreeSymbols(quotient).Any(v => !q.Derivative(v).Numerator.IsZero)) continue;
                // A constant form has numerator c times its denominator, so their leading coefficients give c.
                var denominator = q.DenominatorProduct;
                if (q.Numerator.LeadingTerm is not { } top || denominator.LeadingTerm is not { } bottom) continue;
                var c = top.Value / bottom.Value;
                if (c <= Rational.Zero || !SquareRoot(c.Numerator, out var p) || !SquareRoot(c.Denominator, out var r)) continue;
                ExpressionNode result = Ex.Rat(new Rational(p, r));
                for (var j = 0; j < count; j++)
                    if (exponents[j] != 0) result = Ex.Mul(result, Ex.Pow(Ex.Sym(roots[j].Name), exponents[j]));
                return result;
            }
            return null;
        }
    }

    private static bool SquareRoot(System.Numerics.BigInteger n, out System.Numerics.BigInteger root)
    {
        root = System.Numerics.BigInteger.Zero;
        if (n.Sign < 0) return false;
        if (n.IsZero) return true;
        if (n.GetBitLength() > 2000) return false;
        var x = (System.Numerics.BigInteger)Math.Sqrt((double)n);
        for (var step = 0; step < 200; step++)
        {
            var next = (x + n / x) / 2;
            if (System.Numerics.BigInteger.Abs(next - x) <= 1) { x = next; break; }
            x = next;
        }
        for (var candidate = x - 2; candidate <= x + 2; candidate++)
            if (candidate.Sign >= 0 && candidate * candidate == n) { root = candidate; return true; }
        return false;
    }

    private static readonly Rational[] SamplePoints = [new(3, 7), new(5, 11), new(7, 13), new(-2, 9), new(11, 17), new(13, 23)];

    /// <summary>True when, at one of a few rational points, a certified enclosure of the expression excludes zero; so it is not identically zero.</summary>
    private static bool CertifiedNonzero(ExpressionNode expression)
    {
        var free = Ex.FreeSymbols(expression);
        if (free.Count > 8) return false;
        for (var shift = 0; shift < 3; shift++)
        {
            var point = free.Select((_, i) => SamplePoints[(i + 2 * shift) % SamplePoints.Length] + new Rational(shift, 1)).ToArray();
            CertifiedEnclosure? enclosure;
            try { enclosure = BoxEnclosure.Of(expression, RationalBox.Point(free, point)); }
            catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException) { enclosure = null; }
            if (enclosure is not null && (enclosure.Lower > Rational.Zero || enclosure.Upper < Rational.Zero)) return true;
        }
        return false;
    }

    /// <summary>A polynomial is shown expanded and collected; anything else in its tidied form.</summary>
    internal static ExpressionNode Display(ExpressionNode expression)
    {
        var tidy = Ex.Tidy(SquaredRoots(Ex.Tidy(SquaredRoots(expression))));
        // Like terms that the rewrite brings together, as in (1 + y1^2) − y1^2, are combined by the shared simplifier when that is smaller.
        var simplified = Simplify(tidy);
        if (Ex.NodeCount(simplified) < Ex.NodeCount(tidy)) tidy = simplified;
        if (SparsePolynomial.TryFromExpression(tidy, out var polynomial)) return polynomial.ToDisplayExpression();
        var smaller = Smaller(tidy);
        return OverRoots(smaller) is { } overRoots && Ex.NodeCount(overRoots) < Ex.NodeCount(smaller) ? overRoots : smaller;
    }

    /// <summary>
    /// sqrt(u)^n written as u^(n/2) for even n and u^((n−1)/2)·sqrt(u) for odd n ≥ 3. (√u)² = u wherever √u is defined, for real and complex u alike,
    /// so the rewrite needs no condition; the converse, √(u²) = |u|, is not used.
    /// </summary>
    internal static ExpressionNode SquaredRoots(ExpressionNode expression) => SymbolicTraversal.Replace(expression, node =>
        node is BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "sqrt", Arguments: [var radicand] } root, Right: var power }
        && Ex.TryRational(power, out var n) && n.Denominator.IsOne && n.Numerator >= 2 && n.Numerator <= 64
            ? n.Numerator.IsEven ? Ex.Pow(radicand, (long)(n.Numerator / 2)) : Ex.Mul(Ex.Pow(radicand, (long)((n.Numerator - 1) / 2)), root)
            : null);

    /// <summary>
    /// The expression as a reduced rational function in its square roots and transcendental subexpressions, each an independent symbol. Identities that
    /// hold for every value of independent symbols hold for the originals, so nothing is invented; (√u)² = u must be applied first. Null when it does not apply.
    /// </summary>
    private static ExpressionNode? OverRoots(ExpressionNode expression)
    {
        // A root multiplied by itself as an atom comes back as (√u)²; rewriting it to u can let more cancel, so the reduction is repeated until it settles.
        ExpressionNode? reduced = null;
        var current = expression;
        for (var pass = 0; pass < 4; pass++)
        {
            if (Abstract(current, true, out var nodes) is not { } abstracted || RationalForm.TryFrom(abstracted) is not { } form) break;
            var result = form.CancelSymbolFactors().ToExpression();
            foreach (var (name, node) in nodes) result = Ex.Substitute(result, name, node);
            result = Ex.Tidy(SquaredRoots(Ex.Tidy(result)));
            if (reduced is not null && result.CanonicalForm == reduced.CanonicalForm) break;
            reduced = current = result;
        }
        return reduced;
    }

    /// <summary>
    /// The numerator of the expression as a rational function in its square roots and transcendental subexpressions, divided by its rational content and
    /// signed so its first term is positive: the equation expression = 0 with the denominator cleared. Null when the expression is not such a quotient.
    /// </summary>
    internal static ExpressionNode? ClearedNumerator(ExpressionNode expression)
    {
        var tidy = Ex.Tidy(SquaredRoots(Ex.Tidy(SquaredRoots(expression))));
        if (Abstract(tidy, true, out var nodes) is not { } abstracted || RationalForm.TryFrom(abstracted) is not { } form || form.Numerator.IsZero) return null;
        if (form.DenominatorProduct.TotalDegree <= 0) return null;
        var numerator = form.Numerator;
        var content = numerator.Terms.Values.Select(static c => System.Numerics.BigInteger.Abs(c.Numerator)).Aggregate(System.Numerics.BigInteger.GreatestCommonDivisor);
        var common = numerator.Terms.Values.Select(static c => c.Denominator).Aggregate(System.Numerics.BigInteger.One, static (a, b) => a / System.Numerics.BigInteger.GreatestCommonDivisor(a, b) * b);
        var scale = new Rational(common, content);
        var first = numerator.Scale(scale).ToDisplayExpression();
        while (first is BinaryExpression { Operator: "+" or "-" } sum) first = sum.Left;
        if (first is UnaryExpression { Operator: "-" } || Ex.TryRational(first, out var leading) && leading < Rational.Zero) scale = -scale;
        var result = numerator.Scale(scale).ToDisplayExpression();
        foreach (var (name, node) in nodes) result = Ex.Substitute(result, name, node);
        return Ex.Tidy(SquaredRoots(result));
    }

    internal static bool IsPolynomial(ExpressionNode expression, out SparsePolynomial polynomial) => SparsePolynomial.TryFromExpression(Ex.Tidy(expression), out polynomial);

    internal static string Text(ExpressionNode expression) => ReadableMathFormatter.Format(Display(expression));
}

/// <summary>A three-valued zero test and how it was decided: exact, or certified by an enclosure. A null value is undecided and means neither answer.</summary>
internal readonly record struct ZeroDecision(bool? Value, AmpStatus Status);
