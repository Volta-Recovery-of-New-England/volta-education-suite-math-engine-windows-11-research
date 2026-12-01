using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text.RegularExpressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Groebner;

/// <summary>
/// Calculator calls for Gröbner bases: monomial orders, multivariate division, S-polynomials, Buchberger's criterion and algorithm, reduced bases,
/// ideal membership and comparison, elimination, resultants, dimension, zero-dimensional solving, triangular resolution, multiplicities, residual
/// verification and resource caps. Coefficients are exact rationals, or integers modulo a prime with modulus(p). Every Gröbner computation runs
/// under caps (gblimits(pairs, size, degree, seconds) raises them) and reports the resources it used.
/// </summary>
internal static partial class GroebnerOperations
{
    internal const string OrderName = "monomial-order";
    internal const string LeadName = "leading-term";
    internal const string CompareName = "monomial-compare";
    internal const string SelectName = "order-select";
    internal const string DivideName = "multivariate-divide";
    internal const string NormalFormName = "groebner-normal-form";
    internal const string SPolyName = "s-polynomial";
    internal const string PairsName = "s-pair-list";
    internal const string CriterionName = "buchberger-criterion";
    internal const string BuchbergerName = "buchberger-algorithm";
    internal const string ReducedName = "reduced-groebner-basis";
    internal const string ReduceBasisName = "groebner-basis-reduce";
    internal const string MemberName = "ideal-membership";
    internal const string IdealCompareName = "ideal-compare";
    internal const string EliminateName = "ideal-eliminate";
    internal const string ResultantName = "resultant-eliminate";
    internal const string ResultantCheckName = "resultant-groebner-check";
    internal const string DimensionName = "ideal-dimension";
    internal const string SolveName = "zero-dimensional-solve";
    internal const string TriangularName = "triangular-layers";
    internal const string BackSubstituteName = "lex-back-substitute";
    internal const string MultiplicityName = "solution-multiplicities";
    internal const string RadicalName = "zero-dimensional-radical";
    internal const string VerifyName = "polynomial-system-verify";
    internal const string LimitsName = "groebner-limits";

    /// <summary>The most variables and generators a call accepts.</summary>
    internal const int MaximumVariables = 8;
    internal const int MaximumGenerators = 200;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (OrderName, "Checks a monomial order (lex, grlex, grevlex, weighted(vector(w), tiebreak), block(k) or a matrix order) against the axioms and states its rule: gborder(order, vector(x, y))", (e, _) => Guard(e, OrderName, "gborder", 2, 2, Order)),
        (LeadName, "The leading term of a polynomial under a monomial order, with its leading monomial and coefficient: gblead(p, vector(x, y), order)", (e, _) => Guard(e, LeadName, "gblead", 3, 4, Lead)),
        (CompareName, "Compares two monomials under a monomial order: 1 if the first is larger, −1 if smaller, 0 if equal: gbmonocmp(a, b, vector(x, y), order)", (e, _) => Guard(e, CompareName, "gbmonocmp", 4, 4, CompareMonomials)),
        (SelectName, "The recommended monomial order for a task (elimination, membership, equality or dimension), with its reason: gbselect(task)", (e, _) => Guard(e, SelectName, "gbselect", 1, 1, Select)),
        (DivideName, "Multivariate division with remainder f = Σ qᵢfᵢ + r, using the first divisor whose leading term divides: gbdivide(f, vector(f1, …), vector(x, y), order) with an optional step cap", (e, _) => Guard(e, DivideName, "gbdivide", 4, 6, Divide)),
        (NormalFormName, "The normal form of f modulo G, after checking that G is a Gröbner basis: gbnormalform(f, vector(g1, …), vector(x, y), order)", (e, _) => Guard(e, NormalFormName, "gbnormalform", 4, 6, NormalForm)),
        (SPolyName, "The S-polynomial S(f, g) = (L/LT(f))·f − (L/LT(g))·g, L the lcm of the leading monomials: gbspoly(f, g, vector(x, y), order)", (e, _) => Guard(e, SPolyName, "gbspoly", 4, 5, SPoly)),
        (PairsName, "Every pair (i, j), i < j, of nonzero elements of a list, the smaller index first: gbpairs(vector(g1, …), vector(x, y), order)", (e, _) => Guard(e, PairsName, "gbpairs", 3, 3, Pairs)),
        (CriterionName, "Buchberger's criterion: whether a list is a Gröbner basis, with the first failing pair (or every one with audit) and the pairs skipped by product: isgroebner(vector(g1, …), vector(x, y), order)", (e, _) => Guard(e, CriterionName, "isgroebner", 3, 7, Criterion)),
        (BuchbergerName, "Buchberger's algorithm with the normal pair strategy, under resource caps; the basis is not reduced: buchberger(vector(f1, …), vector(x, y), order)", (e, _) => Guard(e, BuchbergerName, "buchberger", 3, 6, RunBuchberger)),
        (ReducedName, "The reduced Gröbner basis of an ideal (monic, sorted by leading monomial), a function of the ideal and the order alone: groebner(vector(f1, …), vector(x, y), order)", (e, _) => Guard(e, ReducedName, "groebner", 3, 6, Reduced)),
        (ReduceBasisName, "Reduces a Gröbner basis (checked first) to the reduced basis: gbreduce(vector(g1, …), vector(x, y), order)", (e, _) => Guard(e, ReduceBasisName, "gbreduce", 3, 6, ReduceBasis)),
        (MemberName, "Ideal membership: f ∈ ⟨F⟩ exactly when its normal form modulo the reduced basis is 0: gbmember(f, vector(f1, …), vector(x, y), order)", (e, _) => Guard(e, MemberName, "gbmember", 4, 7, Member)),
        (IdealCompareName, "Compares two ideals for one order: equal, strictly-contained, strictly-contains or incomparable, with failing generators: gbideals(vector(f1, …), vector(h1, …), vector(x, y), order)", (e, _) => Guard(e, IdealCompareName, "gbideals", 4, 8, CompareIdeals)),
        (EliminateName, "The elimination ideal ⟨F⟩ ∩ K[remaining variables] from a lex (or, with block, a block-order) basis: gbeliminate(vector(f1, …), vector(x), vector(x, y, z))", (e, _) => Guard(e, EliminateName, "gbeliminate", 3, 7, Eliminate)),
        (ResultantName, "The resultant Res_x(f, g) as the Sylvester determinant: gbresultant(f, g, x, vector(x, y, z))", (e, _) => Guard(e, ResultantName, "gbresultant", 4, 4, Resultant)),
        (ResultantCheckName, "Checks Res_x(f, g) against the elimination ideal of ⟨F⟩ and flags possible extraneous factors: gbrescheck(f, g, vector(f1, …), x, vector(x, y, z))", (e, _) => Guard(e, ResultantCheckName, "gbrescheck", 5, 5, ResultantCheck)),
        (DimensionName, "The dimension of a polynomial system from its leading monomials, and the quotient dimension when it is zero-dimensional (−1 for no solutions): gbdim(vector(f1, …), vector(x, y))", (e, _) => Guard(e, DimensionName, "gbdim", 2, 6, Dimension)),
        (SolveName, "Every complex solution of a zero-dimensional system with its multiplicity, from a rational univariate representation; real solutions in certified boxes: gbsolve(vector(f1, …), vector(x, y)) with optional digits", (e, _) => Guard(e, SolveName, "gbsolve", 2, 4, Solve)),
        (TriangularName, "The triangular layers of the lex basis of a zero-dimensional system, last variable first: gbtriangular(vector(f1, …), vector(x, y))", (e, _) => Guard(e, TriangularName, "gbtriangular", 2, 3, TriangularLayers)),
        (BackSubstituteName, "Solves a zero-dimensional system layer by layer from its lex basis, in floating point: gbbacksub(vector(f1, …), vector(x, y)) with optional digits", (e, _) => Guard(e, BackSubstituteName, "gbbacksub", 2, 4, BackSubstitute)),
        (MultiplicityName, "Each solution of a zero-dimensional system as an exact algebraic number with its multiplicity; the multiplicities sum to the quotient dimension: gbmult(vector(f1, …), vector(x, y))", (e, _) => Guard(e, MultiplicityName, "gbmult", 2, 3, Multiplicities)),
        (RadicalName, "Whether a zero-dimensional ideal is radical (quotient dimension equal to the number of distinct solutions), with its radical: gbradical(vector(f1, …), vector(x, y))", (e, _) => Guard(e, RadicalName, "gbradical", 2, 3, Radical)),
        (VerifyName, "Residuals of a polynomial system at its solutions, the count against the number of solutions, and a Jacobian condition estimate: gbverify(vector(f1, …), vector(x, y)) or with points vector(vector(a, b), …)", (e, _) => Guard(e, VerifyName, "gbverify", 2, 5, Verify)),
        (LimitsName, "Resource caps for Gröbner computations (S-pairs, basis size, degree, seconds), passed as an option to the other calls: gblimits(pairs, size, degree, seconds)", (e, _) => Guard(e, LimitsName, "gblimits", 4, 4, Limits)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (GroebnerRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (PolynomialOptimizationRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- reporting ---------------------------------------------------------------------------------------------------------------------------------

    private static readonly Regex Indexed = new(@"(?<![\p{L}\p{N}_])x(\d+)(?![\p{N}_])", RegexOptions.CultureInvariant);

    /// <summary>The engine numbers variables x1, …, xn in some notes; this renames them to the variables the user gave.</summary>
    private static string Rename(string text, IReadOnlyList<string> names)
        => Indexed.Replace(text, m => int.TryParse(m.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var i) && i >= 1 && i <= names.Count ? names[i - 1] : m.Value);

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IReadOnlyList<string>? names, IEnumerable<string?> notes)
    {
        var list = notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)).Select(n => names is null ? n : Rename(n, names)).Distinct(StringComparer.Ordinal);
        return ApproximationOperations.Report(operation, answer, status, list);
    }

    private static ExpressionNode Word(string text) => LiteralExpression.Text(text);

    private static ExpressionNode Vector(IEnumerable<ExpressionNode> items) => Ex.Fn("vector", [.. items]);

    private static ExpressionNode PolyNode(GbRing ring, GbPolynomial p, IReadOnlyList<string> names) => p.IsZero ? Ex.Int(0) : ring.ToExact(p).ToExpression(names);

    /// <summary>The answer when a system has no solution: a vector cannot be empty.</summary>
    internal const string NoSolution = "no solution";

    /// <summary>A list of polynomials; the empty list (a basis of the zero ideal) is written vector(0), which generates the same ideal.</summary>
    private static ExpressionNode List(GbRing ring, IEnumerable<GbPolynomial> list, IReadOnlyList<string> names)
    {
        var items = list.Select(p => PolyNode(ring, p, names)).ToList();
        return items.Count == 0 ? Vector([Ex.Int(0)]) : Vector(items);
    }

    private static string ListText(GbRing ring, IEnumerable<GbPolynomial> list, IReadOnlyList<string> names) => "{" + string.Join(", ", list.Select(p => ring.Text(p, names))) + "}";

    private static string Setting(GbRing ring) => $"order {ring.Order.Name}; {ring.Order.Rule}; coefficients in {ring.Field.Name}";

    private static string G(double value) => double.IsPositiveInfinity(value) ? "infinite" : value.ToString("G6", CultureInfo.InvariantCulture);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static ImmutableArray<string> Names(ExpressionNode node)
    {
        var items = node is FunctionExpression { Name: "vector", Arguments: var a } ? a : [node];
        if (items.Length == 0 || items.Any(static i => i is not SymbolExpression))
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "the variables must be a symbol or a vector of symbols, such as vector(x, y)");
        var names = items.Select(static i => ((SymbolExpression)i).Name).ToImmutableArray();
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "a variable is listed twice");
        if (names.Length > MaximumVariables)
            throw new GroebnerRefusal(GroebnerCodes.SizeCap, $"{names.Length} variables were given; at most {MaximumVariables} are accepted");
        return names;
    }

    private static ImmutableArray<ExpressionNode> Items(ExpressionNode node)
        => node is FunctionExpression { Name: "vector", Arguments: var a } ? a : [node];

    private static ExactPolynomial Exact(ExpressionNode node, IReadOnlyList<string> names) => ExactPolynomial.FromExpression(node, names);

    private static List<ExactPolynomial> ExactList(ExpressionNode node, IReadOnlyList<string> names)
    {
        var items = Items(node);
        if (items.Length > MaximumGenerators)
            throw new GroebnerRefusal(GroebnerCodes.SizeCap, $"{items.Length} polynomials were given; at most {MaximumGenerators} are accepted");
        return [.. items.Select(i => Exact(i, names))];
    }

    private static int Integer(ExpressionNode node, string what, long minimum, long maximum)
    {
        if (!Ex.TryRational(node, out var value) || value.Denominator != 1 || value < new Rational(minimum, 1) || value > new Rational(maximum, 1))
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the {what} must be a whole number from {minimum} to {maximum}");
        return (int)value.Numerator;
    }

    private static bool IsOrder(ExpressionNode node)
        => node is SymbolExpression { Name: "lex" or "grlex" or "grevlex" } or FunctionExpression { Name: "weighted" or "block" } or MatrixExpression;

    /// <summary>An order argument: lex, grlex, grevlex, weighted(vector(w)) or weighted(vector(w), tiebreak), block(k) or block(k, order, order), or a matrix.</summary>
    private static MonomialOrder ReadOrder(ExpressionNode node, int n)
    {
        switch (node)
        {
            case SymbolExpression { Name: "lex" }: return MonomialOrder.Lex(n);
            case SymbolExpression { Name: "grlex" }: return MonomialOrder.Grlex(n);
            case SymbolExpression { Name: "grevlex" }: return MonomialOrder.Grevlex(n);
            case FunctionExpression { Name: "weighted", Arguments: var a } when a.Length is 1 or 2:
            {
                var weights = Items(a[0]).Select((w, i) => Ex.TryRational(w, out var r) ? r
                    : throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"weight {i + 1} must be a rational number")).ToList();
                var tiebreak = a.Length == 2 ? ReadOrder(a[1], n) : MonomialOrder.Lex(n);
                return MonomialOrder.Weighted(weights, tiebreak);
            }
            case FunctionExpression { Name: "block", Arguments: var a } when a.Length is 1 or 3:
            {
                var k = Integer(a[0], "block size", 1, Math.Max(1, n - 1));
                var first = a.Length == 3 ? ReadOrder(a[1], k) : MonomialOrder.Grevlex(k);
                var second = a.Length == 3 ? ReadOrder(a[2], n - k) : MonomialOrder.Grevlex(n - k);
                return MonomialOrder.Block(n, k, first, second);
            }
            case MatrixExpression m:
            {
                if (m.Columns != n)
                    throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the order matrix has {m.Columns} columns for {n} variables");
                var rows = new Rational[m.Rows, m.Columns];
                for (var i = 0; i < m.Rows; i++)
                    for (var j = 0; j < m.Columns; j++)
                        rows[i, j] = Ex.TryRational(m[i, j], out var r) ? r : throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"matrix entry ({i + 1}, {j + 1}) must be a rational number");
                return MonomialOrder.Matrix(rows);
            }
            default:
                throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "the order must be lex, grlex, grevlex, weighted(vector(w1, …), tiebreak), block(k) or a matrix matrix(row(…), …)");
        }
    }

    private sealed record Options(bool Product, bool Audit, bool Block, bool Solutions, CoefficientField Field, GroebnerLimits Limits, MonomialOrder? Order, int? Digits, ExpressionNode? Points);

    /// <summary>Trailing options: product, audit, block, solutions, modulus(p), gblimits(pairs, size, degree, seconds), an order, digits, or points.</summary>
    private static Options ReadOptions(IEnumerable<ExpressionNode> nodes, int n, params string[] allowed)
    {
        var o = new Options(false, false, false, false, CoefficientField.Rationals, GroebnerLimits.Default, null, null, null);
        foreach (var node in nodes)
        {
            switch (node)
            {
                case SymbolExpression { Name: "product" } when allowed.Contains("product"): o = o with { Product = true }; break;
                case SymbolExpression { Name: "audit" } when allowed.Contains("audit"): o = o with { Audit = true }; break;
                case SymbolExpression { Name: "block" } when allowed.Contains("block"): o = o with { Block = true }; break;
                case SymbolExpression { Name: "solutions" } when allowed.Contains("solutions"): o = o with { Solutions = true }; break;
                case FunctionExpression { Name: "modulus", Arguments.Length: 1 } m when allowed.Contains("modulus"):
                    if (!Ex.TryRational(m.Arguments[0], out var p) || p.Denominator != 1)
                        throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "the modulus must be a whole number");
                    o = o with { Field = CoefficientField.Prime(p.Numerator) };
                    break;
                case FunctionExpression { Name: "gblimits", Arguments.Length: 4 } l when allowed.Contains("limits"): o = o with { Limits = ReadLimits(l) }; break;
                case FunctionExpression { Name: "vector" } when allowed.Contains("points"): o = o with { Points = node }; break;
                case var x when allowed.Contains("order") && IsOrder(x): o = o with { Order = ReadOrder(x, n) }; break;
                case var x when allowed.Contains("digits") && Ex.TryRational(x, out _): o = o with { Digits = Integer(x, "number of digits", 1, ZeroDimensional.MaximumCertifiedDigits) }; break;
                default:
                    throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"{node.CanonicalForm} is not an option here; the options are {string.Join(", ", allowed.Select(Describe))}");
            }
        }
        return o;
    }

    private static string Describe(string option) => option switch
    {
        "modulus" => "modulus(p)",
        "limits" => "gblimits(pairs, size, degree, seconds)",
        "order" => "an order",
        "digits" => "a number of digits",
        "points" => "points vector(vector(…), …)",
        _ => option,
    };

    private static GroebnerLimits ReadLimits(FunctionExpression f)
    {
        var c = GroebnerLimits.Ceiling;
        var pairs = Integer(f.Arguments[0], "pair cap", 0, c.Pairs);
        var size = Integer(f.Arguments[1], "basis-size cap", 1, c.Size);
        var degree = Integer(f.Arguments[2], "degree cap", 0, c.Degree);
        if (!Ex.TryRational(f.Arguments[3], out var seconds) || seconds < Rational.Zero || seconds > new Rational((long)c.Seconds, 1))
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the time cap must be a number of seconds from 0 to {c.Seconds}");
        return new(pairs, size, degree, seconds.ToDouble());
    }

    private static GbRing Ring(int n, MonomialOrder order, CoefficientField field) => new(n, order, field);

    private static GbPolynomial NonZero(GbPolynomial p, string what)
        => p.IsZero ? throw new GroebnerRefusal(GroebnerCodes.ZeroPolynomial, $"the {what} is the zero polynomial, which has no leading term") : p;

    private static Monomial ReadMonomial(ExpressionNode node, IReadOnlyList<string> names, string what)
    {
        var p = Exact(node, names);
        if (p.Terms.Count != 1 || p.Terms.Single().Value != Rational.One)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the {what} must be a monomial with coefficient 1, such as x^2*y");
        return p.Terms.Single().Key;
    }

    // ---- orders ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Order(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var order = ReadOrder(f.Arguments[0], names.Length);
        var single = names.Length == 1 ? "a ring in one variable has a single monomial order (xᵏ < xᵏ⁺¹), so every order here agrees" : null;
        return Report(OrderName, Word(order.Name), ApproximationStatus.Exact, names,
            [order.Rule, $"variables ordered {string.Join(" > ", names)}", "checked: total, multiplicative and a well-order, so every division with it terminates", single]);
    }

    private static SymbolicResult Lead(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var o = ReadOptions(f.Arguments.Skip(3), names.Length, "modulus");
        var ring = Ring(names.Length, ReadOrder(f.Arguments[2], names.Length), o.Field);
        var p = NonZero(ring.FromExact(Exact(f.Arguments[0], names)), "polynomial");
        var lm = ring.Term(p.LeadingMonomial);
        var term = ring.Combine(ring.Zero, p.LeadingCoefficient, p.LeadingMonomial, ring.One);
        return Report(LeadName, PolyNode(ring, term, names), ApproximationStatus.Exact, names,
            [$"leading monomial {ring.Text(lm, names)}", $"leading coefficient {p.LeadingCoefficient}", $"leading term {ring.Text(term, names)}", Setting(ring)]);
    }

    private static SymbolicResult CompareMonomials(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var order = ReadOrder(f.Arguments[3], names.Length);
        var a = ReadMonomial(f.Arguments[0], names, "first monomial");
        var b = ReadMonomial(f.Arguments[1], names, "second monomial");
        var c = Math.Sign(order.Compare(a, b));
        var relation = c > 0 ? ">" : c < 0 ? "<" : "=";
        var ta = ExactPolynomial.Term(a, Rational.One).ToText(names);
        var tb = ExactPolynomial.Term(b, Rational.One).ToText(names);
        return Report(CompareName, Ex.Int(c), ApproximationStatus.Exact, names, [$"{ta} {relation} {tb} under {order.Name}", order.Rule]);
    }

    private static SymbolicResult Select(FunctionExpression f)
    {
        if (f.Arguments[0] is not SymbolExpression { Name: var task })
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the task must be one of {string.Join(", ", OrderSelection.Tasks)}");
        var choice = OrderSelection.Select(task);
        return Report(SelectName, Word(choice.Order), ApproximationStatus.Exact, null,
            [choice.Reason, "a recommendation only: the other monomial orders give correct answers too, often at a different cost", "no order is claimed to give the smallest basis"]);
    }

    // ---- division and S-polynomials ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Divide(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var n = names.Length;
        var order = ReadOrder(f.Arguments[3], n);
        int? maxSteps = null;
        var rest = f.Arguments.Skip(4).ToList();
        if (rest.Count > 0 && Ex.TryRational(rest[0], out _))
        {
            maxSteps = Integer(rest[0], "step cap", 1, 10_000_000);
            rest.RemoveAt(0);
        }
        var o = ReadOptions(rest, n, "modulus");
        var ring = Ring(n, order, o.Field);
        var dividend = ring.FromExact(Exact(f.Arguments[0], names));
        var divisors = ExactList(f.Arguments[1], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(GroebnerLimits.Default);
        var result = ring.Divide(dividend, divisors, budget, maxSteps);

        // The division identity, re-expanded exactly.
        var expanded = result.Remainder;
        for (var i = 0; i < divisors.Count; i++) expanded = ring.Add(expanded, ring.Multiply(result.Quotients[i], divisors[i]));
        if (!ring.Equal(expanded, dividend)) throw new InvalidOperationException("the division identity failed");
        var leads = divisors.Where(static d => !d.IsZero).Select(static d => d.LeadingMonomial).ToList();
        if (result.Remainder.Monomials.Any(m => leads.Any(l => l.Divides(m)))) throw new InvalidOperationException("a remainder term is divisible by a leading term");

        var zeros = Enumerable.Range(0, divisors.Count).Where(i => divisors[i].IsZero).Select(i => i + 1).ToList();
        var constant = divisors.Any(static d => d.IsConstant) ? "a divisor is a nonzero constant, so every polynomial reduces to 0" : null;
        var answer = Vector([PolyNode(ring, result.Remainder, names), List(ring, result.Quotients, names)]);
        return Report(DivideName, answer, ApproximationStatus.Exact, names,
            [$"remainder r = {ring.Text(result.Remainder, names)}",
             $"quotients ({string.Join(", ", result.Quotients.Select(q => ring.Text(q, names)))})",
             $"checked: f = Σ qᵢ·fᵢ + r holds exactly and no term of r is divisible by a leading term of the divisors ({result.Steps} division steps)",
             zeros.Count > 0 ? $"divisor(s) {string.Join(", ", zeros)} are zero and were skipped" : null,
             constant,
             "the remainder depends on the order of the divisors unless they form a Gröbner basis; r = 0 is not necessary for membership otherwise",
             Setting(ring)]);
    }

    private static SymbolicResult NormalForm(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(4), n, "modulus", "limits");
        var ring = Ring(n, ReadOrder(f.Arguments[3], n), o.Field);
        var basis = ExactList(f.Arguments[1], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var check = Buchberger.Check(ring, basis, budget, product: false, audit: false);
        if (!check.IsBasis)
        {
            var (pair, remainder) = check.Witnesses[0];
            throw new GroebnerRefusal(GroebnerCodes.NotAGroebnerBasis,
                $"the list is not a Gröbner basis for {ring.Order.Name}: S{pair} reduces to {ring.Text(remainder, names)} ≠ 0, so a remainder modulo it is not a normal form; compute groebner(…) first");
        }
        var nf = ring.Remainder(ring.FromExact(Exact(f.Arguments[0], names)), basis, budget);
        return Report(NormalFormName, PolyNode(ring, nf, names), ApproximationStatus.Exact, names,
            [$"normal form {ring.Text(nf, names)}", $"checked first: the list passed Buchberger's criterion on all {check.Tested} pairs, so the normal form is unique",
             nf.IsZero ? "the normal form is 0, so f lies in the ideal" : "the normal form is not 0, so f does not lie in the ideal", Setting(ring), budget.Record]);
    }

    private static SymbolicResult SPoly(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(4), n, "modulus");
        var ring = Ring(n, ReadOrder(f.Arguments[3], n), o.Field);
        var a = ring.FromExact(Exact(f.Arguments[0], names));
        var b = ring.FromExact(Exact(f.Arguments[1], names));
        var s = ring.SPolynomial(a, b);
        var l = GbRing.Lcm(a.LeadingMonomial, b.LeadingMonomial);
        if (!s.IsZero && ring.Order.Compare(s.LeadingMonomial, l) >= 0) throw new InvalidOperationException("the leading terms did not cancel");
        var coprime = GbRing.Coprime(a.LeadingMonomial, b.LeadingMonomial)
            ? "the leading monomials are coprime: the product criterion would skip this pair in Buchberger's algorithm (a separate rule; the S-polynomial itself need not be 0)" : null;
        return Report(SPolyName, PolyNode(ring, s, names), ApproximationStatus.Exact, names,
            [$"S(f, g) = {ring.Text(s, names)}", $"lcm of the leading monomials L = {ring.Text(ring.Term(l), names)}",
             "checked: the leading monomial of S is smaller than L (or S = 0)", "S(g, f) = −S(f, g)", coprime, Setting(ring)]);
    }

    private static SymbolicResult Pairs(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var n = names.Length;
        var ring = Ring(n, ReadOrder(f.Arguments[2], n), CoefficientField.Rationals);
        var basis = ExactList(f.Arguments[0], names).Select(ring.FromExact).ToList();
        var pairs = Buchberger.Pairs(basis);
        var zeros = Enumerable.Range(0, basis.Count).Where(i => basis[i].IsZero).Select(i => i + 1).ToList();
        return Report(PairsName, pairs.Count == 0 ? Word("no pairs") : Vector(pairs.Select(p => Vector([Ex.Int(p.I + 1), Ex.Int(p.J + 1)]))), ApproximationStatus.Exact, names,
            [$"{pairs.Count} pair(s), the smaller index first", zeros.Count > 0 ? $"entries {string.Join(", ", zeros)} are zero and take part in no pair" : null]);
    }

    // ---- criterion, algorithm, reduced bases -------------------------------------------------------------------------------------------------------

    private static (ImmutableArray<string> Names, GbRing Ring, List<GbPolynomial> List, Options Options) Setup(FunctionExpression f, int listAt, int namesAt, int orderAt, params string[] allowed)
    {
        var names = Names(f.Arguments[namesAt]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(orderAt + 1), n, allowed);
        var ring = Ring(n, ReadOrder(f.Arguments[orderAt], n), o.Field);
        return (names, ring, [.. ExactList(f.Arguments[listAt], names).Select(ring.FromExact)], o);
    }

    private static SymbolicResult Criterion(FunctionExpression f)
    {
        var (names, ring, basis, o) = Setup(f, 0, 1, 2, "product", "audit", "modulus", "limits");
        var budget = new GroebnerBudget(o.Limits);
        var report = Buchberger.Check(ring, basis, budget, o.Product, o.Audit);
        var notes = new List<string?>
        {
            report.IsBasis ? $"every one of the {report.Tested} tested S-polynomials reduces to 0, so the list is a Gröbner basis" : null,
        };
        foreach (var (pair, remainder) in report.Witnesses)
            notes.Add($"witness: S{pair} reduces to {ring.Text(remainder, names)} ≠ 0");
        notes.Add(o.Product
            ? $"product criterion on: {report.Skipped.Count} pair(s) with coprime leading monomials skipped{(report.Skipped.Count > 0 ? ": " + string.Join(", ", report.Skipped) : "")}"
            : "no criterion: every pair was tested (criteria are opt-in)");
        notes.Add(o.Audit ? "audit mode: every pair was tested and every failing pair is listed" : "witness mode: the test stops at the first failing pair");
        if (report.ZeroEntries.Count > 0) notes.Add($"entries {string.Join(", ", report.ZeroEntries.Select(i => i + 1))} are zero and were skipped");
        if (basis.Any(static g => g.IsConstant)) notes.Add("the list contains a nonzero constant: it generates the unit ideal");
        notes.Add(Setting(ring));
        notes.Add(budget.Record);
        return Report(CriterionName, Word(report.IsBasis ? "true" : "false"), ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult RunBuchberger(FunctionExpression f)
    {
        var (names, ring, generators, o) = Setup(f, 0, 1, 2, "product", "modulus", "limits");
        var budget = new GroebnerBudget(o.Limits);
        var result = Buchberger.Run(ring, generators, budget, o.Product);
        var check = Buchberger.Check(ring, result.Basis, budget, product: false, audit: false);
        if (!check.IsBasis) throw new InvalidOperationException("Buchberger's algorithm returned a list that fails the criterion");
        return Report(BuchbergerName, List(ring, result.Basis, names), ApproximationStatus.Exact, names,
            [$"{result.Basis.Count} element(s); {result.PairsProcessed} S-pair(s) processed, {result.Added} element(s) added",
             result.UnitShortcut ? "a nonzero constant lies in the ideal, so the basis is {1}" : null,
             o.Product ? $"product criterion on: {result.Skipped.Count} pair(s) skipped" : "no criterion: every pair was processed",
             "pair selection: smallest lcm degree first, ties by index (the normal strategy)",
             $"checked: the output passes Buchberger's criterion on all {check.Tested} pairs, and every added element is a remainder of an S-polynomial, so the ideal is unchanged",
             "the basis is neither minimal nor reduced; groebner(…) returns the reduced basis",
             Setting(ring), budget.Record]);
    }

    private static SymbolicResult Reduced(FunctionExpression f)
    {
        var (names, ring, generators, o) = Setup(f, 0, 1, 2, "product", "modulus", "limits");
        var budget = new GroebnerBudget(o.Limits);
        var basis = Buchberger.ReducedBasis(ring, generators, budget, o.Product);
        return ReducedReport(ReducedName, ring, basis, names, budget, null);
    }

    private static SymbolicResult ReducedReport(string operation, GbRing ring, IReadOnlyList<GbPolynomial> basis, IReadOnlyList<string> names, GroebnerBudget budget, string? extra)
    {
        var check = Buchberger.Check(ring, basis, budget, product: false, audit: false);
        if (!check.IsBasis) throw new InvalidOperationException("the reduced basis fails Buchberger's criterion");
        var unit = basis.Count == 1 && basis[0].IsConstant;
        return Report(operation, List(ring, basis, names), ApproximationStatus.Exact, names,
            [$"{basis.Count} element(s), monic, sorted by leading monomial (largest first); leading monomials {string.Join(", ", basis.Select(g => ring.Text(ring.Term(g.LeadingMonomial), names)))}",
             unit ? "the ideal is the unit ideal" : basis.Count == 0 ? "the zero ideal: its reduced basis is empty" : null,
             $"checked: the basis passes Buchberger's criterion on all {check.Tested} pairs",
             "for a fixed order the reduced basis depends on the ideal alone, not on the generators or their order",
             extra, Setting(ring), budget.Record]);
    }

    private static SymbolicResult ReduceBasis(FunctionExpression f)
    {
        var (names, ring, basis, o) = Setup(f, 0, 1, 2, "modulus", "limits");
        var budget = new GroebnerBudget(o.Limits);
        var check = Buchberger.Check(ring, basis, budget, product: false, audit: false);
        if (!check.IsBasis)
        {
            var (pair, remainder) = check.Witnesses[0];
            throw new GroebnerRefusal(GroebnerCodes.InputNotGroebner, $"the list is not a Gröbner basis for {ring.Order.Name}: S{pair} reduces to {ring.Text(remainder, names)} ≠ 0");
        }
        return ReducedReport(ReduceBasisName, ring, Buchberger.Reduce(ring, basis, budget), names, budget, "checked first: the input passed Buchberger's criterion");
    }

    // ---- membership and comparison -----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Member(FunctionExpression f)
    {
        var (names, ring, generators, o) = Setup(f, 1, 2, 3, "product", "modulus", "limits");
        var budget = new GroebnerBudget(o.Limits);
        var report = IdealOperations.Member(ring, ring.FromExact(Exact(f.Arguments[0], names)), generators, budget, o.Product);
        return Report(MemberName, Word(report.Member ? "member" : "non-member"), ApproximationStatus.Exact, names,
            [$"normal form {ring.Text(report.NormalForm, names)} modulo the reduced basis {ListText(ring, report.Basis, names)}",
             report.Member ? "certificate: the normal form is 0 modulo the reduced basis above" : "the nonzero normal form shows f ∉ ⟨F⟩",
             "radical membership (fᵏ ∈ I for some k) is a different question and is not decided here",
             Setting(ring), budget.Record]);
    }

    private static SymbolicResult CompareIdeals(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var n = names.Length;
        var order = ReadOrder(f.Arguments[3], n);
        var rest = f.Arguments.Skip(4).ToList();
        if (rest.Count > 0 && IsOrder(rest[0]))
        {
            var second = ReadOrder(rest[0], n);
            if (!second.SameAs(order))
                throw new GroebnerRefusal(GroebnerCodes.DifferentOrders, $"the ideals were given with two different orders ({order.Name} and {second.Name}); reduced bases are comparable only for one order");
            rest.RemoveAt(0);
        }
        var o = ReadOptions(rest, n, "product", "modulus", "limits");
        var ring = Ring(n, order, o.Field);
        var first = ExactList(f.Arguments[0], names).Select(ring.FromExact).ToList();
        var other = ExactList(f.Arguments[1], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var report = IdealOperations.Compare(ring, first, other, budget, o.Product);
        var notes = new List<string?>
        {
            $"reduced basis of the first: {ListText(ring, report.FirstBasis, names)}",
            $"reduced basis of the second: {ListText(ring, report.SecondBasis, names)}",
            report.Verdict == "equal" ? "the reduced bases coincide, and every generator of each ideal lies in the other" : null,
        };
        foreach (var (i, nf) in report.FirstWitnesses) notes.Add($"generator {i + 1} of the first is not in the second: normal form {ring.Text(nf, names)}");
        foreach (var (i, nf) in report.SecondWitnesses) notes.Add($"generator {i + 1} of the second is not in the first: normal form {ring.Text(nf, names)}");
        notes.Add("equality of ideals, not of radicals or of zero sets: different ideals can have the same solutions");
        notes.Add(Setting(ring));
        notes.Add(budget.Record);
        return Report(IdealCompareName, Word(report.Verdict), ApproximationStatus.Exact, names, notes);
    }

    // ---- elimination and resultants ----------------------------------------------------------------------------------------------------------------

    /// <summary>The variables with the named ones first (in the order they were named), then the rest in their given order.</summary>
    private static ImmutableArray<string> Front(ImmutableArray<string> names, IReadOnlyList<string> first)
    {
        foreach (var v in first)
            if (!names.Contains(v)) throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"{v} is not among the variables");
        return [.. first, .. names.Where(v => !first.Contains(v))];
    }

    private static SymbolicResult Eliminate(FunctionExpression f)
    {
        var all = Names(f.Arguments[2]);
        var eliminated = Names(f.Arguments[1]);
        if (eliminated.Length >= all.Length)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "at least one variable must remain after elimination");
        var names = Front(all, eliminated);
        var n = names.Length;
        var k = eliminated.Length;
        var o = ReadOptions(f.Arguments.Skip(3), n, "block", "solutions", "product", "modulus", "limits");
        var order = o.Block ? MonomialOrder.Block(n, k, MonomialOrder.Grevlex(k), MonomialOrder.Grevlex(n - k)) : MonomialOrder.Lex(n);
        var ring = Ring(n, order, o.Field);
        var generators = ExactList(f.Arguments[0], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var (elimination, basis) = IdealOperations.Eliminate(ring, generators, k, budget, o.Product);
        var unit = basis.Count == 1 && basis[0].IsConstant;
        return Report(EliminateName, List(ring, elimination, names), ApproximationStatus.Exact, names,
            [$"the elimination ideal ⟨F⟩ ∩ K[{string.Join(", ", names.Skip(k))}] has basis {ListText(ring, elimination, names)}",
             elimination.Count == 0 ? $"the elimination ideal is {{0}}: the remaining variables are not constrained by the ideal" : null,
             unit ? "the ideal is the unit ideal, so its elimination ideal is too" : null,
             $"read off the reduced basis {ListText(ring, basis, names)}",
             o.Block ? "a block order eliminating the named block gives the same elimination ideal as lex" : null,
             o.Solutions ? $"{GroebnerCodes.ExtensionUnchecked}: a solution of the elimination ideal need not extend to a solution of the system; the extension theorem is not applied" : null,
             Setting(ring), budget.Record]);
    }

    private static SymbolicResult Resultant(FunctionExpression f)
    {
        var all = Names(f.Arguments[3]);
        var x = Names(f.Arguments[2]);
        if (x.Length != 1) throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "name one variable to eliminate");
        var names = Front(all, x);
        var a = Exact(f.Arguments[0], names);
        var b = Exact(f.Arguments[1], names);
        var budget = new GroebnerBudget(GroebnerLimits.Default);
        var r = IdealOperations.Resultant(a, b, 0, budget);
        var ring = Ring(names.Length, MonomialOrder.Lex(names.Length), CoefficientField.Rationals);
        return Report(ResultantName, r.IsZero ? Ex.Int(0) : r.ToExpression(names), ApproximationStatus.Exact, names,
            [$"Res_{x[0]}(f, g) = {(r.IsZero ? "0" : r.ToText(names))}, the determinant of the Sylvester matrix of degrees {IdealOperations.CoefficientsIn(a, 0).Count - 1} and {IdealOperations.CoefficientsIn(b, 0).Count - 1} in {x[0]}",
             r.IsZero ? "the resultant is 0: f and g have a common factor of positive degree in the eliminated variable" : null,
             "the resultant lies in ⟨f, g⟩ and vanishes at the projection of every common zero; it can be a proper multiple of the generator of the elimination ideal",
             Setting(ring), budget.Record]);
    }

    private static SymbolicResult ResultantCheck(FunctionExpression f)
    {
        var all = Names(f.Arguments[4]);
        var x = Names(f.Arguments[3]);
        if (x.Length != 1) throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "name one variable to eliminate");
        var names = Front(all, x);
        var ring = Ring(names.Length, MonomialOrder.Lex(names.Length), CoefficientField.Rationals);
        var a = Exact(f.Arguments[0], names);
        var b = Exact(f.Arguments[1], names);
        var generators = ExactList(f.Arguments[2], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(GroebnerLimits.Default);
        var check = IdealOperations.CheckResultant(ring, a, b, generators, budget);
        var verdict = check.MemberOfEliminationIdeal ? "in-elimination-ideal" : "not-in-elimination-ideal";
        return Report(ResultantCheckName, Word(verdict), ApproximationStatus.Exact, names,
            [$"Res_{x[0]}(f, g) = {ring.Text(check.Resultant, names)}",
             check.FreeOfVariable ? $"free of {x[0]}" : $"not free of {x[0]}",
             check.GeneratorsInIdeal ? "f and g lie in ⟨F⟩" : "f and g do not both lie in ⟨F⟩, so the resultant need not lie in its elimination ideal",
             $"elimination basis of ⟨F⟩ ∩ K[{string.Join(", ", names.Skip(1))}]: {ListText(ring, check.EliminationBasis, names)}",
             check.MemberOfEliminationIdeal ? "the resultant reduces to 0 modulo the elimination basis" : "the resultant does not reduce to 0 modulo the elimination basis",
             $"{(check.ExtraneousFactorPossible ? GroebnerCodes.ExtraneousFactorPossible : GroebnerCodes.NoExtraneousFactor)}: {check.ExtraneousReason}",
             "the resultant is not claimed to generate the elimination ideal", Setting(ring), budget.Record]);
    }

    // ---- dimension ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Dimension(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(2), n, "order", "product", "modulus", "limits");
        var ring = Ring(n, o.Order ?? MonomialOrder.Grevlex(n), o.Field);
        var generators = ExactList(f.Arguments[0], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var report = IdealOperations.Dimension(ring, generators, budget, o.Product);
        var notes = new List<string?>();
        if (report.Empty) notes.Add($"{GroebnerCodes.Empty}: 1 lies in the ideal, so the system has no solution (dimension −1)");
        else if (report.ZeroDimensional)
        {
            notes.Add("zero-dimensional: finitely many solutions over the complex numbers");
            notes.Add(report.EnumerationCapped
                ? $"{GroebnerCodes.EnumerationCapped}: more than {IdealOperations.StandardMonomialCap} standard monomials; the quotient dimension is not reported"
                : $"quotient dimension {report.QuotientDimension} (the number of solutions counted with multiplicity); standard monomials {string.Join(", ", report.StandardMonomials!.Select(m => ExactPolynomial.Term(m, Rational.One).ToText(names)))}");
        }
        else notes.Add($"positive-dimensional; a maximal independent set: {{{string.Join(", ", report.IndependentSet.Select(i => names[i]))}}}");
        notes.Add($"leading monomials {string.Join(", ", report.Basis.Select(g => ExactPolynomial.Term(g.LeadingMonomial, Rational.One).ToText(names)))}");
        notes.Add("the dimension is that of the complex variety; it is not a statement about real solutions");
        notes.Add(Setting(ring));
        notes.Add(budget.Record);
        return Report(DimensionName, Ex.Int(report.Dimension), ApproximationStatus.Exact, names, notes);
    }

    // ---- zero-dimensional solving ------------------------------------------------------------------------------------------------------------------

    private static (ImmutableArray<string> Names, GbRing Ring, List<GbPolynomial> Generators, Options Options) SolveSetup(FunctionExpression f, params string[] allowed)
    {
        var names = Names(f.Arguments[1]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(2), n, allowed);
        var ring = Ring(n, MonomialOrder.Grevlex(n), CoefficientField.Rationals);
        return (names, ring, [.. ExactList(f.Arguments[0], names).Select(ring.FromExact)], o);
    }

    private static string AnalysisNote(ZeroDimensionalAnalysis a)
        => $"quotient dimension D = {a.QuotientDimension}, distinct solutions N = {a.Distinct}; {(a.Radical ? "radical (D = N): every solution is simple" : "not radical (D > N)")}";

    private static IEnumerable<string> RurNotes(ZeroDimensionalAnalysis a, int n)
    {
        yield return $"separating form t = {ZeroDimensional.FormText(a.Form)}; attempts: {string.Join("; ", a.Attempts)}";
        yield return $"h(T) = {Univariate.Text(a.H)}, square-free of degree N = {a.Distinct}; on V(I), " + string.Join(", ", Enumerable.Range(0, n).Select(i => $"x{i + 1} = {Univariate.Text(a.Coordinates[i])}"));
        yield return "rational univariate representation xᵢ = vᵢ(T)/h′(T): " + string.Join(", ", Enumerable.Range(0, n).Select(i => $"v{i + 1} = {Univariate.Text(a.RurNumerators[i])}"));
        yield return "checked exactly: every input polynomial vanishes after substituting xᵢ = gᵢ(T) modulo h(T)";
    }

    private const int DecimalLiteralDigits = 26;

    private static ExpressionNode Coordinate(SolutionPoint p, int i, int digits)
    {
        if (p.Box is { } box)
        {
            var (lo, hi) = box[i];
            if (lo == hi) return Ex.Rat(lo);
            var mid = (lo + hi) / new Rational(2, 1);
            var scaled = mid * new Rational(BigInteger.Pow(10, digits), 1);
            var rounded = BigInteger.Divide(scaled.Numerator * 2 + scaled.Denominator * (scaled.Numerator.Sign < 0 ? -1 : 1), scaled.Denominator * 2);
            // A decimal literal holds at most 28 significant digits; beyond that the rounded midpoint is given as the exact fraction p/10^digits.
            if (digits > DecimalLiteralDigits) return Ex.Rat(new Rational(rounded, BigInteger.Pow(10, digits)));
            var value = (decimal)rounded / (decimal)BigInteger.Pow(10, digits);
            return value < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-value)) : LiteralExpression.Decimal(value);
        }
        return ComplexNode(p.Coordinates[i]);
    }

    private static ExpressionNode ComplexNode(Complex z)
    {
        static ExpressionNode Num(double d) => d < 0 ? new UnaryExpression("-", Ex.Literal(-d)) : Ex.Literal(d);
        var small = 1e-14 * Math.Max(1, z.Magnitude);
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return Num(re);
        ExpressionNode unit = Math.Abs(im) == 1 ? Ex.Sym("i") : new BinaryExpression("*", Ex.Literal(Math.Abs(im)), Ex.Sym("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", unit) : unit;
        return new BinaryExpression(im < 0 ? "-" : "+", Num(re), unit);
    }

    private static string BoxText(SolutionPoint p, IReadOnlyList<string> names, int digits)
    {
        if (p.Box is not { } box) return "";
        var scale = BigInteger.Pow(10, digits + 2);
        string Down(Rational r) => Decimal(Floor(r * new Rational(scale, 1)), digits + 2);
        string Up(Rational r) => Decimal(-Floor(-r * new Rational(scale, 1)), digits + 2);
        return string.Join(", ", box.Select((b, i) => b.Lo == b.Hi ? $"{names[i]} = {b.Lo}" : $"{names[i]} ∈ [{Down(b.Lo)}, {Up(b.Hi)}]"));
    }

    private static BigInteger Floor(Rational r) => BigInteger.Divide(r.Numerator - (r.Numerator.Sign < 0 ? r.Denominator - 1 : 0), r.Denominator);

    private static string Decimal(BigInteger scaled, int places)
    {
        var negative = scaled.Sign < 0;
        var text = BigInteger.Abs(scaled).ToString(CultureInfo.InvariantCulture).PadLeft(places + 1, '0');
        return (negative ? "-" : "") + text[..^places] + "." + text[^places..];
    }

    private static ExpressionNode PointNode(SolutionPoint p, int n, int digits) => Vector(Enumerable.Range(0, n).Select(i => Coordinate(p, i, digits)));

    private static SymbolicResult Solve(FunctionExpression f)
    {
        var (names, ring, generators, o) = SolveSetup(f, "digits", "limits");
        var digits = o.Digits ?? 10;
        var budget = new GroebnerBudget(o.Limits);
        var analysis = ZeroDimensional.Analyze(ring, generators, budget);
        if (analysis.Empty)
            return Report(SolveName, Word(NoSolution), ApproximationStatus.Exact, names, [$"{GroebnerCodes.Empty}: 1 lies in the ideal, so the system has no solution", budget.Record]);
        var points = ZeroDimensional.Points(analysis, digits);
        var n = names.Length;
        var notes = new List<string?> { AnalysisNote(analysis) };
        notes.AddRange(RurNotes(analysis, n));
        for (var i = 0; i < points.Count; i++)
        {
            var p = points[i];
            notes.Add(p.Real
                ? $"solution {i + 1} (multiplicity {p.Multiplicity}): {Univariate.Text(p.Factor)} has a real root here; certified box {BoxText(p, names, digits)}"
                : $"solution {i + 1} (multiplicity {p.Multiplicity}): not real; coordinates from floating-point root finding ({GroebnerCodes.Numerical})");
        }
        var nonreal = points.Count(static p => !p.Real);
        if (nonreal > 0)
            notes.Add($"{GroebnerCodes.MissingComplexIsolation}: certified boxes for the {nonreal} nonreal solution(s) need a certified complex root isolation provider, which is not registered");
        notes.Add($"multiplicities sum to {points.Sum(static p => p.Multiplicity)} = D");
        notes.Add(budget.Record);
        var status = nonreal == 0 ? ApproximationStatus.Certified : ApproximationStatus.Numerical;
        return Report(SolveName, Vector(points.Select(p => PointNode(p, n, digits))), status, names, notes);
    }

    private static SymbolicResult TriangularLayers(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var n = names.Length;
        var o = ReadOptions(f.Arguments.Skip(2), n, "limits");
        var ring = Ring(n, MonomialOrder.Lex(n), CoefficientField.Rationals);
        var generators = ExactList(f.Arguments[0], names).Select(ring.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var (layers, basis) = Triangular.Triangularize(ring, generators, budget);
        if (layers.Count == 0)
            return Report(TriangularName, Word(NoSolution), ApproximationStatus.Exact, names, [$"{GroebnerCodes.Empty}: the lex basis is {{1}}, so there is no solution", budget.Record]);
        return Report(TriangularName, Vector(layers.Select(l => List(ring, l.Elements, names))), ApproximationStatus.Exact, names,
            [.. layers.Select(l => $"layer of {names[l.Variable]}: {ListText(ring, l.Elements, names)}"),
             $"lex basis {ListText(ring, basis, names)}",
             "each layer has an element whose leading monomial is a pure power of its variable",
             "a lex basis need not be a regular chain or radical; repeated roots keep their multiplicity", Setting(ring), budget.Record]);
    }

    private static SymbolicResult BackSubstitute(FunctionExpression f)
    {
        var (names, _, _, o) = SolveSetup(f, "digits", "limits");
        var n = names.Length;
        var digits = o.Digits ?? 10;
        if (digits > ZeroDimensional.DoubleDigits)
            throw new GroebnerRefusal(GroebnerCodes.MissingMultiprecision, $"back-substitution runs in floating point with about {ZeroDimensional.DoubleDigits} digits; {digits} digits need a multiprecision provider, which is not registered");
        var lex = Ring(n, MonomialOrder.Lex(n), CoefficientField.Rationals);
        var generators = ExactList(f.Arguments[0], names).Select(lex.FromExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var result = Triangular.BackSubstitute(lex, generators, budget);
        if (result.Analysis.Empty)
            return Report(BackSubstituteName, Word(NoSolution), ApproximationStatus.Exact, names, [$"{GroebnerCodes.Empty}: the system has no solution", budget.Record]);
        var notes = new List<string?> { AnalysisNote(result.Analysis) };
        notes.AddRange(result.Layers.Select(l => $"layer of {names[l.Variable]} (lex basis of I): {ListText(lex, l.Elements, names)}"));
        notes.AddRange(result.RadicalLayers.Select(l => $"layer of {names[l.Variable]} (lex basis of the radical, used for the branches): {ListText(lex, l.Elements, names)}"));
        notes.AddRange(result.DroppedBranches);
        for (var i = 0; i < result.Points.Count; i++) notes.Add($"solution {i + 1}: multiplicity {result.Points[i].Multiplicity}");
        notes.Add(result.Points.Count == result.Analysis.Distinct
            ? $"{result.Points.Count} branch(es) = N distinct solutions"
            : $"{GroebnerCodes.CountMismatch}: {result.Points.Count} branch(es) for N = {result.Analysis.Distinct} distinct solutions");
        notes.Add("the branches follow Gianni–Kalkbrener: at each partial solution the layer element of lowest degree whose leading coefficient does not vanish gives the extensions");
        notes.Add($"coordinates in floating point ({GroebnerCodes.Numerical})");
        notes.Add(budget.Record);
        var answer = Vector(result.Points.Select(p => Vector(p.Coordinates.Select(ComplexNode))));
        var ok = result.Points.Count == result.Analysis.Distinct;
        return Report(BackSubstituteName, answer, ok ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, names, notes);
    }

    private static SymbolicResult Multiplicities(FunctionExpression f)
    {
        var (names, ring, generators, o) = SolveSetup(f, "limits");
        var budget = new GroebnerBudget(o.Limits);
        var analysis = ZeroDimensional.Analyze(ring, generators, budget);
        if (analysis.Empty)
            return Report(MultiplicityName, Word(NoSolution), ApproximationStatus.Exact, names, [$"{GroebnerCodes.Empty}: the system has no solution", budget.Record]);
        var n = names.Length;
        var points = ZeroDimensional.Points(analysis, 10);
        var notes = new List<string?> { AnalysisNote(analysis) };
        notes.AddRange(RurNotes(analysis, n));
        notes.Add($"χ_t on K[x]/I = {Univariate.Text(analysis.CharacteristicOnI)} = " + string.Join(" · ", analysis.Parts.Select(p => p.Multiplicity == 1 ? $"({Univariate.Text(p.Part)})" : $"({Univariate.Text(p.Part)})^{p.Multiplicity}")));
        notes.Add("each solution is xᵢ = gᵢ(τ) for a root τ of a factor above; its multiplicity is that factor's exponent (Stickelberger: the eigenvalue t(p) of multiplication by t has algebraic multiplicity equal to the local multiplicity of p)");
        foreach (var (part, multiplicity) in analysis.Parts)
            notes.Add($"{Univariate.Degree(part)} solution(s) of multiplicity {multiplicity}: τ a root of {Univariate.Text(part)}");
        notes.Add($"checked: multiplicities sum to {analysis.Parts.Sum(static p => Univariate.Degree(p.Part) * p.Multiplicity)} = D = {analysis.QuotientDimension}");
        notes.Add(budget.Record);
        var answer = Vector(points.Select(p => Vector([PointNode(p, n, 10), Ex.Int(p.Multiplicity)])));
        return Report(MultiplicityName, answer, ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult Radical(FunctionExpression f)
    {
        var (names, ring, generators, o) = SolveSetup(f, "limits");
        var budget = new GroebnerBudget(o.Limits);
        var analysis = ZeroDimensional.Analyze(ring, generators, budget);
        if (analysis.Empty)
            return Report(RadicalName, Word("radical"), ApproximationStatus.Exact, names, [$"{GroebnerCodes.Empty}: the ideal is the unit ideal, which is radical", budget.Record]);
        return Report(RadicalName, Word(analysis.Radical ? "radical" : "not-radical"), ApproximationStatus.Exact, names,
            [AnalysisNote(analysis),
             $"radical √I by Seidenberg's lemma (I plus the square-free part of the characteristic polynomial of each xᵢ): reduced basis {ListText(ring, analysis.RadicalBasis, names)}",
             "square-free parts added: " + string.Join(", ", analysis.RadicalAdditions.Select((p, i) => Univariate.Text(p, names[i]))),
             "distinct points and multiple roots are told apart exactly, not by a tolerance", budget.Record]);
    }

    // ---- residual verification ---------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Verify(FunctionExpression f)
    {
        var (names, ring, generators, o) = SolveSetup(f, "points", "digits", "limits");
        var n = names.Length;
        var system = generators.Select(ring.ToExact).ToList();
        var budget = new GroebnerBudget(o.Limits);
        var analysis = ZeroDimensional.Analyze(ring, generators, budget);
        if (analysis.Empty)
            throw new GroebnerRefusal(GroebnerCodes.Empty, "1 lies in the ideal, so the system has no solution to verify");
        ResidualReport report;
        string mode;
        if (o.Points is { } node)
        {
            var points = Items(node).Select((p, i) =>
            {
                var coordinates = Items(p);
                if (coordinates.Length != n) throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"point {i + 1} needs {n} coordinate(s)");
                return coordinates.Select((c, j) => Gaussian(c, $"coordinate {j + 1} of point {i + 1}")).ToArray();
            }).ToList();
            report = ResidualVerification.VerifyPoints(system, points, analysis, o.Digits ?? 10);
            mode = $"the typed points were evaluated exactly as Gaussian rationals; threshold max |fᵢ(p)| ≤ 10^−{report.Digits}";
        }
        else
        {
            if (o.Digits is not null) throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "digits apply to typed points; the engine's own solutions are checked exactly");
            report = ResidualVerification.VerifyAnalysis(system, analysis, ZeroDimensional.Points(analysis, ZeroDimensional.DoubleDigits));
            mode = "the engine's own solutions were checked on their exact algebraic description: every input polynomial reduces to 0 modulo h(T) after substituting xᵢ = gᵢ(T), so every residual is exactly 0";
        }
        var notes = new List<string?>
        {
            mode,
            $"maximum residual {G(report.MaxResidual)}",
            $"{report.Points} point(s) against N = {report.Distinct} distinct solutions (quotient dimension D = {report.QuotientDimension}): {(report.CountOk ? "no solution was dropped" : "the counts differ")}",
        };
        foreach (var r in report.PerPoint)
            notes.Add($"point {r.Index}: max |fᵢ| = {G(r.MaxResidual)}, Jacobian condition {(r.Singular ? "infinite (singular Jacobian, as at a multiple solution; reported, not a failure)" : G(r.Condition))}");
        notes.Add("a small residual does not by itself imply closeness to a solution when the Jacobian is ill-conditioned");
        notes.Add(budget.Record);
        var status = report.Verdict == GroebnerCodes.Certified ? ApproximationStatus.Certified
            : report.Verdict == GroebnerCodes.Numerical ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        return Report(VerifyName, Word(report.Verdict), status, names, notes);
    }

    /// <summary>A Gaussian rational from a typed coordinate: rationals, typed decimals, the unit i, sums, differences, products, quotients and integer powers.</summary>
    private static GaussianRational Gaussian(ExpressionNode node, string what)
    {
        switch (node)
        {
            case var x when Ex.TryRational(x, out var r): return new(r, Rational.Zero);
            case LiteralExpression { LiteralKind: LiteralKind.Decimal } d: return new(ExactPolynomial.DecimalValue(d.Value), Rational.Zero);
            case SymbolExpression { Name: "i" }: return new(Rational.Zero, Rational.One);
            case UnaryExpression { Operator: "-" } u: return -Gaussian(u.Operand, what);
            case UnaryExpression { Operator: "+" } u: return Gaussian(u.Operand, what);
            case BinaryExpression { Operator: "+" } b: return Gaussian(b.Left, what) + Gaussian(b.Right, what);
            case BinaryExpression { Operator: "-" } b: return Gaussian(b.Left, what) - Gaussian(b.Right, what);
            case BinaryExpression { Operator: "*" } b: return Gaussian(b.Left, what) * Gaussian(b.Right, what);
            case BinaryExpression { Operator: "/" } b: return Gaussian(b.Left, what) / Gaussian(b.Right, what);
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var e) && e.Denominator == 1 && BigInteger.Abs(e.Numerator) <= 64:
            {
                var baseValue = Gaussian(b.Left, what);
                var result = GaussianRational.One;
                for (var k = 0; k < (int)BigInteger.Abs(e.Numerator); k++) result *= baseValue;
                return e.Numerator.Sign < 0 ? GaussianRational.One / result : result;
            }
            default:
                throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the {what} must be a rational or Gaussian rational number such as 0.5 or -0.5 + 0.866*i; to verify exact algebraic solutions, call gbverify without points");
        }
    }

    // ---- limits ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Limits(FunctionExpression f)
    {
        var limits = ReadLimits(f);
        var d = GroebnerLimits.Default;
        return Report(LimitsName, Word(limits.Text), ApproximationStatus.Exact, null,
            [$"defaults {d.Text}", $"ceilings {GroebnerLimits.Ceiling.Text}",
             "pass gblimits(…) as a trailing option to buchberger, groebner, isgroebner and the other Gröbner calls",
             "a breached cap ends the whole call with resource-limited:pairs, :size, :degree or :time and returns no partial basis; it is not a verdict about the system",
             "the engine does not retry silently with another order"]);
    }
}
