using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// Calculator calls for multivariate Taylor expansion and the calculus of variations. Each call parses its arguments, runs one analysis and reports
/// it through <see cref="Report"/>, which is the only place a disposition and status become a <see cref="SymbolicResult"/>. A call refuses one that
/// is not its own in the shared "operation expects NAME" wording before it parses anything, which is how the call name is found.
/// </summary>
internal static partial class VariationsOperations
{
    internal const string Taylor = "multivariate-taylor";
    internal const string Multinomial = "multinomial-coefficient";
    internal const string Indices = "multi-index-enumeration";
    internal const string Leibniz = "multivariate-leibniz";
    internal const string FaaDiBruno = "faa-di-bruno";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (Taylor, "Taylor polynomial of a function of several variables about a point, with its Lagrange remainder bounded on a declared box", (e, _) => Guard(e, Taylor, EvaluateTaylor)),
        (Multinomial, "Multinomial coefficient (k1 + ... + km)! / (k1! ... km!)", (e, _) => Guard(e, Multinomial, EvaluateMultinomial)),
        (Indices, "Every multi-index of a given number of variables up to a total degree, in graded lexicographic order", (e, _) => Guard(e, Indices, EvaluateIndices)),
        (Leibniz, "Mixed partial derivative of a product by the multivariate Leibniz rule, checked against direct differentiation", (e, _) => Guard(e, Leibniz, EvaluateLeibniz)),
        (FaaDiBruno, "Derivatives of a composition by Faà di Bruno's formula, through Taylor-mode arithmetic on composed jets", (e, _) => Guard(e, FaaDiBruno, EvaluateFaaDiBruno)),
        .. VariationalCalls,
    ];

    // ---- reporting --------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Turns what an analysis decided into a calculator result. A proven or failed claim is an answer; an undecided one is incomplete with the reason;
    /// a missing provider or a refused input is a failure whose diagnostic names the route. The status and every condition go into the notes. A
    /// caller that writes its own status line among the extra notes passes <paramref name="statusLine"/> false, so the result has one status line.
    /// </summary>
    internal static SymbolicResult Report(string operation, ExpressionNode answer, VariationsDisposition disposition, AmpStatus status, IEnumerable<VariationsCondition> conditions, string detail, IEnumerable<string>? extra = null, bool statusLine = true)
    {
        var notes = new List<string>();
        if (statusLine && disposition is VariationsDisposition.Proven or VariationsDisposition.Failed) notes.Add(StatusLine(status));
        notes.AddRange(conditions.Select(ConditionLine));
        if (extra is not null) notes.AddRange(extra);
        var result = disposition switch
        {
            VariationsDisposition.Proven or VariationsDisposition.Failed => SymbolicResult.Evaluated(answer, operation),
            VariationsDisposition.Unknown or VariationsDisposition.Unverified or VariationsDisposition.ResourceLimited =>
                SymbolicResult.Incomplete(answer, $"{Word(disposition)}: {detail}", operation),
            _ => SymbolicResult.Failed($"{Word(disposition)}: {detail}", operation),
        };
        if (disposition is VariationsDisposition.Unknown or VariationsDisposition.Unverified or VariationsDisposition.ResourceLimited)
            notes.Insert(0, Sentence(result.Diagnostic!));
        return result with { Notes = notes };
    }

    internal static string StatusLine(AmpStatus status) => status switch
    {
        AmpStatus.Exact => "Status: exact. Every step was decided in exact arithmetic.",
        AmpStatus.Certified => "Status: certified. At least one step rests on an interval enclosure checked in exact arithmetic.",
        AmpStatus.OProven => "Status: proven up to the stated order.",
        AmpStatus.Estimate => "Status: estimate. The bound is not proven.",
        AmpStatus.Numerical => "Status: numerical. This is numerical evidence, not a proof.",
        _ => "Status: formal. Nothing was proven.",
    };

    internal static string ConditionLine(VariationsCondition condition)
    {
        var how = condition.Disposition is VariationsDisposition.Proven or VariationsDisposition.Failed ? $" ({condition.Status.ToString().ToLowerInvariant()})" : "";
        return $"{Capitalize(condition.Name)}: {Word(condition.Disposition)}{how}. {Sentence(condition.Detail)}";
    }

    internal static string Word(VariationsDisposition disposition) => disposition switch
    {
        VariationsDisposition.Proven => "proven",
        VariationsDisposition.Failed => "fails",
        VariationsDisposition.Unknown => "undecided",
        VariationsDisposition.Unverified => "not verified",
        VariationsDisposition.ResourceLimited => "beyond the resource limit",
        VariationsDisposition.ProviderMissing => "provider missing",
        _ => "refused",
    };

    internal static string Capitalize(string text) => text.Length == 0 ? text : char.ToUpperInvariant(text[0]) + text[1..];

    internal static string Sentence(string text) => text.Length == 0 ? text : Capitalize(text) + (text.EndsWith('.') ? "" : ".");

    /// <summary>A handler must never throw: an analysis that rejects its input with an exception is reported as a refusal of that input.</summary>
    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<ExpressionNode, SymbolicResult> handler)
    {
        try { return handler(expression); }
        catch (VariationsStop stop) { return Report(operation, Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument parsing -------------------------------------------------------------------------------------------------------------------

    private static bool TryCall(ExpressionNode expression, string name, string operation, int minimum, int maximum, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (expression is FunctionExpression f && f.Name == name && f.Arguments.Length >= minimum && f.Arguments.Length <= maximum) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString() : minimum + " to " + maximum)} arguments.", operation);
        return false;
    }

    internal static ExpressionNode Symbol(string name) => new SymbolExpression(name);

    private static IReadOnlyList<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];

    private static IReadOnlyList<string> Names(ExpressionNode node, string what)
    {
        var names = new List<string>();
        foreach (var item in Items(node))
        {
            if (item is not SymbolExpression symbol) throw new VariationsStop(VariationsDisposition.Refused, $"the {what} must be names, written as vector(x, y)");
            names.Add(symbol.Name);
        }
        if (names.Count == 0 || names.Distinct(StringComparer.Ordinal).Count() != names.Count) throw new VariationsStop(VariationsDisposition.Refused, $"list each of the {what} once");
        return names;
    }

    private static int Integer(ExpressionNode node, string what, int minimum)
    {
        if (!Ex.TryRational(node, out var value) || value.Denominator != BigInteger.One || value.Numerator < minimum || value.Numerator > int.MaxValue)
            throw new VariationsStop(VariationsDisposition.Refused, $"the {what} must be an integer of at least {minimum}");
        return (int)value.Numerator;
    }

    private static Rational RationalValue(ExpressionNode node, string what)
    {
        if (!Ex.TryRational(node, out var value)) throw new VariationsStop(VariationsDisposition.Refused, $"the {what} must be an exact rational number");
        return value;
    }

    private static ExpressionNode IndexVector(IReadOnlyList<int> alpha) => Ex.Fn("vector", [.. alpha.Select(static a => Ex.Int(a))]);

    private static ExpressionNode Integer(BigInteger value) => LiteralExpression.Integer(value);

    // ---- multivariate Taylor ----------------------------------------------------------------------------------------------------------------

    // mtaylor(f, vector(x, y), vector(a, b), N [, vector(r1, r2)])
    private static SymbolicResult EvaluateTaylor(ExpressionNode expression)
    {
        if (!TryCall(expression, "mtaylor", Taylor, 4, 5, out var call, out var failure)) return failure!;
        var variables = Names(call.Arguments[1], "variables");
        var point = Items(call.Arguments[2]);
        var degree = Integer(call.Arguments[3], "degree", 0);
        IReadOnlyList<Rational>? radii = call.Arguments.Length == 5 ? [.. Items(call.Arguments[4]).Select(r => RationalValue(r, "half-width"))] : null;

        var result = MultivariateTaylor.Expand(call.Arguments[0], variables, point, degree, radii);
        if (result.Disposition != VariationsDisposition.Proven || result.Polynomial is null)
            return Report(Taylor, Symbol("none"), result.Disposition, AmpStatus.Formal, [], result.Detail);

        var remainder = result.Remainder!;
        var condition = remainder.State switch
        {
            RemainderState.ExactlyZero => VariationsCondition.Exact("remainder", remainder.Detail),
            RemainderState.Bounded => new VariationsCondition("remainder", VariationsDisposition.Proven, AmpStatus.Certified, remainder.Detail),
            _ => new VariationsCondition("remainder", VariationsDisposition.Unverified, AmpStatus.Formal, remainder.Detail),
        };
        var lines = new List<string> { $"Degree {degree} in {string.Join(", ", variables)} about ({string.Join(", ", point.Select(ReadableMathFormatter.Format))}), terms in graded lexicographic order." };
        if (result.Terms.Count <= 40)
            lines.AddRange(result.Terms.Where(static t => !Ex.IsZero(t.Coefficient))
                .Select(t => $"α = {MultiIndices.Text(t.Alpha)}: ∂^α f = {ReadableMathFormatter.Format(t.Derivative)}, coefficient {ReadableMathFormatter.Format(t.Coefficient)}."));
        // The polynomial itself is exact; a bounded remainder is certified, an unverified one is simply not offered as a bound.
        return Report(Taylor, result.Polynomial, VariationsDisposition.Proven, result.Status, [condition], "", lines);
    }

    // multinomial(vector(k1, ..., km)) or multinomial(k1, ..., km)
    private static SymbolicResult EvaluateMultinomial(ExpressionNode expression)
    {
        if (!TryCall(expression, "multinomial", Multinomial, 1, 64, out var call, out var failure)) return failure!;
        var items = call.Arguments.Length == 1 ? Items(call.Arguments[0]) : call.Arguments;
        var k = items.Select(item => Integer(item, "entry", 0)).ToArray();
        if (k.Sum() > 2000) throw new VariationsStop(VariationsDisposition.ResourceLimited, "the entries may total at most 2000");
        return Report(Multinomial, Integer(MultiIndices.Multinomial(k)), VariationsDisposition.Proven, AmpStatus.Exact, [], "",
            [$"({string.Join(" + ", k)})! / ({string.Join("! ", k)}!) in exact integer arithmetic."]);
    }

    // multiindices(n, N)
    private static SymbolicResult EvaluateIndices(ExpressionNode expression)
    {
        if (!TryCall(expression, "multiindices", Indices, 2, 2, out var call, out var failure)) return failure!;
        var n = Integer(call.Arguments[0], "number of variables", 1);
        var degree = Integer(call.Arguments[1], "total degree", 0);
        if (n > MultivariateTaylor.MaximumVariables || MultiIndices.CountUpToDegree(n, degree) > MultivariateTaylor.MaximumTerms)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"at most {MultivariateTaylor.MaximumTerms} multi-indices are listed");
        var all = MultiIndices.UpToDegree(n, degree);
        return Report(Indices, Ex.Fn("vector", [.. all.Select(IndexVector)]), VariationsDisposition.Proven, AmpStatus.Exact, [], "",
            [$"{all.Count} multi-indices, C({n + degree}, {degree}) as expected, lower total degree first and larger leading exponents first within a degree."]);
    }

    // mleibniz(f, g, vector(x, y), vector(a1, a2))
    private static SymbolicResult EvaluateLeibniz(ExpressionNode expression)
    {
        if (!TryCall(expression, "mleibniz", Leibniz, 4, 4, out var call, out var failure)) return failure!;
        var variables = Names(call.Arguments[2], "variables");
        var alpha = Items(call.Arguments[3]).Select(a => Integer(a, "order", 0)).ToArray();
        if (alpha.Length != variables.Count) throw new VariationsStop(VariationsDisposition.Refused, "the order needs one entry per variable");
        if (alpha.Sum() > 12) throw new VariationsStop(VariationsDisposition.ResourceLimited, "the total order is limited to 12");

        var f = new PartialDerivativeTable(call.Arguments[0], variables);
        var g = new PartialDerivativeTable(call.Arguments[1], variables);
        ExpressionNode sum = Ex.Int(0);
        foreach (var beta in MultiIndices.Below(alpha))
        {
            var rest = alpha.Zip(beta, static (a, b) => a - b).ToArray();
            var term = Ex.Mul(Ex.Mul(Ex.Rat(new Rational(MultiIndices.Binomial(alpha, beta), BigInteger.One)), f.Get(beta)), g.Get(rest));
            sum = Ex.Add(sum, term);
        }
        var product = new PartialDerivativeTable(Ex.Mul(call.Arguments[0], call.Arguments[1]), variables).Get(alpha);
        var decision = VariationalAlgebra.DecideEqual(sum, product);
        var agrees = decision.Value;
        var check = agrees switch
        {
            true => VariationsCondition.Exact("check against direct differentiation", "the sum equals ∂^α(f g) computed directly, decided exactly"),
            false => new VariationsCondition("check against direct differentiation", VariationsDisposition.Failed, decision.Status, "the sum differs from ∂^α(f g) computed directly"),
            _ => new VariationsCondition("check against direct differentiation", VariationsDisposition.Unknown, AmpStatus.Formal, "the two forms could not be compared exactly"),
        };
        var disposition = agrees switch { true => VariationsDisposition.Proven, false => VariationsDisposition.Failed, _ => VariationsDisposition.Unknown };
        return Report(Leibniz, VariationalAlgebra.Display(sum), disposition, agrees == true ? AmpStatus.Exact : AmpStatus.Formal, [check],
            "the Leibniz sum could not be checked against direct differentiation",
            [$"∂^α(f g) = Σ_(β ≤ α) C(α, β) ∂^β f ∂^(α−β) g with α = {MultiIndices.Text(alpha)}, {MultiIndices.Below(alpha).Count} terms."]);
    }
}
