using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// Calculator-facing calls into the dynamical-systems analyses. Each call parses its arguments, runs one analysis and reports it through
/// <see cref="Report"/>, which is the only place a disposition and status become a <see cref="SymbolicResult"/>. Nothing here decides a sign
/// or a condition; it only carries what the analysis decided, including its status, to the reader.
/// </summary>
internal static partial class DynamicsOperations
{
    internal const string Lyapunov = "dynamics-lyapunov";
    internal const string Bendixson = "dynamics-bendixson";

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Lyapunov, "Stability of an equilibrium of x' = F(x) proved by a supplied Lyapunov function, with each condition and how it was decided", (e, _) => Guard(e, Lyapunov, EvaluateLyapunov)),
        (Bendixson, "Bendixson's criterion on the whole plane: a divergence of one strict sign rules out closed orbits of a planar polynomial field", (e, _) => Guard(e, Bendixson, EvaluateBendixson)),
        .. Analyses,
    ];

    /// <summary>
    /// Turns what an analysis decided into a calculator result. A proven or disproven claim is an answer; an undecided one is incomplete with the
    /// reason; a missing provider, a refused input or a contradiction is a failure whose diagnostic names the route. The status and every
    /// condition go into the notes, so a certified or numerical answer never reads as exact.
    /// </summary>
    internal static SymbolicResult Report(string operation, ExpressionNode answer, DynamicsDisposition disposition, AmpStatus status, IEnumerable<DynamicsCondition> conditions, string detail)
    {
        var notes = new List<string>();
        if (disposition is DynamicsDisposition.Proven or DynamicsDisposition.Failed) notes.Add(StatusLine(status));
        notes.AddRange(conditions.Select(ConditionLine));
        var result = disposition switch
        {
            DynamicsDisposition.Proven or DynamicsDisposition.Failed => SymbolicResult.Evaluated(answer, operation),
            DynamicsDisposition.Unknown or DynamicsDisposition.Unverified or DynamicsDisposition.ResourceLimited =>
                SymbolicResult.Incomplete(answer, $"{Word(disposition)}: {detail}", operation),
            _ => SymbolicResult.Failed($"{Word(disposition)}: {detail}", operation),
        };
        if (disposition is DynamicsDisposition.Unknown or DynamicsDisposition.Unverified or DynamicsDisposition.ResourceLimited) notes.Insert(0, Capitalize(result.Diagnostic!) + ".");
        return result with { Notes = notes };
    }

    internal static string StatusLine(AmpStatus status) => status switch
    {
        AmpStatus.Exact => "Status: exact. Every condition was decided in exact arithmetic.",
        AmpStatus.Certified => "Status: certified. At least one condition rests on a certificate or an interval enclosure checked in exact arithmetic.",
        AmpStatus.OProven => "Status: proven up to the stated order.",
        AmpStatus.Estimate => "Status: estimate. The bound is not proven.",
        AmpStatus.Numerical => "Status: numerical. This is numerical evidence, not a proof.",
        _ => "Status: formal. Nothing was proven.",
    };

    internal static string ConditionLine(DynamicsCondition condition)
    {
        var how = condition.Disposition is DynamicsDisposition.Proven or DynamicsDisposition.Failed ? $" ({condition.Status.ToString().ToLowerInvariant()})" : "";
        return $"{Capitalize(condition.Name)}: {Word(condition.Disposition)}{how}. {Capitalize(condition.Detail)}{(condition.Detail.EndsWith('.') ? "" : ".")}";
    }

    private static string Word(DynamicsDisposition disposition) => disposition switch
    {
        DynamicsDisposition.Proven => "proven",
        DynamicsDisposition.Failed => "fails",
        DynamicsDisposition.Unknown => "undecided",
        DynamicsDisposition.Unverified => "not verified",
        DynamicsDisposition.ResourceLimited => "beyond the resource limit",
        DynamicsDisposition.ProviderMissing => "provider missing",
        DynamicsDisposition.Refused => "refused",
        _ => "contradiction",
    };

    /// <summary>Capitalizes a leading Latin letter. A leading Greek symbol such as ω or λ is a mathematical name, so it is left as written.</summary>
    private static string Capitalize(string text) => text.Length == 0 || !char.IsAsciiLetterLower(text[0]) ? text : char.ToUpperInvariant(text[0]) + text[1..];

    /// <summary>A handler must never throw: an analysis that rejects its input with an exception is reported as a refusal of that input.</summary>
    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<ExpressionNode, SymbolicResult> handler)
    {
        try { return handler(expression); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // lyapunov(vector(F1, ..., Fn), vector(x1, ..., xn), vector(c1, ..., cn), V)
    private static SymbolicResult EvaluateLyapunov(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "lyapunov", Lyapunov, 4, 4, out var call, out var failure)) return failure!;
        if (!TryVariables(call.Arguments[1], Lyapunov, out var variables, out failure)) return failure!;
        if (!TryComponents(call.Arguments[0], variables.Count, Lyapunov, out var components, out failure)) return failure!;
        if (!TryPoint(call.Arguments[2], variables.Count, Lyapunov, out var point, out failure)) return failure!;
        if (!TrySource(call.Arguments[3], Lyapunov, out var candidate, out failure)) return failure!;

        var check = LyapunovAnalysis.Check(variables, components, point, candidate, SignDomain.Everywhere);
        if (check.Verdict != LyapunovVerdict.None)
        {
            var status = AmpStatusRules.Weakest([.. check.Conditions.Where(static c => c.IsProven).Select(static c => c.Status)]);
            return Report(Lyapunov, Symbol(check.Verdict switch
            {
                LyapunovVerdict.GloballyAsymptoticallyStable => "globally_asymptotically_stable",
                LyapunovVerdict.LocallyAsymptoticallyStable => "locally_asymptotically_stable",
                _ => "stable",
            }), DynamicsDisposition.Proven, status, check.Conditions, "");
        }

        // A refused or missing condition is reported through the last line as a failure of the call; a failed one leaves no verdict.
        var failed = check.Conditions.FirstOrDefault(static c => c.Disposition == DynamicsDisposition.Failed);
        if (failed is not null)
            return Report(Lyapunov, Symbol("no_verdict"), DynamicsDisposition.Failed, failed.Status, check.Conditions, failed.Detail);
        var open = check.Conditions.FirstOrDefault(static c => !c.IsProven);
        return Report(Lyapunov, Symbol("undecided"), open?.Disposition ?? DynamicsDisposition.Unknown, AmpStatus.Formal, check.Conditions,
            open?.Detail ?? "no condition settled a verdict");
    }

    // bendixson(vector(P, Q), vector(x, y))
    private static SymbolicResult EvaluateBendixson(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "bendixson", Bendixson, 2, 2, out var call, out var failure)) return failure!;
        if (!TryVariables(call.Arguments[1], Bendixson, out var variables, out failure)) return failure!;
        if (variables.Count != 2) return SymbolicResult.Failed("Use bendixson(vector(P, Q), vector(x, y)): the criterion is for a planar field in two state variables.", Bendixson);
        if (!TryComponents(call.Arguments[0], 2, Bendixson, out var components, out failure)) return failure!;
        if (!PolynomialVectorField.TryParse(variables, components, out var field, out var reason))
            return SymbolicResult.Failed($"refused: Bendixson's criterion here needs a polynomial field: {reason}", Bendixson);

        var verdict = PlanarCriteria.Bendixson(field!, SignDomain.Everywhere);
        var conditions = verdict.Hypotheses.IsDefaultOrEmpty ? [verdict.Verdict] : verdict.Hypotheses;
        return verdict.Disposition switch
        {
            DynamicsDisposition.Proven => Report(Bendixson, Symbol("no_closed_orbits"), DynamicsDisposition.Proven, verdict.Verdict.Status, conditions, ""),
            DynamicsDisposition.Failed => Report(Bendixson, Symbol("no_conclusion"), DynamicsDisposition.Failed, verdict.Verdict.Status, conditions, verdict.Verdict.Detail),
            var other => Report(Bendixson, Symbol("undecided"), other, AmpStatus.Formal, conditions, verdict.Verdict.Detail),
        };
    }

    private static ExpressionNode Symbol(string name) => new SymbolExpression(name);

    private static IReadOnlyList<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];

    private static bool TryVariables(ExpressionNode node, string operation, out IReadOnlyList<string> variables, out SymbolicResult? failure)
    {
        var names = new List<string>();
        foreach (var item in Items(node))
        {
            if (item is not SymbolExpression symbol)
            {
                variables = [];
                failure = SymbolicResult.Failed("The state variables must be names, written as vector(x, y).", operation);
                return false;
            }
            names.Add(symbol.Name);
        }
        if (names.Distinct(StringComparer.OrdinalIgnoreCase).Count() != names.Count)
        {
            variables = [];
            failure = SymbolicResult.Failed("Each state variable may appear only once.", operation);
            return false;
        }
        variables = names;
        failure = null;
        return true;
    }

    private static bool TryComponents(ExpressionNode node, int count, string operation, out IReadOnlyList<string> components, out SymbolicResult? failure)
    {
        var items = Items(node);
        components = [];
        if (items.Count != count)
        {
            failure = SymbolicResult.Failed($"The field needs one component per state variable: {count} expected, {items.Count} given.", operation);
            return false;
        }
        var texts = new List<string>();
        foreach (var item in items)
        {
            if (!TrySource(item, operation, out var text, out failure)) return false;
            texts.Add(text);
        }
        components = texts;
        failure = null;
        return true;
    }

    private static bool TryPoint(ExpressionNode node, int count, string operation, out IReadOnlyList<Rational> point, out SymbolicResult? failure)
    {
        var items = Items(node);
        var values = new List<Rational>();
        point = [];
        if (items.Count != count)
        {
            failure = SymbolicResult.Failed($"The equilibrium needs one coordinate per state variable: {count} expected, {items.Count} given.", operation);
            return false;
        }
        foreach (var item in items)
        {
            if (!Calculus.Ex.TryRational(item, out var value))
            {
                failure = SymbolicResult.Failed("Each coordinate of the equilibrium must be an exact rational number.", operation);
                return false;
            }
            values.Add(value);
        }
        point = values;
        failure = null;
        return true;
    }

    private static bool TrySource(ExpressionNode node, string operation, out string text, out SymbolicResult? failure)
    {
        try
        {
            text = ExpressionSourceSerializer.Serialize(node);
            failure = null;
            return true;
        }
        catch (NotSupportedException ex)
        {
            text = "";
            failure = SymbolicResult.Failed($"refused: {ex.Message}", operation);
            return false;
        }
    }
}
