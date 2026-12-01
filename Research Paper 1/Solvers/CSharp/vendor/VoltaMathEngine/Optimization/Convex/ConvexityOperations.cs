using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// The calculator call convexity(f, x, domain...) or convexity(f, vector(x, y), domain...). The domain is required: real for all of ℝⁿ, inequalities, or
/// posdef(M). The answer is convex, concave, affine, neither, nonconvex (convexity fails and concavity is undecided) or unknown, with each finding as a note.
/// </summary>
internal static class ConvexityOperations
{
    internal const string Certificate = "convexity-certificate";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (Certificate, "Convexity, strict and strong convexity, and concavity of a function on a declared convex domain, with replayed certificates", (e, _) => Guard(e, Evaluate)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, Func<ExpressionNode, SymbolicResult> handler)
    {
        try { return handler(expression); }
        catch (VariationsStop stop) { return VariationsOperations.Report(Certificate, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", Certificate);
        }
    }

    private static SymbolicResult Evaluate(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "convexity" } call || call.Arguments.Length < 2)
            return SymbolicResult.Failed($"The {Certificate} operation expects convexity with at least 2 arguments.", Certificate);
        var f = call.Arguments[0];
        var variables = Variables(call.Arguments[1]);
        var parsed = ConvexDomainParser.Parse(f, variables, call.Arguments.Skip(2).ToList());
        if (parsed.Domain is not { } domain) throw new VariationsStop(VariationsDisposition.Refused, parsed.Refusal!);
        var (report, refusal) = Convexity.Certify(f, domain);
        if (report is null) throw new VariationsStop(VariationsDisposition.Refused, refusal!);
        return Answer(report, domain);
    }

    internal static IReadOnlyList<string> Variables(ExpressionNode node)
    {
        var items = node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];
        var names = new List<string>();
        foreach (var item in items)
        {
            if (item is not SymbolExpression symbol) throw new VariationsStop(VariationsDisposition.Refused, "the variables must be names, written as x or vector(x, y)");
            names.Add(symbol.Name);
        }
        if (names.Count == 0 || names.Distinct(StringComparer.Ordinal).Count() != names.Count) throw new VariationsStop(VariationsDisposition.Refused, "list each variable once");
        return names;
    }

    private static SymbolicResult Answer(ConvexityReport report, ConvexDomain domain)
    {
        var (word, finding) = report switch
        {
            { IsAffine: true } => ("affine", report.Convex),
            { Convex.IsProven: true } => ("convex", report.Convex),
            { Concave.IsProven: true } => ("concave", report.Concave),
            { Convex.IsFailed: true, Concave.IsFailed: true } => ("neither", report.Convex),
            { Convex.IsFailed: true } => ("nonconvex", report.Convex),
            _ => ("unknown", report.Convex),
        };
        var disposition = word switch
        {
            "affine" or "convex" or "concave" => VariationsDisposition.Proven,
            "neither" or "nonconvex" => VariationsDisposition.Failed,
            _ => VariationsDisposition.Unknown,
        };
        var status = word == "affine" ? AmpStatusRules.Weakest(report.Convex.Status, report.Concave.Status)
            : word == "neither" ? AmpStatusRules.Weakest(report.Convex.Status, report.Concave.Status)
            : finding.Status;
        var strongDetail = report.M is { } m ? $"m = {ConvexText.Number(m)}; {report.Strong.Detail}" : report.Strong.Detail;
        VariationsCondition[] conditions =
        [
            Condition("convex", report.Convex),
            Condition("strictly convex", report.Strict),
            Condition("strongly convex", report.Strong with { Detail = strongDetail }),
            Condition("concave", report.Concave),
            Condition("strictly concave", report.StrictConcave),
        ];
        var notes = new List<string> { $"Domain: {domain.Text}." };
        if (report.Witness is { } w) notes.Add($"Witness: {ConvexText.Point(domain.Variables, w)}.");
        notes.Add(Replay("Composition-rule certificate", report.DcpReplay));
        notes.Add(Replay("Hessian certificate", report.HessianReplay));
        return VariationsOperations.Report(Certificate, VariationsOperations.Symbol(word), disposition, status, conditions,
            word == "unknown" ? report.Convex.Detail : finding.Detail, notes);
    }

    private static VariationsCondition Condition(string name, ConvexFinding finding) => new(name, finding.Disposition, finding.Status, finding.Detail);

    private static string Replay(string what, VerificationResult? replay) => replay switch
    {
        null => $"{what}: none was formed.",
        { Verdict: VerificationVerdict.Valid } => $"{what}: replayed by the independent checker ({replay.Reason}).",
        _ => $"{what}: did not replay ({replay.Reason}), so nothing rests on it.",
    };
}
