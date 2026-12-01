using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Conic;

/// <summary>
/// The calculator call conicform(f, x, parts...) or conicform(maximize(f), vector(x, y), parts...). Bounds on single variables such as x&gt;0, real and
/// posdef(M) make up the domain, which must have an interior; every other part is a constraint, which need not. The answer is the conic program with
/// its blocks, the rewriting steps, the epigraph variables and the replayed composition certificates. conicsolve takes the same arguments, rewrites the
/// problem the same way and then solves the conic program with <see cref="ConicSolver"/>; the numerical answer is then checked by <see cref="ConicVerifier"/>,
/// and only what the exact check proves is reported as proven.
/// </summary>
internal static class ConicFormOperations
{
    internal const string Name = "conic-form";
    internal const string SolveName = "conic-solve";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (Name, "A disciplined convex problem rewritten as a conic program with free, orthant, second-order, rotated, semidefinite and exponential blocks", (e, _) => Guard(e)),
        (SolveName, "A disciplined convex problem rewritten as a conic program and solved by a primal-dual interior-point method, with an infeasibility certificate when there is no optimum", (e, _) => GuardSolve(e)),
    ];

    private static SymbolicResult GuardSolve(ExpressionNode expression)
    {
        try { return EvaluateSolve(expression); }
        catch (VariationsStop stop) { return VariationsOperations.Report(SolveName, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", SolveName);
        }
    }

    private static SymbolicResult Guard(ExpressionNode expression)
    {
        try { return Evaluate(expression); }
        catch (VariationsStop stop) { return VariationsOperations.Report(Name, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", Name);
        }
    }

    private static SymbolicResult Evaluate(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "conicform" } call || call.Arguments.Length < 2)
            return SymbolicResult.Failed($"The {Name} operation expects conicform with at least 2 arguments.", Name);
        var (form, objective, maximize) = Rewrite(call);
        return Answer(form, objective, maximize);
    }

    private static SymbolicResult EvaluateSolve(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "conicsolve" } call || call.Arguments.Length < 2)
            return SymbolicResult.Failed($"The {SolveName} operation expects conicsolve with at least 2 arguments.", SolveName);
        var (form, objective, maximize) = Rewrite(call);
        return SolveAnswer(form, objective, maximize);
    }

    private static (DcpConicForm Form, ExpressionNode Objective, bool Maximize) Rewrite(FunctionExpression call)
    {
        var (objective, maximize) = call.Arguments[0] switch
        {
            FunctionExpression { Name: "maximize", Arguments: [var f] } => (f, true),
            FunctionExpression { Name: "minimize", Arguments: [var f] } => (f, false),
            var f => (f, false),
        };
        var variables = ConvexityOperations.Variables(call.Arguments[1]);
        var domain = new List<ExpressionNode>();
        var constraints = new List<ExpressionNode>();
        foreach (var part in call.Arguments.Skip(2))
            (IsDomainPart(part, variables) ? domain : constraints).Add(part);
        var (form, refusal) = DcpCanonicalizer.Canonicalize(new(objective, maximize, [.. variables], [.. domain], [.. constraints]));
        if (form is null) throw new VariationsStop(VariationsDisposition.Refused, refusal!);
        return (form, objective, maximize);
    }

    /// <summary>real, posdef(M), or an inequality between one variable and a rational constant.</summary>
    private static bool IsDomainPart(ExpressionNode part, IReadOnlyList<string> variables) => part switch
    {
        SymbolExpression { Name: "real" } => true,
        FunctionExpression { Name: "posdef" } => true,
        BinaryExpression { Operator: "<" or "<=" or "≤" or ">" or ">=" or "≥" } relation =>
            (relation.Left is SymbolExpression left && variables.Contains(left.Name) && Ex.TryRational(relation.Right, out _))
            || (relation.Right is SymbolExpression right && variables.Contains(right.Name) && Ex.TryRational(relation.Left, out _)),
        _ => false,
    };

    private static SymbolicResult Answer(DcpConicForm form, ExpressionNode objective, bool maximize)
    {
        var model = form.Model;
        var blocks = string.Join(" × ", model.Cones.Select(static b => b.Text));
        var relation = (maximize
            ? "maximizing f is minimizing −f, so the original optimal value is −1 times the conic optimal value"
            : "the original optimal value equals the conic optimal value")
            + (form.ClosedStrict
                ? " when the original problem has a feasible point; a strict inequality was replaced by its closure, and the closed program can be feasible when the original is not"
                : "");
        var detail = $"{(maximize ? "maximize" : "minimize")} {VariationalAlgebra.Text(objective)} is the conic program with {model.Variables} coordinates and {model.Rows} equality rows over {blocks}; {relation}";
        var notes = new List<string>
        {
            $"Rewriting: {detail}.",
            $"Program: {ConicDuality.Describe(model)}.",
            $"Coordinates: {string.Join("; ", form.Columns)}.",
        };
        notes.AddRange(form.Steps.Select(static (s, i) => $"Step {i + 1}: {s}."));
        notes.AddRange(form.Auxiliaries.Select(static a => $"Variable {a.Text}."));
        notes.Add(form.Certificates.Length == 0
            ? "Composition certificates: none was needed, because every part is affine."
            : $"Composition certificates: {form.Certificates.Length}, each replayed by the independent checker before it was used.");
        notes.Add("Duality: the dual program is built exactly, but no point is solved for here, and strong duality is claimed only from a verified strictly feasible point or a zero gap between feasible points.");
        VariationsCondition[] conditions =
        [
            new("disciplined convex", VariationsDisposition.Proven, form.Status, $"{form.Certificates.Length} composition certificate(s) replayed"),
        ];
        return VariationsOperations.Report(Name, VariationsOperations.Symbol("conic"), VariationsDisposition.Proven, form.Status, conditions, detail, notes);
    }

    private static string Number(double value) => value.ToString("G10", System.Globalization.CultureInfo.InvariantCulture);

    /// <summary>
    /// Whether the problem has a feasible point: true with an exact feasible point, false with an exact certificate that it has none, and null when
    /// neither was found. The conic program is solved again with the objective 0, and its answer is checked by <see cref="ConicVerifier"/>.
    /// </summary>
    private static (bool? Feasible, string Detail) Feasibility(DcpConicForm form)
    {
        var model = form.Model;
        var zero = model with { C = [.. Enumerable.Repeat(Rational.Zero, model.Variables)] };
        var (solution, refusal) = ConicSolver.Solve(zero);
        if (solution is null) return (null, $"the feasibility problem was not solved: {refusal}");
        switch (solution.Outcome)
        {
            case ConicOutcome.Optimal:
            {
                if (ConicVerifier.VerifyOptimal(zero, solution).X is not { } x)
                    return (null, "the feasibility problem found a numerical point, but no rounding of it is exactly feasible, so feasibility is not proven");
                var point = form.MapBack(x);
                var where = string.Join(", ", form.Variables.Select((v, i) => $"{v} = {ConvexText.Number(point[i])}"));
                if (form.ClosedStrict && form.Violation(point) is { } violation)
                    return (null, $"the closed program is feasible at {where}, but that point violates the original problem ({violation})");
                return (true, $"the exact point {where} is feasible");
            }
            case ConicOutcome.PrimalInfeasible:
            {
                var exact = solution.Status == AmpStatus.Exact || ConicVerifier.VerifyPrimalInfeasibility(zero, solution.Ray).Verified;
                return exact
                    ? (false, "an exact certificate shows that the rows and cones have no common point")
                    : (null, "the feasibility problem returned a certificate of infeasibility that did not pass the exact check");
            }
            default:
                return (null, $"the feasibility problem was inconclusive: {solution.Detail}");
        }
    }

    private static SymbolicResult SolveAnswer(DcpConicForm form, ExpressionNode objective, bool maximize)
    {
        var model = form.Model;
        var (solution, refusal) = ConicSolver.Solve(model);
        if (solution is null) throw new VariationsStop(VariationsDisposition.Refused, refusal!);
        var problem = $"{(maximize ? "maximize" : "minimize")} {VariationalAlgebra.Text(objective)}";
        var notes = new List<string>
        {
            $"Program: {ConicDuality.Describe(model)}.",
            $"Coordinates: {string.Join("; ", form.Columns)}.",
            $"Method: {ConicSolution.Method}.",
        };
        notes.AddRange(form.Steps.Select(static (s, i) => $"Step {i + 1}: {s}."));
        notes.AddRange(solution.Notes.Select(static n => $"Presolve: {n}."));
        var scale = ConicSolver.ToDouble(form.Scale);
        var offset = ConicSolver.ToDouble(form.Offset);
        var closure = form.ClosedStrict
            ? "; a strict inequality was replaced by its closure, so this is the optimal value of the closed program, which equals the original infimum only when the original problem has a feasible point"
            : "";
        switch (solution.Outcome)
        {
            case ConicOutcome.Optimal:
            {
                var value = scale * solution.PrimalObjective + offset;
                var dual = scale * solution.DualObjective + offset;
                var point = string.Join(", ", form.Variables.Select((v, i) => $"{v} = {Number(solution.X[i])}"));
                var verification = ConicVerifier.VerifyOptimal(model, solution);
                var convex = new VariationsCondition("disciplined convex", VariationsDisposition.Proven, form.Status, $"{form.Certificates.Length} composition certificate(s) replayed");
                if (verification.Exact)
                {
                    var exactValue = form.Scale * verification.Upper!.Value + form.Offset;
                    var exactPoint = form.MapBack(verification.X!.Value);
                    var violation = form.ClosedStrict ? form.Violation(exactPoint) : null;
                    var where = string.Join(", ", form.Variables.Select((v, i) => $"{v} = {ConvexText.Number(exactPoint[i])}"));
                    notes.Add($"Verification: {verification.Detail}.");
                    notes.AddRange(verification.Notes.Select(static n => $"Rounding: {n}."));
                    if (violation is null)
                    {
                        var exactDetail = $"{problem} has the optimal value {ConvexText.Number(exactValue)} at {where}; the problem is convex because every composition certificate was replayed, and an exact feasible point and an exact dual point with the same objective prove that this is the global optimum";
                        notes.Insert(0, $"Solution: {exactDetail}.");
                        VariationsCondition[] proven =
                        [
                            convex,
                            new("optimal", VariationsDisposition.Proven, AmpStatus.Exact, verification.Detail),
                            new("global optimum", VariationsDisposition.Proven, AmpStatus.Exact, "a convex problem with a verified zero duality gap"),
                        ];
                        return VariationsOperations.Report(SolveName, Ex.Rat(exactValue), VariationsDisposition.Proven, AmpStatus.Exact, proven, exactDetail, notes);
                    }
                    var closedDetail = $"{problem}: the closed program has the exact optimal value {ConvexText.Number(exactValue)} at {where}, but that point violates the original problem ({violation}); the original infimum equals it only when the original problem has a feasible point";
                    notes.Insert(0, $"Solution: {closedDetail}.");
                    VariationsCondition[] closed =
                    [
                        convex,
                        new("optimal for the closed program", VariationsDisposition.Proven, AmpStatus.Exact, verification.Detail),
                        new("attained by the original problem", VariationsDisposition.Unverified, AmpStatus.Exact, violation),
                    ];
                    return VariationsOperations.Report(SolveName, Ex.Rat(exactValue), VariationsDisposition.Unverified, AmpStatus.Exact, closed, closedDetail, notes);
                }
                var detail = $"{problem} has the numerical optimal value {Number(value)} at {point}, with the dual value {Number(dual)}; {solution.Detail}{closure}";
                notes.Insert(0, $"Solution: {detail}.");
                notes.AddRange(verification.Notes.Select(static n => $"Rounding: {n}."));
                var conditions = new List<VariationsCondition>
                {
                    convex,
                    new("optimal", VariationsDisposition.Unverified, AmpStatus.Numerical, solution.Detail),
                };
                if (verification.Verified)
                {
                    // The bounds are on the conic value; a maximization multiplies by -1, which swaps them.
                    Rational? Map(Rational? conic) => conic is { } c ? form.Scale * c + form.Offset : null;
                    var (low, high) = form.Scale < Rational.Zero ? (Map(verification.Upper), Map(verification.Lower)) : (Map(verification.Lower), Map(verification.Upper));
                    var interval = (low, high) switch
                    {
                        ({ } l, { } h) => $"the optimal value lies in [{ConvexText.Number(l)}, {ConvexText.Number(h)}]",
                        ({ } l, null) => $"the optimal value is at least {ConvexText.Number(l)}",
                        (null, { } h) => $"the optimal value is at most {ConvexText.Number(h)}",
                        _ => "",
                    };
                    var lossy = form.ClosedStrict ? " for the closed program" : "";
                    conditions.Add(new("bounds", VariationsDisposition.Proven, AmpStatus.Exact, $"{interval}{lossy}, proven by exact feasible points"));
                    notes.Add($"Verification: exact feasible points prove that {interval}{lossy}; the value itself is numerical.");
                }
                else
                {
                    notes.Add("Verification: no rounding of the point or the dual point was exactly feasible, so no bound on the optimal value is proven.");
                }
                return VariationsOperations.Report(SolveName, new NumericValueExpression(NumericValue.Approximate(value)), VariationsDisposition.Unverified, AmpStatus.Numerical, [.. conditions], detail, notes);
            }
            case ConicOutcome.PrimalInfeasible or ConicOutcome.DualInfeasible:
            {
                var primal = solution.Outcome == ConicOutcome.PrimalInfeasible;
                var what = primal
                    ? "the conic program has no feasible point, so the problem has none"
                    : maximize
                        ? "the conic dual has no feasible point; when the problem is feasible its objective grows without bound"
                        : "the conic dual has no feasible point; when the problem is feasible its objective falls without bound";
                var convention = primal ? ConicSolution.PrimalCertificateConvention : ConicSolution.DualCertificateConvention;
                var ray = string.Join(", ", solution.Ray.Select(Number));
                var detail = $"{problem}: {what}; the certificate is ({ray}), {convention}; {solution.Detail}";
                notes.Insert(0, $"Certificate: {detail}.");
                var exact = solution.Status == AmpStatus.Exact;
                if (!exact)
                {
                    var check = primal ? ConicVerifier.VerifyPrimalInfeasibility(model, solution.Ray) : ConicVerifier.VerifyDualInfeasibility(model, solution.Ray);
                    notes.Add($"Verification: {check.Detail}.");
                    exact = check.Verified;
                }
                var certificate = new VariationsCondition(primal ? "infeasible" : "dual infeasible", exact ? VariationsDisposition.Proven : VariationsDisposition.Unverified, exact ? AmpStatus.Exact : solution.Status, solution.Detail);
                if (primal)
                    return VariationsOperations.Report(SolveName, VariationsOperations.Symbol("infeasible"),
                        exact ? VariationsDisposition.Proven : VariationsDisposition.Unverified, exact ? AmpStatus.Exact : solution.Status, [certificate], detail, notes);
                // A ray proves that the dual has no feasible point. The objective is unbounded only when the problem also has a feasible point, and a
                // problem can have neither, so the feasibility of the problem is decided separately.
                var (feasible, feasibility) = Feasibility(form);
                notes.Add($"Feasibility: {feasibility}.");
                if (feasible == false)
                {
                    var none = $"{problem}: the problem has no feasible point, and its conic dual has none either; {feasibility}";
                    notes.Insert(0, $"Solution: {none}.");
                    return VariationsOperations.Report(SolveName, VariationsOperations.Symbol("infeasible"), VariationsDisposition.Proven, AmpStatus.Exact,
                        [new("infeasible", VariationsDisposition.Proven, AmpStatus.Exact, feasibility), certificate], none, notes);
                }
                var proven = exact && feasible == true;
                VariationsCondition[] conditions =
                [
                    certificate,
                    new("feasible", feasible == true ? VariationsDisposition.Proven : VariationsDisposition.Unverified, feasible == true ? AmpStatus.Exact : AmpStatus.Numerical, feasibility),
                ];
                return VariationsOperations.Report(SolveName, VariationsOperations.Symbol("unbounded"),
                    proven ? VariationsDisposition.Proven : VariationsDisposition.Unverified, proven ? AmpStatus.Exact : AmpStatus.Numerical, conditions, detail, notes);
            }
            default:
            {
                var stop = solution.Stop switch
                {
                    ConicStop.IllPosed => "the problem looks ill-posed",
                    ConicStop.Stagnation => "the iteration stagnated",
                    ConicStop.Breakdown => "the iteration broke down in floating point",
                    _ => "the iteration budget ran out",
                };
                var detail = $"{problem}: {stop}, and no optimal value or certificate is claimed; {solution.Detail}";
                return VariationsOperations.Report(SolveName, VariationsOperations.Symbol("none"), VariationsDisposition.Unknown, AmpStatus.Numerical, [], detail, notes);
            }
        }
    }
}
