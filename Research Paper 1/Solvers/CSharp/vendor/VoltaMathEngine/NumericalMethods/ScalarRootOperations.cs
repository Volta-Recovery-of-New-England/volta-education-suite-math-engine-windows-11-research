using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Calculator calls for scalar root finding: bracket validation and discovery, false position and the Illinois repair, safeguarded Newton, the hybrid
/// bracketing method, one inverse quadratic interpolation step, the derivative-free fallback, multiple roots, and the diagnostics and termination
/// classification. Each takes f, the variable name, and numbers; derivatives are taken exactly from the expression.
/// </summary>
internal static class ScalarRootOperations
{
    internal const string BracketCheckName = "root-bracket-check";
    internal const string FindBracketsName = "root-find-brackets";
    internal const string FalsePositionName = "root-false-position";
    internal const string IllinoisName = "root-illinois";
    internal const string SafeNewtonName = "root-safeguarded-newton";
    internal const string HybridName = "root-hybrid";
    internal const string IqiName = "root-iqi-step";
    internal const string DerivativeFreeName = "root-derivative-free";
    internal const string MultipleName = "root-multiple";
    internal const string DiagnosticsName = "root-diagnostics";
    internal const string TerminationName = "root-termination";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (BracketCheckName, "Whether [a, b] is a root bracket: the signs of f at the ends, compared without multiplying, and continuity proved, assumed or refuted: bracketcheck(f, x, a, b)", (e, _) => Guard(e, BracketCheckName, "bracketcheck", 4, 4, BracketCheck)),
        (FindBracketsName, "Sign-change brackets of f on [A, B] from a uniform mesh, refined around dips of |f| that might hide two close roots; poles are rejected and roots without a sign change are listed only as touching minima: findbrackets(f, x, A, B) or findbrackets(f, x, A, B, n)", (e, _) => Guard(e, FindBracketsName, "findbrackets", 4, 5, FindBrackets)),
        (FalsePositionName, "Root by regula falsi, which keeps a sign change but can leave one end fixed, so it stops on a small step with a sign-change check, never on the bracket length: falseposition(f, x, a, b)", (e, _) => Guard(e, FalsePositionName, "falseposition", 4, 4, args => Bracketed(args, FalsePositionName, ScalarRoots.RegulaFalsi))),
        (IllinoisName, "Root by the Illinois modification of false position, which halves the stored value at an end kept twice in a row so the bracket closes: illinois(f, x, a, b)", (e, _) => Guard(e, IllinoisName, "illinois", 4, 4, args => Bracketed(args, IllinoisName, ScalarRoots.Illinois))),
        (SafeNewtonName, "Root by Newton's method kept inside a bracket: a Newton step is taken only inside the central half of the bracket and only if |f| decreases, otherwise the bracket is bisected: safenewton(f, x, a, b)", (e, _) => Guard(e, SafeNewtonName, "safenewton", 4, 4, SafeNewton)),
        (HybridName, "Root on a bracket by inverse quadratic interpolation or secant steps, each accepted only inside the central half of the bracket with |f| decreasing, otherwise bisection: hybridroot(f, x, a, b)", (e, _) => Guard(e, HybridName, "hybridroot", 4, 4, args => Bracketed(args, HybridName, (f, a, b, t, g) => ScalarRoots.HybridBracketing(f, null, a, b, t, g)))),
        (IqiName, "One inverse quadratic interpolation step through three points, refused when two of the values of f are equal: iqistep(f, x, a, b, c)", (e, _) => Guard(e, IqiName, "iqistep", 5, 5, IqiStep)),
        (DerivativeFreeName, "Root without derivatives: the secant method from x0, then a bracket search in the window [a, b] and bisection; with no bracket no root is claimed: dfroot(f, x, x0, a, b)", (e, _) => Guard(e, DerivativeFreeName, "dfroot", 5, 5, DerivativeFree)),
        (MultipleName, "Root of multiplicity m by the corrected Newton step x − m·f/f′; m is taken exactly from a polynomial's square-free factorization, otherwise estimated from the ratio of plain Newton steps: multiroot(f, x, x0) or multiroot(f, x, x0, m)", (e, _) => Guard(e, MultipleName, "multiroot", 3, 4, MultipleRoot)),
        (DiagnosticsName, "Runs Newton's method from x0 and reports the residual, an error estimate and the measured convergence order, from errors against a reference root r when given: rootdiag(f, x, x0) or rootdiag(f, x, x0, r)", (e, _) => Guard(e, DiagnosticsName, "rootdiag", 3, 4, Diagnostics)),
        (TerminationName, "Runs Newton's method from x0 and says how it ended: converged, stagnated, cycle, diverged or budget, clipping a tolerance finer than the spacing of doubles: rootterm(f, x, x0) or rootterm(f, x, x0, tol)", (e, _) => Guard(e, TerminationName, "rootterm", 3, 4, Termination)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Refusal stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private sealed class Refusal(string message) : Exception(message);

    // ---- argument helpers -------------------------------------------------------------------------------------------------------------------------

    private static (ExpressionNode Expression, string Variable, Func<double, double> F) Function(FunctionExpression call)
    {
        if (call.Arguments[1] is not SymbolExpression variable) throw new Refusal("The second argument must be the variable name.");
        if (!DoubleFunction.TryCompile(call.Arguments[0], variable.Name, out var f, out var diagnostic)) throw new Refusal(diagnostic);
        return (call.Arguments[0], variable.Name, f);
    }

    private static double Number(FunctionExpression call, int index, string what)
    {
        if (!NumericalOperations.TryConstant(call.Arguments[index], out var value)) throw new Refusal($"The {what} must be a finite number.");
        return value;
    }

    /// <summary>The exact derivative of f compiled to a double function, or null when it is not exact.</summary>
    private static Func<double, double>? Derivative(ExpressionNode expression, string variable, out ExpressionNode? derivative)
    {
        derivative = null;
        var result = new CalculusDifferentiator().Differentiate(expression, variable);
        if (!result.IsExact || result.Expression is null) return null;
        derivative = Ex.SimplifyKeeping(result.Expression, []);
        return DoubleFunction.TryCompile(derivative, variable, out var d, out _) ? d : null;
    }

    private static ExpressionNode Word(string text) => LiteralExpression.Text(text);

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G3(double value) => value.ToString("G3", CultureInfo.InvariantCulture);

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, params string?[] notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    /// <summary>Converged runs report the root as a numerical value; every other ending is refused with its status and diagnostic.</summary>
    private static SymbolicResult RootResult(string operation, ScalarRootRun run, string? continuityNote = null, string? extra = null)
    {
        var outcome = run.Outcome;
        if (!outcome.Converged || !double.IsFinite(outcome.Value))
            return SymbolicResult.Failed($"{Code(outcome.Status)}: {outcome.Method} stopped with status {outcome.Status}. {outcome.Diagnostic}".TrimEnd(), operation);
        var status = outcome.ErrorKind == NumericalErrorKind.Exact ? ApproximationStatus.Numerical
            : continuityNote is not null ? ApproximationStatus.Conditional
            : outcome.ErrorKind == NumericalErrorKind.Bound ? ApproximationStatus.Numerical : ApproximationStatus.Estimate;
        var bracket = double.IsFinite(run.Lower) && double.IsFinite(run.Upper) && run.Lower < run.Upper ? $"final bracket: [{G(run.Lower)}, {G(run.Upper)}]" : null;
        return Report(operation, NumericalOperations.Number(outcome.Value), status,
            $"method: {outcome.Method}",
            outcome.ErrorKind == NumericalErrorKind.Exact ? "f is exactly zero at the reported point" : $"error {(outcome.ErrorKind == NumericalErrorKind.Bound ? "bound" : "estimate")}: {G3(outcome.ErrorEstimate)}",
            $"residual |f|: {G3(outcome.Residual)}",
            $"iterations: {outcome.Iterations}, evaluations: {outcome.Evaluations}",
            bracket,
            run.FastSteps + run.BisectionSteps > 0 ? $"fast steps: {run.FastSteps}, bisection steps: {run.BisectionSteps}" : null,
            run.AcceptanceRule,
            continuityNote,
            extra,
            outcome.Diagnostic);
    }

    private static string Code(NumericalStatus status) => status switch
    {
        NumericalStatus.NoBracket => "unsupported:no-bracket",
        NumericalStatus.Cycle => "cycle",
        NumericalStatus.Stagnated => "stagnated",
        NumericalStatus.MaxIterations or NumericalStatus.EvaluationLimit => "resource-limited",
        NumericalStatus.Unsupported => "unverified",
        _ => "refused",
    };

    /// <summary>Continuity on [a, b] proved from the expression, or the reason it was not.</summary>
    private static (ContinuityEvidence Evidence, string Reason) Continuity(ExpressionNode expression, string variable, double a, double b)
    {
        try
        {
            var result = ContinuityAnalyzer.OnInterval(expression, variable, CalculusInterval.Closed(NumericalOperations.Number(a), NumericalOperations.Number(b)));
            return result.Status switch
            {
                IntervalContinuityStatus.Continuous => (ContinuityEvidence.Certified, "continuity proved from the expression"),
                IntervalContinuityStatus.HasDiscontinuity => (ContinuityEvidence.Refuted, "discontinuous at " + string.Join(", ", result.Discontinuities.Select(static d => d.Point.ToString()))),
                _ => (ContinuityEvidence.Assumed, "continuity on the interval was not decided from the expression"),
            };
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return (ContinuityEvidence.Assumed, "continuity on the interval was not decided from the expression");
        }
    }

    private static string? ContinuityNote(BracketReport check)
        => check.Status == BracketStatus.Conditional ? "conditional: continuity of f on the bracket is assumed, not proved" : null;

    // ---- handlers ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult BracketCheck(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var a = Number(call, 2, "left end");
        var b = Number(call, 3, "right end");
        var (evidence, reason) = a < b ? Continuity(expression, variable, a, b) : (ContinuityEvidence.Assumed, "");
        var check = ScalarRoots.ValidateBracket(f, a, b, evidence, reason);
        var status = check.Status switch
        {
            BracketStatus.Certified => ApproximationStatus.Exact,
            BracketStatus.Conditional => ApproximationStatus.Conditional,
            BracketStatus.Invalid => ApproximationStatus.Unverified,
            _ => ApproximationStatus.Numerical,
        };
        return Report(BracketCheckName, Word(check.Code), status,
            $"f({G(a)}) = {G(check.FLower)}, f({G(b)}) = {G(check.FUpper)}",
            $"continuity: {check.Continuity.ToString().ToLowerInvariant()}",
            "the signs are compared directly; the product f(a)·f(b) is never formed, so it cannot overflow or underflow",
            check.Reason);
    }

    private static SymbolicResult FindBrackets(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var lower = Number(call, 2, "left end");
        var upper = Number(call, 3, "right end");
        var mesh = call.Arguments.Length > 4 ? Number(call, 4, "mesh size") : 101;
        if (mesh != Math.Floor(mesh) || mesh < 2 || mesh > 100_000) throw new Refusal("The mesh size must be a whole number from 2 to 100000.");
        var search = ScalarRoots.FindBrackets(f, lower, upper, (int)mesh, NumericalSettings.Active.Budget.MaximumEvaluations * 4,
            (a, b) => Continuity(expression, variable, a, b).Evidence);
        var answer = Ex.Fn("vector", [.. search.Brackets.Select(static br => Ex.Fn("vector", NumericalOperations.Number(br.Lower), NumericalOperations.Number(br.Upper)))]);
        return Report(FindBracketsName, answer, search.ResourceLimited ? ApproximationStatus.ResourceLimited : ApproximationStatus.Conditional,
            $"status: {search.Code}",
            $"mesh: {search.Mesh} points, spacing {G3(search.Spacing)}; refinements around dips of |f|: {search.Refinements}; evaluations: {search.Evaluations}",
            search.Brackets.Length == 0 ? "no sign-change bracket was found" : $"brackets: {string.Join("; ", search.Brackets.Select(br => $"[{G(br.Lower)}, {G(br.Upper)}] {br.Code}"))}",
            search.SampleRoots.IsEmpty ? null : $"f is exactly zero at the sample point(s) {string.Join(", ", search.SampleRoots.Select(G))}",
            search.Rejected.IsEmpty ? null : $"rejected sign changes: {string.Join("; ", search.Rejected.Select(br => $"[{G(br.Lower)}, {G(br.Upper)}] {br.Code}"))}",
            search.TouchingMinima.IsEmpty ? null : $"|f| has a minimum without a sign change near {string.Join(", ", search.TouchingMinima.Select(G))}: possibly a root of even multiplicity, which a sign-change search cannot certify",
            "the search is conditional on the mesh: roots of even multiplicity and pairs closer than the refinement can resolve are missed, so it never claims to have found every root");
    }

    private static SymbolicResult Bracketed(FunctionExpression call, string operation, Func<Func<double, double>, double, double, NumericalTolerance, NumericalBudget, ScalarRootRun> method)
    {
        var (expression, variable, f) = Function(call);
        var a = Number(call, 2, "left end");
        var b = Number(call, 3, "right end");
        var check = Check(expression, variable, f, a, b);
        if (check is { IsBracket: false, Status: not BracketStatus.EndpointRoot })
            return SymbolicResult.Failed($"{check.Code}: {check.Reason}", operation);
        var settings = NumericalSettings.Active;
        return RootResult(operation, method(f, a, b, settings.Tolerance, settings.Budget), ContinuityNote(check));
    }

    private static BracketReport Check(ExpressionNode expression, string variable, Func<double, double> f, double a, double b)
    {
        var (evidence, reason) = a < b ? Continuity(expression, variable, a, b) : (ContinuityEvidence.Assumed, "");
        return ScalarRoots.ValidateBracket(f, a, b, evidence, reason);
    }

    private static SymbolicResult SafeNewton(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var derivative = Derivative(expression, variable, out _);
        return Bracketed(call, SafeNewtonName, (g, a, b, t, budget) => ScalarRoots.SafeguardedNewton(g, derivative, a, b, t, budget));
    }

    private static SymbolicResult IqiStep(FunctionExpression call)
    {
        var (_, _, f) = Function(call);
        var a = Number(call, 2, "first point");
        var b = Number(call, 3, "second point");
        var c = Number(call, 4, "third point");
        double fa = f(a), fb = f(b), fc = f(c);
        var step = ScalarRoots.InverseQuadraticStep(a, fa, b, fb, c, fc);
        if (step is null)
            return SymbolicResult.Failed($"unsupported:repeated-value: the values f(a) = {G(fa)}, f(b) = {G(fb)}, f(c) = {G(fc)} must be finite and pairwise distinct for the inverse quadratic through them to exist.", IqiName);
        var lo = Math.Min(a, Math.Min(b, c));
        var hi = Math.Max(a, Math.Max(b, c));
        return Report(IqiName, NumericalOperations.Number(step.Value), ApproximationStatus.Numerical,
            $"f({G(a)}) = {G(fa)}, f({G(b)}) = {G(fb)}, f({G(c)}) = {G(fc)}",
            "the point is where the quadratic x(y) through the three points (f, x) meets y = 0",
            step.Value < lo || step.Value > hi ? "the step lies outside the three points; a bracketing method would reject it" : null,
            $"f at the new point: {G(f(step.Value))}");
    }

    private static SymbolicResult DerivativeFree(FunctionExpression call)
    {
        var (_, _, f) = Function(call);
        var start = Number(call, 2, "starting point");
        var a = Number(call, 3, "left end of the window");
        var b = Number(call, 4, "right end of the window");
        var settings = NumericalSettings.Active;
        var run = ScalarRoots.DerivativeFree(f, start, a, b, settings.Tolerance, settings.Budget);
        if (!run.Converged)
        {
            var code = Code(run.Outcome.Status);
            var diagnostic = run.Outcome.Diagnostic ?? "";
            return SymbolicResult.Failed(diagnostic.StartsWith(code + ":", StringComparison.Ordinal) ? diagnostic : $"{code}: {diagnostic}", DerivativeFreeName);
        }
        var conditional = run.Outcome.Diagnostic?.Contains("continuity assumed", StringComparison.Ordinal) == true ? "conditional: continuity of f on the bracket is assumed, not proved" : null;
        return RootResult(DerivativeFreeName, run, conditional, $"route: {run.Route}");
    }

    private static SymbolicResult MultipleRoot(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var start = Number(call, 2, "starting point");
        int? supplied = null;
        if (call.Arguments.Length > 3)
        {
            var m = Number(call, 3, "multiplicity");
            if (m != Math.Floor(m) || m < 1 || m > 64) throw new Refusal("The multiplicity must be a whole number from 1 to 64.");
            supplied = (int)m;
        }
        var derivative = Derivative(expression, variable, out var derivativeExpression) ?? throw new Refusal("unsupported:derivative: the derivative of f was not found exactly, and the multiple-root iteration needs it.");
        var higher = HigherDerivatives(derivativeExpression!, variable, 6);
        var settings = NumericalSettings.Active;
        var run = ScalarRoots.MultipleRoot(f, derivative, start, supplied, settings.Tolerance, settings.Budget, higher);
        string? exactNote = null;
        if (supplied is null && RPoly.TryParse(expression, variable, out var polynomial) && !polynomial.IsZero && double.IsFinite(run.Outcome.Value))
        {
            if (ExactMultiplicity(polynomial, run.Outcome.Value) is { } exact)
            {
                exactNote = run.Source == MultiplicitySource.Estimate && run.Multiplicity != exact
                    ? $"the estimate m = {run.Multiplicity} disagreed with the exact multiplicity {exact} from the square-free factorization; the run was repeated with m = {exact}"
                    : $"the multiplicity {exact} is exact: the factor of multiplicity {exact} in the square-free factorization changes sign at the root";
                run = ScalarRoots.MultipleRoot(f, derivative, start, exact, settings.Tolerance, settings.Budget, higher, MultiplicitySource.Exact);
            }
        }
        var outcome = run.Outcome;
        if (!outcome.Converged || !double.IsFinite(outcome.Value))
            return SymbolicResult.Failed($"{Code(outcome.Status)}: {outcome.Method} stopped with status {outcome.Status}. {outcome.Diagnostic}".TrimEnd(), MultipleName);
        var status = run.Source == MultiplicitySource.Estimate ? (run.Confirmed ? ApproximationStatus.Estimate : ApproximationStatus.Unverified) : ApproximationStatus.Numerical;
        return Report(MultipleName, NumericalOperations.Number(outcome.Value), status,
            $"status: {run.Code}",
            $"multiplicity: {run.Multiplicity} ({run.Source.ToString().ToLowerInvariant()})",
            exactNote,
            run.Note,
            $"corrected iterates: {string.Join(", ", run.CorrectedIterates.Select(G))}",
            outcome.ErrorKind == NumericalErrorKind.Exact ? "f is exactly zero at the reported point" : $"last step: {G3(outcome.ErrorEstimate)}",
            $"residual |f|: {G3(outcome.Residual)}",
            run.Multiplicity > 1 ? $"a root of multiplicity {run.Multiplicity} is ill conditioned: changing f by ε can move it by about ε^(1/{run.Multiplicity})" : null);
    }

    private static IReadOnlyList<Func<double, double>> HigherDerivatives(ExpressionNode first, string variable, int count)
    {
        var list = new List<Func<double, double>>();
        var current = first;
        for (var k = 1; k <= count; k++)
        {
            if (!DoubleFunction.TryCompile(current, variable, out var compiled, out _)) break;
            list.Add(compiled);
            var next = new CalculusDifferentiator().Differentiate(current, variable);
            if (!next.IsExact || next.Expression is null) break;
            current = Ex.SimplifyKeeping(next.Expression, []);
        }
        return list;
    }

    /// <summary>
    /// The exact multiplicity of the root near x: the square-free factorization p = Π qᵢ^i has square-free factors qᵢ with simple roots, so the
    /// factor that changes sign in a small interval around x gives the multiplicity. Null when no factor, or more than one, changes sign there.
    /// </summary>
    private static int? ExactMultiplicity(RPoly polynomial, double x)
    {
        var delta = Math.Max(1e-6, 1e-6 * Math.Abs(x));
        int? found = null;
        foreach (var (part, multiplicity) in PolynomialFactoring.SquareFree(polynomial.Monic()))
        {
            if (part.Coefficients.Count < 2) continue;
            double left = Horner(part, x - delta), right = Horner(part, x + delta), here = Horner(part, x);
            if (here == 0 || (double.IsFinite(left) && double.IsFinite(right) && Math.Sign(left) != Math.Sign(right) && left != 0 && right != 0))
            {
                if (found is not null) return null;
                found = multiplicity;
            }
        }
        return found;
    }

    private static double Horner(RPoly polynomial, double x)
    {
        var c = polynomial.Coefficients;
        var value = 0.0;
        for (var i = c.Count - 1; i >= 0; i--) value = value * x + c[i].ToDouble();
        return value;
    }

    /// <summary>Plain Newton from x0 with the exact derivative, returning every iterate including the start.</summary>
    private static List<double> NewtonIterates(Func<double, double> f, Func<double, double> derivative, double start, int limit, NumericalTolerance tolerance)
    {
        var xs = new List<double> { start };
        var x = start;
        for (var i = 0; i < limit; i++)
        {
            double fx, dx;
            try { fx = f(x); dx = derivative(x); } catch (ArithmeticException) { break; }
            if (!double.IsFinite(fx) || !double.IsFinite(dx) || fx == 0 || dx == 0) break;
            var next = x - fx / dx;
            if (!double.IsFinite(next)) { xs.Add(next); break; }
            xs.Add(next);
            if (next == x || Math.Abs(next - x) <= tolerance.Threshold(next)) break;
            var repeated = false;
            for (var back = 2; back <= 8 && xs.Count - 1 - back >= 0; back++) if (xs[^(back + 1)] == next) { repeated = true; break; }
            if (repeated) break;
            x = next;
        }
        return xs;
    }

    private static SymbolicResult Diagnostics(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var start = Number(call, 2, "starting point");
        double? reference = call.Arguments.Length > 3 ? Number(call, 3, "reference root") : null;
        var derivative = Derivative(expression, variable, out _) ?? throw new Refusal("unsupported:derivative: the derivative of f was not found exactly, and the Newton run needs it.");
        var iterates = NewtonIterates(f, derivative, start, 60, NumericalSettings.Active.Tolerance);
        var report = ScalarRoots.Diagnose(iterates, f, reference);
        var status = report.Status == "estimate" ? ApproximationStatus.Estimate : ApproximationStatus.Unverified;
        var answer = Ex.Fn("vector", NumericalOperations.Number(iterates[^1]), NumericalOperations.Number(report.Residual),
            double.IsFinite(report.ErrorEstimate) ? NumericalOperations.Number(report.ErrorEstimate) : Word("none"),
            double.IsFinite(report.Order) ? NumericalOperations.Number(Math.Round(report.Order, 3)) : Word("none"));
        return Report(DiagnosticsName, answer, status,
            $"status: {report.Status}",
            "answer: vector(last iterate, residual |f|, error estimate, measured order)",
            $"error basis: {report.ErrorBasis}",
            $"stopping quantity: {report.StoppingQuantity}",
            $"iterates: {string.Join(", ", iterates.Select(G))}",
            report.Note);
    }

    private static SymbolicResult Termination(FunctionExpression call)
    {
        var (expression, variable, f) = Function(call);
        var start = Number(call, 2, "starting point");
        var settings = NumericalSettings.Active;
        var tolerance = settings.Tolerance;
        if (call.Arguments.Length > 3)
        {
            var tol = Number(call, 3, "tolerance");
            if (!(tol > 0)) throw new Refusal("The tolerance must be positive.");
            tolerance = new NumericalTolerance(0, tol);
        }
        var derivative = Derivative(expression, variable, out _) ?? throw new Refusal("unsupported:derivative: the derivative of f was not found exactly, and the Newton run needs it.");
        var limit = Math.Min(settings.Budget.MaximumIterations, 100);
        var iterates = NewtonIterates(f, derivative, start, limit, tolerance);
        var x = iterates[^1];
        var residualTolerance = Math.Max(1e-12, 64 * double.Epsilon) * Math.Max(1, ResidualScale(f, x));
        var report = ScalarRoots.ClassifyTermination(iterates, f, tolerance, residualTolerance, limit);
        var status = report.Class == TerminationClass.Converged ? ApproximationStatus.Numerical : report.Class == TerminationClass.Budget ? ApproximationStatus.ResourceLimited : ApproximationStatus.Unverified;
        return Report(TerminationName, Word(report.Code), status,
            $"last iterate: {G(x)}",
            report.Evidence,
            report.Class == TerminationClass.Cycle ? $"cycle length: {report.CycleLength}" : null,
            $"spacing of doubles at the iterate: {G3(report.Spacing)}; tolerance used: {G3(report.ToleranceUsed)}" + (report.ToleranceClipped ? " (clipped)" : ""),
            $"iterates: {string.Join(", ", iterates.TakeLast(12).Select(G))}");
    }

    /// <summary>A scale for the residual test: the size of f's terms is not known, so the magnitude of f near x is used.</summary>
    private static double ResidualScale(Func<double, double> f, double x)
    {
        try
        {
            var h = Math.Max(1e-3, Math.Abs(x) * 1e-3);
            var s = Math.Max(Math.Abs(f(x - h)), Math.Abs(f(x + h)));
            return double.IsFinite(s) ? s : 1;
        }
        catch (ArithmeticException) { return 1; }
    }
}
