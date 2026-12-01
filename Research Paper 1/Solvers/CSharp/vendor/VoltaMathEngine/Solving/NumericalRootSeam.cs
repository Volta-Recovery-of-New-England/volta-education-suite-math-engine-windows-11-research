using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

public enum NumericalRootMethod { Bisection, Secant, Newton, Brent, Scan, RepeatedRoot, PolynomialComplex, NonlinearSystem }

/// <summary>What a numerical provider is asked to find: roots of the residual in a bounded window.</summary>
public sealed record NumericalRootRequest(ExpressionNode Residual, string Variable, double Lower, double Upper, NumericalRootMethod Method, double Tolerance, int MaxIterations);

public sealed record NumericalRoot(double Value, double Residual, int Multiplicity, bool Converged);

public sealed record NumericalRootOutcome(IReadOnlyList<NumericalRoot> Roots, NumericalFailure? Failure = null);

/// <summary>
/// The seam to the numerical root engine. The solver owns no iteration of its own: it hands the residual to whichever provider the
/// caller supplies, then checks every returned root against the original equation before accepting it.
/// </summary>
public interface INumericalRootProvider
{
    NumericalRootOutcome Find(NumericalRootRequest request);
}

internal static class NumericalRootRun
{
    internal static SolveResult Run(SolverRequest request, ExpressionNode left, ExpressionNode right, string reason)
    {
        const string Id = "numerical-fallback";
        var provider = request.NumericalRoots!;
        if (request.SearchScope is not { IsEmpty: false } scope || scope.Intervals.Any(static i => i.Lower is null || i.Upper is null))
            return SolveResult.Unsupported(request, Id, "A numerical search needs a bounded search interval.", reason);

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("numerical-root-search", SolverTransformationKind.NumericalSolving, Equation(left, right), Equation(Sub(left, right), Int(0)),
                "Handed the residual to the numerical provider over the requested window.")
        };
        var rejected = new List<RejectedCandidate>();
        var entries = new List<SolutionEntry>();
        var diagnostics = new List<SolverDiagnosticNote>();
        foreach (var interval in scope.Intervals)
        {
            var window = new NumericalRootRequest(Sub(left, right), request.Variable, (double)interval.Lower!.Value.Numerator / (double)interval.Lower.Value.Denominator,
                (double)interval.Upper!.Value.Numerator / (double)interval.Upper.Value.Denominator, NumericalRootMethod.Scan, 1e-12, request.Profile.MaxIterations);
            var outcome = provider.Find(window);
            if (outcome.Failure is { } failure)
                diagnostics.Add(new(SolverDiagnostics.ForNumericalFailure(failure), "The numerical provider reported: " + failure));
            foreach (var root in outcome.Roots)
            {
                var value = new NumericValueExpression(NumericValue.Approximate(root.Value));
                var check = CheckCandidate(left, right, request.Variable, value, root.Value, opaque: true);
                if (check.Rejection is { } why || !root.Converged)
                {
                    rejected.Add(new(value, RejectionReason.NumericalFalseRoot, check.Detail));
                    continue;
                }
                entries.Add(new(value, root.Multiplicity, check.Verification, root.Value));
            }
        }
        var ordered = entries.OrderBy(static e => e.Approximation).ToImmutableArray();
        SolutionSet set = ordered.IsEmpty ? new EmptySolutionSet() : new FiniteSolutionSet(ordered);
        return new(request, SolveStatus.Partial, set, SolutionCompleteness.SearchLimited, Id, reason, steps, rejected, diagnostics,
            completenessNote: "Roots were searched for only inside the requested window by an approximate method, so other solutions may exist.");
    }
}
