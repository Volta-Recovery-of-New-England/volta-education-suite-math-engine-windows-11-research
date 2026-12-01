using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>
/// The eigenfunction expansion of a Green's function, truncated after a stated number of terms. The truncation is labeled and its tail is
/// an estimate, not a bound.
/// </summary>
internal sealed class GreensExpansion
{
    private readonly SturmLiouvilleEigenpair[] _pairs;

    internal GreensExpansion(GreensConvention convention, int signFactor, SturmLiouvilleEigenpair[] pairs, double tailEstimate)
    {
        Convention = convention;
        SignFactor = signFactor;
        _pairs = pairs;
        TailEstimate = tailEstimate;
    }

    internal GreensConvention Convention { get; }

    /// <summary>
    /// The sign relating the expansion to the Sturm-Liouville eigenproblem it was built from. MinusFlux is that eigenproblem's own operator, so
    /// G = +sum phi_n(x) phi_n(s) / lambda_n. PlusFlux is its negative (the eigenproblem carries -q), so G = -sum phi_n(x) phi_n(s) / lambda_n.
    /// </summary>
    internal int SignFactor { get; }
    internal int Terms => _pairs.Length;
    internal IReadOnlyList<SturmLiouvilleEigenpair> Eigenpairs => _pairs;

    /// <summary>The label under which the truncated sum is reported.</summary>
    internal string TruncationLabel => $"TruncatedAfter{Terms}Terms";

    /// <summary>Estimated size of the omitted tail: the squared peak eigenfunction times the sum of the reciprocal Weyl-asymptotic eigenvalues beyond the last term.</summary>
    internal double TailEstimate { get; }

    /// <summary>The truncated sum has the status of an estimate: the eigenpairs are numerical and the tail is not bounded.</summary>
    internal AmpStatus Status => AmpStatus.Estimate;

    internal double Evaluate(double x, double s)
    {
        var sum = 0.0;
        foreach (var pair in _pairs) sum += pair.Function.Evaluate(x) * pair.Function.Evaluate(s) / pair.Value;
        return SignFactor * sum;
    }
}

internal sealed record GreensExpansionResult(GreensDisposition Disposition, GreensExpansion? Expansion, GreensRefusal Refusal, string Reason);

/// <summary>Builds the expansion G = +/- sum phi_n(x) phi_n(s) / lambda_n from the Sturm-Liouville eigenpairs of the same operator.</summary>
internal static class GreensEigenExpansion
{
    internal static GreensExpansionResult Build(GreensProblem problem, int terms)
    {
        if (problem.Convention is not { } convention)
            return new(GreensDisposition.Refused, null, GreensRefusal.ConventionMissing, "The operator convention is required.");
        if (terms < 1) return new(GreensDisposition.Refused, null, GreensRefusal.InvalidOperator, "At least one term is required.");
        // L- = -(p u')' + q u is the Sturm-Liouville operator itself. L+ = (p u')' + q u is minus the Sturm-Liouville operator with q replaced by -q.
        var minus = convention == GreensConvention.MinusFlux;
        var q = minus ? problem.Q : -problem.Q;
        var sl = SturmLiouvilleProblem.Separated(problem.P, q, RFunc.One, problem.Left, problem.Right, problem.LeftCondition, problem.RightCondition);
        var pairs = new SturmLiouvilleEigenpair[terms];
        for (var n = 1; n <= terms; n++)
        {
            var result = SturmLiouvilleSolver.SolveIndex(sl, n);
            if (result.Disposition == SturmLiouvilleDisposition.Refused)
                return new(GreensDisposition.Refused, null, GreensRefusal.NotRegular, result.Reason);
            if (result.Disposition != SturmLiouvilleDisposition.Solved)
                return new(GreensDisposition.Blocked, null, GreensRefusal.NumericalFailure, $"Eigenvalue {n} could not be certified: {result.Reason}");
            pairs[n - 1] = result.Pair!;
        }
        var lowest = pairs[0];
        if (Math.Abs(lowest.Value) <= 10 * lowest.ErrorEstimate + 1e-9)
            return new(GreensDisposition.Refused, null, GreensRefusal.Resonant, "A zero eigenvalue means the problem is resonant and has no ordinary Green's function.");

        var a = problem.A;
        var b = problem.B;
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var weyl = SturmLiouvilleSolver.GaussLegendre(x => 1 / Math.Sqrt(p(x)), a, b, 200);
        var peak = 0.0;
        foreach (var pair in pairs)
            for (var i = 0; i <= 200; i++) peak = Math.Max(peak, Math.Abs(pair.Function.Evaluate(a + (b - a) * i / 200)));
        var tail = peak * peak * weyl * weyl / (Math.PI * Math.PI * terms);
        return new(GreensDisposition.Built, new GreensExpansion(convention, minus ? 1 : -1, pairs, tail), GreensRefusal.None, "");
    }
}
