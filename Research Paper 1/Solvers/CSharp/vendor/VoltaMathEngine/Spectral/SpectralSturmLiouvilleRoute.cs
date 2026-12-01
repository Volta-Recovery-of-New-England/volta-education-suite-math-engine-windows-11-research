using VoltaMathEngine.DifferentialEquations.Analytic;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The spectral collocation eigensolver offered to the Sturm–Liouville provider as an alternative independent route to its Prüfer shooting
/// solver. It covers regular problems with Dirichlet conditions at both ends, the problems <see cref="SpectralCollocation"/> discretizes; any other
/// boundary condition, a periodic problem, a mode the doubling cannot resolve, or doubling that stops before agreement is reported as a failure of
/// the route, so the provider blocks rather than accept an unchecked value.
/// </summary>
internal sealed class SpectralSturmLiouvilleRoute : ISturmLiouvilleSecondRoute
{
    /// <summary>The roundoff allowance per unit of eigenvalue magnitude: ε times the growth of the second-derivative matrix, like N⁴.</summary>
    private static double Roundoff(int n) => 4e-16 * Math.Pow(n, 4);

    public SturmLiouvilleSecondRouteResult LowestEigenvalues(SturmLiouvilleProblem problem, int count)
    {
        if (problem.Periodic || !problem.LeftCondition.IsDirichlet || !problem.RightCondition.IsDirichlet)
            return new([], [], 0, "The spectral collocation route imposes Dirichlet conditions at both ends only.");
        var p = SturmLiouvilleNumerics.Evaluator(problem.P);
        var q = SturmLiouvilleNumerics.Evaluator(problem.Q);
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        SpectralEigenSolution solution;
        try
        {
            solution = SpectralCollocation.Eigen(p, q, w, problem.A, problem.B, count);
        }
        catch (SpectralException failure)
        {
            return new([], [], 0, $"{failure.Code}: {failure.Message}");
        }
        if (!solution.Converged)
            return new([], [], solution.N, $"The collocation eigenvalues did not agree to {SpectralCollocation.Tolerance:0e0} before N reached {SpectralCollocation.MaximumN}.");
        if (solution.Pairs.FirstOrDefault(static pair => !pair.Reliable) is { } unreliable)
            return new([], [], solution.N, $"Eigenvalue {unreliable.Index} is not reliable at N = {solution.N}: it is beyond the resolved modes, has a large residual, or is not real.");
        var values = solution.Pairs.Select(static pair => pair.Value).ToArray();
        var errors = values.Select(v => (solution.Agreement + Roundoff(solution.N)) * Math.Max(1, Math.Abs(v))).ToArray();
        return new(values, errors, solution.N, null);
    }
}
