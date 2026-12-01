using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// The numerical counterparts of the symbolic location routes: continuation of an equilibrium branch with its special points reported as located
/// points, and Newton refinement of an approximate fold or Hopf point on a minimally extended system. Everything is double precision and labeled
/// numerical; nothing here claims completeness.
/// </summary>
internal static class NumericalBifurcations
{
    private static readonly NumericalTolerance RefinementTolerance = new(1e-12, 1e-12);
    private static readonly NumericalBudget RefinementBudget = new(50, 20_000);

    internal static BifurcationLocation Continue(PolynomialVectorField field, string parameter, IReadOnlyList<double> start, double startParameter, double endParameter,
        ContinuationSettings? settings)
    {
        const string route = "numerical continuation";
        var problem = ContinuationProblem.FromField(field, parameter, out var refusal);
        if (problem is null) return Refused(route, refusal!);
        if (start.Count != field.Dimension) return Refused(route, "the start needs one coordinate per state variable");
        if (!double.IsFinite(endParameter) || endParameter == startParameter) return Refused(route, "the end parameter must be finite and differ from the start");
        var direction = endParameter > startParameter ? 1 : -1;
        settings = (settings ?? ContinuationSettings.Default) with
        {
            ParameterMinimum = Math.Min(startParameter, endParameter),
            ParameterMaximum = Math.Max(startParameter, endParameter),
        };
        var branch = Continuation.PseudoArclength(problem, [.. start], startParameter, direction, settings);
        var mu = ParameterName(field, parameter);
        var points = branch.SpecialPoints.Where(p => p.Kind != SpecialPointKind.NeutralSaddle).Select(p => Located(mu, p.State, p.Parameter, $"{p.Kind}: {p.Detail}"));
        var excluded = branch.SpecialPoints.Where(p => p.Kind == SpecialPointKind.NeutralSaddle).Select(p => Located(mu, p.State, p.Parameter, p.Detail));
        // A branch traced in floating point that met every tolerance is numerical evidence, not a proof, so its line says not verified; the result keeps the branch's outcome.
        var condition = branch.Disposition == DynamicsDisposition.Proven
            ? new DynamicsCondition("equilibrium branch by pseudo-arclength continuation", DynamicsDisposition.Unverified, AmpStatus.Numerical, "nonlinear-system Newton corrector",
                $"{branch.Detail}; a branch traced in floating point within its tolerances is numerical evidence, not a proof")
            : new DynamicsCondition("equilibrium branch by pseudo-arclength continuation", branch.Disposition, AmpStatus.Numerical, "nonlinear-system Newton corrector", branch.Detail);
        return new(route, branch.Disposition, AmpStatus.Numerical, false, [.. points], [.. excluded], [condition],
            $"from {mu} = {startParameter:G10} towards {endParameter:G10}: {branch.Detail}. Special points are those whose test functions changed sign between computed points; a pair of sign changes inside one step is not seen, so the list is not claimed complete");
    }

    /// <summary>Picks fold or Hopf from the spectrum at the guess: the smallest real eigenvalue against the smallest real part of a complex pair.</summary>
    internal static BifurcationLocation Refine(PolynomialVectorField field, string parameter, IReadOnlyList<double> guess, double guessParameter)
    {
        const string route = "numerical refinement";
        var problem = ContinuationProblem.FromField(field, parameter, out var refusal);
        if (problem is null) return Refused(route, refusal!);
        if (guess.Count != field.Dimension || guess.Any(static v => !double.IsFinite(v)) || !double.IsFinite(guessParameter))
            return Refused(route, "the guess needs one finite coordinate per state variable and a finite parameter");
        var fx = StateJacobian(problem, [.. guess, guessParameter]);
        if (fx is null) return Refused(route, "the Jacobian is not finite at the guess");
        var eigen = DenseSpectral.Eigenvalues(Continuation.ToDense(fx));
        if (!eigen.IsOk) return Unverified(route, "the eigenvalues at the guess could not be computed: " + eigen.Diagnostic);
        var scale = Math.Max(1, Continuation.ToDense(fx).FrobeniusNorm());
        var real = eigen.Value!.Where(l => Math.Abs(l.Imaginary) <= 1e-8 * scale).Select(static l => Math.Abs(l.Real)).DefaultIfEmpty(double.PositiveInfinity).Min();
        var complex = eigen.Value!.Where(l => l.Imaginary > 1e-8 * scale).Select(static l => Math.Abs(l.Real)).DefaultIfEmpty(double.PositiveInfinity).Min();
        if (double.IsPositiveInfinity(real) && double.IsPositiveInfinity(complex)) return Unverified(route, "the spectrum at the guess suggests neither a fold nor a Hopf point");
        var kind = real <= complex ? SpecialPointKind.Fold : SpecialPointKind.Hopf;
        var location = Refine(field, parameter, guess, guessParameter, kind);
        return location with { Detail = $"chose {kind} from the spectrum at the guess (smallest real eigenvalue {real:G3}, smallest real part of a complex pair {complex:G3}); " + location.Detail };
    }

    /// <summary>
    /// Refines a fold (F = 0, F_x singular) or a Hopf point (F = 0, 2F_x⊙I singular) by Newton's method on the minimally extended system
    /// (F, g) in (x, μ), where g is the bordered test function of the defining matrix with bordering vectors from its smallest singular value at
    /// the guess. The converged point is then checked from the eigenvalues: a fold needs a real eigenvalue at zero, a Hopf point an imaginary pair
    /// (ω² > 0); a neutral saddle goes to <see cref="BifurcationLocation.Excluded"/>.
    /// </summary>
    internal static BifurcationLocation Refine(PolynomialVectorField field, string parameter, IReadOnlyList<double> guess, double guessParameter, SpecialPointKind kind)
    {
        const string route = "numerical refinement";
        if (kind is SpecialPointKind.BranchPoint or SpecialPointKind.NeutralSaddle)
            return Refused(route, $"refinement is defined for folds and Hopf points; a {kind} is singular for the fold system and is located by continuation instead");
        var problem = ContinuationProblem.FromField(field, parameter, out var refusal);
        if (problem is null) return Refused(route, refusal!);
        var n = field.Dimension;
        if (guess.Count != n || guess.Any(static v => !double.IsFinite(v)) || !double.IsFinite(guessParameter))
            return Refused(route, "the guess needs one finite coordinate per state variable and a finite parameter");
        if (kind == SpecialPointKind.Hopf && n is < 2 or > Continuation.MaximumHopfDimension)
            return Refused(route, $"Hopf refinement needs 2 ≤ n ≤ {Continuation.MaximumHopfDimension}");
        Func<double[,], double[,]> matrixOf = kind == SpecialPointKind.Fold ? static m => m : Continuation.Bialternate;

        var y0 = (double[])[.. guess, guessParameter];
        if (StateJacobian(problem, y0) is not { } start) return Refused(route, "the Jacobian is not finite at the guess");
        var defining = matrixOf(start);
        var m = defining.GetLength(0);
        var svd = DenseSpectral.SingularValueDecomposition(Continuation.ToDense(defining));
        if (!svd.IsOk) return Unverified(route, "the singular value decomposition at the guess failed: " + svd.Diagnostic);
        var smallest = Enumerable.Range(0, m).MinBy(i => svd.Value!.SingularValues[i]);
        var left = Enumerable.Range(0, m).Select(r => svd.Value!.U[r, smallest]).ToArray();
        var right = Enumerable.Range(0, m).Select(r => svd.Value!.V[r, smallest]).ToArray();

        double Test(double[] y)
        {
            if (StateJacobian(problem, y) is not { } fx) return double.NaN;
            var matrix = matrixOf(fx);
            var bordered = new double[m + 1, m + 1];
            for (var r = 0; r < m; r++)
            {
                for (var c = 0; c < m; c++) bordered[r, c] = matrix[r, c];
                bordered[r, m] = left[r];
                bordered[m, r] = right[r];
            }
            var rhs = new double[m + 1];
            rhs[m] = 1;
            return Continuation.Solve(bordered, rhs) is { } solved ? solved[m] : double.NaN;
        }
        double[] Residual(double[] y) => [.. problem.Residual(y), Test(y)];
        double[,] Jacobian(double[] y)
        {
            var j = new double[n + 1, n + 1];
            var dh = problem.Jacobian(y);
            var row = NonlinearSystems.FiniteDifferenceJacobian(v => [Test(v)], y);
            for (var r = 0; r <= n; r++)
                for (var c = 0; c <= n; c++)
                    j[r, c] = r < n ? dh?[r, c] ?? double.NaN : row?[0, c] ?? double.NaN;
            return j;
        }
        var newton = NonlinearSystems.Newton(Residual, Jacobian, y0, RefinementTolerance, RefinementBudget);
        var mu = ParameterName(field, parameter);
        var system = kind == SpecialPointKind.Fold ? "F = 0 and the bordered test function of F_x = 0" : "F = 0 and the bordered test function of 2F_x⊙I = 0";
        // Convergence of Newton in floating point is never a proof, so the line says not verified whether or not it converged; only the detail differs.
        var newtonCondition = new DynamicsCondition($"Newton on {system}", DynamicsDisposition.Unverified, AmpStatus.Numerical,
            newton.Method + " (gradient of the test function by central differences)",
            $"{newton.Status} after {newton.Iterations} iterations, residual {newton.Residual:G3}: {newton.Diagnostic?.TrimEnd('.')}"
                + (newton.Converged ? "; convergence within the tolerance in floating point is numerical evidence, not a proof" : ""));
        if (!newton.Converged)
            return new(route, DynamicsDisposition.Unverified, AmpStatus.Numerical, false, [], [], [newtonCondition],
                $"the refinement did not converge ({newton.Status}); no point is reported");

        var y = newton.Value!;
        var fxAt = StateJacobian(problem, y)!;
        var verdict = kind == SpecialPointKind.Fold ? FoldCheck(fxAt) : HopfCheck(fxAt);
        // Double-precision eigenvalues within a tolerance can show the point is not of this kind, but agreement is numerical evidence, not a proof.
        var spectrum = new DynamicsCondition(kind == SpecialPointKind.Fold ? "real eigenvalue at zero" : "imaginary pair ω² > 0", verdict.Holds ? DynamicsDisposition.Unverified : DynamicsDisposition.Failed,
            AmpStatus.Numerical, "double-precision eigenvalues",
            verdict.Holds ? $"{verdict.Detail}; eigenvalues within a tolerance in double precision are numerical evidence, not a proof" : verdict.Detail);
        var point = Located(mu, y[..n], y[n], $"{kind} refined by Newton on {system}; {verdict.Detail}");
        return verdict.Holds
            ? new(route, DynamicsDisposition.Proven, AmpStatus.Numerical, false, [point], [], [newtonCondition, spectrum],
                $"{kind} at {mu} = {y[n]:R} (residual {newton.Residual:G3}); {verdict.Detail}")
            : new(route, DynamicsDisposition.Failed, AmpStatus.Numerical, false, [], [point], [newtonCondition, spectrum],
                $"the defining system converged at {mu} = {y[n]:R}, but the point is not a {kind}: {verdict.Detail}");
    }

    private static (bool Holds, string Detail) FoldCheck(double[,] fx)
    {
        var eigen = DenseSpectral.Eigenvalues(Continuation.ToDense(fx));
        if (!eigen.IsOk) return (false, "the eigenvalues could not be computed");
        var tolerance = 1e-7 * Math.Max(1, Continuation.ToDense(fx).FrobeniusNorm());
        var nearest = eigen.Value!.MinBy(static l => Complex.Abs(l));
        return Complex.Abs(nearest) <= tolerance && Math.Abs(nearest.Imaginary) <= tolerance
            ? (true, $"eigenvalue {nearest.Real:G3} within {tolerance:G3} of zero")
            : (false, $"no eigenvalue within {tolerance:G3} of zero (nearest {nearest})");
    }

    private static (bool Holds, string Detail) HopfCheck(double[,] fx)
    {
        if (Continuation.SmallestEigenvalueSum(fx) is not { } pair) return (false, "the eigenvalues could not be computed");
        return pair.OmegaSquared > 0
            ? (true, $"imaginary pair with ω = {Math.Sqrt(pair.OmegaSquared):R} (sum {Complex.Abs(pair.First + pair.Second):G3})")
            : (false, $"the eigenvalues whose sum vanishes are real ({pair.First.Real:G6}, {pair.Second.Real:G6}), ω² = {pair.OmegaSquared:G6} ≤ 0: a neutral saddle");
    }

    private static double[,]? StateJacobian(ContinuationProblem problem, double[] y)
    {
        var dh = problem.Jacobian(y);
        if (dh is null) return null;
        var n = problem.Dimension;
        var fx = new double[n, n];
        for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) fx[r, c] = dh[r, c];
        return fx;
    }

    private static string ParameterName(PolynomialVectorField field, string parameter) =>
        field.Parameters.FirstOrDefault(p => p.Equals(parameter, StringComparison.OrdinalIgnoreCase)) ?? parameter;

    private static LocatedPoint Located(string parameter, IReadOnlyList<double> state, double value, string note) =>
        new(parameter, Approximate(value), null, value, [.. state.Select(Approximate)], [.. state.Select(static _ => (Rational?)null)], [.. state], note);

    private static ExpressionNode Approximate(double value) => new NumericValueExpression(NumericValue.Approximate(value));

    private static BifurcationLocation Refused(string route, string detail) =>
        new(route, DynamicsDisposition.Refused, AmpStatus.Numerical, false, [], [], [], detail);

    private static BifurcationLocation Unverified(string route, string detail) =>
        new(route, DynamicsDisposition.Unverified, AmpStatus.Numerical, false, [], [], [], detail);
}
