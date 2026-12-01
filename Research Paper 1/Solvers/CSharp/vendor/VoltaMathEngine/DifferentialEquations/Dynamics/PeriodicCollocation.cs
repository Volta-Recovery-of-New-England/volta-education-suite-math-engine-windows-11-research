using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// Periodic orbits by orthogonal collocation. Time is rescaled to [0, 1] so that u' = T f(u); the orbit is a continuous piecewise polynomial of
/// degree <see cref="Degree"/> on <see cref="Intervals"/> equal intervals, the differential equation holds exactly at the Gauss–Legendre points of
/// each interval, the last node is the first (periodicity), and the phase is fixed by f(x̄)·(u(0) − x̄) = 0 through the guess x̄, as in single
/// shooting. Newton's method solves for the nodes and the period together. Because the method solves a boundary value problem it reaches repelling
/// orbits directly. The multipliers come from the same collocation applied to the variational equation along the converged orbit, and the
/// accuracy is checked by solving again on half as many intervals and comparing the periods. While the two disagree by more than
/// <see cref="MeshAgreement"/>, the mesh is doubled from the finer solution and compared with it, up to <see cref="MaximumUnknowns"/> unknowns.
/// </summary>
internal static class PeriodicCollocation
{
    internal const int Degree = 5;
    internal const int Intervals = 40;
    internal const int MaximumDimension = 5;

    /// <summary>The relative change of the period under halving the mesh that is accepted as converged.</summary>
    internal const double MeshAgreement = 1e-7;

    /// <summary>The largest number of unknowns a refined mesh may have; the Newton step factors a dense matrix of this size.</summary>
    internal const int MaximumUnknowns = 1601;

    // Gauss–Legendre points of degree 5 on [-1, 1]
    private static readonly double[] GaussNodes = [-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640];

    private const int NewtonIterations = 40;
    private const double NewtonResidual = 1e-10;

    internal static PeriodicOrbitResult FindPeriodicOrbit(PolynomialVectorField field, IReadOnlyList<double> guessPoint, double guessPeriod)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(guessPoint);
        if (field.Parameters.Length > 0) return Stop(DynamicsDisposition.Refused, $"the vector field still contains the parameter {field.Parameters[0]}");
        var n = field.Dimension;
        if (n > MaximumDimension) return Stop(DynamicsDisposition.Refused, $"collocation handles systems of up to {MaximumDimension} equations; use shooting");
        if (guessPoint.Count != n || guessPoint.Any(static v => !double.IsFinite(v)) || !(guessPeriod > 0) || !double.IsFinite(guessPeriod))
            return Stop(DynamicsDisposition.Refused, "the guess must have one finite coordinate per state variable and a positive finite period");
        var rhs = field.CompileDouble();
        var jacobian = field.CompileJacobianDouble();
        var anchor = guessPoint.ToArray();
        var normal = rhs(anchor);
        if (Norm(normal) <= 1e-12 * Math.Max(1, Norm(anchor)))
            return Stop(DynamicsDisposition.Refused, "the guessed point is an equilibrium, so it fixes no phase and lies on no periodic orbit");

        // the starting mesh is the trajectory through the guess, forward in time, or backward when the forward one runs away
        Solved? fine = null;
        var attempts = new List<string>();
        foreach (var backward in new[] { false, true })
        {
            var start = InitialMesh(rhs, anchor, guessPeriod, Intervals, backward);
            if (start is null) { attempts.Add($"the {(backward ? "backward" : "forward")} trajectory through the guess could not be integrated"); continue; }
            var attempt = Solve(rhs, jacobian, anchor, normal, start, guessPeriod, Intervals);
            if (attempt.Newton.Converged && Plausible(rhs, attempt, guessPeriod) is null) { fine = attempt; break; }
            attempts.Add($"from the {(backward ? "backward" : "forward")} trajectory {(attempt.Newton.Converged ? Plausible(rhs, attempt, guessPeriod) : $"Newton did not converge ({attempt.Newton.Status}: {attempt.Newton.Diagnostic})")}");
        }
        if (fine is null)
            return Stop(DynamicsDisposition.Unverified, $"orthogonal collocation (degree {Degree} at the Gauss–Legendre points, {Intervals} intervals) found no periodic orbit: {string.Join("; ", attempts)}");

        // the same problem on half the intervals, started from the fine solution
        var coarseStart = new double[Intervals / 2 * Degree][];
        for (var g = 0; g < coarseStart.Length; g++) coarseStart[g] = fine.Nodes[2 * g];
        var coarse = Solve(rhs, jacobian, anchor, normal, coarseStart, fine.Period, Intervals / 2);
        var meshChange = coarse.Newton.Converged ? Math.Abs(coarse.Period - fine.Period) / fine.Period : double.NaN;

        // while the two meshes disagree, double the intervals from the fine solution and compare with it, as long as the dense system stays small
        var intervals = Intervals;
        while (!(meshChange <= MeshAgreement) && (2 * intervals * Degree * n + 1) <= MaximumUnknowns)
        {
            var refined = Solve(rhs, jacobian, anchor, normal, Refine(fine.Nodes, intervals), fine.Period, 2 * intervals);
            if (!refined.Newton.Converged || Plausible(rhs, refined, guessPeriod) is not null) break;
            meshChange = Math.Abs(refined.Period - fine.Period) / refined.Period;
            fine = refined;
            intervals *= 2;
        }
        var method = $"orthogonal collocation (degree {Degree} at the Gauss–Legendre points, {intervals} intervals)";

        var point = fine.Nodes[0];
        var monodromy = Monodromy(jacobian, fine.Nodes, fine.Period, intervals, n);
        var rows = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => monodromy[i, j]).ToArray()).ToArray();
        var eigen = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(rows));
        var (earlier, time, _) = PeriodicShooting.EarlierReturn(rhs, point, fine.Period);
        var summary = $"{method}, {fine.Newton.Method} on the collocation and phase equations ({fine.Newton.Status} after {fine.Newton.Iterations} iterations, residual {fine.Newton.Residual:G3})";
        var mesh = double.IsNaN(meshChange)
            ? "; the check on half as many intervals did not converge, so the accuracy is not confirmed"
            : $"; on half as many intervals the period changes by a relative {meshChange:G3}";
        var returnNote = earlier
            ? $"; the sampled orbit returns near its start at t = {time:G6}, so {fine.Period:G10} may be a multiple of the least period"
            : "; no earlier return was seen in 800 samples (an observation, not a proof of least period)";
        if (!eigen.IsOk)
            return new([.. point], fine.Period, fine.Newton.Status, fine.Newton.Iterations, fine.Newton.Residual, earlier, earlier ? time : double.NaN, null,
                DynamicsDisposition.Unverified, AmpStatus.Numerical, $"{summary}{mesh}; the monodromy eigenvalues failed: {eigen.Diagnostic}");
        var floquet = FloquetAnalysis.Classify(eigen.Value!, monodromy, fine.Newton.Residual, fine.Period,
            $"monodromy from collocation of the variational equations along the orbit (equivalent to the {Degree}-stage Gauss–Legendre method)");
        var confirmed = !double.IsNaN(meshChange) && meshChange <= MeshAgreement;
        var disposition = floquet.Disposition == DynamicsDisposition.Proven && confirmed ? DynamicsDisposition.Proven : DynamicsDisposition.Unverified;
        return new([.. point], fine.Period, fine.Newton.Status, fine.Newton.Iterations, fine.Newton.Residual, earlier, earlier ? time : double.NaN, floquet,
            disposition, AmpStatus.Numerical, $"{summary}{mesh}{(confirmed ? "" : $", more than the accepted {MeshAgreement:G1}")}{returnNote}; Floquet: {floquet.Detail}");

        static PeriodicOrbitResult Stop(DynamicsDisposition disposition, string detail) =>
            new([], double.NaN, NumericalStatus.InvalidArgument, 0, double.NaN, false, double.NaN, null, disposition, AmpStatus.Numerical, detail);
    }

    private sealed record NewtonRun(double[] Value, bool Converged, NumericalStatus Status, int Iterations, double Residual, string Diagnostic)
    {
        internal string Method => "damped Newton with a dense LU factorization";
    }

    private sealed record Solved(double[][] Nodes, double Period, NewtonRun Newton);

    private static string? Plausible(Func<double[], double[]> rhs, Solved solved, double guessPeriod)
    {
        if (!(solved.Period > 1e-6 * guessPeriod)) return $"converged to the period {solved.Period:G3}, which collapsed towards zero";
        if (solved.Nodes.All(u => Norm(rhs(u)) <= 1e-8 * Math.Max(1, Norm(u)))) return "converged to an equilibrium, a trivial solution of the collocation equations";
        return null;
    }

    /// <summary>The nodes u(t_g) at t_g = g / (intervals · degree) of the trajectory through the anchor, for g = 0 .. intervals · degree − 1.</summary>
    private static double[][]? InitialMesh(Func<double[], double[]> rhs, double[] anchor, double period, int intervals, bool backward)
    {
        var count = intervals * Degree;
        var sign = backward ? -1.0 : 1.0;
        var run = OdeSolver.Solve((_, y) => [.. rhs(y).Select(v => sign * v)], 0, anchor, period, OdeMethod.AdaptiveRk45, new OdeOptions(new NumericalTolerance(1e-10, 1e-10), MaximumSteps: 200_000));
        if (!run.Complete) return null;
        var nodes = new double[count][];
        for (var g = 0; g < count; g++)
        {
            // forward: u(t) = φ_{tT}(x̄); backward: u(t) = φ_{-(1-t)T}(x̄), which ends at the anchor
            var s = backward ? (count - g) * period / count : g * period / count;
            if (!run.TryEvaluate(s, out var state) || state.Any(static v => !double.IsFinite(v))) return null;
            nodes[g] = state;
        }
        return nodes;
    }

    /// <summary>The nodes of the mesh with twice as many intervals, from the piecewise polynomial on the given mesh.</summary>
    private static double[][] Refine(double[][] nodes, int intervals)
    {
        var count = intervals * Degree;
        var n = nodes[0].Length;
        var refined = new double[2 * count][];
        for (var h = 0; h < refined.Length; h++)
        {
            // new node h is at t = h / (2 count): old interval h / (2 Degree), local position (h mod 2 Degree) / (2 Degree)
            var interval = h / (2 * Degree);
            var s = (double)(h % (2 * Degree)) / (2 * Degree);
            var value = new double[n];
            for (var j = 0; j <= Degree; j++)
            {
                var weight = 1.0;
                for (var m = 0; m <= Degree; m++) if (m != j) weight *= (s - (double)m / Degree) / ((double)(j - m) / Degree);
                var g = (interval * Degree + j) % count;
                for (var c = 0; c < n; c++) value[c] += weight * nodes[g][c];
            }
            refined[h] = value;
        }
        return refined;
    }

    private static Solved Solve(Func<double[], double[]> rhs, Func<double[], double[,]> jacobian, double[] anchor, double[] normal, double[][] start, double period, int intervals)
    {
        var n = anchor.Length;
        var count = intervals * Degree;
        var size = count * n + 1;
        var (basis, derivative) = Basis();

        double[] Point(double[] z, int interval, int k)
        {
            var value = new double[n];
            for (var j = 0; j <= Degree; j++)
            {
                var g = (interval * Degree + j) % count;
                for (var c = 0; c < n; c++) value[c] += basis[k, j] * z[g * n + c];
            }
            return value;
        }

        double[] Residual(double[] z)
        {
            var t = z[^1];
            var r = new double[size];
            for (var i = 0; i < intervals; i++)
                for (var k = 0; k < Degree; k++)
                {
                    var f = rhs(Point(z, i, k));
                    var row = (i * Degree + k) * n;
                    for (var j = 0; j <= Degree; j++)
                    {
                        var g = (i * Degree + j) % count;
                        for (var c = 0; c < n; c++) r[row + c] += intervals * derivative[k, j] * z[g * n + c];
                    }
                    for (var c = 0; c < n; c++) r[row + c] -= t * f[c];
                }
            for (var c = 0; c < n; c++) r[^1] += normal[c] * (z[c] - anchor[c]);
            return r;
        }

        double[,] Jacobian(double[] z)
        {
            var t = z[^1];
            var a = new double[size, size];
            for (var i = 0; i < intervals; i++)
                for (var k = 0; k < Degree; k++)
                {
                    var u = Point(z, i, k);
                    var f = rhs(u);
                    var df = jacobian(u);
                    var row = (i * Degree + k) * n;
                    for (var j = 0; j <= Degree; j++)
                    {
                        var g = (i * Degree + j) % count;
                        for (var r = 0; r < n; r++)
                        {
                            a[row + r, g * n + r] += intervals * derivative[k, j];
                            for (var c = 0; c < n; c++) a[row + r, g * n + c] -= t * df[r, c] * basis[k, j];
                        }
                    }
                    for (var r = 0; r < n; r++) a[row + r, size - 1] = -f[r];
                }
            for (var c = 0; c < n; c++) a[size - 1, c] = normal[c];
            return a;
        }

        var initial = new double[size];
        for (var g = 0; g < count; g++) Array.Copy(start[g], 0, initial, g * n, n);
        initial[^1] = period;
        var newton = Newton(Residual, Jacobian, initial);
        var z = newton.Value;
        var nodes = new double[count][];
        for (var g = 0; g < count; g++) nodes[g] = z[(g * n)..((g + 1) * n)];
        return new(nodes, z[^1], newton);
    }

    /// <summary>
    /// Newton's method with backtracking on the Euclidean norm of the residual. Converged when the largest residual entry is at most
    /// <see cref="NewtonResidual"/> times the size of the iterate (at least 1).
    /// </summary>
    private static NewtonRun Newton(Func<double[], double[]> residual, Func<double[], double[,]> jacobian, double[] start)
    {
        var x = (double[])start.Clone();
        var r = residual(x);
        if (r.Any(static v => !double.IsFinite(v))) return new(x, false, NumericalStatus.NonFinite, 0, double.NaN, "the residual is not finite at the start");
        for (var iteration = 0; ; iteration++)
        {
            var size = Math.Max(1, x.Max(static v => Math.Abs(v)));
            var largest = r.Max(static v => Math.Abs(v));
            if (largest <= NewtonResidual * size) return new(x, true, NumericalStatus.Converged, iteration, largest, "");
            if (iteration == NewtonIterations) return new(x, false, NumericalStatus.MaxIterations, iteration, largest, $"the residual is still {largest:G3} after {iteration} iterations");
            var step = SolveDense(jacobian(x), [.. r.Select(static v => -v)]);
            if (step is null) return new(x, false, NumericalStatus.Singular, iteration, largest, "the collocation Jacobian is singular, so the orbit is not isolated or the guess is too far off");
            var norm = Norm(r);
            var alpha = 1.0;
            double[]? accepted = null, acceptedResidual = null;
            for (var halving = 0; halving <= 30; halving++, alpha /= 2)
            {
                var trial = new double[x.Length];
                for (var i = 0; i < x.Length; i++) trial[i] = x[i] + alpha * step[i];
                var rt = residual(trial);
                if (rt.All(double.IsFinite) && Norm(rt) <= (1 - 1e-4 * alpha) * norm) { accepted = trial; acceptedResidual = rt; break; }
            }
            if (accepted is null) return new(x, false, NumericalStatus.Stagnated, iteration, largest, "no damped step reduced the residual");
            x = accepted;
            r = acceptedResidual!;
        }
    }

    /// <summary>Gaussian elimination with partial pivoting on a copy; null when a pivot vanishes relative to the largest entry.</summary>
    private static double[]? SolveDense(double[,] matrix, double[] b)
    {
        var n = b.Length;
        var a = new double[n][];
        var scale = 0.0;
        for (var i = 0; i < n; i++)
        {
            a[i] = new double[n + 1];
            for (var j = 0; j < n; j++) { a[i][j] = matrix[i, j]; scale = Math.Max(scale, Math.Abs(matrix[i, j])); }
            a[i][n] = b[i];
        }
        if (!(scale > 0) || !double.IsFinite(scale)) return null;
        for (var c = 0; c < n; c++)
        {
            var pivot = c;
            for (var i = c + 1; i < n; i++) if (Math.Abs(a[i][c]) > Math.Abs(a[pivot][c])) pivot = i;
            if (!(Math.Abs(a[pivot][c]) > 1e-14 * scale)) return null;
            (a[c], a[pivot]) = (a[pivot], a[c]);
            var row = a[c];
            for (var i = c + 1; i < n; i++)
            {
                var target = a[i];
                var factor = target[c] / row[c];
                if (factor == 0) continue;
                for (var j = c; j <= n; j++) target[j] -= factor * row[j];
            }
        }
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var sum = a[i][n];
            for (var j = i + 1; j < n; j++) sum -= a[i][j] * x[j];
            x[i] = sum / a[i][i];
        }
        return x.All(double.IsFinite) ? x : null;
    }

    /// <summary>
    /// The monodromy of the variational equation Y' = T Df(u(t)) Y over [0, 1], by the same collocation, interval by interval: on each interval the
    /// node values of Y solve a linear system given its value at the start.
    /// </summary>
    private static double[,] Monodromy(Func<double[], double[,]> jacobian, double[][] nodes, double period, int intervals, int n)
    {
        var (basis, derivative) = Basis();
        var count = intervals * Degree;
        var y = new double[n, n];
        for (var i = 0; i < n; i++) y[i, i] = 1;
        var block = Degree * n;
        for (var interval = 0; interval < intervals; interval++)
        {
            var a = new double[block, block];
            var b = new double[block, n];
            for (var k = 0; k < Degree; k++)
            {
                var u = new double[n];
                for (var j = 0; j <= Degree; j++)
                {
                    var g = (interval * Degree + j) % count;
                    for (var c = 0; c < n; c++) u[c] += basis[k, j] * nodes[g][c];
                }
                var df = jacobian(u);
                for (var j = 0; j <= Degree; j++)
                    for (var r = 0; r < n; r++)
                        for (var c = 0; c < n; c++)
                        {
                            var entry = (r == c ? intervals * derivative[k, j] : 0) - period * df[r, c] * basis[k, j];
                            if (j == 0)
                                for (var column = 0; column < n; column++) b[k * n + r, column] -= entry * y[c, column];
                            else a[k * n + r, (j - 1) * n + c] += entry;
                        }
            }
            var next = new double[n, n];
            for (var column = 0; column < n; column++)
            {
                var solved = Continuation.Solve(a, [.. Enumerable.Range(0, block).Select(r => b[r, column])])
                    ?? throw new InvalidOperationException("the collocation system for the variational equation is singular");
                for (var r = 0; r < n; r++) next[r, column] = solved[(Degree - 1) * n + r];
            }
            y = next;
        }
        return y;
    }

    /// <summary>The Lagrange basis on the equally spaced nodes j / degree of [0, 1] and its derivative, at the Gauss–Legendre points: [point, node].</summary>
    private static (double[,] Basis, double[,] Derivative) Basis()
    {
        var nodes = Enumerable.Range(0, Degree + 1).Select(static j => (double)j / Degree).ToArray();
        var basis = new double[Degree, Degree + 1];
        var derivative = new double[Degree, Degree + 1];
        for (var k = 0; k < Degree; k++)
        {
            var s = (1 + GaussNodes[k]) / 2;
            for (var j = 0; j <= Degree; j++)
            {
                var value = 1.0;
                for (var m = 0; m <= Degree; m++) if (m != j) value *= (s - nodes[m]) / (nodes[j] - nodes[m]);
                basis[k, j] = value;
                var slope = 0.0;
                for (var skip = 0; skip <= Degree; skip++)
                {
                    if (skip == j) continue;
                    var term = 1 / (nodes[j] - nodes[skip]);
                    for (var m = 0; m <= Degree; m++) if (m != j && m != skip) term *= (s - nodes[m]) / (nodes[j] - nodes[m]);
                    slope += term;
                }
                derivative[k, j] = slope;
            }
        }
        return (basis, derivative);
    }

    private static double Norm(double[] values) => Math.Sqrt(values.Sum(static v => v * v));
}
