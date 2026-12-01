using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal enum ManifoldKind { Stable, Unstable }

/// <summary>Why the growth of a manifold branch stopped. Only <see cref="ArclengthReached"/> means the requested length was covered.</summary>
internal enum ManifoldTermination { ArclengthReached, LeftDomain, ReturnedToEquilibrium, ApproachedOtherEquilibrium, IntegrationFailed }

/// <summary>One branch of a one-dimensional invariant manifold, as points spaced by arclength along the computed trajectory.</summary>
internal sealed record ManifoldBranch(
    int Sign,
    ImmutableArray<double[]> Points,
    double Arclength,
    ManifoldTermination Termination,
    double VerificationDistance,
    bool Verified,
    string Detail);

internal sealed record InvariantManifold(
    ManifoldKind Kind,
    double Eigenvalue,
    ImmutableArray<double> Eigenvector,
    ImmutableArray<ManifoldBranch> Branches,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail);

/// <summary>
/// The Taylor jet of a one-dimensional local stable or unstable manifold, exact through total degree <see cref="Order"/>. The coordinates are
/// (u, v) = T⁻¹(x − x*) with u along the eigenvector; <see cref="Graph"/> holds v = h(u), <see cref="Field"/> the restricted field u' = λu + …, and
/// <see cref="Parametrization"/> x − x* = T(u, h(u)). The remainder beyond the order is not bounded. The polynomial lists are null when nothing was
/// computed.
/// </summary>
internal sealed record LocalManifoldJet(
    ManifoldKind Kind,
    Rational? Eigenvalue,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail,
    ExactMatrix? Transform = null,
    string? GraphVariable = null,
    IReadOnlyList<string>? NormalVariables = null,
    IReadOnlyList<SparsePolynomial>? Graph = null,
    SparsePolynomial? Field = null,
    IReadOnlyList<SparsePolynomial>? Parametrization = null,
    int? Order = null);

/// <summary>
/// One-dimensional stable and unstable manifolds of a hyperbolic equilibrium. The local manifold is the order-one approximation (the eigenvector
/// line); each branch is grown by integrating from a small offset along it, forward for unstable and backward for stable, and resampled by
/// arclength. A branch is checked by integrating its last point back the other way and measuring how close it comes to the equilibrium.
/// The exact Taylor jet of the local manifold beyond the tangent line is <see cref="HigherOrderLocalManifold"/>.
/// Two-dimensional local manifolds are <see cref="LocalInvariantSurfaces"/>.
/// </summary>
internal static class InvariantManifolds
{
    internal static InvariantManifold OneDimensional(
        PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, ManifoldKind kind,
        double arclength = 5, double spacing = 0.05, double offset = 1e-6, double domainRadius = 100, double returnRadius = 1e-3)
    {
        if (field.Parameters.Length > 0) return Refuse(kind, $"the vector field still contains the parameter {field.Parameters[0]}");
        if (equilibrium.Count != field.Dimension) return Refuse(kind, "the equilibrium must have one coordinate per state variable");
        if (!(arclength > 0) || !(spacing > 0) || !(offset > 0) || !(domainRadius > 0) || !(returnRadius > offset)) return Refuse(kind, "arclength, spacing, offset and domain radius must be positive, and the return radius must exceed the offset");
        if (field.EvaluateAt(equilibrium) is not { } residual || residual.Any(static r => r != Rational.Zero))
            return Refuse(kind, "the supplied point is not an exact equilibrium of the vector field");
        if (field.JacobianAt(equilibrium) is not { } exactJacobian) return Refuse(kind, "the Jacobian could not be evaluated exactly");

        var n = field.Dimension;
        var jacobianRows = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => ToDouble(exactJacobian[i, j])).ToArray()).ToArray();
        var jacobian = DenseMatrix.FromRows(jacobianRows);
        var eigen = DenseSpectral.Eigenvalues(jacobian);
        if (!eigen.IsOk) return Refuse(kind, $"the Jacobian eigenvalues failed: {eigen.Diagnostic}");
        var values = eigen.Value!;
        var scale = Math.Max(1, values.Max(static v => v.Magnitude));
        if (values.Any(v => Math.Abs(v.Real) <= 1e-10 * scale))
            return Refuse(kind, "the equilibrium is not hyperbolic (an eigenvalue has zero real part); use the centre-manifold route");
        var selected = values.Where(v => kind == ManifoldKind.Unstable ? v.Real > 0 : v.Real < 0).ToList();
        if (selected.Count == 0) return Refuse(kind, $"the equilibrium has no {(kind == ManifoldKind.Unstable ? "unstable" : "stable")} direction");
        if (selected.Count > 1)
            return new(kind, double.NaN, [], [], DynamicsDisposition.ResourceLimited, AmpStatus.Numerical,
                $"the {(kind == ManifoldKind.Unstable ? "unstable" : "stable")} manifold has dimension {selected.Count}; only one-dimensional manifolds are grown");
        var lambda = selected[0];
        if (Math.Abs(lambda.Imaginary) > 1e-12 * scale) return Refuse(kind, "the selected eigenvalue is not real");

        var space = DenseSpectral.Eigenspace(jacobian, lambda.Real);
        if (!space.IsOk || space.Value!.Length != 1) return Refuse(kind, "the eigenvector of the selected eigenvalue could not be isolated");
        var vector = Normalize(space.Value![0]);

        var rhs = field.CompileDouble();
        var point = equilibrium.Select(ToDouble).ToArray();
        var direction = kind == ManifoldKind.Unstable ? 1.0 : -1.0;
        var otherEquilibria = OtherEquilibria(field, point);
        var branches = new[] { 1, -1 }.Select(sign =>
        {
            var branch = Grow(rhs, point, vector, sign, direction, arclength, spacing, offset, domainRadius, returnRadius, otherEquilibria, verify: true);
            if (branch.Verified || branch.Termination is ManifoldTermination.IntegrationFailed or ManifoldTermination.ReturnedToEquilibrium) return branch;
            var refined = Grow(rhs, point, vector, sign, direction, arclength, spacing, offset / 10, domainRadius, returnRadius, otherEquilibria, verify: false);
            return Refine(branch, refined, offset);
        }).ToImmutableArray();
        var verified = branches.All(static b => b.Verified);
        return new(kind, lambda.Real, [.. vector], branches, verified ? DynamicsDisposition.Proven : DynamicsDisposition.Unverified, AmpStatus.Numerical,
            $"order-one local manifold along the eigenvector of {lambda.Real:G6}, grown by adaptive Dormand-Prince 5(4) from offset {offset:G3}; "
            + (verified ? "every branch passed the reverse-integration or the offset-refinement check" : "a branch failed both the reverse-integration and the offset-refinement check"));
    }

    /// <summary>
    /// The exact Taylor jet through <paramref name="order"/> of the one-dimensional stable or unstable manifold of a hyperbolic equilibrium. The
    /// selected eigenvalue r must be a simple rational root of the characteristic polynomial with every other root strictly on the other side of the
    /// imaginary axis (checked exactly by the Hurwitz criterion), so the manifold is one-dimensional and no resonance can occur. The linear part is
    /// block-diagonalized by ker(J − rI) and the kernel of the deflated characteristic polynomial at J, and the graph is solved by the same exact
    /// homological equations as the centre manifold. An irrational selected eigenvalue is refused rather than approximated.
    /// </summary>
    internal static LocalManifoldJet HigherOrderLocalManifold(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, ManifoldKind kind, int order)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(equilibrium);
        var label = kind == ManifoldKind.Unstable ? "unstable" : "stable";
        LocalManifoldJet Fail(DynamicsDisposition disposition, string detail, Rational? eigenvalue = null) => new(kind, eigenvalue, disposition, AmpStatus.Exact, detail);
        if (order < 1) return Fail(DynamicsDisposition.Refused, "the order must be at least one");
        if (order > InvariantGraph.MaximumOrder) return Fail(DynamicsDisposition.ResourceLimited, $"local manifolds are computed through order {InvariantGraph.MaximumOrder} at most");
        if (field.Parameters.Length > 0) return Fail(DynamicsDisposition.Refused, $"the vector field still contains the parameter {field.Parameters[0]}");
        if (equilibrium.Count != field.Dimension) return Fail(DynamicsDisposition.Refused, "the equilibrium must have one coordinate per state variable");
        if (field.EvaluateAt(equilibrium) is not { } residual || residual.Any(static r => r != Rational.Zero))
            return Fail(DynamicsDisposition.Refused, "the supplied point is not an exact equilibrium of the vector field");
        var jacobian = field.JacobianAt(equilibrium)!;
        var characteristic = jacobian.CharacteristicPolynomial();
        if (!characteristic.IsOk) return Fail(DynamicsDisposition.Refused, "the characteristic polynomial could not be formed: " + characteristic.Diagnostic);
        var chi = characteristic.Value;

        Rational? selected = null;
        Rational[]? rest = null;
        foreach (var (root, multiplicity) in ExactMatrix.RationalRoots(chi))
        {
            if (multiplicity != 1 || (kind == ManifoldKind.Unstable ? root <= Rational.Zero : root >= Rational.Zero)) continue;
            var quotient = Deflate(chi, root);
            var mirrored = kind == ManifoldKind.Unstable ? quotient : quotient.Select((c, k) => k % 2 == 0 ? c : -c).ToArray();
            if (InvariantGraph.IsHurwitz(mirrored)) { selected = root; rest = quotient; break; }
        }
        if (selected is not { } r)
            return Fail(DynamicsDisposition.Refused,
                $"no simple rational eigenvalue r {(kind == ManifoldKind.Unstable ? "> 0" : "< 0")} was found with every other eigenvalue strictly " +
                $"{(kind == ManifoldKind.Unstable ? "left" : "right")} of the imaginary axis, so a one-dimensional {label} manifold with a rational " +
                $"tangent is not established (characteristic coefficients [{string.Join(", ", chi)}], constant first)");

        var n = field.Dimension;
        var tangent = (jacobian - r * ExactMatrix.Identity(n)).NullSpaceBasis();
        var complement = rest!.Length == 1 ? [] : jacobian.EvaluatePolynomial(rest).NullSpaceBasis();
        if (tangent.Length != 1 || complement.Length != n - 1)
            return Fail(DynamicsDisposition.Contradiction, $"the kernels of J − ({r})I and of the deflated characteristic polynomial at J have dimensions {tangent.Length} and {complement.Length}", r);
        var columns = tangent.Concat(complement).ToArray();
        var transform = new ExactMatrix(n, n, Enumerable.Range(0, n * n).Select(k => columns[k % n][k / n]));
        var (graphNames, normalNames) = InvariantGraph.Names(field, transform, 1);
        var outcome = InvariantGraph.Solve(field.TranslatedTo(equilibrium), transform, 1, order, graphNames, normalNames);
        if (outcome.Solution is not { } solution)
            return new(kind, r, outcome.Disposition, AmpStatus.Exact, outcome.Detail, transform, graphNames[0], normalNames);
        return new(kind, r, DynamicsDisposition.Proven, AmpStatus.Exact,
            $"{label} manifold of the eigenvalue {r}, exact through degree {order} in u = {graphNames[0]}, (u, v) = T⁻¹(x − x*); {outcome.Detail}",
            transform, graphNames[0], normalNames, solution.Graph, solution.ReducedField[0], solution.Parametrization, order);
    }

    /// <summary>The quotient of a polynomial (coefficients constant first) by λ − r, for a root r.</summary>
    private static Rational[] Deflate(IReadOnlyList<Rational> coefficients, Rational root)
    {
        var d = coefficients.Count - 1;
        var quotient = new Rational[d];
        var carry = Rational.Zero;
        for (var k = d; k >= 1; k--)
        {
            carry = coefficients[k] + carry * root;
            quotient[k - 1] = carry;
        }
        return quotient;
    }

    private static ManifoldBranch Grow(
        Func<double[], double[]> rhs, double[] equilibrium, double[] vector, int sign, double direction,
        double arclength, double spacing, double offset, double domainRadius, double returnRadius, IReadOnlyList<double[]> otherEquilibria, bool verify)
    {
        var n = equilibrium.Length;
        var start = Enumerable.Range(0, n).Select(i => equilibrium[i] + sign * offset * vector[i]).ToArray();
        var points = new List<double[]> { (double[])equilibrium.Clone(), start };
        var travelled = offset;
        var nextSample = spacing;
        var termination = ManifoldTermination.ArclengthReached;
        var current = start;
        var options = new OdeOptions(new NumericalTolerance(1e-11, 1e-11), MaximumSteps: 50_000);
        var leftNeighbourhood = false;
        var chunk = 0.05;
        var elapsed = 0.0;
        var guard = 0;
        while (travelled < arclength && guard++ < 200_000)
        {
            var run = OdeSolver.Solve((_, y) => Scale(rhs(y), direction), 0, current, chunk, OdeMethod.AdaptiveRk45, options);
            if (!run.Complete) { termination = ManifoldTermination.IntegrationFailed; break; }
            var stop = false;
            var reached = elapsed;
            for (var i = 1; i < run.States.Length && !stop; i++)
            {
                var a = run.States[i - 1];
                var b = run.States[i];
                var segment = Distance(a, b);
                // Samples at each multiple of the spacing, placed by the integrator's Hermite dense output within the step.
                while (segment > 0 && travelled + segment >= nextSample && nextSample <= arclength)
                {
                    var fraction = (nextSample - travelled) / segment;
                    var time = run.Times[i - 1] + fraction * (run.Times[i] - run.Times[i - 1]);
                    points.Add(run.TryEvaluate(time, out var sample) ? sample : (double[])b.Clone());
                    nextSample += spacing;
                }
                travelled += segment;
                var fromEquilibrium = Distance(b, equilibrium);
                if (fromEquilibrium > 10 * returnRadius) leftNeighbourhood = true;
                if (Norm(b) > domainRadius) { termination = ManifoldTermination.LeftDomain; stop = true; }
                else if (leftNeighbourhood && fromEquilibrium < returnRadius) { termination = ManifoldTermination.ReturnedToEquilibrium; stop = true; }
                else if (otherEquilibria.Any(e => Distance(b, e) < returnRadius)) { termination = ManifoldTermination.ApproachedOtherEquilibrium; stop = true; }
                else if (travelled >= arclength) stop = true;
                current = b;
                reached = elapsed + run.Times[i];
            }
            elapsed = reached;
            if (stop) break;
            // Lengthen the chunk while the flow is slow near the equilibrium so the branch leaves the neighbourhood in a bounded number of chunks.
            var speed = Norm(rhs(current));
            chunk = Math.Clamp(spacing / Math.Max(speed, 1e-12), 0.01, 1);
        }
        if (termination != ManifoldTermination.IntegrationFailed && Distance(points[^1], current) > 1e-12) points.Add((double[])current.Clone());

        if (!verify) return new(sign, [.. points], Math.Min(travelled, arclength), termination, double.NaN, false, "not checked");
        var (distance, verified, detail) = Verify(rhs, equilibrium, current, direction, offset, termination, elapsed);
        return new(sign, [.. points], Math.Min(travelled, arclength), termination, distance, verified, detail);
    }

    /// <summary>
    /// The second check, used when the reverse integration fails. Integrating back towards the equilibrium amplifies any error transverse to the
    /// manifold by the other eigenvalues, so when they dominate the selected one the reverse check cannot pass even for a correct branch. Growing
    /// forward is the well-conditioned direction: every other direction contracts near the equilibrium, so trajectories started at different small
    /// offsets along the eigenvector converge onto the same curve. The branch is accepted when a second growth from a tenth of the offset stops the
    /// same way and each of its interior points lies within 1e-6 (relative to the size of the branch) of the first branch, measured to a cubic
    /// through four neighbouring points of the first branch.
    /// </summary>
    private static ManifoldBranch Refine(ManifoldBranch branch, ManifoldBranch refined, double offset)
    {
        if (refined.Termination != branch.Termination)
            return branch with { Detail = $"{branch.Detail}; a second growth from offset {offset / 10:G3} stopped differently ({refined.Termination} instead of {branch.Termination})" };
        var tolerance = 1e-6 * Math.Max(1, branch.Points.Max(Norm));
        var worst = CurveDeviation(branch.Points, refined.Points);
        if (!(worst <= tolerance))
            return branch with { Detail = $"{branch.Detail}; a second growth from offset {offset / 10:G3} deviates from it by up to {worst:G3}, more than {tolerance:G3}" };
        return branch with
        {
            Verified = true,
            Detail = $"{branch.Detail}, as expected when the other eigenvalues dominate (reverse integration amplifies the error transverse to the manifold); "
                + $"a second growth from offset {offset / 10:G3} stays within {worst:G3} of the branch along its whole length",
        };
    }

    /// <summary>
    /// The largest distance from an interior point of <paramref name="candidate"/> to the curve through <paramref name="reference"/>, the curve being
    /// the cubic through four neighbouring reference points parameterized by cumulative chord length.
    /// </summary>
    internal static double CurveDeviation(IReadOnlyList<double[]> reference, IReadOnlyList<double[]> candidate)
    {
        var count = reference.Count;
        if (count < 4 || candidate.Count < 4) return double.PositiveInfinity;
        var knots = new double[count];
        for (var k = 1; k < count; k++) knots[k] = knots[k - 1] + Distance(reference[k - 1], reference[k]);
        var worst = 0.0;
        for (var c = 2; c < candidate.Count - 1; c++)
        {
            var p = candidate[c];
            var nearest = 0;
            for (var k = 1; k < count; k++) if (Distance(reference[k], p) < Distance(reference[nearest], p)) nearest = k;
            if (nearest == count - 1) continue;
            var best = double.PositiveInfinity;
            foreach (var segment in new[] { nearest - 1, nearest })
            {
                if (segment < 0 || segment + 1 >= count) continue;
                var first = Math.Clamp(segment - 1, 0, count - 4);
                double At(double s) => Distance(Lagrange(reference, knots, first, s), p);
                var (low, high) = (knots[segment], knots[segment + 1]);
                for (var iteration = 0; iteration < 80; iteration++)
                {
                    var a = low + (high - low) * 0.381966011250105;
                    var b = high - (high - low) * 0.381966011250105;
                    if (At(a) <= At(b)) high = b; else low = a;
                }
                best = Math.Min(best, Math.Min(At(0.5 * (low + high)), Math.Min(At(knots[segment]), At(knots[segment + 1]))));
            }
            worst = Math.Max(worst, best);
        }
        return worst;
    }

    private static double[] Lagrange(IReadOnlyList<double[]> points, double[] knots, int first, double s)
    {
        var result = new double[points[0].Length];
        for (var i = first; i < first + 4; i++)
        {
            var weight = 1.0;
            for (var j = first; j < first + 4; j++) if (j != i) weight *= (s - knots[j]) / (knots[i] - knots[j]);
            for (var d = 0; d < result.Length; d++) result[d] += weight * points[i][d];
        }
        return result;
    }

    /// <summary>
    /// Integrates the last point back the other way and reports the closest approach to the equilibrium. A point on the unstable manifold must
    /// return close to the equilibrium in backward time. The check runs for at least the time the branch took to grow before it may stop for
    /// want of progress, because a branch that bends away (around a homoclinic loop, say) first moves farther from the equilibrium on the way back.
    /// </summary>
    internal static (double Distance, bool Verified, string Detail) Verify(
        Func<double[], double[]> rhs, double[] equilibrium, double[] last, double direction, double offset, ManifoldTermination termination, double elapsed)
    {
        if (termination == ManifoldTermination.IntegrationFailed) return (double.NaN, false, "the forward integration failed, so the branch was not checked");
        if (termination == ManifoldTermination.ReturnedToEquilibrium)
            return (Distance(last, equilibrium), true, "the branch returned to the equilibrium, so it lies on both the stable and unstable manifolds (a homoclinic connection)");
        var options = new OdeOptions(new NumericalTolerance(1e-11, 1e-11), MaximumSteps: 200_000);
        var best = Distance(last, equilibrium);
        var current = last;
        var chunk = Math.Max(0.25, elapsed / 100);
        var minimum = 1.25 * elapsed + 1;
        var clock = 0.0;
        for (var i = 0; i < 400; i++)
        {
            var run = OdeSolver.Solve((_, y) => Scale(rhs(y), -direction), 0, current, chunk, OdeMethod.AdaptiveRk45, options);
            if (!run.Complete) break;
            var improved = false;
            foreach (var state in run.States)
            {
                var d = Distance(state, equilibrium);
                if (d < best) { best = d; improved = true; }
            }
            current = run.Final;
            clock += chunk;
            if (best < 10 * offset || (!improved && clock >= minimum)) break;
        }
        var verified = best < 100 * offset;
        return (best, verified, verified
            ? $"reverse integration from the last point returned to within {best:G3} of the equilibrium"
            : $"reverse integration from the last point came no closer than {best:G3} to the equilibrium");
    }

    private static List<double[]> OtherEquilibria(PolynomialVectorField field, double[] equilibrium)
    {
        var found = new List<double[]>();
        var fixedPoints = MapDynamics.FixedPoints(new PolynomialVectorField(field.Variables,
            field.Components.Select((c, i) => c.Add(PolynomialVectorField.Variable(field.Variables[i])))));
        foreach (var point in fixedPoints.Points)
        {
            var coordinates = point.Approximation.ToArray();
            if (coordinates.All(double.IsFinite) && Distance(coordinates, equilibrium) > 1e-9) found.Add(coordinates);
        }
        return found;
    }

    private static InvariantManifold Refuse(ManifoldKind kind, string detail) =>
        new(kind, double.NaN, [], [], DynamicsDisposition.Refused, AmpStatus.Numerical, detail);

    private static double[] Normalize(double[] v)
    {
        var norm = Norm(v);
        var normalized = v.Select(x => x / norm).ToArray();
        var pivot = normalized.MaxBy(Math.Abs);
        return pivot < 0 ? normalized.Select(static x => -x).ToArray() : normalized;
    }

    private static double[] Scale(double[] v, double s) => s == 1 ? v : v.Select(x => x * s).ToArray();
    private static double Norm(double[] v) => Math.Sqrt(v.Sum(static x => x * x));
    private static double Distance(double[] a, double[] b) => Math.Sqrt(a.Select((x, i) => (x - b[i]) * (x - b[i])).Sum());
    private static double ToDouble(Rational value) => value.ToDouble();
}
