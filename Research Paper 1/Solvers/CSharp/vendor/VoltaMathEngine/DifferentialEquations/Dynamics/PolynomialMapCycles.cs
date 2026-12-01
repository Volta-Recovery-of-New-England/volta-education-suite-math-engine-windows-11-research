using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// One cycle of least period k of an n-dimensional polynomial map. <see cref="Multipliers"/> are the eigenvalues of D(f^k) at the first point, the
/// product of the Jacobians along the orbit. Points are exact when they came from the exact system solver and approximate when they came from the scan.
/// </summary>
internal sealed record PolynomialMapCycle(
    ImmutableArray<ImmutableArray<ExpressionNode>> Points,
    ImmutableArray<ImmutableArray<double>> Approximations,
    ImmutableArray<Complex> Multipliers,
    CycleStability Stability,
    MultiplierCrossingKind Marginal,
    bool ExactPoints,
    AmpStatus Status);

/// <param name="Complete">True only when the exact system solver proved the solution set of f^k(x) = x complete.</param>
internal sealed record PolynomialMapCycleEnumeration(int Period, ImmutableArray<PolynomialMapCycle> Cycles, bool Complete, DynamicsDisposition Disposition, string Detail);

/// <summary>
/// Cycles of least period k of a polynomial map in several variables. The points solve f^k(x) = x; points whose least period is a proper divisor of
/// k are removed, the rest are grouped into orbits by applying f, and stability comes from the eigenvalues of the product of the Jacobians along the
/// orbit. The exact polynomial system solver is tried first; when it cannot finish, a numerical scan looks for solutions and the list is reported as
/// incomplete.
/// </summary>
internal static class PolynomialMapCycles
{
    internal const int MaximumPeriod = 4;
    internal const int MaximumIterateDegree = 64;

    internal static PolynomialMapCycleEnumeration Cycles(PolynomialVectorField map, int k)
    {
        if (k < 1 || k > MaximumPeriod)
            return new(k, [], false, DynamicsDisposition.Refused, $"period {k} is outside the resource profile (1 to {MaximumPeriod})");
        if (map.Parameters.Length > 0)
            return new(k, [], false, DynamicsDisposition.Refused, $"the map still contains the parameter {map.Parameters[0]}; give it a value");

        if (map.Variables.Any(static v => v.StartsWith("cycletemporary", StringComparison.OrdinalIgnoreCase)))
            return new(k, [], false, DynamicsDisposition.Refused, "variable names beginning with cycletemporary are reserved for the composition");
        var iterate = Iterate(map, k);
        var degree = iterate.Max(static p => p.TotalDegree);
        if (degree > MaximumIterateDegree)
            return new(k, [], false, DynamicsDisposition.ResourceLimited, $"the {k}-fold iterate has degree {degree}, above the limit of {MaximumIterateDegree}");
        var equations = iterate.Select((p, i) => p.Subtract(PolynomialVectorField.Variable(map.Variables[i]))).ToList();
        if (equations.All(static e => e.IsZero))
            return new(k, [], false, DynamicsDisposition.Unknown, $"f^{k} is the identity, so every point is periodic and the points of period {k} are not isolated");

        var candidates = new List<(ImmutableArray<ExpressionNode> Point, double[] Approximation, Rational[]? Exact)>();
        bool complete;
        string detail;
        if (TrySolveExactly(map, equations, out var exact, out var solverComplete, out var solverDetail))
        {
            candidates.AddRange(exact);
            complete = solverComplete;
            detail = solverDetail;
        }
        else
        {
            var scan = BifurcationScan.Scan(equations, map.Variables);
            if (scan.NotIsolated) return new(k, [], false, DynamicsDisposition.Unknown, $"the exact solver could not finish ({solverDetail}), and {scan.Detail}");
            foreach (var root in scan.Roots)
            {
                ImmutableArray<ExpressionNode> point = root.Exact is { } r
                    ? [.. r.Select(static v => Ex.Rat(v))]
                    : [.. root.Values.Select(static v => ApproximateNumber.Write(v))];
                candidates.Add((point, root.Values, root.Exact));
            }
            complete = false;
            detail = $"the exact solver could not finish ({solverDetail}), so the points come from a numerical scan: {scan.Detail}";
        }

        // keep least period k, then group into orbits
        var kept = candidates.Where(c => LeastPeriod(map, c.Approximation, c.Exact, k) == k).ToList();
        var cycles = new List<PolynomialMapCycle>();
        var jacobian = map.Jacobian();
        while (kept.Count > 0)
        {
            var start = kept[0];
            var orbit = new List<(ImmutableArray<ExpressionNode> Point, double[] Approximation, Rational[]? Exact)> { start };
            kept.RemoveAt(0);
            var current = start.Approximation;
            var exactCurrent = start.Exact;
            for (var j = 1; j < k; j++)
            {
                current = Apply(map, current);
                exactCurrent = exactCurrent is null ? null : ApplyExact(map, exactCurrent);
                var index = kept.Count == 0 ? -1 : Enumerable.Range(0, kept.Count).MinBy(i => Distance(kept[i].Approximation, current));
                if (index >= 0 && Distance(kept[index].Approximation, current) <= 1e-6 * (1 + Size(current)))
                {
                    orbit.Add(kept[index]);
                    kept.RemoveAt(index);
                }
                else
                {
                    // the image was not among the solutions found: report it from the iteration itself
                    ImmutableArray<ExpressionNode> image = exactCurrent is not null ? [.. exactCurrent.Select(static v => Ex.Rat(v))] : [.. current.Select(static v => ApproximateNumber.Write(v))];
                    orbit.Add((image, current, exactCurrent));
                    complete = false;
                }
            }
            cycles.Add(BuildCycle(map, jacobian, orbit));
        }
        var disposition = complete ? DynamicsDisposition.Proven : DynamicsDisposition.Unknown;
        return new(k, [.. cycles], complete, disposition, detail);
    }

    private static PolynomialMapCycle BuildCycle(PolynomialVectorField map, SparsePolynomial[,] jacobian, List<(ImmutableArray<ExpressionNode> Point, double[] Approximation, Rational[]? Exact)> orbit)
    {
        var n = map.Dimension;
        var exactPoints = orbit.All(static p => p.Exact is not null);
        double[,] product;
        if (exactPoints)
        {
            var exact = Identity(n);
            foreach (var point in orbit) exact = Multiply(EvaluateExact(map, jacobian, point.Exact!), exact, n);
            product = new double[n, n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) product[i, j] = (double)exact[i, j].Numerator / (double)exact[i, j].Denominator;
        }
        else
        {
            var compiled = map.CompileJacobianDouble();
            product = new double[n, n];
            for (var i = 0; i < n; i++) product[i, i] = 1;
            foreach (var point in orbit) product = Multiply(compiled(point.Approximation), product, n);
        }
        var rows = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => product[i, j]).ToArray()).ToArray();
        var eigen = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(rows));
        Complex[] multipliers = eigen.IsOk ? eigen.Value! : [];
        var (stability, marginal) = MapDynamics.Classify(multipliers);
        return new([.. orbit.Select(static p => p.Point)], [.. orbit.Select(static p => p.Approximation.ToImmutableArray())], [.. multipliers], stability, marginal, exactPoints, AmpStatus.Numerical);
    }

    private static bool TrySolveExactly(PolynomialVectorField map, List<SparsePolynomial> equations,
        out List<(ImmutableArray<ExpressionNode>, double[], Rational[]?)> points, out bool complete, out string detail)
    {
        points = [];
        complete = false;
        ExpressionNode? relation = null;
        foreach (var equation in equations)
        {
            var node = new BinaryExpression("==", equation.ToExpression(), Ex.Int(0));
            relation = relation is null ? node : new BinaryExpression("and", relation, node);
        }
        SolveResult solved;
        try { solved = SystemSolver.Solve(new SolverRequest(relation!, map.Variables)); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            detail = ex.Message;
            return false;
        }
        if (solved.Solutions is EmptySolutionSet)
        {
            complete = solved.Completeness == SolutionCompleteness.ProvenComplete;
            detail = complete ? "the polynomial system solver reports the solution set complete" : $"completeness: {solved.Completeness}";
            return true;
        }
        if (solved.Solutions is not TupleSolutionSet tuples)
        {
            detail = $"the system solver returned {solved.Solutions.GetType().Name}, {solved.FallbackReason ?? solved.Status.ToString()}";
            return false;
        }
        foreach (var tuple in tuples.Tuples)
        {
            var ordered = map.Variables.Select(v => tuple.Values[tuples.Unknowns.IndexOf(v)]).ToList();
            var exact = ordered.All(static e => Ex.TryRational(e.Value, out _))
                ? ordered.Select(static e => { Ex.TryRational(e.Value, out var r); return r; }).ToArray()
                : null;
            var approximation = ordered.Select((e, i) => exact is not null ? (double)exact[i].Numerator / (double)exact[i].Denominator : e.Approximation ?? double.NaN).ToArray();
            if (approximation.Any(static v => !double.IsFinite(v)))
            {
                detail = "a solution has no numerical value";
                return false;
            }
            points.Add(([.. ordered.Select(static e => e.Value)], approximation, exact));
        }
        complete = solved.Completeness == SolutionCompleteness.ProvenComplete;
        detail = complete ? "the polynomial system solver reports the solution set complete" : $"completeness: {solved.Completeness}";
        return true;
    }

    /// <summary>The smallest d dividing k with f^d(x) = x: exact at a rational point, otherwise within a tolerance relative to the size of the point.</summary>
    private static int LeastPeriod(PolynomialVectorField map, double[] approximation, Rational[]? exact, int k)
    {
        for (var d = 1; d < k; d++)
        {
            if (k % d != 0) continue;
            if (exact is not null)
            {
                var image = exact;
                for (var j = 0; j < d; j++) image = ApplyExact(map, image);
                if (image.Zip(exact).All(static p => p.First == p.Second)) return d;
            }
            else
            {
                var image = approximation;
                for (var j = 0; j < d; j++) image = Apply(map, image);
                if (Distance(image, approximation) <= 1e-7 * (1 + Size(approximation))) return d;
            }
        }
        return k;
    }

    /// <summary>The components of f^k, by simultaneous substitution through temporary names.</summary>
    internal static SparsePolynomial[] Iterate(PolynomialVectorField map, int k)
    {
        var current = map.Variables.Select(PolynomialVectorField.Variable).ToArray();
        for (var step = 0; step < k; step++) current = [.. map.Components.Select(c => Substitute(c, map.Variables, current))];
        return current;
    }

    private static SparsePolynomial Substitute(SparsePolynomial p, IReadOnlyList<string> variables, IReadOnlyList<SparsePolynomial> values)
    {
        var result = p;
        for (var i = 0; i < variables.Count; i++) result = result.Compose(variables[i], PolynomialVectorField.Variable("cycletemporary" + i));
        for (var i = 0; i < variables.Count; i++) result = result.Compose("cycletemporary" + i, values[i]);
        return result;
    }

    private static double[] Apply(PolynomialVectorField map, double[] point)
    {
        var values = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < map.Dimension; i++) values[map.Variables[i]] = point[i];
        return [.. map.Components.Select(c => PolynomialVectorField.EvaluateDouble(c, values))];
    }

    private static Rational[] ApplyExact(PolynomialVectorField map, Rational[] point)
    {
        var values = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < map.Dimension; i++) values[map.Variables[i]] = point[i];
        return [.. map.Components.Select(c => PolynomialVectorField.Evaluate(c, values)!.Value)];
    }

    private static Rational[,] EvaluateExact(PolynomialVectorField map, SparsePolynomial[,] jacobian, Rational[] point)
    {
        var n = map.Dimension;
        var values = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase);
        for (var i = 0; i < n; i++) values[map.Variables[i]] = point[i];
        var result = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) result[i, j] = PolynomialVectorField.Evaluate(jacobian[i, j], values)!.Value;
        return result;
    }

    private static Rational[,] Identity(int n)
    {
        var result = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) result[i, j] = i == j ? Rational.One : Rational.Zero;
        return result;
    }

    private static Rational[,] Multiply(Rational[,] a, Rational[,] b, int n)
    {
        var result = new Rational[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var sum = Rational.Zero;
                for (var m = 0; m < n; m++) sum += a[i, m] * b[m, j];
                result[i, j] = sum;
            }
        return result;
    }

    private static double[,] Multiply(double[,] a, double[,] b, int n)
    {
        var result = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                for (var m = 0; m < n; m++) result[i, j] += a[i, m] * b[m, j];
        return result;
    }

    private static double Distance(double[] a, double[] b) => a.Zip(b).Max(static p => Math.Abs(p.First - p.Second));
    private static double Size(double[] a) => a.Max(static v => Math.Abs(v));
}
