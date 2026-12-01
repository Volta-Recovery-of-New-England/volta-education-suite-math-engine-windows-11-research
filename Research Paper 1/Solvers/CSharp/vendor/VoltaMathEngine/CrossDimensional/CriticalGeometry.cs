using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// Critical points of functions of several variables and the vector-calculus checks that go with them: the Morse index and the kernel of a
/// degenerate Hessian, all critical points of a polynomial, Lagrange points with their multipliers and the bordered-Hessian test, whether a curl-free
/// field is conservative on its domain, and the two sides of the divergence and Stokes theorems with their hypotheses.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string MorseName = "morse-index";
    internal const string CriticalPointsName = "critical-point-geometry";
    internal const string LagrangeName = "lagrange-critical-points";
    internal const string CurlFreeName = "curl-free-conservative";
    internal const string DivergenceName = "divergence-theorem-check";
    internal const string StokesName = "stokes-theorem-check";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> CriticalCalls =>
    [
        (MorseName, "The Morse index (number of negative Hessian eigenvalues) and kernel dimension at a critical point, decided exactly at a rational point: morseindex(f, vector(x, y), vector(x0, y0))", (e, _) => Guard(e, MorseName, "morseindex", 3, 3, Morse)),
        (CriticalPointsName, "Every real critical point of a polynomial, each classified by its Hessian, exactly or in certified boxes: critpoints(f, vector(x, y))", (e, _) => Guard(e, CriticalPointsName, "critpoints", 2, 2, CriticalPoints)),
        (LagrangeName, "Critical points of f on the level set g = 0, with the multiplier λ, the value of f, and the bordered-Hessian test: lagrangecrit(f, g, vector(x, y))", (e, _) => Guard(e, LagrangeName, "lagrangecrit", 3, 3, LagrangeCritical)),
        (CurlFreeName, "Whether a field is conservative on its domain: the curl, a potential when one exists, and a loop around a hole when the curl is zero but the field is not a gradient: curlfree(vector(P, Q), vector(x, y))", (e, _) => Guard(e, CurlFreeName, "curlfree", 2, 2, CurlFree)),
        (DivergenceName, "Both sides of the divergence theorem over x in [a, b], y in [h1, h2], z in [g1, g2], with each hypothesis checked: divthm(vector(P, Q, R), vector(x, y, z), vector(a, b), vector(h1, h2), vector(g1, g2)); or over the ball of radius r about a centre, exactly for a polynomial field: divthm(vector(P, Q, R), vector(x, y, z), vector(c1, c2, c3), r)", (e, _) => Guard(e, DivergenceName, "divthm", 4, 5, DivergenceCheck)),
        (StokesName, "Both sides of Stokes' theorem on a parametrized surface, with each hypothesis checked: stokesthm(vector(P, Q, R), vector(x, y, z), vector(X, Y, Z), u, vector(u0, u1), v, vector(v0, v1))", (e, _) => Guard(e, StokesName, "stokesthm", 7, 7, StokesCheck)),
    ];

    /// <summary>The second-order verdict at a critical point.</summary>
    internal enum CriticalKind { Minimum, Maximum, Saddle, Degenerate }

    internal static string KindWord(CriticalKind kind) => kind switch
    {
        CriticalKind.Minimum => "minimum",
        CriticalKind.Maximum => "maximum",
        CriticalKind.Saddle => "saddle",
        _ => "degenerate",
    };

    internal static CriticalKind FromInertia((int Positive, int Negative, int Zero) inertia)
        => inertia.Zero > 0 ? CriticalKind.Degenerate : inertia.Negative == 0 ? CriticalKind.Minimum : inertia.Positive == 0 ? CriticalKind.Maximum : CriticalKind.Saddle;

    internal static string InertiaText((int Positive, int Negative, int Zero) inertia, CriticalKind kind)
        => kind == CriticalKind.Degenerate
            ? $"degenerate: the Hessian has a kernel of dimension {inertia.Zero}, so the second-derivative test is inconclusive; the nondegenerate part has {inertia.Negative} negative and {inertia.Positive} positive direction(s), and higher-order terms decide the point"
            : $"{KindWord(kind)}, Morse index {inertia.Negative} (signature {inertia.Positive} positive, {inertia.Negative} negative)";

    // ---- Morse index at a point -------------------------------------------------------------------------------------------------------------------

    /// <summary>The morseindex report for a call, for the 3D page: refuses (throws) exactly when the calculator call is refused.</summary>
    internal static SymbolicResult MorseReport(FunctionExpression call) => Morse(call);

    private static SymbolicResult Morse(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var names = Variables(call.Arguments[1]);
        var coordinates = Items(call.Arguments[2], names.Length, "point");
        var extra = Ex.FreeSymbols(f).Where(s => !names.Contains(s) && s is not ("pi" or "π" or "e")).ToList();
        if (extra.Count > 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The function depends on {string.Join(", ", extra)} besides {string.Join(", ", names)}.");
        var exactPoint = coordinates.All(c => Ex.TryRational(c, out _)) ? coordinates.Select(c => ExactNumber(c, "coordinate")).ToArray() : null;
        foreach (var name in names)
        {
            var component = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(Partial(f, name), names, coordinates));
            var zero = VariationalAlgebra.DecideZero(component).Value;
            if (zero == false)
                throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The point is not critical: ∂f/∂{name} = {Show(component)} ≠ 0 there.");
            if (zero is null)
                throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, $"Whether ∂f/∂{name} = {Show(component)} vanishes at the point could not be decided exactly, so the point is not shown to be critical.");
        }
        if (exactPoint is not null && ExactHessian(f, names, exactPoint) is { } h)
        {
            var inertia = Inertia(h);
            var kind = FromInertia(inertia);
            return Report(MorseName, kind == CriticalKind.Degenerate ? Ex.Sym("degenerate") : Ex.Int(inertia.Negative), ApproximationStatus.Exact,
                [$"Critical point {Show(Vector(exactPoint.Select(Ex.Rat)))}: {InertiaText(inertia, kind)}.",
                 "The gradient vanishes exactly, and the inertia of the exact Hessian comes from symmetric Gaussian elimination, a congruence, so Sylvester's law makes the counts exact.",
                 kind == CriticalKind.Degenerate ? "A degenerate critical point is never reported as a saddle, minimum or maximum from the Hessian alone." : null]);
        }
        var numeric = NumericHessian(f, names, coordinates);
        var eigenvalues = SymmetricEigenvalues(numeric);
        var scale = Math.Max(1, eigenvalues.Max(Math.Abs));
        var counted = (eigenvalues.Count(v => v > 1e-9 * scale), eigenvalues.Count(v => v < -1e-9 * scale), eigenvalues.Count(v => Math.Abs(v) <= 1e-9 * scale));
        var numericKind = FromInertia(counted);
        return Report(MorseName, numericKind == CriticalKind.Degenerate ? Ex.Sym("degenerate") : Ex.Int(counted.Item2), ApproximationStatus.Numerical,
            [$"Hessian eigenvalues {string.Join(", ", eigenvalues.Select(G))}: {InertiaText(counted, numericKind)}.",
             "The Hessian entries are not rational at this point, so its eigenvalues are computed in floating point; an eigenvalue within 10^-9 of zero (relative) is treated as zero."]);
    }

    private static double[,] NumericHessian(ExpressionNode f, string[] names, ExpressionNode[] coordinates)
    {
        var n = names.Length;
        var h = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            var fi = Partial(f, names[i]);
            for (var j = i; j < n; j++)
            {
                var entry = VariationalAlgebra.Substitute(Partial(fi, names[j]), names, coordinates);
                h[i, j] = h[j, i] = RealNumber(entry, "Hessian entry");
            }
        }
        return h;
    }

    /// <summary>The eigenvalues of a small symmetric matrix by cyclic Jacobi rotations, sorted ascending.</summary>
    internal static double[] SymmetricEigenvalues(double[,] source)
    {
        var n = source.GetLength(0);
        var a = (double[,])source.Clone();
        for (var sweep = 0; sweep < 100; sweep++)
        {
            double off = 0;
            for (var i = 0; i < n; i++) for (var j = i + 1; j < n; j++) off += a[i, j] * a[i, j];
            if (off < 1e-30) break;
            for (var p = 0; p < n; p++)
                for (var q = p + 1; q < n; q++)
                {
                    if (Math.Abs(a[p, q]) < 1e-300) continue;
                    var theta = (a[q, q] - a[p, p]) / (2 * a[p, q]);
                    var t = Math.Sign(theta == 0 ? 1 : theta) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                    var c = 1 / Math.Sqrt(t * t + 1);
                    var s = t * c;
                    for (var k = 0; k < n; k++)
                    {
                        var akp = a[k, p]; var akq = a[k, q];
                        a[k, p] = c * akp - s * akq; a[k, q] = s * akp + c * akq;
                    }
                    for (var k = 0; k < n; k++)
                    {
                        var apk = a[p, k]; var aqk = a[q, k];
                        a[p, k] = c * apk - s * aqk; a[q, k] = s * apk + c * aqk;
                    }
                }
        }
        return [.. Enumerable.Range(0, n).Select(i => a[i, i]).Order()];
    }

    // ---- all critical points of a polynomial ------------------------------------------------------------------------------------------------------

    /// <summary>A classified critical point: the verdict, the inertia, and whether the verdict is exact, certified or numerical.</summary>
    internal sealed record ClassifiedPoint(RealSolution Point, CriticalKind Kind, (int Positive, int Negative, int Zero) Inertia, ApproximationStatus Status, string Basis);

    internal static (AlgebraicSolve Solve, List<ClassifiedPoint> Points) CriticalPointsOf(ExpressionNode f, string[] names)
    {
        var p = Poly(f, names, "function");
        var solve = Solve([.. Enumerable.Range(0, names.Length).Select(p.Derivative)], names.Length);
        var classified = new List<ClassifiedPoint>();
        foreach (var point in solve.Real) classified.Add(Classify(f, names, point));
        return (solve, classified);
    }

    private static ClassifiedPoint Classify(ExpressionNode f, string[] names, RealSolution point)
    {
        if (point.ExactPoint is { } exact && ExactHessian(f, names, exact) is { } h)
        {
            var inertia = Inertia(h);
            return new(point, FromInertia(inertia), inertia, ApproximationStatus.Exact, "exact Hessian inertia");
        }
        // Jacobi's rule: when every leading principal minor D1, …, Dn is nonzero, the number of sign changes in 1, D1, …, Dn is the number of negative
        // eigenvalues. Each minor is enclosed over the certified box, so a minor whose enclosure excludes zero has a certified sign at the true point.
        var n = names.Length;
        var hessian = new ExpressionNode[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) hessian[i, j] = Partial(Partial(f, names[i]), names[j]);
        var box = new RationalBox(names.Select((v, i) => (v, new CertifiedEnclosure(point.Box[i].Lo, point.Box[i].Hi))).ToDictionary(t => t.v, t => t.Item2));
        var signs = new List<int>();
        for (var k = 1; k <= n; k++)
        {
            var minor = Determinant(hessian, k);
            var enclosure = BoxEnclosure.Of(minor, box);
            if (enclosure is null || (enclosure.Lower <= Rational.Zero && enclosure.Upper >= Rational.Zero)) { signs.Clear(); break; }
            signs.Add(enclosure.Lower > Rational.Zero ? 1 : -1);
        }
        if (signs.Count == n)
        {
            var changes = 0;
            var previous = 1;
            foreach (var s in signs) { if (s != previous) changes++; previous = s; }
            var inertia = (n - changes, changes, 0);
            return new(point, FromInertia(inertia), inertia, ApproximationStatus.Certified, "leading principal minors enclosed over the certified box (Jacobi's sign rule)");
        }
        var numeric = new double[n, n];
        var mid = point.Approx;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                numeric[i, j] = DoubleFunction.TryCompileN(hessian[i, j], names, out var fn) ? fn(mid) : double.NaN;
        var values = SymmetricEigenvalues(numeric);
        var scale = Math.Max(1, values.Max(Math.Abs));
        var counted = (values.Count(v => v > 1e-9 * scale), values.Count(v => v < -1e-9 * scale), values.Count(v => Math.Abs(v) <= 1e-9 * scale));
        return new(point, FromInertia(counted), counted, ApproximationStatus.Numerical, "floating-point eigenvalues at the box midpoint (a leading minor's enclosure contains zero)");
    }

    /// <summary>The determinant of the leading k × k block, expanded exactly.</summary>
    internal static ExpressionNode Determinant(ExpressionNode[,] m, int k)
    {
        if (k == 1) return m[0, 0];
        ExpressionNode Minor(int[] rows, int[] cols)
        {
            if (rows.Length == 1) return m[rows[0], cols[0]];
            ExpressionNode sum = Ex.Int(0);
            for (var c = 0; c < cols.Length; c++)
            {
                var term = Ex.Mul(m[rows[0], cols[c]], Minor(rows[1..], [.. cols.Where((_, i) => i != c)]));
                sum = c % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
            }
            return sum;
        }
        return VariationalAlgebra.Simplify(Minor([.. Enumerable.Range(0, k)], [.. Enumerable.Range(0, k)]));
    }

    private static SymbolicResult CriticalPoints(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var names = Variables(call.Arguments[1]);
        var (solve, points) = CriticalPointsOf(f, names);
        if (solve.Empty || (solve.ZeroDimensional && points.Count == 0))
            return Report(CriticalPointsName, None, ApproximationStatus.Exact, ["f has no real critical points.", SolveNote(solve)]);
        if (!solve.ZeroDimensional)
            return Report(CriticalPointsName, Ex.Sym("unresolved"), ApproximationStatus.Unverified,
                [$"{CrossDimensionalCodes.Unresolved}: the critical set ∇f = 0 has dimension {solve.Dimension}, so it is a curve or surface of critical points (every point of it is degenerate), not a list.", SolveNote(solve)]);
        var answer = Vector(points.Select(p => Vector([p.Point.Node, Ex.Sym(KindWord(p.Kind))])));
        var status = ApproximationStatuses.Weakest(points.Select(p => p.Point.AllExact ? ApproximationStatus.Exact : ApproximationStatus.Certified).Concat(points.Select(p => p.Status)));
        return Report(CriticalPointsName, answer, status,
            [.. points.Select(p => $"{p.Point.Text}: {InertiaText(p.Inertia, p.Kind)} — {p.Basis}, {ApproximationStatuses.Word(p.Status)}."), SolveNote(solve)]);
    }

    // ---- Lagrange multipliers ---------------------------------------------------------------------------------------------------------------------

    /// <summary>One solution of the Lagrange system: the point with λ last, the value of f, and the bordered-Hessian verdict (and its one-word kind).</summary>
    internal sealed record LagrangePoint(RealSolution Point, (ExpressionNode Node, string Text, bool Exact) Value, string Verdict, string Kind);

    /// <summary>The Lagrange system solved exactly: its solve, the notes on points where ∇g = 0, and each real solution classified.</summary>
    internal sealed record LagrangeAnalysis(string[] Names, AlgebraicSolve Solve, List<string?> Notes, List<LagrangePoint> Points);

    internal static LagrangeAnalysis LagrangeOf(ExpressionNode f, ExpressionNode g, string[] names)
    {
        if (names.Length is < 2 or > 3) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, "Give two or three variables.");
        const string lambda = "λ";
        if (names.Contains(lambda)) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, "λ is reserved for the multiplier.");
        string[] all = [.. names, lambda];
        var n = names.Length;
        var fp = Poly(f, names, "objective");
        var gp = Poly(g, names, "constraint");
        var lam = PolynomialOptimization.ExactPolynomial.Variable(n + 1, n);
        PolynomialOptimization.ExactPolynomial Lift(PolynomialOptimization.ExactPolynomial p) => PolynomialOptimization.ExactPolynomial.FromExpression(p.ToExpression(names), all);
        var fl = Lift(fp);
        var gl = Lift(gp);
        var equations = Enumerable.Range(0, n).Select(i => fl.Derivative(i).Subtract(lam.Multiply(gl.Derivative(i)))).Append(gl).ToList();
        var solve = Solve(equations, n + 1);
        var notes = new List<string?>();

        // Points of g = 0 where ∇g = 0 are not covered by the multiplier rule and must be examined separately.
        var singular = Solve([gp, .. Enumerable.Range(0, n).Select(gp.Derivative)], n);
        if (singular.ZeroDimensional && singular.Real.Count > 0)
            notes.Add($"∇g = 0 on the constraint at {string.Join(", ", singular.Real.Select(s => s.Text))}: the multiplier rule does not apply there, so these points must be checked directly.");
        else if (!singular.Empty && !singular.ZeroDimensional)
            notes.Add($"{CrossDimensionalCodes.Unresolved}: ∇g = 0 on a set of dimension {singular.Dimension} of the constraint; the multiplier rule does not apply there.");
        var points = new List<LagrangePoint>();
        if (!solve.ZeroDimensional || solve.Real.Count == 0) return new(all, solve, notes, points);

        // Bordered Hessian of L = f − λ g with the gradient of g as the border.
        var lagrangian = Ex.Sub(f, Ex.Mul(Ex.Sym(lambda), g));
        var size = n + 1;
        var bordered = new ExpressionNode[size, size];
        bordered[0, 0] = Ex.Int(0);
        for (var i = 0; i < n; i++)
        {
            bordered[0, i + 1] = bordered[i + 1, 0] = Partial(g, names[i]);
            for (var j = 0; j < n; j++) bordered[i + 1, j + 1] = Partial(Partial(lagrangian, names[i]), names[j]);
        }
        var minors = Enumerable.Range(3, size - 2).Select(k => (Order: k, Minor: Determinant(bordered, k))).ToList();
        foreach (var point in solve.Real)
        {
            var value = Value(f, fl, all, point);
            var signs = minors.Select(m => Sign(m.Minor, all, point)).ToList();
            string verdict, kind;
            if (signs.Any(static s => s == 0)) (verdict, kind) = ("bordered-Hessian test inconclusive (a minor is zero or its sign is not certified)", "inconclusive");
            else if (minors.Select((m, i) => signs[i] == -1).All(static b => b)) (verdict, kind) = ("local minimum on the constraint (every bordered minor is negative)", "minimum");
            else if (minors.Select((m, i) => signs[i] == ((m.Order - 1) % 2 == 0 ? 1 : -1)).All(static b => b)) (verdict, kind) = ("local maximum on the constraint (the bordered minors alternate in sign, starting positive)", "maximum");
            else (verdict, kind) = ("saddle on the constraint (the bordered minors fit neither pattern)", "saddle");
            points.Add(new(point, value, verdict, kind));
        }
        return new(all, solve, notes, points);
    }

    private static SymbolicResult LagrangeCritical(FunctionExpression call)
    {
        var names = Variables(call.Arguments[2]);
        var analysis = LagrangeOf(call.Arguments[0], call.Arguments[1], names);
        var (solve, notes) = (analysis.Solve, analysis.Notes);
        var n = names.Length;
        if (!solve.ZeroDimensional)
        {
            if (solve.Empty || solve.Dimension < 0) return Report(LagrangeName, None, ApproximationStatus.Exact, ["The Lagrange system has no solutions.", .. notes, SolveNote(solve)]);
            return Report(LagrangeName, Ex.Sym("unresolved"), ApproximationStatus.Unverified,
                [$"{CrossDimensionalCodes.Unresolved}: the Lagrange system has a solution set of dimension {solve.Dimension} (f is constant along part of the constraint), so the points are not isolated.", .. notes, SolveNote(solve)]);
        }
        if (solve.Real.Count == 0) return Report(LagrangeName, None, ApproximationStatus.Exact, ["The Lagrange system has no real solutions.", .. notes, SolveNote(solve)]);
        var rows = new List<ExpressionNode>();
        var statuses = new List<ApproximationStatus>();
        foreach (var (point, value, verdict, _) in analysis.Points)
        {
            var coordinates = Enumerable.Range(0, n + 1).Select(point.CoordinateNode).ToArray();
            rows.Add(Vector([Vector(coordinates.Take(n)), coordinates[n], value.Node]));
            statuses.Add(point.AllExact && value.Exact ? ApproximationStatus.Exact : ApproximationStatus.Certified);
            notes.Add($"({string.Join(", ", Enumerable.Range(0, n).Select(point.CoordinateText))}): λ = {point.CoordinateText(n)}, f = {value.Text}; {verdict}.");
        }
        notes.Add("If the constraint set is closed and bounded, f attains its maximum and minimum there, and they are among these values and the points where ∇g = 0.");
        notes.Add(SolveNote(solve));
        return Report(LagrangeName, Vector(rows), ApproximationStatuses.Weakest(statuses), notes);
    }

    /// <summary>The value of f at a solution: exact when it is rational (proven through the point's algebraic description), else a certified enclosure.</summary>
    private static (ExpressionNode Node, string Text, bool Exact) Value(ExpressionNode f, PolynomialOptimization.ExactPolynomial p, string[] names, RealSolution point)
    {
        if (point.RationalAt(p) is { } exact) return (Ex.Rat(exact), exact.ToString(), true);
        var enclosure = BoxEnclosure.Of(f, BoxOf(names, point));
        if (enclosure is null) return (Ex.Sym("undefined"), "not enclosed", false);
        var mid = ((enclosure.Lower + enclosure.Upper) / new Rational(2, 1)).ToDouble();
        return (Num(Round12(mid)), $"{G(mid)} (certified in [{G(enclosure.Lower.ToDouble())}, {G(enclosure.Upper.ToDouble())}])", false);
    }

    internal static RationalBox BoxOf(IReadOnlyList<string> names, RealSolution point)
        => new(names.Select((v, i) => (v, new CertifiedEnclosure(point.Box[i].Lo, point.Box[i].Hi))).ToDictionary(t => t.v, t => t.Item2));

    /// <summary>The sign of an expression at a solution: exact at a rational point, certified over the box otherwise, 0 when undecided.</summary>
    internal static int Sign(ExpressionNode expression, IReadOnlyList<string> names, RealSolution point)
    {
        var enclosure = BoxEnclosure.Of(expression, BoxOf(names, point));
        if (enclosure is null) return 0;
        return enclosure.Lower > Rational.Zero ? 1 : enclosure.Upper < Rational.Zero ? -1 : 0;
    }

    // ---- conservative fields ----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult CurlFree(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1]);
        if (names.Length is < 2 or > 3) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, "Give two or three variables.");
        var components = Items(call.Arguments[0], names.Length, "field");
        var field = new VectorField([.. names], [.. components]);
        var result = new VectorFieldOperator().IsConservative(field);
        var notes = new List<string?>();
        ExpressionNode answer;
        ApproximationStatus status;
        switch (result.Verdict)
        {
            case ConservativeVerdict.Conservative:
                answer = result.Potential?.Potential is { } potential ? potential.Body : Ex.Sym("conservative");
                status = ApproximationStatus.Exact;
                notes.Add(result.Basis == ConservativeBasis.VerifiedGlobalPotential
                    ? "Conservative: the potential φ above satisfies ∇φ = F exactly on the whole domain."
                    : "Conservative: the curl is zero on a domain with no holes; no closed-form potential was found.");
                break;
            case ConservativeVerdict.NotConservative when result.Loop is { } loop:
                answer = Ex.Sym("nonconservative");
                status = ApproximationStatus.Numerical;
                notes.Add($"The curl is {(result.Curl.IsProven ? "exactly zero" : "zero numerically")}, but the circulation around {loop.Description} is {G(loop.Circulation)}, not 0, so F is closed but not exact: the domain has a hole that F winds around, and there is no single-valued potential on it.");
                notes.Add("A zero curl gives a potential only on a simply connected part of the domain, such as the plane with a ray removed.");
                break;
            case ConservativeVerdict.NotConservative:
                answer = Ex.Sym("nonconservative");
                status = ApproximationStatus.Exact;
                notes.Add("Not conservative: the curl is nonzero, so a small loop around such a point has nonzero circulation.");
                break;
            default:
                answer = Ex.Sym("unresolved");
                status = ApproximationStatus.Unverified;
                notes.Add($"{CrossDimensionalCodes.Unresolved}: {result.Diagnostic ?? "conservativeness is not established."}");
                break;
        }
        if (result.Diagnostic is { } d && result.Verdict != ConservativeVerdict.Unknown) notes.Add(d);
        notes.Add($"{CrossDimensionalCodes.MissingHodge}: splitting F into gradient, curl and harmonic parts needs an elliptic boundary-value solver, which is not registered.");
        return Report(CurlFreeName, answer, status, notes);
    }

    // ---- integral theorems ------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult DivergenceCheck(FunctionExpression call)
    {
        if (call.Arguments.Length == 4) return DivergenceOverBall(call);
        var names = Variables(call.Arguments[1], 3);
        var field = new VectorField([.. names], [.. Items(call.Arguments[0], 3, "field")]);
        var x = Items(call.Arguments[2], 2, "range of " + names[0]);
        var y = Items(call.Arguments[3], 2, "range of " + names[1]);
        var z = Items(call.Arguments[4], 2, "range of " + names[2]);
        var result = new IntegralTheorems().Divergence(field, new(names[0], x[0], x[1]), new(names[1], y[0], y[1]), new(names[2], z[0], z[1]));
        return TheoremReport(DivergenceName, result, "flux through the boundary", "integral of the divergence");
    }

    /// <summary>The flux of F through the sphere |X − c| = r (outward) and the integral of div F over the ball, both exact, with their comparison.</summary>
    internal sealed record BallDivergence(Rational FluxOverPi, Rational VolumeOverPi);

    /// <summary>
    /// Both sides of the divergence theorem over the ball |X − c| ≤ r for a polynomial field, exactly. With X = c + r·u, the flux is
    /// r² ∫_{S²} F(c + r u) · u dS and the volume side is r³ ∫_{|u| ≤ 1} div F(c + r u) du; each is a sum of monomial moments of the unit sphere and
    /// ball, ∫_{S²} u^a v^b w^c dS = 4π (a − 1)!! (b − 1)!! (c − 1)!! / (a + b + c + 1)!! when a, b and c are all even and 0 otherwise, and the ball
    /// moment is that divided by a + b + c + 3. Both sides are rational multiples of π.
    /// </summary>
    internal static BallDivergence DivergenceOfBall(IReadOnlyList<ExpressionNode> components, string[] names, Rational[] centre, Rational radius)
    {
        if (radius.Numerator.Sign <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The radius of the ball must be positive.");
        PolynomialOptimization.ExactPolynomial[] field;
        try { field = [.. components.Select((c, i) => Poly(c, names, $"field component {i + 1}"))]; }
        catch (CrossDimensionalRefusal stop) when (stop.Code == CrossDimensionalCodes.NonPolynomial)
        {
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NonPolynomial, $"The ball form integrates exactly by monomial moments, so it needs a polynomial field. {stop.Message}");
        }
        string[] unit = ["ʘu", "ʘv", "ʘw"];
        var images = Enumerable.Range(0, 3).Select(i => Ex.Add(Ex.Rat(centre[i]), Ex.Mul(Ex.Rat(radius), Ex.Sym(unit[i])))).ToArray();
        PolynomialOptimization.ExactPolynomial OnUnit(PolynomialOptimization.ExactPolynomial p)
            => PolynomialOptimization.ExactPolynomial.FromExpression(VariationalAlgebra.Substitute(p.ToExpression(names), names, images), unit);
        static Rational DoubleFactorial(int n) { var v = Rational.One; for (var k = n; k > 1; k -= 2) v *= new Rational(k, 1); return v; }
        static Rational SphereMoment(int a, int b, int c)
            => a % 2 != 0 || b % 2 != 0 || c % 2 != 0 ? Rational.Zero
                : new Rational(4, 1) * DoubleFactorial(a - 1) * DoubleFactorial(b - 1) * DoubleFactorial(c - 1) / DoubleFactorial(a + b + c + 1);
        var flux = Rational.Zero;
        for (var i = 0; i < 3; i++)
            foreach (var (m, coefficient) in OnUnit(field[i]).Terms)
            {
                int[] e = [m[0], m[1], m[2]];
                e[i]++;
                flux += coefficient * SphereMoment(e[0], e[1], e[2]);
            }
        flux *= radius * radius;
        var divergence = field[0].Derivative(0).Add(field[1].Derivative(1)).Add(field[2].Derivative(2));
        var volume = Rational.Zero;
        foreach (var (m, coefficient) in OnUnit(divergence).Terms)
            volume += coefficient * SphereMoment(m[0], m[1], m[2]) / new Rational(m[0] + m[1] + m[2] + 3, 1);
        volume *= radius * radius * radius;
        return new(flux, volume);
    }

    private static SymbolicResult DivergenceOverBall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var components = Items(call.Arguments[0], 3, "field");
        var centre = Items(call.Arguments[2], 3, "centre").Select((e, i) => ExactNumber(e, $"centre entry {i + 1}")).ToArray();
        var radius = ExactNumber(call.Arguments[3], "radius");
        var result = DivergenceOfBall(components, names, centre, radius);
        ExpressionNode Times(Rational q) => q.Numerator.IsZero ? Ex.Int(0) : q == Rational.One ? Ex.Pi : Ex.Mul(Ex.Rat(q), Ex.Pi);
        var agrees = result.FluxOverPi == result.VolumeOverPi;
        var notes = new List<string?>
        {
            agrees ? "The divergence theorem applies: every hypothesis is verified." : $"{CrossDimensionalCodes.Inconsistent}: the two sides disagree.",
            "F is C¹ on a neighbourhood of the ball: verified — a polynomial field is smooth everywhere.",
            "The region is compact with a smooth boundary: verified — a closed ball of positive radius, bounded by a sphere.",
            $"Flux through the boundary: {Show(Times(result.FluxOverPi))} (exact, by monomial moments of the unit sphere).",
            $"Integral of the divergence: {Show(Times(result.VolumeOverPi))} (exact, by monomial moments of the unit ball).",
            agrees ? "The two sides agree exactly." : "The two sides were computed exactly and are not equal.",
            "The boundary sphere is oriented by the outward normal.",
        };
        return Report(DivergenceName, Times(result.FluxOverPi), agrees ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
    }

    private static SymbolicResult StokesCheck(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var field = new VectorField([.. names], [.. Items(call.Arguments[0], 3, "field")]);
        var components = Items(call.Arguments[2], 3, "surface");
        var u = Variables(call.Arguments[3], 1, "parameter")[0];
        var v = Variables(call.Arguments[5], 1, "parameter")[0];
        var ur = Items(call.Arguments[4], 2, "range of " + u);
        var vr = Items(call.Arguments[6], 2, "range of " + v);
        var surface = new ParametricSurface([.. components], new(u, ur[0], ur[1]), new(v, vr[0], vr[1]));
        var result = new IntegralTheorems().Stokes(field, surface);
        return TheoremReport(StokesName, result, "circulation around the boundary", "flux of the curl");
    }

    private static SymbolicResult TheoremReport(string operation, TheoremWorkflowResult result, string boundary, string interior)
    {
        var notes = new List<string?>
        {
            result.IsApplicable
                ? $"{result.Theorem} applies: every hypothesis is verified."
                : $"{CrossDimensionalCodes.NotApplicable}: {result.Theorem} is not cited, because a hypothesis {(result.Application.Status == PrerequisiteStatus.Disproven ? "fails" : "is not established")}; both sides are still reported separately.",
        };
        notes.AddRange(result.Application.Prerequisites.Select(p => $"{p.Hypothesis}: {p.Status.ToString().ToLowerInvariant()} — {p.Evidence}"));
        notes.Add($"{char.ToUpperInvariant(boundary[0])}{boundary[1..]}: {(result.BoundaryExact is { } be ? Show(be) : result.BoundaryValue is { } bv ? G(bv) : "not evaluated")}.");
        notes.Add($"{char.ToUpperInvariant(interior[0])}{interior[1..]}: {(result.InteriorExact is { } ie ? Show(ie) : result.InteriorValue is { } iv ? G(iv) : "not evaluated")}.");
        notes.Add(result.Agreement switch
        {
            NumericalAgreement.Agrees => "The two sides agree.",
            NumericalAgreement.Disagrees => $"{CrossDimensionalCodes.Inconsistent}: the two sides disagree.",
            _ => "The two sides were not both evaluated, so they are not compared.",
        });
        notes.Add(result.Orientation);
        notes.AddRange(result.Notes);
        if (result.Diagnostic is { } d) notes.Add(d);
        var answer = result.BoundaryExact ?? result.InteriorExact ?? (result.BoundaryValue ?? result.InteriorValue) switch { { } value => Num(value), _ => Ex.Sym("unresolved") };
        var exact = result.BoundaryExact is not null && result.InteriorExact is not null && result.Agreement == NumericalAgreement.Agrees;
        var status = !result.IsApplicable && result.Agreement != NumericalAgreement.Agrees ? ApproximationStatus.Unverified
            : exact ? ApproximationStatus.Exact : result.BoundaryValue is null && result.InteriorValue is null ? ApproximationStatus.Unverified : ApproximationStatus.Numerical;
        return Report(operation, answer, status, notes);
    }
}
