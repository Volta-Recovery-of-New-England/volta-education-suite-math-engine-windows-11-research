using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>A planar rational system x' = Nf/Df, y' = Ng/Dg with polynomial numerators and denominators over Q.</summary>
internal sealed record PolySystem(SparsePolynomial Nf, SparsePolynomial Df, SparsePolynomial Ng, SparsePolynomial Dg)
{
    /// <summary>Factors cancelled between a numerator and its denominator: f or g is undefined where they vanish, so no equilibrium lies there.</summary>
    internal SparsePolynomial? Holes { get; init; }
}

/// <summary>One equilibrium with its exact position, multiplicities, linearization and type.</summary>
internal sealed record Equilibrium(
    string Text,
    double X,
    double Y,
    ExactPoint? ExactX,
    ExactPoint? ExactY,
    int IntersectionMultiplicity,
    int ResultantMultiplicity,
    string? Degeneracy,
    string Jacobian,
    string Eigenvalues,
    string Type,
    bool NonHyperbolic,
    bool OnBoundary,
    string Residual,
    NullclineStatus Status);

/// <summary>
/// Equilibria of a planar system as the intersections of its nullclines. A polynomial or rational system is solved exactly by the Groebner
/// zero-dimensional provider, with the resultants onto each axis reported beside it (the multiplicity of a root of a resultant is a property of the
/// projection and is reported apart from the intersection multiplicity of the point). Types come from the exact signs of det J, tr J and the
/// discriminant tr² − 4 det. A non-polynomial system in a window is localized by exclusion with certified interval enclosures and Newton refinement,
/// which is numerical: no interval Newton or Krawczyk provider is registered, so existence in a box is not proven.
/// </summary>
internal static class EquilibriumAnalysis
{
    /// <summary>
    /// <see cref="Status"/> is the status of the localization alone. <see cref="ClassifiedStatus"/> also folds in each point's type, for the calls
    /// that print a type.
    /// </summary>
    internal sealed record Result(List<Equilibrium> Points, List<string> Notes, NullclineStatus Status, RPoly? ResultantX, RPoly? ResultantY)
    {
        internal NullclineStatus ClassifiedStatus => NullclineStatuses.Weakest(Points.Select(static p => p.Status).Append(Status));
    }

    internal static Result Exact(PolySystem s, string x, string y, PlaneWindow? window)
    {
        var notes = new List<string>();
        var common = PlanarAlgebra.Gcd(s.Nf, s.Ng, x, y);
        if (!PlanarAlgebra.IsConstant(common))
            throw new NullclineRefusal(NullclineCodes.SharedComponent, $"the nullclines share the curve {PlanarAlgebra.Equation(common)}, so every point of it is an equilibrium and they are not isolated");
        var resX = PlanarAlgebra.ResultantIn(s.Nf, s.Ng, y, x);
        var resY = PlanarAlgebra.ResultantIn(s.Nf, s.Ng, x, y);
        var rootsX = resX.IsZero ? [] : PlanarAlgebra.RealRoots(resX);
        var rootsY = resY.IsZero ? [] : PlanarAlgebra.RealRoots(resY);
        notes.Add($"resultant eliminating {y} (monic): {Factored(resX, x, rootsX)}");
        notes.Add($"resultant eliminating {x} (monic): {Factored(resY, y, rootsY)}");
        var solved = ExactPlanarSolver.Solve(s.Nf, s.Ng, x, y)
            ?? throw new NullclineRefusal(NullclineCodes.SharedComponent, "the nullclines share a curve, so the equilibria are not isolated");
        if (solved.NonReal > 0) notes.Add($"{solved.NonReal} further intersection(s) of the nullclines are not real");
        notes.Add("equilibria at infinity are not reported");
        notes.Add(solved.Record);

        var projectionX = new RPolyRoots([.. rootsX.Select(static r => r.Point)]);
        var projectionY = new RPolyRoots([.. rootsY.Select(static r => r.Point)]);
        var nx = s.Nf.Derivative(x);
        var ny = s.Nf.Derivative(y);
        var mx = s.Ng.Derivative(x);
        var my = s.Ng.Derivative(y);
        var a = nx.Multiply(s.Dg);
        var b = ny.Multiply(s.Dg);
        var c = mx.Multiply(s.Df);
        var d = my.Multiply(s.Df);
        var det = a.Multiply(d).Subtract(b.Multiply(c));
        var trace = a.Add(d);
        var discriminant = trace.Multiply(trace).Subtract(det.Scale(new Rational(4, 1)));
        var denominators = s.Df.Multiply(s.Dg);

        var points = new List<Equilibrium>();
        var outside = 0;
        foreach (var p in solved.Real.OrderBy(static p => p.X).ThenBy(static p => p.Y))
        {
            if (p.SignOf(s.Df, x, y) == 0 || p.SignOf(s.Dg, x, y) == 0 || (s.Holes is { } holes && p.SignOf(holes, x, y) == 0))
            {
                notes.Add($"the intersection near {CurveTracer.PointText(p.X, p.Y)} is not in the domain: a denominator vanishes there");
                continue;
            }
            var ex = p.Coordinate(0, projectionX);
            var ey = p.Coordinate(1, projectionY);
            var onBoundary = false;
            if (window is not null)
            {
                var cx0 = ex.CompareTo(ExactPoint.Of(window.XMin));
                var cx1 = ex.CompareTo(ExactPoint.Of(window.XMax));
                var cy0 = ey.CompareTo(ExactPoint.Of(window.YMin));
                var cy1 = ey.CompareTo(ExactPoint.Of(window.YMax));
                if (cx0 < 0 || cx1 > 0 || cy0 < 0 || cy1 > 0) { outside++; continue; }
                onBoundary = cx0 == 0 || cx1 == 0 || cy0 == 0 || cy1 == 0;
            }
            var resultantMultiplicity = rootsX.FirstOrDefault(r => r.Point.Same(ex)).Multiplicity;
            var signDet = p.SignOf(det, x, y);
            var signTrace = p.SignOf(trace, x, y) * p.SignOf(denominators, x, y);
            var signDisc = p.SignOf(discriminant, x, y);
            string? degeneracy = null;
            if (signDet == 0)
            {
                var fRegular = p.SignOf(nx, x, y) != 0 || p.SignOf(ny, x, y) != 0;
                var gRegular = p.SignOf(mx, x, y) != 0 || p.SignOf(my, x, y) != 0;
                degeneracy = fRegular && gRegular ? "degenerate: the nullclines are tangent here (det J = 0 with both gradients nonzero)"
                    : $"degenerate: det J = 0 and the {(fRegular ? "y" : "x")}-nullcline is singular here";
            }
            var (type, nonHyperbolic) = Classify(signDet, signTrace, signDisc);
            string jacobian, eigen;
            if (ex.Rational is { } rx && ey.Rational is { } ry)
            {
                var j = new[] { Value(s.Nf, s.Df, x, y, rx, ry, x), Value(s.Nf, s.Df, x, y, rx, ry, y), Value(s.Ng, s.Dg, x, y, rx, ry, x), Value(s.Ng, s.Dg, x, y, rx, ry, y) };
                jacobian = $"J = [[{D(j[0])}, {D(j[1])}], [{D(j[2])}, {D(j[3])}]]";
                eigen = ExactEigenvalues(j[0] + j[3], j[0] * j[3] - j[1] * j[2]);
            }
            else
            {
                var j = NumericJacobian(s, x, y, p.X, p.Y);
                jacobian = $"J ≈ [[{N(j[0])}, {N(j[1])}], [{N(j[2])}, {N(j[3])}]]";
                eigen = NumericEigenvalues(j[0] + j[3], j[0] * j[3] - j[1] * j[2]);
            }
            var text = $"({ex.Text}, {ey.Text})";
            points.Add(new(text, p.X, p.Y, ex, ey, p.Multiplicity, resultantMultiplicity, degeneracy, jacobian, eigen, type, nonHyperbolic, onBoundary,
                "f and g vanish exactly (an exact algebraic point of both numerators)", NullclineStatus.Exact));
        }
        if (outside > 0) notes.Add($"{outside} real equilibri{(outside == 1 ? "um lies" : "a lie")} outside the window");
        return new(points, notes, NullclineStatus.Exact, resX, resY);
    }

    /// <summary>The type from the exact signs of det J, tr J and the discriminant.</summary>
    internal static (string Type, bool NonHyperbolic) Classify(int det, int trace, int discriminant)
    {
        if (det < 0) return ("saddle", false);
        if (det == 0) return ("non-hyperbolic: a zero eigenvalue, so linearization does not decide the type", true);
        if (trace == 0) return ("non-hyperbolic: purely imaginary eigenvalues (a linear center), so linearization does not decide between a center and a weak focus", true);
        var stability = trace < 0 ? "stable" : "unstable";
        var shape = discriminant > 0 ? "node" : discriminant < 0 ? "focus" : "degenerate node";
        return ($"{stability} {shape} ({(trace < 0 ? "sink" : "source")})", false);
    }

    private static Rational Value(SparsePolynomial n, SparsePolynomial d, string x, string y, Rational rx, Rational ry, string by)
    {
        // At a zero of n, the derivative of n/d is n'/d.
        var at = (SparsePolynomial q) => PlanarAlgebra.Substitute(PlanarAlgebra.Substitute(q, x, rx), y, ry);
        var numerator = Constant(at(n.Derivative(by)));
        var denominator = Constant(at(d));
        return numerator / denominator;
    }

    private static Rational Constant(SparsePolynomial p) => p.IsZero ? Rational.Zero : p.Terms.Values.Single();

    private static double[] NumericJacobian(PolySystem s, string x, string y, double px, double py)
    {
        double Eval(SparsePolynomial n, SparsePolynomial d, string by)
            => DoubleFunction.TryCompile2(n.Derivative(by).ToExpression(), x, y, out var fn) && DoubleFunction.TryCompile2(d.ToExpression(), x, y, out var fd) ? fn(px, py) / fd(px, py) : double.NaN;
        return [Eval(s.Nf, s.Df, x), Eval(s.Nf, s.Df, y), Eval(s.Ng, s.Dg, x), Eval(s.Ng, s.Dg, y)];
    }

    internal static string ExactEigenvalues(Rational trace, Rational det)
    {
        var half = trace / new Rational(2, 1);
        var quarter = half * half - det;
        if (quarter == Rational.Zero) return $"eigenvalue {D(half)} (double)";
        if (PlanarAlgebra.TryRationalSquareRoot(quarter.Numerator.Sign > 0 ? quarter : -quarter, out var root))
            return quarter.Numerator.Sign > 0 ? $"eigenvalues {D(half + root)}, {D(half - root)}"
                : half == Rational.Zero ? $"eigenvalues ±{D(root)}i" : $"eigenvalues {D(half)} ± {D(root)}i";
        var radical = quarter.Numerator.Sign > 0 ? Surd(quarter) : $"({Surd(-quarter)})i";
        return half == Rational.Zero ? $"eigenvalues ±{radical}" : $"eigenvalues {D(half)} ± {radical}";
    }

    /// <summary>√q for a positive rational q that is not a square, written c√r/d with r a square-free integer: √(3/4) = √3/2, √8 = 2√2.</summary>
    internal static string Surd(Rational q)
    {
        var radicand = q.Numerator * q.Denominator;
        var outside = System.Numerics.BigInteger.One;
        for (System.Numerics.BigInteger k = 2; k * k <= radicand && k < 100000; k++)
            while (radicand % (k * k) == 0) { radicand /= k * k; outside *= k; }
        var coefficient = new Rational(outside, q.Denominator);
        var top = coefficient.Numerator.IsOne ? $"√{radicand}" : $"{coefficient.Numerator}√{radicand}";
        return coefficient.Denominator.IsOne ? top : $"{top}/{coefficient.Denominator}";
    }

    internal static string NumericEigenvalues(double trace, double det)
    {
        var half = trace / 2;
        var quarter = half * half - det;
        if (!double.IsFinite(quarter)) return "eigenvalues not evaluated";
        if (quarter >= 0) return $"eigenvalues ≈ {N(half + Math.Sqrt(quarter))}, {N(half - Math.Sqrt(quarter))}";
        return $"eigenvalues ≈ {N(half)} ± {N(Math.Sqrt(-quarter))}i";
    }

    private static string D(Rational r) => PolynomialRealRoots.Describe(r);

    private static string N(double v) => ExplicitGraphs.Number(v);

    private static string Factored(RPoly p, string variable, List<(ExactPoint Point, int Multiplicity)> roots)
    {
        if (p.IsZero) return "0";
        var text = PlanarAlgebra.Display(p.ToExpression(variable));
        if (roots.Count == 0) return text + ", no real roots";
        return text + ", real roots " + string.Join(", ", roots.Select(static r => r.Multiplicity == 1 ? r.Point.Text : $"{r.Point.Text} (multiplicity {r.Multiplicity})"));
    }

    // ---- non-polynomial systems --------------------------------------------------------------------------------------------------------------------

    /// <summary>The time allowed for the exact interval exclusion of boxes; each enclosure of a long expression is costly in rational arithmetic.</summary>
    internal const int ExclusionSeconds = 3;

    internal static Result Numerical(ExpressionNode f, ExpressionNode g, string x, string y, PlaneWindow window)
    {
        var notes = new List<string>();
        if (!DoubleFunction.TryCompile2(f, x, y, out var ff) || !DoubleFunction.TryCompile2(g, x, y, out var gg))
            throw new NullclineRefusal(NullclineCodes.Unsupported, "the system could not be evaluated in floating point");
        var fx = Compile(CurveTracer.Derivative(f, x), x, y);
        var fy = Compile(CurveTracer.Derivative(f, y), x, y);
        var gx = Compile(CurveTracer.Derivative(g, x), x, y);
        var gy = Compile(CurveTracer.Derivative(g, y), x, y);
        var queue = new Queue<(RationalBox Box, int Depth)>();
        queue.Enqueue((new RationalBox(new Dictionary<string, CertifiedEnclosure> { [x] = new(window.XMin, window.XMax), [y] = new(window.YMin, window.YMax) }), 0));
        var candidates = new List<RationalBox>();
        var excluded = 0;
        var status = NullclineStatus.Numerical;
        const int depthLimit = 12;
        var clock = System.Diagnostics.Stopwatch.StartNew();
        var stopped = false;
        while (queue.Count > 0)
        {
            var (box, depth) = queue.Dequeue();
            if (stopped || clock.Elapsed.TotalSeconds > ExclusionSeconds) { stopped = true; candidates.Add(box); continue; }
            if (Excludes(BoxEnclosure.Of(f, box)) || Excludes(BoxEnclosure.Of(g, box))) { excluded++; continue; }
            if (depth >= depthLimit || candidates.Count + queue.Count > 6000) { candidates.Add(box); continue; }
            var (left, right) = box.Bisect();
            queue.Enqueue((left, depth + 1));
            queue.Enqueue((right, depth + 1));
        }
        notes.Add($"{excluded} boxes were excluded by certified interval enclosures; {candidates.Count} remaining boxes were refined by Newton's method");
        notes.Add("existence inside a box is not proven: no interval Newton or Krawczyk provider is registered");
        if (stopped) notes.Add($"the interval exclusion stopped after {ExclusionSeconds} s, so the boxes still unexamined were refined by Newton's method without being tested");
        var found = new List<(double X, double Y)>();
        foreach (var box in candidates)
        {
            var mid = box.Midpoint;
            var start = new[] { mid[x].ToDouble(), mid[y].ToDouble() };
            var outcome = NonlinearSystems.Newton(v => [ff(v[0], v[1]), gg(v[0], v[1])],
                v => new double[2, 2] { { fx(v[0], v[1]), fy(v[0], v[1]) }, { gx(v[0], v[1]), gy(v[0], v[1]) } },
                start, NumericalTolerance.Standard, new NumericalBudget(60, 2000));
            if (!outcome.Converged || outcome.Value is not { } v) continue;
            if (!window.Contains(v[0], v[1], 1e-12) || found.Any(q => Math.Abs(q.X - v[0]) < 1e-7 && Math.Abs(q.Y - v[1]) < 1e-7)) continue;
            found.Add((v[0], v[1]));
        }
        var points = new List<Equilibrium>();
        foreach (var (px, py) in found.OrderBy(static p => p.X).ThenBy(static p => p.Y))
        {
            var j = new[] { fx(px, py), fy(px, py), gx(px, py), gy(px, py) };
            var tr = j[0] + j[3];
            var det = j[0] * j[3] - j[1] * j[2];
            var disc = tr * tr - 4 * det;
            var scale = Math.Max(1, j.Max(Math.Abs));
            var tiny = 1e-8 * scale * scale;
            var pointStatus = NullclineStatus.Numerical;
            string type;
            bool nonHyperbolic;
            if (Math.Abs(det) <= tiny || (det > 0 && Math.Abs(tr) <= 1e-8 * scale))
            {
                type = "undecided: a linearization quantity is numerically zero, so the type is not classified";
                nonHyperbolic = true;
                pointStatus = NullclineStatus.Unverified;
            }
            else if (det > 0 && Math.Abs(disc) <= tiny)
            {
                // Both eigenvalues have the sign of tr J, so the point is hyperbolic and its stability is decided; only node against focus is not.
                type = $"{(tr < 0 ? "stable" : "unstable")} node or focus ({(tr < 0 ? "sink" : "source")}): tr² − 4 det J is numerically zero, so node and focus are not separated";
                nonHyperbolic = false;
                pointStatus = NullclineStatus.Unverified;
            }
            else (type, nonHyperbolic) = Classify(Math.Sign(det), Math.Sign(tr), Math.Sign(disc));
            var residual = Math.Max(Math.Abs(ff(px, py)), Math.Abs(gg(px, py)));
            var boundary = Math.Abs(px - window.X0) < 1e-9 || Math.Abs(px - window.X1) < 1e-9 || Math.Abs(py - window.Y0) < 1e-9 || Math.Abs(py - window.Y1) < 1e-9;
            points.Add(new(CurveTracer.PointText(px, py), px, py, null, null, 0, 0, Math.Abs(det) <= tiny ? "degenerate: det J is numerically zero" : null,
                $"J ≈ [[{N(j[0])}, {N(j[1])}], [{N(j[2])}, {N(j[3])}]]", NumericEigenvalues(tr, det), type, nonHyperbolic, boundary,
                $"residual max(|f|, |g|) = {N(residual)}", pointStatus));
        }
        return new(points, notes, status, null, null);
    }

    private static bool Excludes(CertifiedEnclosure? enclosure) => enclosure is not null && (enclosure.Lower > Rational.Zero || enclosure.Upper < Rational.Zero);

    private static Func<double, double, double> Compile(ExpressionNode e, string x, string y)
        => DoubleFunction.TryCompile2(e, x, y, out var f) ? f : static (_, _) => double.NaN;
}
