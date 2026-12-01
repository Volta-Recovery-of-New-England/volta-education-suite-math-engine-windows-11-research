using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// What a phase portrait and a conservation-law graph rest on: the equilibria of a planar polynomial field with their linear type and the separatrices
/// of each saddle, the breaking time of the inviscid Burgers equation, the Riemann problem for a convex flux with the Lax entropy check, and the type
/// of a second-order linear PDE. Solving a PDE is not done here: that needs a PDE solver, which is not registered.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string PhaseName = "phase-portrait-geometry";
    internal const string BreakingName = "burgers-breaking-time";
    internal const string RiemannName = "riemann-problem";
    internal const string PdeTypeName = "pde-type";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> DynamicsCalls =>
    [
        (PhaseName, "The equilibria of a planar polynomial field, each with its linear type, and the separatrices of every saddle: phasegeom(vector(f, g), vector(x, y)) or with a separatrix length as a third argument", (e, _) => Guard(e, PhaseName, "phasegeom", 2, 3, Phase)),
        (BreakingName, "When a smooth solution of u_t + u u_x = 0 first breaks, t* = −1/inf u0′, and where: breaktime(u0, x) or breaktime(u0, x, vector(a, b))", (e, _) => Guard(e, BreakingName, "breaktime", 2, 3, Breaking)),
        (RiemannName, "The entropy solution of the Riemann problem for u_t + f(u)_x = 0 with a convex or concave flux: a shock with its Rankine–Hugoniot speed, or a rarefaction fan: riemann(f, u, uL, uR)", (e, _) => Guard(e, RiemannName, "riemann", 4, 4, Riemann)),
        (PdeTypeName, "The type of A u_xx + B u_xy + C u_yy + … = 0 from B² − 4AC: hyperbolic, parabolic or elliptic, everywhere or region by region: pdetype(A, B, C, vector(x, y)) or at a point with vector(x0, y0) as a fifth argument", (e, _) => Guard(e, PdeTypeName, "pdetype", 4, 5, PdeType)),
    ];

    // ---- phase portraits --------------------------------------------------------------------------------------------------------------------------

    /// <summary>One equilibrium of a planar field: the point, its linear type, whether the type is decided, and the separatrices of a saddle.</summary>
    public sealed record PhaseEquilibrium(double X, double Y, string Type, bool NonHyperbolic, bool Decided, string Status, IReadOnlyList<IReadOnlyList<(double X, double Y)>> Separatrices, string? SeparatrixNote);

    /// <summary>The equilibria and saddle separatrices of a planar polynomial field, as plane data a 2D or 3D page can draw.</summary>
    public sealed record PhasePortraitGeometry(IReadOnlyList<PhaseEquilibrium> Equilibria, string? Unresolved, IReadOnlyList<string> Notes);

    internal static PhasePortraitGeometry PhaseGeometry(ExpressionNode f, ExpressionNode g, string[] names, double length)
    {
        var fp = Poly(f, names, "first component");
        var gp = Poly(g, names, "second component");
        var solve = Solve([fp, gp], 2);
        var notes = new List<string> { SolveNote(solve) };
        if (solve.Empty) return new([], null, notes);
        if (!solve.ZeroDimensional)
            return new([], $"{CrossDimensionalCodes.Unresolved}: the equilibria form a set of dimension {solve.Dimension} (f and g share a factor), so they are a curve of equilibria, every one non-hyperbolic.", notes);
        var fx = fp.Derivative(0); var fy = fp.Derivative(1); var gx = gp.Derivative(0); var gy = gp.Derivative(1);
        var det = fx.Multiply(gy).Subtract(fy.Multiply(gx));
        var trace = fx.Add(gy);
        var disc = trace.Multiply(trace).Subtract(det.Scale(new Rational(4, 1)));
        PolynomialVectorField? field = null;
        if (!PolynomialVectorField.TryParse(names, [ExpressionSourceSerializer.Serialize(fp.ToExpression(names)), ExpressionSourceSerializer.Serialize(gp.ToExpression(names))], out field, out _)) field = null;
        var equilibria = new List<PhaseEquilibrium>();
        foreach (var point in solve.Real)
        {
            var signs = new[] { det, trace, disc }.Select(p => PolySign(p, names, point)).ToArray();
            var decided = signs.All(static s => s is not null);
            var (type, nonHyperbolic) = decided ? EquilibriumAnalysis.Classify(signs[0]!.Value, signs[1]!.Value, signs[2]!.Value) : ("undecided: a sign of the Jacobian's determinant, trace or discriminant could not be certified", false);
            var status = point.AllExact && decided ? "exact" : decided ? "certified" : "unresolved";
            var separatrices = new List<IReadOnlyList<(double X, double Y)>>();
            string? note = null;
            if (decided && signs[0] < 0)
            {
                if (point.ExactPoint is { } exact && field is not null)
                {
                    var where = point.Text;
                    var parts = new List<string>();
                    foreach (var kind in new[] { ManifoldKind.Stable, ManifoldKind.Unstable })
                    {
                        var manifold = InvariantManifolds.OneDimensional(field, exact, kind, length);
                        if (manifold.Branches.IsDefaultOrEmpty) { parts.Add($"{(kind == ManifoldKind.Stable ? "stable" : "unstable")} manifold not grown: {manifold.Detail}"); continue; }
                        separatrices.AddRange(manifold.Branches.Select(static b => (IReadOnlyList<(double X, double Y)>)[.. b.Points.Select(static p => (p[0], p[1]))]));
                        parts.Add(DynamicsVisual.ManifoldNote(manifold, where));
                    }
                    note = string.Join(" ", parts);
                }
                else note = "The separatrices of a saddle at an irrational point are not grown: the manifold integrator starts from an exact equilibrium.";
            }
            equilibria.Add(new(point.Approx[0], point.Approx[1], type, nonHyperbolic, decided, status, separatrices, note));
        }
        return new(equilibria, null, notes);
    }

    /// <summary>The sign of a polynomial at a solution: exact when its value is rational, certified by an enclosure over the box otherwise, null when undecided.</summary>
    private static int? PolySign(ExactPolynomial p, string[] names, RealSolution point)
    {
        if (point.RationalAt(p) is { } exact) return exact.Numerator.Sign;
        var s = Sign(p.ToExpression(names), names, point);
        return s == 0 ? null : s;
    }

    private static string TypeWord(string type, bool nonHyperbolic)
        => nonHyperbolic ? "nonhyperbolic" : type.StartsWith("saddle", StringComparison.Ordinal) ? "saddle"
            : type.StartsWith("undecided", StringComparison.Ordinal) ? "unresolved"
            : type.Split(" (")[0].Replace(" ", "", StringComparison.Ordinal);

    private static SymbolicResult Phase(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 2);
        var components = Items(call.Arguments[0], 2, "field");
        var length = call.Arguments.Length == 3 ? RealNumber(call.Arguments[2], "separatrix length") : 5;
        if (!(length > 0) || length > 1000) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The separatrix length must be positive and at most 1000.");
        var portrait = PhaseGeometry(components[0], components[1], names, length);
        if (portrait.Unresolved is { } u) return Report(PhaseName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [u, .. portrait.Notes]);
        if (portrait.Equilibria.Count == 0) return Report(PhaseName, None, ApproximationStatus.Exact, ["The field has no real equilibria.", .. portrait.Notes]);
        var notes = new List<string?>();
        var statuses = new List<ApproximationStatus>();
        foreach (var e in portrait.Equilibria)
        {
            notes.Add($"({G(e.X)}, {G(e.Y)}): {e.Type}{(e.NonHyperbolic ? $" — {CrossDimensionalCodes.NonHyperbolic}" : "")}, {e.Status}.");
            statuses.Add(e.Status switch { "exact" => ApproximationStatus.Exact, "certified" => ApproximationStatus.Certified, _ => ApproximationStatus.Unverified });
            if (e.SeparatrixNote is { } s) notes.Add(s);
        }
        notes.AddRange(portrait.Notes);
        notes.Add("The equilibria and their linear types are decided exactly or by certified enclosures; separatrices are numerical integrations and say so.");
        var answer = Vector(portrait.Equilibria.Select(e => Vector([Vector([Num(Round12(e.X)), Num(Round12(e.Y))]), Ex.Sym(TypeWord(e.Type, e.NonHyperbolic))])));
        return Report(PhaseName, answer, ApproximationStatuses.Weakest(statuses), notes);
    }

    // ---- Burgers breaking time --------------------------------------------------------------------------------------------------------------------

    internal static Rational[] Univariate1(ExactPolynomial p)
    {
        var coefficients = new Rational[Math.Max(0, p.Degree + 1)];
        for (var i = 0; i < coefficients.Length; i++) coefficients[i] = Rational.Zero;
        foreach (var (m, c) in p.Terms) coefficients[m[0]] = c;
        return Groebner.Univariate.Trim(coefficients);
    }

    private static SymbolicResult Breaking(FunctionExpression call)
    {
        var u0 = call.Arguments[0];
        var x = Variables(call.Arguments[1], 1, "space variable")[0];
        (Rational Lo, Rational Hi)? window = call.Arguments.Length == 3 ? ExactRange(call.Arguments[2], "interval") : null;
        var slope = Partial(u0, x);
        var notes = new List<string?> { $"u0′({x}) = {Show(slope)}. Characteristics x = x0 + u0(x0) t first cross at t* = −1/inf u0′ when u0′ is negative somewhere; if u0′ ≥ 0 everywhere they never cross." };
        if (TryPoly(slope, [x], out var sp))
        {
            var p = Univariate1(sp);
            var (inf, at, exact) = PolynomialInfimum(p, window);
            if (inf is null)
                return Report(BreakingName, Ex.Int(0), ApproximationStatus.Exact,
                    [.. notes, $"u0′ is unbounded below{(window is null ? " on the real line" : "")}, so characteristics cross immediately: t* = 0 and there is no classical solution for any t > 0."]);
            if (inf.Value.Hi >= Rational.Zero && inf.Value.Lo >= Rational.Zero)
                return Report(BreakingName, Ex.Sym("infinity"), ApproximationStatus.Exact, [.. notes, $"inf u0′ = {G(inf.Value.Lo.ToDouble())} ≥ 0, so the characteristics never cross and the solution stays smooth for all t > 0."]);
            if (inf.Value.Hi >= Rational.Zero)
                return Report(BreakingName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [.. notes, $"{CrossDimensionalCodes.Unresolved}: the enclosure of inf u0′ contains 0."]);
            if (exact)
            {
                var t = -Rational.One / inf.Value.Lo;
                var where = at == "every point" ? "u0′ is constant, so every pair of characteristics meets at the same moment" : $"attained at {x} = {at}; the first crossing starts from the characteristic through {x}0 = {at}";
                return Report(BreakingName, Ex.Rat(t), ApproximationStatus.Exact,
                    [.. notes, $"inf u0′ = {inf.Value.Lo}, {where}; t* = {t}."]);
            }
            var lo = -Rational.One / inf.Value.Lo; var hi = -Rational.One / inf.Value.Hi;
            var mid = ((lo + hi) / new Rational(2, 1)).ToDouble();
            return Report(BreakingName, Num(Round12(mid)), ApproximationStatus.Certified,
                [.. notes, $"inf u0′ lies in [{G(inf.Value.Lo.ToDouble())}, {G(inf.Value.Hi.ToDouble())}], from exactly isolated roots of u0″; t* lies in [{G(lo.ToDouble())}, {G(hi.ToDouble())}], near {x}0 = {at}."]);
        }
        if (window is not { } w)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "For an initial profile that is not a polynomial, give the interval to search: breaktime(u0, x, vector(a, b)).");
        if (!DoubleFunction.TryCompileN(slope, [x], out var fn)) throw new CrossDimensionalRefusal(CrossDimensionalCodes.NoExactDerivative, "u0′ could not be evaluated.");
        double a = w.Lo.ToDouble(), b = w.Hi.ToDouble();
        const int samples = 4000;
        var best = double.PositiveInfinity; var bestX = a;
        for (var i = 0; i <= samples; i++)
        {
            var xi = a + (b - a) * i / samples;
            var v = fn([xi]);
            if (double.IsFinite(v) && v < best) { best = v; bestX = xi; }
        }
        var h = (b - a) / samples;
        double l = Math.Max(a, bestX - h), r = Math.Min(b, bestX + h);
        for (var k = 0; k < 80; k++)
        {
            var m1 = l + (r - l) / 3; var m2 = r - (r - l) / 3;
            if (fn([m1]) < fn([m2])) r = m2; else l = m1;
        }
        bestX = (l + r) / 2; best = Math.Min(best, fn([bestX]));
        notes.Add($"{CrossDimensionalCodes.UnreliableSampling}: u0′ is not a polynomial, so its infimum on [{G(a)}, {G(b)}] comes from {samples + 1} samples refined by ternary search; a narrower dip between samples could be missed.");
        if (!(best < 0)) return Report(BreakingName, Ex.Sym("infinity"), ApproximationStatus.Numerical, [.. notes, $"The sampled minimum of u0′ is {G(best)} ≥ 0, so no crossing is seen in the interval."]);
        return Report(BreakingName, Num(Round12(-1 / best)), ApproximationStatus.Numerical, [.. notes, $"min u0′ ≈ {G(best)} at {x} ≈ {G(bestX)}; t* ≈ {G(-1 / best)}."]);
    }

    /// <summary>
    /// The infimum of a univariate polynomial on the line or an interval: null when it is unbounded below; otherwise an enclosure, exact when it is
    /// attained at a rational point. Candidates are the real roots of p′ (isolated exactly) and the interval ends.
    /// </summary>
    private static ((Rational Lo, Rational Hi)? Value, string At, bool Exact) PolynomialInfimum(Rational[] p, (Rational Lo, Rational Hi)? window)
    {
        var degree = Groebner.Univariate.Degree(p);
        if (degree <= 0) return ((p.Length == 0 ? Rational.Zero : p[0], p.Length == 0 ? Rational.Zero : p[0]), "every point", true);
        if (window is null && (degree % 2 == 1 || p[^1] < Rational.Zero)) return (null, "", false);
        var candidates = new List<((Rational Lo, Rational Hi) Value, string At, bool Exact)>();
        if (window is { } w)
        {
            candidates.Add(((Groebner.Univariate.Evaluate(p, w.Lo), Groebner.Univariate.Evaluate(p, w.Lo)), w.Lo.ToString(), true));
            candidates.Add(((Groebner.Univariate.Evaluate(p, w.Hi), Groebner.Univariate.Evaluate(p, w.Hi)), w.Hi.ToString(), true));
        }
        var derivative = Groebner.Univariate.Derivative(p);
        if (Groebner.Univariate.Degree(derivative) >= 1)
        {
            var roots = PolynomialRealRoots.Analyze(Groebner.Univariate.ToSparse(derivative), Groebner.Univariate.Variable, CasResourceProfile.Standard);
            if (!roots.Complete) throw new CrossDimensionalRefusal(CrossDimensionalCodes.DegreeLimit, $"Real root isolation of u0″ did not finish: {roots.IncompleteReason}.");
            foreach (var root in roots.Roots)
            {
                if (root.Rational is { } r)
                {
                    if (window is { } ww && (r < ww.Lo || r > ww.Hi)) continue;
                    var v = Groebner.Univariate.Evaluate(p, r);
                    candidates.Add(((v, v), r.ToString(), true));
                    continue;
                }
                var number = root.Algebraic!;
                for (var k = 0; k < 60 && number.UpperBound - number.LowerBound > new Rational(1, 1_000_000_000_000); k++) number = number.Refined();
                if (window is { } wa && (number.UpperBound < wa.Lo || number.LowerBound > wa.Hi)) continue;
                if (window is { } wb && (number.LowerBound < wb.Lo || number.UpperBound > wb.Hi))
                    throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, "A critical point of u0′ sits at an end of the interval within the isolation width; widen or shift the interval.");
                var e = Groebner.Univariate.Enclose(p, number.LowerBound, number.UpperBound);
                candidates.Add((e, G(((number.LowerBound + number.UpperBound) / new Rational(2, 1)).ToDouble()), false));
            }
        }
        // The smallest candidate by upper bound; it is the infimum when its enclosure does not overlap a smaller-looking rival.
        var best = candidates.MinBy(static c => c.Value.Hi);
        var overlapping = candidates.Where(c => !ReferenceEquals(c.At, best.At) && c.Value.Lo < best.Value.Hi).ToList();
        var lo = overlapping.Aggregate(best.Value.Lo, (m, c) => c.Value.Lo < m ? c.Value.Lo : m);
        return ((lo, best.Value.Hi), best.At, best.Exact && overlapping.Count == 0);
    }

    // ---- Riemann problem --------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Riemann(FunctionExpression call)
    {
        var flux = call.Arguments[0];
        var u = Variables(call.Arguments[1], 1, "state variable")[0];
        var left = ExactNumber(call.Arguments[2], "left state");
        var right = ExactNumber(call.Arguments[3], "right state");
        var extra = Ex.FreeSymbols(flux).Where(s => s != u && s is not ("pi" or "π" or "e")).ToList();
        if (extra.Count > 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The flux depends on {string.Join(", ", extra)} besides {u}.");
        var f1 = Partial(flux, u);
        var f2 = Partial(f1, u);
        var notes = new List<string?> { $"Flux f({u}) = {Show(flux)}, f′ = {Show(f1)}, f″ = {Show(f2)}." };
        if (left == right) return Report(RiemannName, Ex.Rat(left), ApproximationStatus.Exact, [.. notes, "uL = uR, so the solution is the constant state."]);
        var lo = left < right ? left : right; var hi = left < right ? right : left;
        var convex = CertifiedConvex(f2, u, lo, hi);
        notes.Add($"f″ is {(convex ? "positive" : "negative")} on [{lo}, {hi}] (certified by an exact interval enclosure), so the flux is {(convex ? "convex" : "concave")} there.");
        var (shock, speed, cl, cr, exact, lax) = Jump(flux, f1, u, left, right, convex);
        var status = exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical;
        if (shock)
        {
            notes.Add($"Shock: the Rankine–Hugoniot speed is s = (f(uR) − f(uL))/(uR − uL) = {Show(speed)}; u = {left} for x < s t and u = {right} for x > s t.");
            notes.Add(lax ? $"The Lax entropy condition f′(uL) = {Show(cl)} > s > f′(uR) = {Show(cr)} holds, so the shock is admissible." : $"{CrossDimensionalCodes.Inconsistent}: the Lax condition fails although the flux is {(convex ? "convex" : "concave")} and the states order as a shock.");
            return Report(RiemannName, speed, status, notes);
        }
        notes.Add($"Rarefaction: characteristics spread out, so u = {left} for x < f′(uL) t = {Show(cl)} t, u = {right} for x > f′(uR) t = {Show(cr)} t, and in between f′(u) = x/t.");
        if (TryPoly(f1, [u], out var f1p) && f1p.Degree == 1)
        {
            var a = f1p.Terms.First(t => t.Key[0] == 1).Value;
            var b = f1p.ConstantTerm;
            var profile = VariationalAlgebra.Simplify(Ex.Div(Ex.Sub(Ex.Div(Ex.Sym("x"), Ex.Sym("t")), Ex.Rat(b)), Ex.Rat(a)));
            notes.Add($"Inside the fan u(x, t) = {Show(profile)}.");
        }
        notes.Add($"{CrossDimensionalCodes.EntropyViolation}: the shock joining the same states would move at s = {Show(speed)}, but f′(uL) = {Show(cl)} < s < f′(uR) = {Show(cr)}, so characteristics would leave the shock; it is a weak solution that is not the entropy solution.");
        return Report(RiemannName, Vector([cl, cr]), status, notes);
    }

    // ---- PDE type ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult PdeType(FunctionExpression call)
    {
        var names = Variables(call.Arguments[3], 2);
        var a = call.Arguments[0]; var b = call.Arguments[1]; var c = call.Arguments[2];
        var discriminant = VariationalAlgebra.Simplify(Ex.Sub(Ex.Pow(b, 2), Ex.Mul(Ex.Int(4), Ex.Mul(a, c))));
        var notes = new List<string?> { $"Discriminant B² − 4AC = {Show(discriminant)}: hyperbolic where it is positive, parabolic where it is zero, elliptic where it is negative.",
            $"{CrossDimensionalCodes.MissingPdeSolver}: the type is classified here; solving the equation needs a PDE solver, which is not registered." };
        var at = discriminant;
        if (call.Arguments.Length == 5)
        {
            var point = Items(call.Arguments[4], 2, "point");
            at = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(discriminant, names, point));
            notes.Insert(1, $"At ({Show(point[0])}, {Show(point[1])}) the discriminant is {Show(at)}.");
        }
        if (Ex.FreeSymbols(at).Count == 0)
        {
            int? sign = Ex.TryRational(at, out var r) ? r.Numerator.Sign : VariationalAlgebra.DecideZero(at).Value == true ? 0 : NumericalMethods.NumericalOperations.TryConstant(at, out var d) && Math.Abs(d) > 1e-12 ? Math.Sign(d) : null;
            if (sign is null) return Report(PdeTypeName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [.. notes, $"{CrossDimensionalCodes.Unresolved}: the sign of the discriminant was not decided."]);
            var word = sign > 0 ? "hyperbolic" : sign < 0 ? "elliptic" : "parabolic";
            return Report(PdeTypeName, Ex.Sym(word), Ex.TryRational(at, out _) || sign == 0 ? ApproximationStatus.Exact : ApproximationStatus.Numerical, [.. notes]);
        }
        notes.Add("The discriminant depends on the point: the equation is parabolic on its zero set, and wherever it changes sign across that set the equation is of mixed type.");
        return Report(PdeTypeName, discriminant, ApproximationStatus.Exact, notes);
    }
}
