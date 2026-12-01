using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Named;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.MinimalSurfaces;

internal static partial class MinimalSurfaceOperations
{
    // ---- Bernstein ---------------------------------------------------------------------------------------------------------------------------------

    private static readonly HashSet<string> NonSmooth = new(StringComparer.Ordinal) { "abs", "sign", "sgn", "floor", "ceil", "ceiling", "round", "max", "min", "heaviside", "piecewise", "frac" };

    /// <summary>The exact partial derivative, refused with this area's code when no exact rule applies.</summary>
    internal static ExpressionNode Partial(ExpressionNode expression, string variable)
    {
        try { return VariationalAlgebra.D(expression, variable); }
        catch (VariationsStop stop) { throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"No exact derivative is available: {stop.Message}."); }
    }

    private static SymbolicResult Bernstein(FunctionExpression call)
    {
        var u = call.Arguments[0];
        if (u is PiecewiseExpression || u.TraversePreOrder().Any(n => n is PiecewiseExpression || n is FunctionExpression f && NonSmooth.Contains(f.Name)))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.WeakSolution, "u uses a function that is not twice differentiable everywhere (abs, sign, max, a piecewise rule and so on); weak and viscosity solutions of the minimal surface equation are not handled.");
        var extra = Ex.FreeSymbols(u).Where(v => v is not ("x" or "y")).ToList();
        if (extra.Count > 0)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.HigherDimension, $"u depends on {string.Join(", ", extra)} as well as x and y; minimal graphs over higher-dimensional domains (where Bernstein's theorem holds only up to dimension 7) are not handled.");
        var domain = call.Arguments.Length > 1 ? call.Arguments[1] : null;
        var entire = domain is not null && Name(domain) is "r2" or "plane" or "entire" or "all";
        Func<double, double, bool> inside = domain is null || entire ? (_, _) => true : CompileDomain(domain);
        var ux = Partial(u, "x"); var uy = Partial(u, "y");
        var uxx = Partial(ux, "x"); var uxy = Partial(ux, "y"); var uyy = Partial(uy, "y");
        var one = Ex.Int(1);
        var residual = Ex.Add(Ex.Sub(Ex.Mul(Ex.Add(one, Ex.Pow(uy, 2)), uxx), Ex.Mul(Ex.Mul(Ex.Int(2), Ex.Mul(ux, uy)), uxy)), Ex.Mul(Ex.Add(one, Ex.Pow(ux, 2)), uyy));
        var decision = VariationalAlgebra.DecideZero(residual);
        var affine = new[] { uxx, uxy, uyy }.All(d => VariationalAlgebra.IsIdenticallyZero(d) == true);
        var notes = new List<string>();
        var status = ApproximationStatus.Exact;
        bool zero;
        var where = domain is null ? "with no domain stated" : entire ? "on the whole plane" : $"on {ReadableMathFormatter.Format(domain)}";
        if (decision.Value is { } exact)
        {
            zero = exact;
            notes.Add(exact
                ? "The residual (1 + u_y²)u_xx − 2u_x u_y u_xy + (1 + u_x²)u_yy simplifies exactly to 0."
                : "The residual (1 + u_y²)u_xx − 2u_x u_y u_xy + (1 + u_x²)u_yy is decided exactly to be nonzero.");
        }
        else
        {
            var (maximum, count, scale) = SampleResidual(residual, u, inside);
            if (count == 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "u could not be evaluated at any sample point of [−2, 2]² inside the domain, so the residual was not checked.");
            zero = maximum <= 1e-9 * scale;
            status = ApproximationStatus.Numerical;
            notes.Add($"The residual was not decided symbolically; at {count} sample points of [−2, 2]² {where} its largest size is {G(maximum)} (scale {G(scale)}), {(zero ? "within" : "beyond")} a relative 1e-9.");
        }
        ExpressionNode answer;
        if (!zero)
        {
            notes.Insert(0, $"{MinimalSurfaceCodes.NotASolution}: u does not satisfy the minimal surface equation, so its graph is not a minimal surface.");
            answer = Ex.Sym("false");
        }
        else if (affine)
        {
            notes.Insert(0, $"{MinimalSurfaceCodes.BernsteinPlane}: u is affine, so its graph is a plane, which is the only kind of entire minimal graph by Bernstein's theorem.");
            answer = Ex.Sym("true");
        }
        else if (entire)
        {
            notes.Insert(0, $"{MinimalSurfaceCodes.InputContradiction}: u solves the minimal surface equation but is not affine, so by Bernstein's theorem it cannot be a solution on the whole plane; the stated domain R² contradicts the formula (it must be undefined or fail to be smooth somewhere).");
            answer = Ex.Sym("false");
        }
        else
        {
            notes.Insert(0, $"{MinimalSurfaceCodes.DomainNotEntire}: u is a non-affine solution of the minimal surface equation {where}; by Bernstein's theorem its domain cannot be the whole plane.");
            answer = Ex.Sym("true");
        }
        notes.Add($"u_x = {ReadableMathFormatter.Format(ux)}, u_y = {ReadableMathFormatter.Format(uy)}.");
        return Report(BernsteinName, answer, status, notes);
    }

    private static (double Maximum, int Count, double Scale) SampleResidual(ExpressionNode residual, ExpressionNode u, Func<double, double, bool> inside)
    {
        if (!DoubleFunction.TryCompileN(residual, ["x", "y"], out var r) || !DoubleFunction.TryCompileN(u, ["x", "y"], out var value))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The residual could not be compiled for sampling.");
        double maximum = 0, scale = 1; var count = 0;
        for (var i = 0; i <= 40; i++)
            for (var j = 0; j <= 40; j++)
            {
                double x = -2 + 0.1 * i + 0.0123, y = -2 + 0.1 * j + 0.0071;
                if (!inside(x, y)) continue;
                var v = value([x, y]); var res = r([x, y]);
                if (!double.IsFinite(v) || !double.IsFinite(res)) continue;
                count++;
                maximum = Math.Max(maximum, Math.Abs(res));
                scale = Math.Max(scale, Math.Abs(v));
            }
        return (maximum, count, scale);
    }

    /// <summary>A domain given as inequalities in x and y (joined by and), compiled to a test.</summary>
    internal static Func<double, double, bool> CompileDomain(ExpressionNode node)
    {
        var tests = new List<Func<double[], bool>>();
        void Add(ExpressionNode n)
        {
            switch (n)
            {
                case FunctionExpression { Name: "and" } f: foreach (var a in f.Arguments) Add(a); return;
                case CompositeExpression c: foreach (var a in c.Members) Add(a); return;
                case BinaryExpression { Operator: "and" or "&&" or "∧" } b: Add(b.Left); Add(b.Right); return;
                case BinaryExpression { Operator: "<" or ">" or "<=" or ">=" or "≤" or "≥" } b:
                    if (b.Left is BinaryExpression { Operator: "<" or ">" or "<=" or ">=" or "≤" or "≥" } chained)
                    {
                        Add(chained);
                        Add(new BinaryExpression(b.Operator, chained.Right, b.Right));
                        return;
                    }
                    var difference = Ex.Sub(b.Left, b.Right);
                    if (Ex.FreeSymbols(difference).Any(v => v is not ("x" or "y")) || !DoubleFunction.TryCompileN(difference, ["x", "y"], out var f2))
                        throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The domain must be inequalities in x and y, such as x > 0 or x^2 + y^2 < 1.");
                    var op = b.Operator;
                    tests.Add(p => { var d = f2(p); return op is "<" ? d < 0 : op is ">" ? d > 0 : op is "<=" or "≤" ? d <= 0 : d >= 0; });
                    return;
                default:
                    throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The domain must be R2 or inequalities in x and y, such as x > 0 or x^2 + y^2 < 1.");
            }
        }
        Add(node);
        return (x, y) => tests.All(t => t([x, y]));
    }

    // ---- Delaunay surfaces -------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Delaunay(FunctionExpression call)
    {
        if (IsSymbolic(call.Arguments[0]))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NonRevolutionCmc, "A mean curvature that varies, or a constant-mean-curvature surface that is not a surface of revolution, is not handled; delaunay takes numbers H and c.");
        var h = Real(call.Arguments[0], "mean curvature H");
        var c = Real(call.Arguments[1], "first integral c");
        if (h < 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Take H ≥ 0; the sign of H only reverses the normal.");
        var notes = new List<string>();
        var first = $"The profile r(x) satisfies r cos α − H r² = c, where α is the angle of the profile with the axis.";
        if (h == 0)
        {
            if (c == 0)
            {
                notes.Add("H = 0 and c = 0: the profile is the axis itself or a line perpendicular to it, so the surface is a plane.");
                notes.Add(first);
                return Report(DelaunayName, Ex.Sym("plane"), ApproximationStatus.Exact, notes);
            }
            var neck = Math.Abs(c);
            notes.Add($"H = 0: the surface is the catenoid r = {G(neck)} cosh(x/{G(neck)}), with neck radius |c| = {G(neck)}.");
            notes.Add(first);
            return Report(DelaunayName, Vector(Ex.Sym("catenoid"), Num(neck)), ApproximationStatus.Numerical, notes);
        }
        var disc = 1 - 4 * h * c;
        if (c == 0)
        {
            notes.Add($"c = 0: the profile is a circle through the axis, so the surface is the sphere of radius 1/H = {G(1 / h)}.");
            notes.Add(first);
            return Report(DelaunayName, Vector(Ex.Sym("sphere"), RadiusNode(h, 1)), ApproximationStatus.Exact, notes);
        }
        if (disc < 0)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NoRealProfile, $"4Hc = {G(4 * h * c)} > 1, so H r² − r + c = 0 has no real root and no profile reaches cos α = 1; there is no surface for these values.");
        if (disc == 0)
        {
            notes.Add($"4Hc = 1: the profile is the line r = 1/(2H) = {G(0.5 / h)}, so the surface is the cylinder.");
            notes.Add(first);
            return Report(DelaunayName, Vector(Ex.Sym("cylinder"), RadiusNode(h, 2)), ApproximationStatus.Exact, notes);
        }
        var s = Math.Sqrt(disc);
        var outer = (1 + s) / (2 * h);
        var nodoid = c < 0;
        var inner = nodoid ? (s - 1) / (2 * h) : (1 - s) / (2 * h);
        var ode = DelaunayProfile.Integrate(h, c);
        var quadrature = DelaunayProfile.QuadraturePeriod(h, c);
        notes.Add(nodoid
            ? $"c < 0: the surface is a nodoid; the profile loops (α passes through −π at r = {G(inner)}), so it is not a graph over the axis."
            : $"0 < 4Hc < 1: the surface is an unduloid, with radius between {G(inner)} and {G(outer)}.");
        if (nodoid) notes.Add($"{MinimalSurfaceCodes.ProfileNotGraph}: the nodoid profile turns back along the axis, so x is not a function of r or r of x.");
        if (!ode.Closed)
            notes.Add($"{MinimalSurfaceCodes.IntegrationDrift}: {ode.Problem}");
        double? ellipse = null;
        if (!nodoid)
        {
            var e = EllipticIntegrals.E(new System.Numerics.Complex(disc, 0));
            ellipse = 4 * (0.5 / h) * e.Value.Real;
        }
        var reference = ellipse ?? quadrature;
        var routes = $"Period along the axis: integrating the profile ODE r′ = sin α, x′ = cos α, α′ = cos α / r − 2H gives {G(ode.Period)}; 2∫ q/√(1 − q²) dr over [{G(inner)}, {G(outer)}] with q = (c + H r²)/r gives {G(quadrature)}"
            + (ellipse is { } el ? $"; the rolling ellipse with semi-major axis 1/(2H) and eccentricity² 1 − 4Hc gives 4·(1/(2H))·E(1 − 4Hc) = {G(el)}." : ".");
        notes.Add(routes);
        var odeGap = Math.Abs(ode.Period - reference) / reference;
        var quadGap = Math.Abs(quadrature - reference) / reference;
        if (odeGap > 1e-9 || quadGap > 1e-10)
            notes.Add($"{MinimalSurfaceCodes.IntegrationDrift}: the routes differ by {G(odeGap)} (ODE) and {G(quadGap)} (quadrature) relatively, beyond 1e-9 and 1e-10.");
        else notes.Add($"The routes agree to {G(Math.Max(odeGap, quadGap))} relatively; the first integral drifted by at most {G(ode.Drift)} along the ODE.");
        notes.Add(first);
        return Report(DelaunayName, Vector(Ex.Sym(nodoid ? "nodoid" : "unduloid"), Num(inner), Num(outer), Num(reference)), ApproximationStatus.Numerical, notes);
    }

    private static ExpressionNode RadiusNode(double h, int k)
    {
        var exact = Quadrature.NearestRational(h, 1000);
        return (double)exact.Numerator / (double)exact.Denominator == h ? Ex.Rat(new Rational(exact.Denominator, exact.Numerator * k)) : Num(1 / (k * h));
    }

    // ---- Morse index ------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Index(FunctionExpression call)
    {
        var name = Name(call.Arguments[0])?.Replace("-", "", StringComparison.Ordinal).Replace("_", "", StringComparison.Ordinal)
            ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Name the surface, such as catenoid or noid.");
        int? Argument(int i, string what, int min, int max) => call.Arguments.Length > i ? Integer(call.Arguments[i], what, min, max) : null;
        var notes = new List<string>();
        switch (name)
        {
            case "jacobi" or "jacobioperator":
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.JacobiOperator, "The spectrum of the Jacobi operator Δ + |A|² is not computed; only cited indices and the degree bound are offered.");
            case "helicoid":
                notes.Add($"{MinimalSurfaceCodes.IndexInfinite}: the helicoid has infinite total curvature, and by Fischer-Colbrie's theorem a complete minimal surface has finite index only if its total curvature is finite.");
                return Report(IndexName, Ex.Sym("infinity"), ApproximationStatus.Exact, notes);
            case "genus0" or "genuszero":
            {
                var d = Argument(1, "Gauss map degree d", 1, 1000)
                    ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "minindex(genus0, d) needs the degree d of the Gauss map.");
                if (call.Arguments.Length > 2)
                {
                    notes.Add($"{MinimalSurfaceCodes.IndexCited}: index = 2d − 1 = {2 * d - 1} under the stated hypothesis (Montiel and Ros: genus zero with every branch value of the Gauss map on a great circle).");
                    notes.Add($"{MinimalSurfaceCodes.HypothesisDeclared}: the hypothesis {ReadableMathFormatter.Format(call.Arguments[2])} was taken as given.");
                    return Report(IndexName, Ex.Int(2 * d - 1), ApproximationStatus.Exact, notes);
                }
                notes.Add($"{MinimalSurfaceCodes.IndexBound}: for genus zero with a Gauss map of degree d the index is at most 2d − 1 = {2 * d - 1} (Montiel and Ros), with equality when every branch value lies on a great circle.");
                return Report(IndexName, Vector(Ex.Sym("bound"), Ex.Int(2 * d - 1)), ApproximationStatus.Exact, notes);
            }
            case "gaussdegreeone" or "degreeone" or "sphere":
                notes.Add($"{MinimalSurfaceCodes.IndexCited}: with a Gauss map of degree 1 the index is the number of eigenvalues ℓ(ℓ + 1) < 2 of the round sphere's Laplacian, ℓ = 0 only, so 1; the eigenvalue 2 (ℓ = 1) gives nullity 3.");
                return Report(IndexName, Vector(Ex.Int(1), Ex.Int(3)), ApproximationStatus.Exact, notes);
        }
        int index; string source;
        switch (name)
        {
            case "plane": index = 0; source = "the plane is stable (do Carmo and Peng; Fischer-Colbrie and Schoen)"; break;
            case "catenoid": index = 1; source = "Fischer-Colbrie; Tysk"; break;
            case "enneper": index = 1; source = "Fischer-Colbrie"; break;
            case "chengackstatter": index = 3; source = "Montiel and Ros"; break;
            case "noid" or "jorgemeeks":
            {
                var n = Argument(1, "number of ends n", 2, 1000)
                    ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "minindex(noid, n) needs the number of ends n.");
                index = 2 * n - 3; source = $"Montiel and Ros, for the Jorge–Meeks {n}-noid"; break;
            }
            case "hoffmanmeeks" or "costahoffmanmeeks":
            {
                var k = Argument(1, "index k of M_k", 1, 100000)
                    ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "minindex(hoffmanmeeks, k) needs k, where M_k has genus k − 1, three ends and a Gauss map of degree k + 1.");
                if (k < 2 || k > 38)
                    throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.OutsideCitedRange, $"The index 2k + 1 of the Hoffman–Meeks surface M_k (genus k − 1, three ends) is cited for 2 ≤ k ≤ 38 only (Nayatani); k = {k} is outside that range.");
                index = 2 * k + 1; source = $"Nayatani, for the Hoffman–Meeks surface M_{k} of genus {k - 1} with three ends"; break;
            }
            case "costa": index = 5; source = "Nayatani (the Costa surface is the Hoffman–Meeks surface M_2)"; break;
            default:
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.IndexUnknown, $"No index is catalogued for {name}; the catalogue has plane, catenoid, enneper, noid, chengackstatter, costa, hoffmanmeeks, helicoid, genus0 and gaussdegreeone.");
        }
        notes.Add($"{MinimalSurfaceCodes.IndexCited}: index {index}, cited from {source}.");
        notes.Add($"{MinimalSurfaceCodes.SourceSecondary}: the value is quoted as attributed in Hoffman and Karcher's survey; the original papers were not checked and the index was not computed here.");
        return Report(IndexName, Ex.Int(index), ApproximationStatus.Exact, notes);
    }
}

/// <summary>The meridian of a Delaunay surface, integrated by arclength from the widest point through one full period.</summary>
internal static class DelaunayProfile
{
    internal sealed record Result(double Period, bool Closed, string? Problem, double Drift, List<double[]> Samples);

    private static double[] Rhs(double h, double[] y) => [Math.Cos(y[2]), Math.Sin(y[2]), Math.Cos(y[2]) / y[1] - 2 * h];

    /// <summary>
    /// Dormand–Prince 5(4) with relative tolerance 1e-12 and absolute 1e-13 for (x, r, α), from r = r₊, α = 0 until r is next at a maximum (sin α turns
    /// from positive to negative), which is located by bisection on the step. Samples are (s, x, r, α) after every accepted step.
    /// </summary>
    internal static Result Integrate(double h, double c)
    {
        var s = Math.Sqrt(1 - 4 * h * c);
        var outer = (1 + s) / (2 * h);
        double[] y = [0, outer, 0];
        double t = 0, step = 1e-3 / h;
        var samples = new List<double[]> { new[] { 0, y[0], y[1], y[2] } };
        var cap = 200 / h;
        double drift = 0;
        var wasPositive = false;
        while (t < cap)
        {
            var (next, error) = Step(h, y, step);
            var scale = 0.0;
            for (var i = 0; i < 3; i++) scale = Math.Max(scale, Math.Abs(error[i]) / (1e-13 + 1e-12 * Math.Max(Math.Abs(y[i]), Math.Abs(next[i]))));
            if (scale > 1 || next[1] <= 0)
            {
                step *= Math.Max(0.1, 0.9 * Math.Pow(Math.Max(scale, 1e-10), -0.2));
                if (step < 1e-14 / h) return new(double.NaN, false, "the step size collapsed before the profile closed (the radius approached the axis).", drift, samples);
                continue;
            }
            var sinBefore = Math.Sin(y[2]); var sinAfter = Math.Sin(next[2]);
            if (sinBefore > 0) wasPositive = true;
            if (wasPositive && sinBefore > 0 && sinAfter <= 0)
            {
                // Bisect on the step length for sin α = 0.
                double lo = 0, hi = step;
                var end = next;
                for (var k = 0; k < 100; k++)
                {
                    var mid = 0.5 * (lo + hi);
                    var (trial, _) = Step(h, y, mid);
                    if (Math.Sin(trial[2]) > 0) lo = mid; else { hi = mid; end = trial; }
                }
                t += hi;
                samples.Add([t, end[0], end[1], end[2]]);
                drift = Math.Max(drift, Math.Abs(end[1] * Math.Cos(end[2]) - h * end[1] * end[1] - c));
                var radiusGap = Math.Abs(end[1] - outer) / outer;
                var turns = end[2] / (2 * Math.PI);
                var angleGap = Math.Abs(turns - Math.Round(turns));
                if (radiusGap > 1e-9 || angleGap > 1e-9 || drift > 1e-9)
                    return new(end[0], false, $"after one period r returned to {G(end[1])} (r₊ = {G(outer)}), α to {G(end[2])} and the first integral drifted by {G(drift)}, beyond 1e-9.", drift, samples);
                return new(end[0], true, null, drift, samples);
            }
            t += step; y = next;
            samples.Add([t, y[0], y[1], y[2]]);
            drift = Math.Max(drift, Math.Abs(y[1] * Math.Cos(y[2]) - h * y[1] * y[1] - c));
            step *= Math.Min(5, 0.9 * Math.Pow(Math.Max(scale, 1e-10), -0.2));
        }
        return new(double.NaN, false, $"the profile did not return to its widest point within arclength 200/H = {G(cap)}.", drift, samples);
    }

    private static string G(double v) => MinimalSurfaceOperations.G(v);

    private static readonly double[][] A =
    [
        [],
        [1.0 / 5],
        [3.0 / 40, 9.0 / 40],
        [44.0 / 45, -56.0 / 15, 32.0 / 9],
        [19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729],
        [9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656],
        [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84],
    ];
    private static readonly double[] B5 = [35.0 / 384, 0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84, 0];
    private static readonly double[] B4 = [5179.0 / 57600, 0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100, 1.0 / 40];

    private static (double[] Next, double[] Error) Step(double h, double[] y, double dt)
    {
        var k = new double[7][];
        for (var i = 0; i < 7; i++)
        {
            var yi = (double[])y.Clone();
            for (var j = 0; j < i; j++) for (var m = 0; m < 3; m++) yi[m] += dt * A[i][j] * k[j][m];
            k[i] = Rhs(h, yi);
        }
        var next = new double[3]; var error = new double[3];
        for (var m = 0; m < 3; m++)
        {
            double a = 0, b = 0;
            for (var i = 0; i < 7; i++) { a += B5[i] * k[i][m]; b += B4[i] * k[i][m]; }
            next[m] = y[m] + dt * a;
            error[m] = dt * (a - b);
        }
        return (next, error);
    }

    /// <summary>
    /// 2∫ q/√(1 − q²) dr over the radius range, q = (c + H r²)/r. With 1 − q² = H²(r − a₁)(r − a₂)(r − b₁)(r − b₂)/r² (a the roots of H r² − r + c, b those of
    /// H r² + r + c) and r = mid + half·sin φ, the two factors vanishing at the ends become half²cos²φ and cancel against dr, leaving the smooth integrand
    /// (c + H r²)/(H√((r − o₁)(r − o₂))) with o₁, o₂ the two remaining roots.
    /// </summary>
    internal static double QuadraturePeriod(double h, double c)
    {
        var s = Math.Sqrt(1 - 4 * h * c);
        double a1 = (1 - s) / (2 * h), a2 = (1 + s) / (2 * h), b1 = (-1 - s) / (2 * h), b2 = (-1 + s) / (2 * h);
        var nodoid = c < 0;
        var outer = a2;
        var inner = nodoid ? b2 : a1;
        double o1 = nodoid ? a1 : b1, o2 = nodoid ? b1 : b2;
        var mid = 0.5 * (outer + inner); var half = 0.5 * (outer - inner);
        double F(double phi)
        {
            var r = mid + half * Math.Sin(phi);
            return (c + h * r * r) / (h * Math.Sqrt((r - o1) * (r - o2)));
        }
        double previous = double.NaN;
        for (var panels = 8; panels <= 4096; panels *= 2)
        {
            var value = 2 * Quadrature.Integrate(F, -Math.PI / 2, Math.PI / 2, panels, 20);
            if (!double.IsNaN(previous) && Math.Abs(value - previous) <= 1e-13 * Math.Abs(value)) return value;
            previous = value;
        }
        return previous;
    }

    /// <summary>The area 2π∫ r ds of one period, as 4π∫ r²/(H√((r − o₁)(r − o₂))) dφ with the substitution of <see cref="QuadraturePeriod"/>.</summary>
    internal static double QuadratureArea(double h, double c)
    {
        var s = Math.Sqrt(1 - 4 * h * c);
        double a1 = (1 - s) / (2 * h), a2 = (1 + s) / (2 * h), b1 = (-1 - s) / (2 * h), b2 = (-1 + s) / (2 * h);
        var nodoid = c < 0;
        var inner = nodoid ? b2 : a1;
        double o1 = nodoid ? a1 : b1, o2 = nodoid ? b1 : b2;
        var mid = 0.5 * (a2 + inner); var half = 0.5 * (a2 - inner);
        double F(double phi) { var r = mid + half * Math.Sin(phi); return r * r / (h * Math.Sqrt((r - o1) * (r - o2))); }
        double previous = double.NaN;
        for (var panels = 8; panels <= 4096; panels *= 2)
        {
            var value = 4 * Math.PI * Quadrature.Integrate(F, -Math.PI / 2, Math.PI / 2, panels, 20);
            if (!double.IsNaN(previous) && Math.Abs(value - previous) <= 1e-13 * Math.Abs(value)) return value;
            previous = value;
        }
        return previous;
    }

    /// <summary>(x, r, α) at arclength s from the stored steps: cubic Hermite in x and r (with x′ = cos α, r′ = sin α), linear in α.</summary>
    internal static (double X, double R, double A) Interpolate(List<double[]> samples, double s)
    {
        int lo = 0, hi = samples.Count - 1;
        if (s <= samples[0][0]) return (samples[0][1], samples[0][2], samples[0][3]);
        if (s >= samples[hi][0]) return (samples[hi][1], samples[hi][2], samples[hi][3]);
        while (hi - lo > 1) { var mid = (lo + hi) / 2; if (samples[mid][0] <= s) lo = mid; else hi = mid; }
        var p = samples[lo]; var q = samples[hi];
        var d = q[0] - p[0];
        var u = (s - p[0]) / d;
        double H00 = 2 * u * u * u - 3 * u * u + 1, H10 = u * u * u - 2 * u * u + u, H01 = -2 * u * u * u + 3 * u * u, H11 = u * u * u - u * u;
        var x = H00 * p[1] + H10 * d * Math.Cos(p[3]) + H01 * q[1] + H11 * d * Math.Cos(q[3]);
        var r = H00 * p[2] + H10 * d * Math.Sin(p[3]) + H01 * q[2] + H11 * d * Math.Sin(q[3]);
        return (x, r, p[3] + u * (q[3] - p[3]));
    }
}
