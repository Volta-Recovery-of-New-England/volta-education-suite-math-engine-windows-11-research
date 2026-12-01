using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.MinimalSurfaces;

internal static partial class MinimalSurfaceOperations
{
    internal const int MaximumGaussDegree = 32;

    private static readonly HashSet<string> Transcendental = new(StringComparer.Ordinal) { "exp", "sin", "cos", "tan", "sinh", "cosh", "tanh", "ln", "log", "sqrt", "arctan", "atan" };

    private static SymbolicResult TotalCurvature(FunctionExpression call)
    {
        if (call.Arguments.Length > 1)
        {
            if (Name(call.Arguments[1]) is "classify" or "classification" or "unique" or "uniqueness")
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.ClassificationClaim, "A classification statement (which surfaces have a given total curvature) is not decided here; only the total curvature of the given data is computed.");
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The second argument of totalcurv may only be classify.");
        }
        var node = call.Arguments[0];
        if (node.TraversePreOrder().Any(n => n is FunctionExpression f && Transcendental.Contains(f.Name)))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NoFiniteDegree, "The Gauss map is not a rational function, so it has no finite degree; by Osserman's theorem a complete minimal surface with such a Gauss map (the helicoid's e^ζ, for example) has infinite total curvature.");
        var g = QExpression.Parse(node, "z", "Gauss map g", MaximumGaussDegree);
        var p = g.Num; var q = g.Den;
        var d = g.Degree;
        var (estimate, converged, levels) = DegreeQuadrature(p, q);
        var notes = new List<string>();
        if (!converged)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.QuadratureUnconverged, $"The quadrature of K dA did not settle to a relative 1e-10 after {levels} refinements; its last value was {G(-4 * Math.PI * estimate)}.");
        var agreement = Math.Abs(estimate - d) / Math.Max(1, d);
        notes.Add(agreement <= 1e-8
            ? $"{MinimalSurfaceCodes.FiniteTotalCurvature}: deg g = {d}, so ∫K dA = −4π·{d}; a quadrature of −4|g′|²/(1 + |g|²)² over the sphere gives {G(-4 * Math.PI * estimate)} (degree {G(estimate)})."
            : $"{MinimalSurfaceCodes.QuadratureDegreeMismatch}: deg g = {d} but the quadrature of K dA gives degree {G(estimate)}, a relative difference of {G(agreement)}, beyond 1e-8.");
        notes.Add($"{MinimalSurfaceCodes.CompletenessDeclared}: −4π·deg g is the total curvature when the surface is complete and g extends to the compactified domain; that is assumed, not checked.");
        notes.Add($"g = {g}; the sheet count of g over the sphere is max(deg P, deg Q) = max({(p.IsZero ? 0 : p.Degree)}, {q.Degree}) = {d}.");
        return Report(TotalCurvatureName, d == 0 ? Ex.Int(0) : PiMultiple(new Rational(-4 * d, 1)), agreement <= 1e-8 ? ApproximationStatus.Exact : ApproximationStatus.Numerical, notes);
    }

    /// <summary>
    /// (1/4π)∫∫ 4|P′Q − PQ′|²/(|P|² + |Q|²)² du dv over the plane, split into |z| ≤ 1 and |w| ≤ 1 with w = 1/z (where g = w^{d−deg P}P̃ / w^{d−deg Q}Q̃
    /// with reversed coefficients), each by composite Gauss–Legendre in r and the trapezoid rule in θ, doubled until two levels agree to 1e-10.
    /// </summary>
    internal static (double Degree, bool Converged, int Levels) DegreeQuadrature(QPoly p, QPoly q)
    {
        var d = Math.Max(p.IsZero ? 0 : p.Degree, q.Degree);
        var pw = p.IsZero ? p : p.Reversed(d);
        var qw = q.Reversed(d);
        double previous = double.NaN;
        var levels = 0;
        for (int panels = 4, angles = 64; panels <= 128; panels *= 2, angles *= 2)
        {
            levels++;
            var value = (Disk(p, q, panels, angles) + Disk(pw, qw, panels, angles)) / (4 * Math.PI);
            if (!double.IsNaN(previous) && Math.Abs(value - previous) <= 1e-10 * Math.Max(1, Math.Abs(value))) return (value, true, levels);
            previous = value;
        }
        return (previous, false, levels);
    }

    private static double Disk(QPoly p, QPoly q, int panels, int angles)
    {
        var dp = p.Derivative(); var dq = q.Derivative();
        var (x, w) = Quadrature.Rule(16);
        double total = 0;
        var h = 1.0 / panels;
        var rows = new double[panels * 16];
        Parallel.For(0, panels * 16, index =>
        {
            var panel = index / 16; var k = index % 16;
            var r = (panel + 0.5 * (1 + x[k])) * h;
            double ring = 0;
            for (var j = 0; j < angles; j++)
            {
                var z = Complex.FromPolarCoordinates(r, 2 * Math.PI * j / angles);
                var pz = p.Evaluate(z); var qz = q.Evaluate(z);
                var wr = dp.Evaluate(z) * qz - pz * dq.Evaluate(z);
                var s = pz.Magnitude * pz.Magnitude + qz.Magnitude * qz.Magnitude;
                ring += 4 * wr.Magnitude * wr.Magnitude / (s * s);
            }
            rows[index] = w[k] * 0.5 * h * r * ring * 2 * Math.PI / angles;
        });
        foreach (var v in rows) total += v;
        return total;
    }

    private static SymbolicResult JorgeMeeks(FunctionExpression call)
    {
        int k, r;
        int[] multiplicities;
        string? named = null;
        if (call.Arguments.Length == 1)
        {
            named = Name(call.Arguments[0]);
            (k, r, multiplicities) = named switch
            {
                "costa" => (1, 3, new[] { 1, 1, 1 }),
                "hoffmanmeeks" or "hoffman-meeks" => (2, 3, [1, 1, 1]),
                "chengackstatter" or "chen-gackstatter" => (1, 1, [3]),
                _ => throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "jorgemeeks with one argument takes costa, hoffmanmeeks or chengackstatter; otherwise give the genus k and the number of ends r."),
            };
        }
        else
        {
            k = Integer(call.Arguments[0], "genus k", 0, 1000);
            r = Integer(call.Arguments[1], "number of ends r", 1, 1000);
            if (call.Arguments.Length > 2)
            {
                var items = call.Arguments[2] is FunctionExpression { Name: "vector" or "list" } v ? v.Arguments.ToList() : [call.Arguments[2]];
                if (items.Count != r) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"{items.Count} end multiplicities were given for {r} ends.");
                multiplicities = [.. items.Select((m, j) => Integer(m, $"multiplicity of end {j + 1}", 1, 1000))];
            }
            else multiplicities = [.. Enumerable.Repeat(1, r)];
        }
        var chi = 2 * (1 - k) - r;
        var total = 2 * (chi - multiplicities.Sum());
        var embedded = -4 * (k + r - 1);
        var notes = new List<string>
        {
            total == embedded
                ? $"With every end of multiplicity 1 (embedded ends), ∫K dA = 2π(χ − r) = −4π(k + r − 1) = {total}π."
                : $"∫K dA = 2π(χ − Σd_j) = {total}π, which is below the embedded-ends value −4π(k + r − 1) = {embedded}π by {embedded - total}π.",
            $"χ = 2(1 − k) − r = {chi} for genus {k} with {r} ends; end multiplicities ({string.Join(", ", multiplicities)}).",
            $"{MinimalSurfaceCodes.SourceSecondary}: the Jorge–Meeks formula and Gackstatter's refinement are quoted from Hoffman and Karcher's survey; the original papers were not checked.",
            $"{MinimalSurfaceCodes.CompletenessDeclared}: the surface is assumed complete, of finite total curvature and with the stated end multiplicities.",
        };
        if (named is not null) notes.Add($"Catalogued data for {named}: genus {k}, {r} ends.");
        return Report(JorgeMeeksName, Vector(PiMultiple(new Rational(total, 1)), PiMultiple(new Rational(embedded, 1))), ApproximationStatus.Exact, notes);
    }
}
