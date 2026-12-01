using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>A catalogued minimal surface: Weierstrass data in the z-plane, its ends, a base point and a closed form for ∫Φ.</summary>
internal sealed record ClassicalSurface(
    string Name,
    QFrac G,
    QFrac F,
    EndSet Ends,
    Complex Base,
    Complex DefaultSample,
    string ClosedFormText,
    Func<Complex, Complex[]> ClosedForm,
    string Chart,
    Func<Complex, Complex> FromChart,
    bool FiniteTotalCurvature)
{
    internal WeierstrassData Data => new(G, F);
}

internal static class ClassicalCatalog
{
    private static QFrac Z => QFrac.Of(QPoly.X);
    private static QFrac C(long v) => QFrac.Of(Qi.Of(v));
    private static readonly Complex I = Complex.ImaginaryOne;

    internal static readonly string[] Unverified = ["costa", "schwarzp", "schwarz_p", "schwarz-p", "schwarzd", "schwarz_d", "schwarz-d"];

    internal static ClassicalSurface? Find(string name) => name switch
    {
        "catenoid" => new("catenoid", Z, C(1) / Z, new EndSet(QPoly.X, true, [Qi.Zero]), Complex.One, new Complex(1.5, 0.5),
            "F(z) = (−½(1/z + z), (i/2)(z − 1/z), ln z)",
            z => [-0.5 * (1 / z + z), 0.5 * I * (z - 1 / z), Complex.Log(z)], "z", z => z, true),
        "helicoid" => new("helicoid", Z, QFrac.Of(Qi.I) / Z, new EndSet(QPoly.X, true, [Qi.Zero]), Complex.One, new Complex(0.7, 0.9),
            "with z = e^ζ, ζ = u + iv: X = (sinh u sin v, −sinh u cos v, −v), from F(ζ) = (−i cosh ζ, −sinh ζ, iζ)",
            zeta => [-I * Complex.Cosh(zeta), -Complex.Sinh(zeta), I * zeta], "ζ (z = e^ζ)", Complex.Exp, false),
        "enneper" => new("enneper", Z, Z, new EndSet(QPoly.One, true, []), Complex.Zero, new Complex(0.8, 0.6),
            "F(z) = (½(z − z³/3), (i/2)(z + z³/3), z²/2)",
            z => [0.5 * (z - z * z * z / 3), 0.5 * I * (z + z * z * z / 3), z * z / 2], "z", z => z, true),
        "scherk" => new("scherk", Z, C(4) * Z / (C(1) - Z.Power(4)), new EndSet(new QPoly([Qi.Of(-1), Qi.Zero, Qi.Zero, Qi.Zero, Qi.One]), false, [Qi.One, -Qi.One, Qi.I, -Qi.I]),
            Complex.Zero, new Complex(0.3, 0.4),
            "F(z) = (2 arctan z, i ln((1 + z)/(1 − z)), ln((1 + z²)/(1 − z²))), with principal branches for |z| < 1; the graph is x₃ = ln(cos x₂ / cos x₁)",
            z => [2 * Complex.Atan(z), I * Complex.Log((1 + z) / (1 - z)), Complex.Log((1 + z * z) / (1 - z * z))], "z", z => z, true),
        _ => null,
    };
}

internal static partial class MinimalSurfaceOperations
{
    private static SymbolicResult Classical(Expressions.FunctionExpression call)
    {
        var name = Name(call.Arguments[0])?.Replace(" ", "", StringComparison.Ordinal)
            ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Name the surface: catenoid, helicoid, enneper or scherk.");
        if (ClassicalCatalog.Unverified.Contains(name))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.DataUnverified, $"The Weierstrass data of the {(name.StartsWith("costa", StringComparison.Ordinal) ? "Costa surface" : name.Contains('p', StringComparison.Ordinal) ? "Schwarz P surface" : "Schwarz D surface")} involve elliptic functions and constants that this engine has not verified against a primary source, so they are not offered.");
        var surface = ClassicalCatalog.Find(name)
            ?? throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"{name} is not in the catalogue; it has catenoid, helicoid, enneper and scherk.");
        if (call.Arguments.Length > 1 && IsSymbolic(call.Arguments[1]))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.ParameterSweep, "A sweep over a parameter is not evaluated; give one point as a number.");
        var chartPoint = call.Arguments.Length > 1 ? ComplexPoint(call.Arguments[1], "point") : surface.DefaultSample;
        var z = surface.FromChart(chartPoint);
        var data = surface.Data;
        var gate = data.Gate(surface.Ends);
        var notes = GateNotes(data, gate, surface.Ends);
        if (surface.Name == "helicoid")
            notes.Insert(1, "The helicoid's data g = e^ζ, dh = i dζ are transcendental in ζ; the gate runs in the chart z = e^ζ, where g = z and dh = i dz/z. Its total curvature is infinite, because e^ζ has no finite degree.");
        if (data.PoleOnPath(surface.Base, z) is { } pole)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.PathHitsPole, $"The straight path from the base point to the requested point passes through the pole {G(pole)}.");
        var (integral, converged, nodes) = data.Integrate(surface.Base, z);
        if (!converged)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.QuadratureUnconverged, $"The integral of Φ did not settle to a relative 1e-12 within {nodes} nodes.");
        var baseChart = surface.Name == "helicoid" ? Complex.Zero : surface.Base;
        var closedAt = surface.ClosedForm(chartPoint);
        var closedBase = surface.ClosedForm(baseChart);
        var quadrature = integral.Select(c => c.Real).ToArray();
        var closed = closedAt.Zip(closedBase, (a, b) => (a - b).Real).ToArray();
        var difference = quadrature.Zip(closed, (a, b) => Math.Abs(a - b)).Max();
        var scale = Math.Max(1, closed.Max(Math.Abs));
        notes.Insert(0, difference <= 1e-12 * scale
            ? $"The quadrature of Re ∫Φ and the closed form agree to {G(difference)} at {surface.Chart} = {G(chartPoint)}."
            : $"{MinimalSurfaceCodes.ClosedFormMismatch}: the quadrature {Triple(quadrature)} and the closed form {Triple(closed)} differ by {G(difference)} at {surface.Chart} = {G(chartPoint)}, beyond 1e-12.");
        var warnings = PeriodWarnings(data, Complex.One);
        if (warnings.Count > 0)
            notes.Insert(1, $"{MinimalSurfaceCodes.PeriodNonzero}: {string.Join("; ", warnings)}, so X = Re ∫Φ is multivalued on the punctured plane and the closed form uses principal branches.");
        if (surface.Name == "scherk")
        {
            var graph = Math.Log(Math.Cos(closed[1]) / Math.Cos(closed[0]));
            notes.Add($"Scherk's graph: x₃ − ln(cos x₂ / cos x₁) = {G(closed[2] - graph)} at this point.");
        }
        notes.Add($"Closed form: {surface.ClosedFormText}, taken relative to the base point {G(baseChart)} so that X there is 0.");
        return Report(ClassicalName, Vector(Vector(quadrature), Vector(closed)), ApproximationStatus.Numerical, notes);
    }
}
