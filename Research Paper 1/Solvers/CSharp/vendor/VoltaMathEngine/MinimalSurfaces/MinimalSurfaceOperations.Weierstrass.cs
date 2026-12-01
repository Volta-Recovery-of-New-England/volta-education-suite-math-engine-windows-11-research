using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.MinimalSurfaces;

internal static partial class MinimalSurfaceOperations
{
    internal const int MaximumAngles = 64;

    private static WeierstrassData ReadData(ExpressionNode g, ExpressionNode f)
        => new(QExpression.Parse(g, "z", "Gauss map g"), QExpression.Parse(f, "z", "height differential dh = f dz"));

    private static SymbolicResult Gate(FunctionExpression call)
    {
        var data = ReadData(call.Arguments[0], call.Arguments[1]);
        var ends = EndReader.Read(call.Arguments.Length > 2 ? call.Arguments[2] : null, "z");
        var gate = data.Gate(ends);
        var notes = GateNotes(data, gate, ends);
        var answer = gate.Status == MinimalSurfaceCodes.NotConformal
            ? gate.SumOfSquares.ToExpression("z")
            : Vector(data.PhiExpression(0), data.PhiExpression(1), data.PhiExpression(2));
        return Report(GateName, answer, ApproximationStatus.Exact, notes);
    }

    internal static List<string> GateNotes(WeierstrassData data, WeierstrassGate gate, EndSet ends)
    {
        var notes = new List<string>();
        switch (gate.Status)
        {
            case MinimalSurfaceCodes.Minimal:
                notes.Add($"{MinimalSurfaceCodes.Minimal}: Σφₖ² ≡ 0 exactly, Φ is holomorphic away from the ends, and the metric does not vanish there, so the data give a regular minimal surface.");
                break;
            case MinimalSurfaceCodes.NotConformal:
                notes.Add($"{MinimalSurfaceCodes.NotConformal}: Σφₖ² = {gate.SumOfSquares}, which is not identically zero, so the map is not conformal and the surface is not minimal.");
                break;
            case MinimalSurfaceCodes.Irregular:
                var where = new List<string>();
                if (gate.IrregularPoints.Degree >= 1) where.Add(DescribeRoots(gate.IrregularPoints));
                if (gate.IrregularAtInfinity) where.Add("∞");
                notes.Add($"{MinimalSurfaceCodes.Irregular}: ord(dh) ≠ |ord(g)| at {string.Join(" and ", where)}, which {(where.Count == 1 && gate.IrregularPoints.Degree <= 1 ? "is" : "are")} not declared as ends; Φ has a pole or the metric vanishes there.");
                break;
            case MinimalSurfaceCodes.DeclaredEndRegular:
                var regular = new List<string>();
                if (gate.RegularDeclaredEnds.Degree >= 1) regular.Add(DescribeRoots(gate.RegularDeclaredEnds));
                if (gate.InfinityDeclaredButRegular) regular.Add("∞");
                notes.Add($"{MinimalSurfaceCodes.DeclaredEndRegular}: {string.Join(" and ", regular)} {(regular.Count == 1 && gate.RegularDeclaredEnds.Degree <= 1 ? "was" : "were")} declared as an end, but Φ has no pole there.");
                break;
            case MinimalSurfaceCodes.DegeneratePlane:
                notes.Add($"{MinimalSurfaceCodes.DegeneratePlane}: g is constant, so the Gauss map is constant and the surface lies in a plane.");
                break;
        }
        notes.Add($"g = {data.G}, f = {data.F}; Φ = ({data.Phi[0]}, {data.Phi[1]}, {data.Phi[2]}) dz.");
        notes.Add($"Ends declared: {ends.Describe()}. Finite poles of Φ: {(gate.PoleLocus.Degree < 1 ? "none" : DescribeRoots(gate.PoleLocus))}.");
        return notes;
    }

    /// <summary>The roots of a polynomial: exact when it is linear or every root is a Gaussian rational, otherwise numerical.</summary>
    internal static string DescribeRoots(QPoly p)
    {
        var sf = p.SquareFree();
        if (sf.Degree == 1) return $"z = {-(sf[0] / sf[1])}";
        var roots = sf.Roots();
        var exact = roots.Select(r => Quadrature.Nearest(r, 64)).ToList();
        if (exact.All(e => sf.Evaluate(e).IsZero) && exact.Distinct().Count() == sf.Degree) return "z = " + string.Join(", ", exact);
        return $"the roots of {sf} (numerically {string.Join(", ", roots.Select(G))})";
    }

    private static SymbolicResult PhiSquare(FunctionExpression call)
    {
        var phi = call.Arguments.Select((a, k) => QExpression.Parse(a, "z", $"φ{k + 1}")).ToArray();
        var s = phi[0] * phi[0] + phi[1] * phi[1] + phi[2] * phi[2];
        var notes = new List<string>
        {
            s.IsZero
                ? $"{MinimalSurfaceCodes.Minimal}: φ₁² + φ₂² + φ₃² ≡ 0 exactly, so Re ∫Φ is a conformal harmonic map, hence minimal wherever Φ is holomorphic and nonzero."
                : $"{MinimalSurfaceCodes.NotConformal}: φ₁² + φ₂² + φ₃² = {s}, which is not identically zero, so the map is not conformal.",
        };
        return Report(PhiSquareName, s.ToExpression("z"), ApproximationStatus.Exact, notes);
    }

    private static (Complex Base, string Note) DefaultBase(WeierstrassData data, FunctionExpression call, int index)
    {
        if (call.Arguments.Length > index) return (ComplexPoint(call.Arguments[index], "base point z0"), "");
        var poles = data.Poles().Select(p => p.Point).ToList();
        foreach (var candidate in new[] { Complex.Zero, Complex.One, new Complex(0.5, 0.5) })
            if (poles.All(p => (p - candidate).Magnitude > 1e-9)) return (candidate, $"The base point z0 = {G(candidate)} was used, so X(z0) = 0.");
        throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Give a base point z0 that is not a pole of Φ.");
    }

    private static (Complex[] F, Complex Base, List<string> Notes) Integral(WeierstrassData data, Complex z, FunctionExpression call, int baseIndex)
    {
        var (z0, baseNote) = DefaultBase(data, call, baseIndex);
        if (data.PoleOnPath(z0, z) is { } pole)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.PathHitsPole, $"The straight path from {G(z0)} to {G(z)} passes through the pole {G(pole)} of Φ; choose another base point or end point.");
        var (value, converged, nodes) = data.Integrate(z0, z);
        if (!converged)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.QuadratureUnconverged, $"The integral of Φ from {G(z0)} to {G(z)} did not settle to a relative 1e-12 within {nodes} Gauss–Legendre nodes; the path passes close to a pole.");
        return (value, z0, [baseNote]);
    }

    private static List<string> PeriodWarnings(WeierstrassData data, Complex angle)
    {
        var notes = new List<string>();
        foreach (var (point, exact) in data.Poles())
        {
            var (res, _) = data.Residues(point, exact);
            var period = res.Select(r => (angle * 2 * Math.PI * Complex.ImaginaryOne * r).Real).ToArray();
            if (period.Any(p => Math.Abs(p) > 1e-10))
                notes.Add($"around the pole {G(point)} the period is {Triple(period)}");
        }
        return notes;
    }

    private static SymbolicResult Point(FunctionExpression call)
    {
        var data = ReadData(call.Arguments[0], call.Arguments[1]);
        var gate = data.Gate(EndSet.None);
        if (gate.Status == MinimalSurfaceCodes.NotConformal)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NotConformal, $"Σφₖ² = {gate.SumOfSquares} is not identically zero, so Re ∫Φ is not a minimal surface.");
        var z = ComplexPoint(call.Arguments[2], "point z");
        var (f, z0, notes) = Integral(data, z, call, 3);
        var x = f.Select(c => c.Real).ToArray();
        var conjugate = f.Select(c => c.Imaginary).ToArray();
        var normal = WeierstrassData.Normal(data.GaussAt(z));
        var density = data.AreaDensity(z);
        var warnings = PeriodWarnings(data, Complex.One);
        if (warnings.Count > 0)
            notes.Insert(0, $"{MinimalSurfaceCodes.PeriodNonzero}: {string.Join("; ", warnings)}, so X depends on the path; this value is for the straight segment from z0.");
        var branched = data.Gate(new EndSet(data.PoleLocus, true, []));
        if (branched.Status == MinimalSurfaceCodes.Irregular && branched.IrregularPoints.Degree >= 1)
            notes.Add($"{MinimalSurfaceCodes.Irregular}: the metric vanishes at {DescribeRoots(branched.IrregularPoints)} (the poles of Φ are treated as ends here), so the surface has a branch point there.");
        notes.Add($"X(z) = Re ∫Φ = {Triple(x)}; the conjugate surface X*(z) = Im ∫Φ = {Triple(conjugate)}.");
        notes.Add($"The unit normal from g is {Triple(normal)} and the area density ¼(|g| + 1/|g|)²|f|² is {G(density)}.");
        return Report(PointName, Vector(Vector(x), Vector(conjugate), Vector(normal), Num(density)), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Period(FunctionExpression call)
    {
        var data = ReadData(call.Arguments[0], call.Arguments[1]);
        var target = call.Arguments[2];
        Qi[] exact;
        string where;
        if (EndReader.IsInfinity(target))
        {
            exact = data.ResiduesAtInfinity();
            where = "∞ (in the chart w = 1/z, oriented as a small loop around w = 0)";
        }
        else if (QExpression.TryExactNumber(target, out var a))
        {
            if (!data.PoleLocus.Evaluate(a).IsZero)
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"{a} is not a pole of Φ, so there is no period around it; the finite poles are {(data.PoleLocus.Degree < 1 ? "none" : DescribeRoots(data.PoleLocus))}.");
            exact = [.. data.Phi.Select(p => p.Residue(a))];
            where = $"z = {a}";
        }
        else
        {
            var z = ComplexPoint(target, "pole");
            var nearest = data.Poles().OrderBy(p => (p.Point - z).Magnitude).FirstOrDefault();
            if (data.PoleLocus.Degree < 1 || (nearest.Point - z).Magnitude > 1e-8 * (1 + z.Magnitude))
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"{G(z)} is not a pole of Φ.");
            var (res, _) = data.Residues(nearest.Point, nearest.Exact);
            var periodN = res.Select(r => -2 * Math.PI * r.Imaginary).ToArray();
            var notesN = new List<string>
            {
                periodN.Any(p => Math.Abs(p) > 1e-10)
                    ? $"{MinimalSurfaceCodes.PeriodNonzero}: the period Re(2πi Res Φ) around {G(nearest.Point)} is {Triple(periodN)}, so X = Re ∫Φ is not single-valued around this pole."
                    : $"The period Re(2πi Res Φ) around {G(nearest.Point)} is zero to 1e-10, so X closes up around this pole.",
                $"Residues of φ₁, φ₂, φ₃ there (numerical, from a contour integral): ({string.Join(", ", res.Select(G))}).",
            };
            return Report(PeriodName, Vector(Vector([.. res.Select(ComplexNode)]), Vector(periodN)), ApproximationStatus.Numerical, notesN);
        }
        // The period is Re(2πi·r) = −2π·Im r, an exact rational multiple of π.
        var period = exact.Select(r => -r.Im).ToArray();
        var flux = exact.Select(r => r.Re).ToArray();
        var notes = new List<string>
        {
            period.Any(p => !p.Numerator.IsZero)
                ? $"{MinimalSurfaceCodes.PeriodNonzero}: the period Re(2πi Res Φ) around {where} is 2π·({string.Join(", ", period)}), so X = Re ∫Φ is not single-valued around it."
                : $"The period Re(2πi Res Φ) around {where} is zero exactly, so X closes up around it.",
            $"Residues of φ₁, φ₂, φ₃ at {where}: ({string.Join(", ", exact)}). The flux Im(2πi Res Φ) is 2π·({string.Join(", ", flux)}).",
        };
        return Report(PeriodName, Vector(Vector([.. exact.Select(QPoly.QiExpression)]), Vector([.. period.Select(p => PiMultiple(new Rational(2, 1) * p))])), ApproximationStatus.Exact, notes);
    }

    private static SymbolicResult Associate(FunctionExpression call)
    {
        var data = ReadData(call.Arguments[0], call.Arguments[1]);
        var gate = data.Gate(EndSet.None);
        if (gate.Status == MinimalSurfaceCodes.NotConformal)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NotConformal, $"Σφₖ² = {gate.SumOfSquares} is not identically zero, so there is no associate family.");
        var anglesNode = call.Arguments[3];
        var items = anglesNode is FunctionExpression { Name: "vector" or "list" } v ? v.Arguments.ToList() : [anglesNode];
        if (items.Any(IsSymbolic) || anglesNode is FunctionExpression { Name: "interval" or "range" })
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.ContinuousMorph, "A continuous sweep of the associate angle is not evaluated here; list the angles to evaluate, such as vector(0, pi/4, pi/2).");
        if (items.Count > MaximumAngles)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.AngleCountCap, $"{items.Count} angles were given; at most {MaximumAngles} are evaluated.");
        var angles = items.Select((a, k) => Real(a, $"angle {k + 1}")).ToArray();
        var z = ComplexPoint(call.Arguments[2], "point z");
        var (f, _, notes) = Integral(data, z, call, 4);
        var phi = data.PhiAt(z);
        var (e0, f0, g0) = Metric(phi);
        var normal = UnitNormal(phi) ?? WeierstrassData.Normal(data.GaussAt(z));
        var rows = new List<ExpressionNode>();
        var lines = new List<string>();
        var multivalued = new List<string>();
        foreach (var theta in angles)
        {
            var rotation = Complex.FromPolarCoordinates(1, theta);
            var x = f.Select(c => (rotation * c).Real).ToArray();
            rows.Add(Vector(x));
            lines.Add($"θ = {G(theta)}: {Triple(x)}");
            var rotated = phi.Select(p => rotation * p).ToArray();
            var (e, ff, g) = Metric(rotated);
            var scale = Math.Max(1e-300, Math.Max(e0, g0));
            var n = UnitNormal(rotated);
            var metricError = Math.Max(Math.Abs(e - e0), Math.Max(Math.Abs(ff - f0), Math.Abs(g - g0))) / scale;
            var normalError = n is null ? 0 : Math.Sqrt(n.Zip(normal, (p, q) => (p - q) * (p - q)).Sum());
            if (metricError > 1e-12 || normalError > 1e-12)
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.IsometryCheckFailed, $"At θ = {G(theta)} the metric changed by {G(metricError)} relatively or the normal by {G(normalError)}, beyond 1e-12.");
            var warnings = PeriodWarnings(data, rotation);
            if (warnings.Count > 0) multivalued.Add($"at θ = {G(theta)}, {string.Join("; ", warnings)}");
        }
        if (multivalued.Count > 0)
            notes.Insert(0, $"{MinimalSurfaceCodes.MultivaluedAtAngle}: {string.Join(" | ", multivalued)}, so X_θ depends on the path at those angles; the values are for the straight segment from z0.");
        notes.Add($"X_θ = Re(e^{{iθ}}∫Φ) = cos θ·X − sin θ·Im ∫Φ. Every X_θ has the same metric and Gauss map at z (checked to 1e-12); the conjugate surface is X* = −X_(π/2) = {Triple([.. f.Select(c => c.Imaginary)])}.");
        notes.AddRange(lines);
        return Report(AssociateName, Vector([.. rows]), ApproximationStatus.Numerical, notes);
    }

    private static (double E, double F, double G) Metric(Complex[] phi)
    {
        // X_u = Re Φ and X_v = −Im Φ for Φ = ∂F/∂z.
        var u = phi.Select(p => p.Real).ToArray();
        var v = phi.Select(p => -p.Imaginary).ToArray();
        return (Dot(u, u), Dot(u, v), Dot(v, v));
    }

    private static double[]? UnitNormal(Complex[] phi)
    {
        var u = phi.Select(p => p.Real).ToArray();
        var v = phi.Select(p => -p.Imaginary).ToArray();
        var n = Cross(u, v);
        var length = Math.Sqrt(Dot(n, n));
        return length == 0 ? null : [.. n.Select(c => c / length)];
    }

    internal static double Dot(double[] a, double[] b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

    internal static double[] Cross(double[] a, double[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
}
