using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>The ends of a surface: the finite ends as the roots of one monic polynomial, and whether infinity is an end.</summary>
internal sealed record EndSet(QPoly Finite, bool Infinity, IReadOnlyList<Qi> ExactPoints)
{
    internal static EndSet None { get; } = new(QPoly.One, false, []);
    internal bool Contains(Qi a) => Finite.Degree >= 1 && Finite.Evaluate(a).IsZero;

    internal string Describe()
    {
        var parts = new List<string>();
        if (Finite.Degree >= 1) parts.Add(ExactPoints.Count == Finite.Degree ? string.Join(", ", ExactPoints) : $"the roots of {Finite}");
        if (Infinity) parts.Add("∞");
        return parts.Count == 0 ? "none" : string.Join(", ", parts);
    }
}

/// <summary>The exact verdict of the Weierstrass gate.</summary>
internal sealed record WeierstrassGate(
    string Status,
    QFrac SumOfSquares,
    QPoly IrregularPoints,
    bool IrregularAtInfinity,
    QPoly RegularDeclaredEnds,
    bool InfinityDeclaredButRegular,
    QPoly PoleLocus,
    QPoly BranchLocus);

/// <summary>
/// Weierstrass data g (meromorphic) and dh = f dz (holomorphic) on a domain in the z-plane, with Φ = (½ f(1/g − g), (i/2) f(1/g + g), f) dz.
/// Every test of minimality and regularity is exact over Q(i): Φ is assembled from f/g = φ₁ − iφ₂, −f·g = φ₁ + iφ₂ and f, and orders are read from
/// gcds and lcms of their reduced numerators and denominators, so no root is located numerically to decide them.
/// </summary>
internal sealed class WeierstrassData
{
    internal WeierstrassData(QFrac g, QFrac f, string variable = "z")
    {
        if (g.IsZero) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "g is identically zero, so the Gauss map is the south pole everywhere and Φ is not defined; give a nonzero g.");
        if (f.IsZero) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "dh is identically zero, so Φ vanishes and there is no surface.");
        G = g; F = f; Variable = variable;
        Minus = f / g;
        Plus = -(f * g);
        var half = QFrac.Of(Qi.Of(new Rational(1, 2)));
        var halfI = QFrac.Of(new Qi(Rational.Zero, new Rational(1, 2)));
        Phi = [half * (Minus + Plus), halfI * (Minus - Plus), f];
    }

    internal QFrac G { get; }
    internal QFrac F { get; }
    internal string Variable { get; }

    /// <summary>φ₁ − iφ₂ = f/g.</summary>
    internal QFrac Minus { get; }

    /// <summary>φ₁ + iφ₂ = −f·g.</summary>
    internal QFrac Plus { get; }

    internal QFrac[] Phi { get; }

    internal QFrac SumOfSquares => Phi[0] * Phi[0] + Phi[1] * Phi[1] + Phi[2] * Phi[2];

    /// <summary>The finite poles of Φ: the lcm of the denominators of f, f/g and f·g.</summary>
    internal QPoly PoleLocus => QPoly.Lcm(QPoly.Lcm(F.Den, Minus.Den), Plus.Den);

    /// <summary>The finite common zeros of Φ (where the metric vanishes): the gcd of the numerators of f, f/g and f·g.</summary>
    internal QPoly BranchLocus => QPoly.Gcd(QPoly.Gcd(F.Num, Minus.Num), Plus.Num);

    internal WeierstrassGate Gate(EndSet ends)
    {
        var s = SumOfSquares;
        var poles = PoleLocus;
        var zeros = BranchLocus;
        var badPoles = poles.Without(ends.Finite);
        var badZeros = zeros.Degree < 1 ? QPoly.One : zeros.Without(ends.Finite);
        var irregular = QPoly.Lcm(badPoles.Degree < 1 ? QPoly.One : badPoles, badZeros.Degree < 1 ? QPoly.One : badZeros);
        var orders = new[] { F.FormOrderAtInfinity, Minus.FormOrderAtInfinity, Plus.FormOrderAtInfinity };
        var lowest = orders.Min();
        var irregularAtInfinity = !ends.Infinity && lowest != 0;
        var infinityRegular = ends.Infinity && lowest >= 0;
        var regularEnds = ends.Finite.Degree < 1 ? QPoly.One : ends.Finite.SquareFree().Without(poles);
        string status;
        if (!s.IsZero) status = MinimalSurfaceCodes.NotConformal;
        else if (irregular.Degree >= 1 || irregularAtInfinity) status = MinimalSurfaceCodes.Irregular;
        else if (regularEnds.Degree >= 1 || infinityRegular) status = MinimalSurfaceCodes.DeclaredEndRegular;
        else if (G.IsConstant) status = MinimalSurfaceCodes.DegeneratePlane;
        else status = MinimalSurfaceCodes.Minimal;
        return new WeierstrassGate(status, s, irregular, irregularAtInfinity, regularEnds, infinityRegular, poles, zeros);
    }

    internal Complex[] PhiAt(Complex z)
    {
        var f = F.Evaluate(z);
        var g = G.Evaluate(z);
        return [0.5 * f * (1 / g - g), new Complex(0, 0.5) * f * (1 / g + g), f];
    }

    internal Complex GaussAt(Complex z) => G.Evaluate(z);

    /// <summary>The unit normal (2 Re g, 2 Im g, |g|² − 1)/(|g|² + 1), with the north pole for g = ∞.</summary>
    internal static double[] Normal(Complex g)
    {
        if (!double.IsFinite(g.Real) || !double.IsFinite(g.Imaginary) || g.Magnitude > 1e150) return [0, 0, 1];
        var n2 = g.Real * g.Real + g.Imaginary * g.Imaginary;
        return [2 * g.Real / (n2 + 1), 2 * g.Imaginary / (n2 + 1), (n2 - 1) / (n2 + 1)];
    }

    /// <summary>The area density ¼(|g| + 1/|g|)²|f|² with respect to du dv.</summary>
    internal double AreaDensity(Complex z)
    {
        var g = G.Evaluate(z).Magnitude;
        var f = F.Evaluate(z).Magnitude;
        if (g == 0 || !double.IsFinite(g))
        {
            // At a zero or pole of g the product stays finite; evaluate it from Φ instead.
            var phi = PhiAt(z + new Complex(1e-300, 0));
            return 0.5 * phi.Sum(p => p.Magnitude * p.Magnitude);
        }
        var t = g + 1 / g;
        return 0.25 * t * t * f * f;
    }

    /// <summary>All finite poles of Φ as complex numbers, with the exact value when the pole is a Gaussian rational with small denominators.</summary>
    internal IReadOnlyList<(Complex Point, Qi? Exact)> Poles()
    {
        var locus = PoleLocus;
        var result = new List<(Complex, Qi?)>();
        foreach (var root in locus.SquareFree().Roots())
        {
            var guess = Quadrature.Nearest(root, 64);
            Qi? exact = (guess.ToComplex() - root).Magnitude < 1e-8 && locus.Evaluate(guess).IsZero ? guess : null;
            result.Add((exact?.ToComplex() ?? root, exact));
        }
        return result;
    }

    /// <summary>F(z) − F(z₀) = ∫ Φ along the straight segment, by composite Gauss–Legendre with doubling to a relative 1e-12 and at most 320 nodes.</summary>
    internal (Complex[] Value, bool Converged, int Nodes) Integrate(Complex z0, Complex z1)
    {
        Complex[] previous = [];
        var nodes = 0;
        for (var panels = 1; panels <= 16; panels *= 2)
        {
            var current = Segment(z0, z1, panels, 20);
            nodes = panels * 20;
            if (previous.Length == 3)
            {
                var scale = Math.Max(1, current.Max(c => c.Magnitude));
                var change = current.Zip(previous, (a, b) => (a - b).Magnitude).Max();
                if (change <= 1e-12 * scale) return (current, true, nodes);
            }
            previous = current;
        }
        return (previous, false, nodes);
    }

    private Complex[] Segment(Complex z0, Complex z1, int panels, int points)
    {
        var (x, w) = Quadrature.Rule(points);
        var d = z1 - z0;
        var sum = new Complex[3];
        for (var p = 0; p < panels; p++)
        {
            for (var k = 0; k < points; k++)
            {
                var t = (p + 0.5 * (1 + x[k])) / panels;
                var phi = PhiAt(z0 + t * d);
                for (var c = 0; c < 3; c++) sum[c] += w[k] * phi[c];
            }
        }
        for (var c = 0; c < 3; c++) sum[c] *= d * 0.5 / panels;
        return sum;
    }

    /// <summary>The pole nearest to the segment, if any lies within 1e-10 of it.</summary>
    internal Complex? PoleOnPath(Complex z0, Complex z1)
    {
        var scale = 1 + Math.Max(z0.Magnitude, z1.Magnitude);
        foreach (var (point, _) in Poles())
            if (Quadrature.SegmentDistance(point, z0, z1) <= 1e-10 * scale) return point;
        return null;
    }

    /// <summary>The residues of φ₁, φ₂, φ₃ at a pole: exact when the pole is exact, otherwise by the trapezoid rule on a small circle.</summary>
    internal (Complex[] Residues, Qi[]? Exact) Residues(Complex point, Qi? exact)
    {
        if (exact is { } a)
        {
            var r = Phi.Select(p => p.Residue(a)).ToArray();
            return ([.. r.Select(x => x.ToComplex())], r);
        }
        var others = Poles().Select(p => p.Point).Where(p => (p - point).Magnitude > 1e-9).ToList();
        var radius = others.Count == 0 ? 0.5 : 0.3 * others.Min(p => (p - point).Magnitude);
        const int m = 512;
        var sum = new Complex[3];
        for (var k = 0; k < m; k++)
        {
            var e = Complex.FromPolarCoordinates(radius, 2 * Math.PI * k / m);
            var phi = PhiAt(point + e);
            for (var c = 0; c < 3; c++) sum[c] += phi[c] * e;
        }
        return ([.. sum.Select(s => s / m)], null);
    }

    /// <summary>The residues of φ₁, φ₂, φ₃ at infinity in the chart w = 1/z, where f dz = −f(1/w)/w² dw, exactly.</summary>
    internal Qi[] ResiduesAtInfinity() => [.. Phi.Select(p => AtInfinity(p).Residue(Qi.Zero))];

    /// <summary>The function h(w) with f(z) dz = h(w) dw under z = 1/w.</summary>
    internal static QFrac AtInfinity(QFrac f)
    {
        var n = Math.Max(f.Num.Degree, f.Den.Degree);
        var num = f.Num.Reversed(n);
        var den = f.Den.Reversed(n);
        // f(1/w) = num(w)/den(w); multiply by −1/w².
        return new QFrac(-num, den * new QPoly([Qi.Zero, Qi.Zero, Qi.One]));
    }

    internal ExpressionNode PhiExpression(int k) => Phi[k].ToExpression(Variable);
}

/// <summary>Reads the ends argument: a vector of exact points, infinity, or a polynomial in z whose roots are the ends.</summary>
internal static class EndReader
{
    internal static bool IsInfinity(ExpressionNode node) => node is SymbolExpression { Name: "infinity" or "inf" or "oo" or "∞" } or NamedConstantExpression { Name: "infinity" or "inf" or "∞" }
        || node is FunctionExpression { Name: "infinity" };

    internal static EndSet Read(ExpressionNode? node, string variable)
    {
        if (node is null) return EndSet.None;
        if (node is SymbolExpression { Name: "none" }) return EndSet.None;
        var items = node is FunctionExpression { Name: "vector" or "list" or "set" } v ? v.Arguments.ToList() : [node];
        var finite = QPoly.One;
        var infinity = false;
        var points = new List<Qi>();
        var allExact = true;
        foreach (var item in items)
        {
            if (IsInfinity(item)) { infinity = true; continue; }
            if (QExpression.TryExactNumber(item, out var a))
            {
                if (!finite.Evaluate(a).IsZero) { finite = finite * new QPoly([-a, Qi.One]); points.Add(a); }
                continue;
            }
            var p = QExpression.Parse(item, variable, "end polynomial", 64);
            if (p.Den.Degree != 0 || p.Num.Degree < 1)
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "An end must be an exact point such as 1 or 1/2 + i, infinity, or a polynomial in z whose roots are the ends.");
            finite = QPoly.Lcm(finite, p.Num.SquareFree());
            allExact = false;
        }
        return new EndSet(finite.Monic(), infinity, allExact ? points : []);
    }
}
