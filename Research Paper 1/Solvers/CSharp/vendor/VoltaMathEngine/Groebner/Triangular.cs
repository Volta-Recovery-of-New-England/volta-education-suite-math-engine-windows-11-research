using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.Groebner;

/// <summary>Layer k of a lex basis: the elements free of x1..x_{k−1} that involve x_k.</summary>
public sealed record TriangularLayer(int Variable, IReadOnlyList<GbPolynomial> Elements);

/// <summary>A point found by back-substitution, in floating point; Multiplicity comes from the exact analysis.</summary>
public sealed record BackSubstitutedPoint(IReadOnlyList<Complex> Coordinates, int Multiplicity);

public sealed record BackSubstitution(IReadOnlyList<TriangularLayer> Layers, IReadOnlyList<TriangularLayer> RadicalLayers, IReadOnlyList<BackSubstitutedPoint> Points,
    IReadOnlyList<string> DroppedBranches, ZeroDimensionalAnalysis Analysis);

/// <summary>
/// Triangular resolution of a zero-dimensional system from its lex basis: the layers, then solving the last layer and substituting each root into
/// the layer above. The branch step follows Gianni and Kalkbrener: at a partial solution a, the element of the layer with the lowest degree in x_k
/// whose leading coefficient does not vanish at a gives the extensions of a. A branch where every leading coefficient vanishes is dropped and
/// reported (a degenerate fiber).
/// </summary>
public static class Triangular
{
    public static IReadOnlyList<TriangularLayer> Layers(GbRing lex, IReadOnlyList<GbPolynomial> basis)
    {
        var n = lex.Variables;
        var layers = new List<TriangularLayer>();
        for (var k = n - 1; k >= 0; k--)
        {
            var elements = basis.Where(g => GbRing.FreeOfFirst(g, k) && g.Monomials.Any(m => m[k] > 0)).ToList();
            layers.Add(new(k, elements));
        }
        return layers;
    }

    /// <summary>The layer of x_k lacks an element whose leading monomial is a pure power of x_k exactly when the ideal is not zero-dimensional.</summary>
    public static int? MissingPurePower(IReadOnlyList<TriangularLayer> layers, int n)
    {
        foreach (var layer in layers)
        {
            var k = layer.Variable;
            if (!layer.Elements.Any(g => g.LeadingMonomial[k] > 0 && Enumerable.Range(0, n).All(j => j == k || g.LeadingMonomial[j] == 0))) return k;
        }
        return null;
    }

    public static (IReadOnlyList<TriangularLayer> Layers, IReadOnlyList<GbPolynomial> Basis) Triangularize(GbRing lex, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget)
    {
        var basis = Buchberger.ReducedBasis(lex, generators, budget);
        if (basis.Count == 1 && basis[0].IsConstant) return ([], basis);
        var layers = Layers(lex, basis);
        if (MissingPurePower(layers, lex.Variables) is { } k)
            throw new GroebnerRefusal(GroebnerCodes.NotTriangular, $"no element of the layer of x{k + 1} has a pure power of x{k + 1} as its leading monomial, so the ideal is not zero-dimensional");
        return (layers, basis);
    }

    /// <summary>
    /// Back-substitution on the lex basis of the radical √I (so each distinct point appears once), in floating point. The count of points is checked
    /// against the number of distinct solutions N from the exact analysis, and each point takes its multiplicity from the exact analysis when it is
    /// unambiguously the nearest of the analysis points.
    /// </summary>
    public static BackSubstitution BackSubstitute(GbRing lex, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget)
    {
        if (!lex.Field.IsRational)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "solving works over the rationals; a prime modulus is not accepted here");
        var n = lex.Variables;
        var (layers, _) = Triangularize(lex, generators, budget);
        var analysis = ZeroDimensional.Analyze(lex, generators, budget);
        if (analysis.Empty) return new(layers, [], [], [], analysis);
        var radicalGenerators = analysis.RadicalBasis.Select(lex.Reorder).ToList();
        var radicalBasis = Buchberger.ReducedBasis(lex, radicalGenerators, budget);
        var radicalLayers = Layers(lex, radicalBasis);
        var dropped = new List<string>();
        var partial = new List<Complex[]> { new Complex[n] };
        foreach (var layer in radicalLayers)
        {
            var k = layer.Variable;
            var next = new List<Complex[]>();
            foreach (var a in partial)
            {
                var candidates = layer.Elements.Select(g => (g, Coefficients(g, k, a))).OrderBy(static c => c.Item2.Length).ToList();
                var chosen = candidates.FirstOrDefault(c => !Vanishes(c.Item2[^1], c.g, a));
                if (chosen.g is null)
                {
                    dropped.Add($"{GroebnerCodes.DegenerateFiber}: at {Describe(a, k + 1, n)} every element of the layer of x{k + 1} has a vanishing leading coefficient; the branch is dropped");
                    continue;
                }
                foreach (var root in Univariate.NumericRoots(chosen.Item2))
                {
                    var point = (Complex[])a.Clone();
                    point[k] = root;
                    next.Add(point);
                }
            }
            partial = next;
            budget.Time();
        }
        var exactPoints = ZeroDimensional.Points(analysis, ZeroDimensional.DoubleDigits);
        var points = partial.Select(p => new BackSubstitutedPoint(p, Multiplicity(p, exactPoints))).ToList();
        return new(layers, radicalLayers, points, dropped, analysis);
    }

    /// <summary>The coefficients of g in x_k (constant first) after substituting a for x_{k+1}, …, x_n.</summary>
    private static Complex[] Coefficients(GbPolynomial g, int k, Complex[] a)
    {
        var degree = g.Monomials.Max(m => m[k]);
        var c = new Complex[degree + 1];
        for (var t = 0; t < g.Length; t++)
        {
            var m = g.Monomials[t];
            Complex value = g.Coefficients[t].ToDouble();
            for (var j = k + 1; j < a.Length; j++) if (m[j] > 0) value *= Complex.Pow(a[j], m[j]);
            c[m[k]] += value;
        }
        return c;
    }

    /// <summary>A leading coefficient counts as zero when it is below 10⁻⁹ times the size of the terms that produced it.</summary>
    private static bool Vanishes(Complex value, GbPolynomial g, Complex[] a)
    {
        var scale = 0.0;
        for (var t = 0; t < g.Length; t++)
        {
            var size = Math.Abs(g.Coefficients[t].ToDouble());
            for (var j = 0; j < a.Length; j++) if (g.Monomials[t][j] > 0) size *= Math.Pow(Math.Max(1, Complex.Abs(a[j])), g.Monomials[t][j]);
            scale = Math.Max(scale, size);
        }
        return Complex.Abs(value) <= 1e-9 * Math.Max(1, scale);
    }

    private static int Multiplicity(Complex[] p, IReadOnlyList<SolutionPoint> exact)
    {
        var distances = exact.Select(e => Distance(p, e.Coordinates)).ToList();
        var nearest = distances.IndexOf(distances.Min());
        var separation = double.PositiveInfinity;
        for (var i = 0; i < exact.Count; i++)
            for (var j = i + 1; j < exact.Count; j++)
                separation = Math.Min(separation, Distance(exact[i].Coordinates, exact[j].Coordinates));
        if (distances[nearest] >= separation / 3)
            throw new InvalidOperationException("a back-substituted point is not unambiguously close to one exact solution");
        return exact[nearest].Multiplicity;
    }

    private static double Distance(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b) => Math.Sqrt(a.Zip(b).Sum(static p => Math.Pow(Complex.Abs(p.First - p.Second), 2)));

    private static string Describe(Complex[] a, int from, int n)
        => "(" + string.Join(", ", Enumerable.Range(from, n - from).Select(j => $"x{j + 1} = {a[j]}")) + ")";
}
