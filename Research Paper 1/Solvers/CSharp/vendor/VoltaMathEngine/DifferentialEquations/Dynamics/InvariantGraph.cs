using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// The Taylor jet of an invariant graph v = h(u) at an equilibrium, in the coordinates (u, v) = T⁻¹(x − x*). <see cref="Graph"/> holds hᵢ(u) and
/// <see cref="ReducedField"/> the field on the graph, u' = A₁u + f(u, h(u)), both exact through total degree <see cref="Order"/>.
/// <see cref="Parametrization"/> is x − x* = T(u, h(u)) in the graph variables. Nothing is claimed about the remainder beyond that degree.
/// </summary>
internal sealed record InvariantGraphSolution(
    ExactMatrix Transform,
    ImmutableArray<string> GraphVariables,
    ImmutableArray<string> NormalVariables,
    ImmutableArray<SparsePolynomial> Graph,
    ImmutableArray<SparsePolynomial> ReducedField,
    ImmutableArray<SparsePolynomial> Parametrization,
    int Order);

internal sealed record InvariantGraphOutcome(InvariantGraphSolution? Solution, DynamicsDisposition Disposition, string Detail);

/// <summary>
/// Order-by-order solution of the invariance equation for a graph over an invariant subspace. In coordinates where the linear part is block diagonal,
/// u' = A₁u + f(u, v), v' = A₂v + g(u, v) with f, g of order two, the graph v = h(u) is invariant when Dh(u)(A₁u + f(u, h)) = A₂h + g(u, h). The
/// degree-k part of h solves the Sylvester equation A₂Hₖ − HₖM = Eₖ, where M represents u ↦ Dm·A₁u on the degree-k monomials and Eₖ is the degree-k
/// part of the residual of the lower-order graph. Each solve is exact; a singular solve is a resonance and is refused. After the last order the whole
/// residual is substituted again and must vanish through that degree, or the result is reported as a contradiction.
/// </summary>
internal static class InvariantGraph
{
    /// <summary>The highest order a graph is computed to.</summary>
    internal const int MaximumOrder = 16;

    /// <summary>The coordinate names: the field's own names when T is a permutation of the coordinate axes, otherwise fresh names u…, v….</summary>
    internal static (ImmutableArray<string> Graph, ImmutableArray<string> Normal) Names(PolynomialVectorField field, ExactMatrix transform, int graphDimension)
    {
        var n = field.Dimension;
        var axes = new int[n];
        var permutation = true;
        for (var j = 0; j < n && permutation; j++)
        {
            var ones = Enumerable.Range(0, n).Where(i => transform[i, j] != Rational.Zero).ToList();
            if (ones.Count != 1 || transform[ones[0], j] != Rational.One) permutation = false;
            else axes[j] = ones[0];
        }
        if (permutation && axes.Distinct().Count() == n)
            return ([.. axes.Take(graphDimension).Select(i => field.Variables[i])], [.. axes.Skip(graphDimension).Select(i => field.Variables[i])]);
        var taken = new HashSet<string>(field.Variables.Concat(field.Parameters), StringComparer.OrdinalIgnoreCase);
        string Fresh(string stem, int index, int count)
        {
            var name = count == 1 ? stem : $"{stem}{index + 1}";
            while (taken.Contains(name)) name += "_";
            taken.Add(name);
            return name;
        }
        var graph = Enumerable.Range(0, graphDimension).Select(i => Fresh("u", i, graphDimension)).ToImmutableArray();
        var normal = Enumerable.Range(0, n - graphDimension).Select(i => Fresh("v", i, n - graphDimension)).ToImmutableArray();
        return (graph, normal);
    }

    /// <summary>
    /// Solves for the graph through <paramref name="order"/>. <paramref name="translated"/> has its equilibrium at the origin, the first
    /// <paramref name="graphDimension"/> columns of <paramref name="transform"/> span the subspace the graph lies over and the rest span an invariant
    /// complement.
    /// </summary>
    internal static InvariantGraphOutcome Solve(PolynomialVectorField translated, ExactMatrix transform, int graphDimension, int order,
        IReadOnlyList<string> graphNames, IReadOnlyList<string> normalNames)
    {
        ArgumentNullException.ThrowIfNull(translated);
        ArgumentNullException.ThrowIfNull(transform);
        var n = translated.Dimension;
        var (n1, n2) = (graphDimension, n - graphDimension);
        if (order < 1) return new(null, DynamicsDisposition.Refused, "the order must be at least one");
        if (order > MaximumOrder) return new(null, DynamicsDisposition.ResourceLimited, $"graphs are computed through order {MaximumOrder} at most");
        if (n1 < 1 || n1 > n || graphNames.Count != n1 || normalNames.Count != n2) return new(null, DynamicsDisposition.Refused, "the split of the coordinates is inconsistent");
        var inverse = transform.Inverse();
        if (!inverse.IsOk) return new(null, DynamicsDisposition.Refused, "the change of coordinates is singular");
        var tinv = inverse.Value!;
        var names = graphNames.Concat(normalNames).ToImmutableArray();

        // G(w) = T⁻¹F(Tw), as exact polynomials in the new names.
        var degree = Math.Max(1, translated.Components.Max(static c => c.IsZero ? 0 : c.TotalDegree));
        var x = Enumerable.Range(0, n).Select(i => TruncatedMultivariateSeries.FromTerms(n, degree,
            Enumerable.Range(0, n).Select(j => new KeyValuePair<MultiIndex, Rational>(MultiIndex.Unit(n, j), transform[i, j])))).ToArray();
        var image = translated.Components.Select(c => TruncatedMultivariateSeries.Substitute(c, translated.Variables, x)).ToArray();
        var g = new SparsePolynomial[n];
        for (var i = 0; i < n; i++)
        {
            var sum = TruncatedMultivariateSeries.Zero(n, degree);
            for (var j = 0; j < n; j++) if (tinv[i, j] != Rational.Zero) sum = sum.Add(image[j].Scale(tinv[i, j]));
            g[i] = sum.ToPolynomial(names);
        }

        // The linear part must be block diagonal, and the origin an equilibrium.
        var a = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) a[i, j] = Rational.Zero;
        for (var i = 0; i < n; i++)
            foreach (var (monomial, coefficient) in g[i].Terms)
            {
                var total = monomial.Exponents.Values.Sum();
                if (total == 0) return new(null, DynamicsDisposition.Refused, "the origin of the translated field is not an equilibrium");
                if (total == 1) a[i, IndexOf(names, monomial.Exponents.Keys.Single())] = coefficient;
            }
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                if ((i < n1) != (j < n1) && a[i, j] != Rational.Zero)
                    return new(null, DynamicsDisposition.Refused, "the change of coordinates does not block-diagonalize the linear part");
            }
        var a1 = new ExactMatrix(n1, n1, Enumerable.Range(0, n1 * n1).Select(k => a[k / n1, k % n1]));
        var a2 = n2 == 0 ? null : new ExactMatrix(n2, n2, Enumerable.Range(0, n2 * n2).Select(k => a[n1 + k / n2, n1 + k % n2]));

        var h = Enumerable.Range(0, n2).Select(_ => new Dictionary<MultiIndex, Rational>()).ToArray();
        for (var k = 2; k <= order && n2 > 0; k++)
        {
            var residual = Residual(g, h, n1, n2, k, names);
            if (residual.Any(r => r.Terms.Keys.Any(m => m.TotalDegree < k)))
                return new(null, DynamicsDisposition.Contradiction, $"the residual of the order-{k - 1} graph has terms below degree {k}");
            var monomials = MultiIndex.OfDegree(n1, k);
            var position = monomials.Select((m, index) => (m, index)).ToDictionary(static p => p.m, static p => p.index);
            var e = new ExactMatrix(n2, monomials.Count, Enumerable.Range(0, n2 * monomials.Count)
                .Select(index => residual[index / monomials.Count].Terms.GetValueOrDefault(monomials[index % monomials.Count], Rational.Zero)));
            var derivation = new Rational[monomials.Count * monomials.Count];
            Array.Fill(derivation, Rational.Zero);
            for (var j = 0; j < monomials.Count; j++)
                for (var s = 0; s < n1; s++)
                {
                    var exponent = monomials[j][s];
                    if (exponent == 0) continue;
                    for (var t = 0; t < n1; t++)
                    {
                        if (a1[s, t] == Rational.Zero) continue;
                        var target = monomials[j].WithExponent(s, exponent - 1);
                        target = target.WithExponent(t, target[t] + 1);
                        derivation[j * monomials.Count + position[target]] -= new Rational(exponent, 1) * a1[s, t];
                    }
                }
            var solved = ExactMatrixEquations.Sylvester(a2!, new ExactMatrix(monomials.Count, monomials.Count, derivation), e);
            switch (solved.Status)
            {
                case LinearStatus.Ok: break;
                case LinearStatus.ResourceLimit:
                    return new(null, DynamicsDisposition.ResourceLimited, $"order {k}: {solved.Diagnostic}");
                case LinearStatus.Singular:
                    return new(null, DynamicsDisposition.Refused,
                        $"order {k}: the homological equation is resonant (an eigenvalue of the normal block equals a sum of {k} eigenvalues of the graph block), " +
                        $"so the graph is not determined by its Taylor expansion here: {solved.Diagnostic}");
                default:
                    return new(null, DynamicsDisposition.Unknown, $"order {k}: {solved.Diagnostic}");
            }
            for (var i = 0; i < n2; i++)
                for (var l = 0; l < monomials.Count; l++)
                    if (solved.Value![i, l] != Rational.Zero) h[i][monomials[l]] = solved.Value[i, l];
        }

        var check = Residual(g, h, n1, n2, order, names);
        if (check.Any(static r => !r.IsZero))
            return new(null, DynamicsDisposition.Contradiction, $"the computed graph does not satisfy the invariance equation through degree {order}");

        var graphSeries = h.Select(terms => TruncatedMultivariateSeries.FromTerms(n1, order, terms)).ToArray();
        var values = Values(graphSeries, n1, order);
        var reduced = Enumerable.Range(0, n1).Select(i => TruncatedMultivariateSeries.Substitute(g[i], names, values).ToPolynomial(graphNames)).ToImmutableArray();
        var graph = graphSeries.Select(s => s.ToPolynomial(graphNames)).ToImmutableArray();
        var parametrization = Enumerable.Range(0, n).Select(i =>
        {
            var sum = TruncatedMultivariateSeries.Zero(n1, order);
            for (var j = 0; j < n; j++) if (transform[i, j] != Rational.Zero) sum = sum.Add(values[j].Scale(transform[i, j]));
            return sum.ToPolynomial(graphNames);
        }).ToImmutableArray();
        return new(new(transform, [.. graphNames], [.. normalNames], graph, reduced, parametrization, order), DynamicsDisposition.Proven,
            $"graph and reduced field exact through degree {order}; the invariance residual vanishes through that degree");
    }

    /// <summary>The series (u, h(u)) at the given order, in the order of the combined names.</summary>
    private static TruncatedMultivariateSeries[] Values(IReadOnlyList<TruncatedMultivariateSeries> graph, int n1, int order) =>
        [.. Enumerable.Range(0, n1).Select(j => TruncatedMultivariateSeries.Variable(n1, order, j)), .. graph.Select(s => s.Truncate(Math.Min(order, s.Order)))];

    /// <summary>Dh(u)·u' − v' on the graph, exact through degree <paramref name="order"/>, for the current graph coefficients.</summary>
    private static TruncatedMultivariateSeries[] Residual(SparsePolynomial[] g, Dictionary<MultiIndex, Rational>[] h, int n1, int n2, int order, ImmutableArray<string> names)
    {
        // The graph coefficients are an exact polynomial, so its series one order higher has an exact derivative through the working order.
        var graph = h.Select(terms => TruncatedMultivariateSeries.FromTerms(n1, order + 1, terms)).ToArray();
        var values = Values(graph.Select(s => s.Truncate(order)).ToArray(), n1, order);
        var uPrime = Enumerable.Range(0, n1).Select(i => TruncatedMultivariateSeries.Substitute(g[i], names, values)).ToArray();
        var result = new TruncatedMultivariateSeries[n2];
        for (var i = 0; i < n2; i++)
        {
            var sum = TruncatedMultivariateSeries.Substitute(g[n1 + i], names, values).Negate();
            for (var j = 0; j < n1; j++) sum = sum.Add(graph[i].PartialDerivative(j).Multiply(uPrime[j]));
            result[i] = sum;
        }
        return result;
    }

    private static int IndexOf(IReadOnlyList<string> names, string name)
    {
        for (var i = 0; i < names.Count; i++) if (names[i].Equals(name, StringComparison.OrdinalIgnoreCase)) return i;
        throw new InvalidOperationException($"{name} is not a coordinate name.");
    }

    /// <summary>
    /// True when every root of the polynomial (coefficients constant first) has negative real part, by the leading principal minors of the Hurwitz
    /// matrix after the leading coefficient is made positive. A constant polynomial has no roots and is Hurwitz.
    /// </summary>
    internal static bool IsHurwitz(IReadOnlyList<Rational> coefficients)
    {
        var c = coefficients.ToList();
        while (c.Count > 0 && c[^1] == Rational.Zero) c.RemoveAt(c.Count - 1);
        var d = c.Count - 1;
        if (d <= 0) return true;
        if (c[^1] < Rational.Zero) c = [.. c.Select(static v => -v)];
        // a[k] is the coefficient of λ^(d − k): a[0] is the leading coefficient.
        Rational A(int k) => k < 0 || k > d ? Rational.Zero : c[d - k];
        for (var size = 1; size <= d; size++)
        {
            var minor = new ExactMatrix(size, size, Enumerable.Range(0, size * size).Select(index => A(2 * (index % size + 1) - (index / size + 1))));
            var det = minor.Determinant();
            if (!det.IsOk || det.Value <= Rational.Zero) return false;
        }
        return true;
    }
}
