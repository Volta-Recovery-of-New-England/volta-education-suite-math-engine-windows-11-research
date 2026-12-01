using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>One term c·s₁^a·s₂^b of a graph component over the tangent plane.</summary>
internal readonly record struct SurfaceTerm(int S1, int S2, double Coefficient);

/// <summary>
/// The Taylor jet of a two-dimensional local stable or unstable manifold of an equilibrium, through total degree <see cref="Order"/>. In the coordinates
/// w = T⁻¹(x − x*), the first two coordinates s = (s₁, s₂) span the tangent plane and the rest are the graph w_normal = h(s); <see cref="Graph"/> holds
/// h in doubles. When the split of the linear part is rational, <see cref="Exact"/> holds the exact jet and <see cref="Graph"/> is its conversion. The
/// remainder beyond the order is not bounded, and the surface is local: it is not grown into the global manifold.
/// </summary>
internal sealed record LocalInvariantSurface(
    ManifoldKind Kind,
    ImmutableArray<Complex> Eigenvalues,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail,
    ImmutableArray<double> Equilibrium = default,
    DenseMatrix? Transform = null,
    DenseMatrix? TransformInverse = null,
    ImmutableArray<ImmutableArray<SurfaceTerm>> Graph = default,
    InvariantGraphSolution? Exact = null,
    int? Order = null)
{
    /// <summary>The point x* + T(s, h(s)) of the surface.</summary>
    internal double[] Point(double s1, double s2)
    {
        var w = new[] { s1, s2 }.Concat(Graph.Select(component => component.Sum(t => t.Coefficient * Math.Pow(s1, t.S1) * Math.Pow(s2, t.S2)))).ToArray();
        var image = Transform!.Multiply(w);
        return [.. image.Select((v, i) => Equilibrium[i] + v)];
    }

    /// <summary>The tangent vectors ∂x/∂s₁ and ∂x/∂s₂ of the surface at (s₁, s₂).</summary>
    internal (double[] First, double[] Second) Tangents(double s1, double s2)
    {
        double D(SurfaceTerm t, int which) => which == 0
            ? t.S1 == 0 ? 0 : t.Coefficient * t.S1 * Math.Pow(s1, t.S1 - 1) * Math.Pow(s2, t.S2)
            : t.S2 == 0 ? 0 : t.Coefficient * t.S2 * Math.Pow(s1, t.S1) * Math.Pow(s2, t.S2 - 1);
        double[] Column(int which) => Transform!.Multiply([which == 0 ? 1 : 0, which == 1 ? 1 : 0, .. Graph.Select(c => c.Sum(t => D(t, which)))]);
        return (Column(0), Column(1));
    }

    /// <summary>The distance in the normal coordinates between a point and the surface point over the same tangent coordinates.</summary>
    internal double NormalOffset(IReadOnlyList<double> x)
    {
        var w = TransformInverse!.Multiply(x.Select((v, i) => v - Equilibrium[i]).ToArray());
        return Math.Sqrt(Graph.Select((component, i) => w[2 + i] - component.Sum(t => t.Coefficient * Math.Pow(w[0], t.S1) * Math.Pow(w[1], t.S2))).Sum(static d => d * d));
    }
}

/// <summary>
/// Two-dimensional local stable and unstable manifolds of a hyperbolic equilibrium with a rational state. The selected side of the spectrum must hold
/// exactly two eigenvalues and the rest must lie strictly on the other side, so no resonance can occur. When the characteristic polynomial factors over
/// the rationals into the selected quadratic and a cofactor, the exact invariant-graph solver is used. Otherwise, as for the Lorenz origin, whose stable
/// eigenvalues −β and (−σ−1−√((σ−1)² + 4σr))/2 do not share a rational quadratic, the same homological equations are solved in double precision over
/// the kernel and range of the selected quadratic at J: the result is <see cref="AmpStatus.Numerical"/>, and it is accepted only after the invariance
/// residual is substituted again and is small through the order.
/// </summary>
internal static class LocalInvariantSurfaces
{
    internal const int MaximumOrder = InvariantGraph.MaximumOrder;
    private const double SplitTolerance = 1e-9;

    internal static LocalInvariantSurface Compute(PolynomialVectorField field, IReadOnlyList<Rational> equilibrium, ManifoldKind kind, int order, bool forceNumeric = false)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(equilibrium);
        var label = kind == ManifoldKind.Unstable ? "unstable" : "stable";
        LocalInvariantSurface Fail(DynamicsDisposition disposition, string detail, ImmutableArray<Complex> eigenvalues = default) =>
            new(kind, eigenvalues.IsDefault ? [] : eigenvalues, disposition, AmpStatus.Numerical, detail);
        if (order < 1) return Fail(DynamicsDisposition.Refused, "the order must be at least one");
        if (order > MaximumOrder) return Fail(DynamicsDisposition.ResourceLimited, $"local surfaces are computed through order {MaximumOrder} at most");
        if (field.Parameters.Length > 0) return Fail(DynamicsDisposition.Refused, $"the vector field still contains the parameter {field.Parameters[0]}");
        if (equilibrium.Count != field.Dimension) return Fail(DynamicsDisposition.Refused, "the equilibrium must have one coordinate per state variable");
        if (field.EvaluateAt(equilibrium) is not { } residual || residual.Any(static r => r != Rational.Zero))
            return Fail(DynamicsDisposition.Refused, "the supplied point is not an exact equilibrium of the vector field");
        var n = field.Dimension;
        if (n < 3) return Fail(DynamicsDisposition.Refused, "a two-dimensional manifold is a surface only in three or more dimensions; in the plane it is a neighbourhood");

        var exactJacobian = field.JacobianAt(equilibrium)!;
        var jacobian = DenseMatrix.FromRows([.. Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => ToDouble(exactJacobian[i, j])).ToArray())]);
        var spectrum = DenseSpectral.Eigenvalues(jacobian);
        if (!spectrum.IsOk) return Fail(DynamicsDisposition.Refused, $"the Jacobian eigenvalues failed: {spectrum.Diagnostic}");
        var values = spectrum.Value!.ToImmutableArray();
        var scale = Math.Max(1, values.Max(static v => v.Magnitude));
        if (values.Any(v => Math.Abs(v.Real) <= 1e-10 * scale))
            return Fail(DynamicsDisposition.Refused, "the equilibrium is not hyperbolic (an eigenvalue has zero real part); use the centre-manifold route", values);
        var selected = values.Where(v => kind == ManifoldKind.Unstable ? v.Real > 0 : v.Real < 0).ToList();
        switch (selected.Count)
        {
            case 0: return Fail(DynamicsDisposition.Refused, $"the equilibrium has no {label} direction", values);
            case 1: return Fail(DynamicsDisposition.Refused, $"the {label} manifold is one-dimensional; it is computed as a curve, not a surface", values);
            case 2: break;
            default:
                return Fail(selected.Count == n ? DynamicsDisposition.Refused : DynamicsDisposition.ResourceLimited,
                    selected.Count == n ? $"every eigenvalue is {label}, so the {label} manifold is a neighbourhood of the equilibrium"
                        : $"the {label} manifold has dimension {selected.Count}; only two-dimensional local manifolds are computed", values);
        }

        var point = equilibrium.Select(ToDouble).ToImmutableArray();
        if (!forceNumeric && RationalSplit(exactJacobian, kind) is { } split)
        {
            var (graphNames, normalNames) = InvariantGraph.Names(field, split, 2);
            var outcome = InvariantGraph.Solve(field.TranslatedTo(equilibrium), split, 2, order, graphNames, normalNames);
            if (outcome.Solution is not { } solution) return Fail(outcome.Disposition, outcome.Detail, values);
            var transform = new DenseMatrix(n, n, Enumerable.Range(0, n * n).Select(k => ToDouble(split[k / n, k % n])));
            var graph = solution.Graph.Select(component => component.Terms.Select(t =>
                new SurfaceTerm(t.Key.Exponents.GetValueOrDefault(graphNames[0]), t.Key.Exponents.GetValueOrDefault(graphNames[1]), ToDouble(t.Value))).ToImmutableArray()).ToImmutableArray();
            return new(kind, values, DynamicsDisposition.Proven, AmpStatus.Exact,
                $"{label} surface over the rational kernel of the selected quadratic factor, exact through degree {order} in ({graphNames[0]}, {graphNames[1]}); {outcome.Detail}; local only",
                point, transform, transform.Inverse().Value, graph, solution, order);
        }
        return Numeric(field, point, jacobian, values, selected, kind, order);
    }

    /// <summary>
    /// T = [ker q(J) | ker p(J)] when the characteristic polynomial factors over the rationals as q·p with q the quadratic of the selected side and p the
    /// cofactor strictly on the other side; null when a factor is not split here or straddles the imaginary axis.
    /// </summary>
    private static ExactMatrix? RationalSplit(ExactMatrix jacobian, ManifoldKind kind)
    {
        var characteristic = jacobian.CharacteristicPolynomial();
        if (!characteristic.IsOk) return null;
        var factorization = PolynomialFactoring.Factor(new RPoly(characteristic.Value));
        if (factorization.Unfactored.Length > 0) return null;
        var (q, p) = (RPoly.One, RPoly.One);
        foreach (var factor in factorization.Factors)
        {
            var coefficients = factor.Poly.Coefficients;
            var mirrored = coefficients.Select((c, k) => k % 2 == 0 ? c : -c).ToArray();
            var (stable, unstable) = (InvariantGraph.IsHurwitz(coefficients), InvariantGraph.IsHurwitz(mirrored));
            if (!stable && !unstable) return null;
            var power = factor.Poly.Pow(factor.Multiplicity);
            if (stable == (kind == ManifoldKind.Stable)) q = q.Mul(power); else p = p.Mul(power);
        }
        if (q.Degree != 2) return null;
        var n = jacobian.Rows;
        var tangent = jacobian.EvaluatePolynomial([.. q.Coefficients]).NullSpaceBasis();
        var complement = jacobian.EvaluatePolynomial([.. p.Coefficients]).NullSpaceBasis();
        if (tangent.Length != 2 || complement.Length != n - 2) return null;
        var columns = tangent.Concat(complement).ToArray();
        return new ExactMatrix(n, n, Enumerable.Range(0, n * n).Select(k => columns[k % n][k / n]));
    }

    private static LocalInvariantSurface Numeric(PolynomialVectorField field, ImmutableArray<double> point, DenseMatrix jacobian, ImmutableArray<Complex> values,
        List<Complex> selected, ManifoldKind kind, int order)
    {
        var label = kind == ManifoldKind.Unstable ? "unstable" : "stable";
        LocalInvariantSurface Fail(DynamicsDisposition disposition, string detail) => new(kind, values, disposition, AmpStatus.Numerical, detail);
        var n = field.Dimension;
        var (n1, n2) = (2, n - 2);

        // q(λ) = λ² − (λ₁ + λ₂)λ + λ₁λ₂ has real coefficients; its kernel at J is the selected subspace and its range the invariant complement.
        var sum = (selected[0] + selected[1]).Real;
        var product = (selected[0] * selected[1]).Real;
        var quadratic = jacobian * jacobian - sum * jacobian + product * DenseMatrix.Identity(n);
        var svd = DenseSpectral.SingularValueDecomposition(quadratic);
        if (!svd.IsOk) return Fail(DynamicsDisposition.Unknown, $"the singular value decomposition of the selected quadratic failed: {svd.Diagnostic}");
        var ascending = Enumerable.Range(0, n).OrderBy(j => svd.Value!.SingularValues[j]).ToArray();
        var sigma = svd.Value!.SingularValues;
        var largest = sigma.Max();
        if (sigma[ascending[1]] > SplitTolerance * largest || sigma[ascending[2]] < 1e-6 * largest)
            return Fail(DynamicsDisposition.Contradiction, "the kernel of the selected quadratic at J is not cleanly two-dimensional in double precision");
        var columns = new List<double[]> { svd.Value.V.Column(ascending[0]), svd.Value.V.Column(ascending[1]) };
        columns.AddRange(ascending.Skip(2).Select(j => svd.Value.U.Column(j)));
        var transform = DenseMatrix.FromColumns(columns);
        var inverse = transform.Inverse();
        if (!inverse.IsOk) return Fail(DynamicsDisposition.Contradiction, "the tangent plane and its complement do not span the state space");
        var tinv = inverse.Value!;

        // The linear part in the new coordinates must be block diagonal to rounding.
        var block = tinv * jacobian * transform;
        var size = Math.Max(1, block.FrobeniusNorm());
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if ((i < n1) != (j < n1) && Math.Abs(block[i, j]) > SplitTolerance * size)
                    return Fail(DynamicsDisposition.Contradiction, "the computed tangent plane is not invariant under the linear part to rounding");

        // G(w) = T⁻¹F(x* + Tw) with the linear part removed: the nonlinear terms N(w), as double polynomials in w.
        var degree = Math.Max(1, field.Components.Max(static c => c.IsZero ? 0 : c.TotalDegree));
        var x = Enumerable.Range(0, n).Select(i =>
        {
            var p = DoublePolynomial.Constant(n, point[i]);
            for (var j = 0; j < n; j++) p = p.Add(DoublePolynomial.Variable(n, j).Scale(transform[i, j]));
            return p;
        }).ToArray();
        var image = field.Components.Select(c => DoublePolynomial.Substitute(c, field.Variables, x, degree)).ToArray();
        var nonlinear = new DoublePolynomial[n];
        for (var i = 0; i < n; i++)
        {
            var g = DoublePolynomial.Zero(n);
            for (var j = 0; j < n; j++) g = g.Add(image[j].Scale(tinv[i, j]));
            if (Math.Abs(g.Coefficient(new int[n])) > SplitTolerance * Math.Max(1, image.Max(static p => p.MaxAbs())))
                return Fail(DynamicsDisposition.Contradiction, "the translated field does not vanish at the equilibrium to rounding");
            nonlinear[i] = g.WithoutDegreesBelow(2);
        }
        var au = new double[2, 2] { { block[0, 0], block[0, 1] }, { block[1, 0], block[1, 1] } };
        var av = new double[n2, n2];
        for (var i = 0; i < n2; i++) for (var j = 0; j < n2; j++) av[i, j] = block[n1 + i, n1 + j];

        var h = Enumerable.Range(0, n2).Select(_ => DoublePolynomial.Zero(n1)).ToArray();
        for (var k = 2; k <= order; k++)
        {
            var residual = Residual(nonlinear, au, av, h, n, k);
            var monomials = Enumerable.Range(0, k + 1).Select(a => new[] { a, k - a }).ToArray();
            var m = monomials.Length;
            var unknowns = n2 * m;
            var matrix = new double[unknowns * unknowns];
            var rhs = new double[unknowns];
            int Index(int component, int s1Power) => component * m + s1Power;
            for (var i = 0; i < n2; i++)
            {
                foreach (var mono in monomials)
                {
                    var (a, b) = (mono[0], mono[1]);
                    var column = Index(i, a);
                    // Dh·A_u s for h = s₁^a s₂^b: a·s₁^(a−1)s₂^b·(A₀₀s₁ + A₀₁s₂) + b·s₁^a s₂^(b−1)·(A₁₀s₁ + A₁₁s₂).
                    if (a > 0) { matrix[Index(i, a) * unknowns + column] += a * au[0, 0]; matrix[Index(i, a - 1) * unknowns + column] += a * au[0, 1]; }
                    if (b > 0) { matrix[Index(i, a + 1) * unknowns + column] += b * au[1, 0]; matrix[Index(i, a) * unknowns + column] += b * au[1, 1]; }
                    for (var r = 0; r < n2; r++) matrix[Index(r, a) * unknowns + column] -= av[r, i];
                }
                foreach (var mono in monomials) rhs[Index(i, mono[0])] = -residual[i].Coefficient(mono);
            }
            var system = new DenseMatrix(unknowns, unknowns, matrix);
            var solved = system.Solve(rhs);
            if (!solved.IsOk)
                return Fail(DynamicsDisposition.Contradiction, $"order {k}: the homological equation could not be solved in double precision ({solved.Diagnostic}), although the spectrum excludes resonance");
            for (var i = 0; i < n2; i++)
                foreach (var mono in monomials)
                    h[i] = h[i].WithTerm(mono, solved.Value![Index(i, mono[0])]);
        }

        var check = Residual(nonlinear, au, av, h, n, order);
        var worst = check.Max(static r => r.MaxAbs());
        var magnitude = (1 + h.Max(static p => p.MaxAbs())) * (1 + nonlinear.Max(static p => p.MaxAbs()));
        if (worst > 1e-8 * magnitude)
            return Fail(DynamicsDisposition.Contradiction, $"the computed surface leaves an invariance residual of {worst:G3} through degree {order}");

        var graph = h.Select(p => p.Terms.Where(static t => t.Value != 0).Select(t => new SurfaceTerm(t.Key[0], t.Key[1], t.Value)).ToImmutableArray()).ToImmutableArray();
        return new(kind, values, DynamicsDisposition.Proven, AmpStatus.Numerical,
            $"{label} surface over the kernel of the selected quadratic at J, solved in double precision through degree {order}; " +
            $"the invariance residual through that degree is {worst:G3}; the remainder is not bounded and the surface is local only",
            point, transform, tinv, graph, null, order);
    }

    /// <summary>Dh(s)·s' − A_v h − N_v on the graph, through degree <paramref name="order"/>, where s' = A_u s + N_u.</summary>
    private static DoublePolynomial[] Residual(DoublePolynomial[] nonlinear, double[,] au, double[,] av, DoublePolynomial[] h, int n, int order)
    {
        var n2 = h.Length;
        var w = new DoublePolynomial[n];
        w[0] = DoublePolynomial.Variable(2, 0);
        w[1] = DoublePolynomial.Variable(2, 1);
        for (var i = 0; i < n2; i++) w[2 + i] = h[i];
        var image = nonlinear.Select(p => p.Compose(w, order)).ToArray();
        var sPrime = new DoublePolynomial[2];
        for (var i = 0; i < 2; i++) sPrime[i] = w[0].Scale(au[i, 0]).Add(w[1].Scale(au[i, 1])).Add(image[i]);
        var result = new DoublePolynomial[n2];
        for (var i = 0; i < n2; i++)
        {
            var r = image[2 + i].Scale(-1);
            for (var j = 0; j < n2; j++) r = r.Add(h[j].Scale(-av[i, j]));
            for (var j = 0; j < 2; j++) r = r.Add(h[i].Derivative(j).Multiply(sPrime[j], order));
            result[i] = r.Truncate(order);
        }
        return result;
    }

    private static double ToDouble(Rational value) => value.ToDouble();
}

/// <summary>A multivariate polynomial with double coefficients, keyed by exponent vectors. Used only for the numerical surface.</summary>
internal sealed class DoublePolynomial
{
    private readonly int _variables;
    private readonly Dictionary<ExponentKey, double> _terms;

    private DoublePolynomial(int variables, Dictionary<ExponentKey, double> terms) { _variables = variables; _terms = terms; }

    internal IEnumerable<KeyValuePair<int[], double>> Terms => _terms.Select(static t => new KeyValuePair<int[], double>(t.Key.Exponents, t.Value));

    internal static DoublePolynomial Zero(int variables) => new(variables, []);

    internal static DoublePolynomial Constant(int variables, double value) =>
        new(variables, value == 0 ? [] : new() { [new ExponentKey(new int[variables])] = value });

    internal static DoublePolynomial Variable(int variables, int index)
    {
        var exponents = new int[variables];
        exponents[index] = 1;
        return new(variables, new() { [new ExponentKey(exponents)] = 1 });
    }

    internal double Coefficient(int[] exponents) => _terms.GetValueOrDefault(new ExponentKey(exponents));

    internal double MaxAbs() => _terms.Count == 0 ? 0 : _terms.Values.Max(Math.Abs);

    internal DoublePolynomial WithTerm(int[] exponents, double value)
    {
        var terms = new Dictionary<ExponentKey, double>(_terms) { [new ExponentKey([.. exponents])] = value };
        return new(_variables, terms);
    }

    internal DoublePolynomial Add(DoublePolynomial other)
    {
        var terms = new Dictionary<ExponentKey, double>(_terms);
        foreach (var (key, value) in other._terms) terms[key] = terms.GetValueOrDefault(key) + value;
        return new(_variables, terms);
    }

    internal DoublePolynomial Scale(double factor) => new(_variables, _terms.ToDictionary(static t => t.Key, t => t.Value * factor));

    internal DoublePolynomial Multiply(DoublePolynomial other, int maximumDegree)
    {
        var terms = new Dictionary<ExponentKey, double>();
        foreach (var (a, x) in _terms)
            foreach (var (b, y) in other._terms)
            {
                if (a.Degree + b.Degree > maximumDegree) continue;
                var key = new ExponentKey([.. a.Exponents.Zip(b.Exponents, static (p, q) => p + q)]);
                terms[key] = terms.GetValueOrDefault(key) + x * y;
            }
        return new(_variables, terms);
    }

    internal DoublePolynomial Derivative(int index)
    {
        var terms = new Dictionary<ExponentKey, double>();
        foreach (var (key, value) in _terms)
        {
            var e = key.Exponents[index];
            if (e == 0) continue;
            var exponents = (int[])key.Exponents.Clone();
            exponents[index] = e - 1;
            terms[new ExponentKey(exponents)] = value * e;
        }
        return new(_variables, terms);
    }

    internal DoublePolynomial Truncate(int maximumDegree) => new(_variables, _terms.Where(t => t.Key.Degree <= maximumDegree).ToDictionary(static t => t.Key, static t => t.Value));

    internal DoublePolynomial WithoutDegreesBelow(int minimumDegree) => new(_variables, _terms.Where(t => t.Key.Degree >= minimumDegree).ToDictionary(static t => t.Key, static t => t.Value));

    /// <summary>This polynomial with variable i replaced by <paramref name="values"/>[i], through <paramref name="maximumDegree"/>.</summary>
    internal DoublePolynomial Compose(IReadOnlyList<DoublePolynomial> values, int maximumDegree)
    {
        var target = values[0]._variables;
        var result = Zero(target);
        foreach (var (key, value) in _terms)
        {
            var term = Constant(target, value);
            for (var i = 0; i < key.Exponents.Length; i++)
                for (var e = 0; e < key.Exponents[i]; e++) term = term.Multiply(values[i], maximumDegree);
            result = result.Add(term);
        }
        return result;
    }

    /// <summary>An exact polynomial in the named variables with each variable replaced by a double polynomial, through the given degree.</summary>
    internal static DoublePolynomial Substitute(SparsePolynomial polynomial, IReadOnlyList<string> variables, IReadOnlyList<DoublePolynomial> values, int maximumDegree)
    {
        var target = values[0]._variables;
        var result = Zero(target);
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var term = Constant(target, coefficient.ToDouble());
            foreach (var (name, exponent) in monomial.Exponents)
            {
                var index = Enumerable.Range(0, variables.Count).First(i => variables[i].Equals(name, StringComparison.OrdinalIgnoreCase));
                for (var e = 0; e < exponent; e++) term = term.Multiply(values[index], maximumDegree);
            }
            result = result.Add(term);
        }
        return result;
    }

    private readonly struct ExponentKey : IEquatable<ExponentKey>
    {
        internal ExponentKey(int[] exponents) { Exponents = exponents; Degree = exponents.Sum(); }
        internal int[] Exponents { get; }
        internal int Degree { get; }
        public bool Equals(ExponentKey other) => Exponents.AsSpan().SequenceEqual(other.Exponents);
        public override bool Equals(object? obj) => obj is ExponentKey other && Equals(other);
        public override int GetHashCode()
        {
            var hash = new HashCode();
            foreach (var e in Exponents) hash.Add(e);
            return hash.ToHashCode();
        }
    }
}
