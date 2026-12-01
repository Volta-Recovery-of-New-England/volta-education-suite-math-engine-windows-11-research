using System.Globalization;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Conic;
using VoltaMathEngine.Optimization.Nonlinear;

namespace VoltaMathEngine.Optimization.Proximal;

/// <summary>The closed, proper, convex functions whose proximal operators have closed forms here.</summary>
internal enum ProxKind { Zero, L1, L2, Linf, Nuclear, Box, Ball, L1Ball, Simplex, Psd, SpectralBall, Quadratic }

/// <summary>The shape of the argument: a vector is rows × 1; a matrix is stored row-major.</summary>
internal readonly record struct ProxShape(int Rows, int Columns)
{
    internal int Size => Rows * Columns;

    internal static ProxShape Vector(int n) => new(n, 1);
}

/// <summary>
/// Why a proximal operator could not be formed: the decomposition it needs failed, or the argument does not fit the function. The caller reports it as a
/// structured stop, never as a value.
/// </summary>
internal sealed class ProxStop(string message) : Exception(message);

/// <summary>
/// A function g from the registry with its parameters: a weight λ for the norms, a radius r for the balls and the simplex, bounds for a box, and Q and q
/// for the quadratic ½xᵀQx + qᵀx. Each parameter is kept as a rational too when it was given as one, so that the exact checks can use it.
/// </summary>
internal sealed record ProxFunction(ProxKind Kind, double Weight, Rational? ExactWeight, double[]? Lower = null, double[]? Upper = null,
    Rational[]? ExactLower = null, Rational[]? ExactUpper = null, double[][]? Q = null, double[]? Linear = null)
{
    internal bool IsMatrix => Kind is ProxKind.Nuclear or ProxKind.Psd or ProxKind.SpectralBall;

    internal bool IsIndicator => Kind is ProxKind.Box or ProxKind.Ball or ProxKind.L1Ball or ProxKind.Simplex or ProxKind.Psd or ProxKind.SpectralBall;

    internal bool IsNorm => Kind is ProxKind.L1 or ProxKind.L2 or ProxKind.Linf or ProxKind.Nuclear;

    /// <summary>The dimension the parameters fix, or null when g applies in any dimension.</summary>
    internal int? Dimension => Kind switch
    {
        ProxKind.Box => Lower!.Length,
        ProxKind.Quadratic => Q!.Length,
        _ => null,
    };

    internal string Text => Kind switch
    {
        ProxKind.Zero => "g = 0",
        ProxKind.L1 => $"g(x) = λ‖x‖₁ with λ = {Show(Weight, ExactWeight)}",
        ProxKind.L2 => $"g(x) = λ‖x‖₂ with λ = {Show(Weight, ExactWeight)}",
        ProxKind.Linf => $"g(x) = λ‖x‖∞ with λ = {Show(Weight, ExactWeight)}",
        ProxKind.Nuclear => $"g(X) = λ‖X‖_* (the sum of the singular values) with λ = {Show(Weight, ExactWeight)}",
        ProxKind.Box => $"the indicator of the box {BoxText()}",
        ProxKind.Ball => $"the indicator of the Euclidean ball ‖x‖₂ ≤ {Show(Weight, ExactWeight)}",
        ProxKind.L1Ball => $"the indicator of the ℓ₁ ball ‖x‖₁ ≤ {Show(Weight, ExactWeight)}",
        ProxKind.Simplex => $"the indicator of the simplex x ≥ 0, Σ xᵢ = {Show(Weight, ExactWeight)}",
        ProxKind.Psd => "the indicator of the cone of positive semidefinite matrices",
        ProxKind.SpectralBall => $"the indicator of the spectral-norm ball ‖X‖₂ ≤ {Show(Weight, ExactWeight)}",
        _ => "g(x) = ½xᵀQx + qᵀx",
    };

    /// <summary>What the proximal operator is, in words.</summary>
    internal string Rule => Kind switch
    {
        ProxKind.Zero => "the identity",
        ProxKind.L1 => "soft thresholding at tλ in each coordinate",
        ProxKind.L2 => "block soft thresholding: v scaled by max(0, 1 − tλ/‖v‖₂)",
        ProxKind.Linf => "v − Π(v), with Π the projection onto the ℓ₁ ball of radius tλ, the unit ball of the dual norm scaled by tλ (Parikh and Boyd, (6.7) and (6.8))",
        ProxKind.Nuclear => "the singular values shrunk by tλ, from a singular value decomposition",
        ProxKind.Box => "the projection onto the box, clipping each coordinate; it does not depend on t",
        ProxKind.Ball => "the projection onto the ball, v scaled by min(1, r/‖v‖₂); it does not depend on t",
        ProxKind.L1Ball => "the projection onto the ℓ₁ ball, by sorting |v|; it does not depend on t",
        ProxKind.Simplex => "the projection onto the simplex, by sorting v and subtracting the threshold θ; it does not depend on t",
        ProxKind.Psd => "the projection onto the cone, clipping the negative eigenvalues to 0; it does not depend on t",
        ProxKind.SpectralBall => "the projection onto the ball, clipping the singular values at r; it does not depend on t",
        _ => "the solution of (I + tQ)x = v − tq",
    };

    private string BoxText()
    {
        static string Bound(double value, Rational? exact) => double.IsNegativeInfinity(value) ? "−∞" : double.IsPositiveInfinity(value) ? "∞" : Show(value, exact);
        var parts = Lower!.Select((lo, i) => $"[{Bound(lo, ExactLower?[i])}, {Bound(Upper![i], ExactUpper?[i])}]").ToList();
        return parts.Distinct(StringComparer.Ordinal).Count() == 1 ? $"{parts[0]}^{parts.Count}".Replace("^1", "", StringComparison.Ordinal) : string.Join(" × ", parts);
    }

    internal static string Show(double value, Rational? exact) => exact is { } r ? ConvexTextNumber(r) : value.ToString("G10", CultureInfo.InvariantCulture);

    private static string ConvexTextNumber(Rational r) => Convex.ConvexText.Number(r);
}

/// <summary>
/// The proximal operators of the registry, prox_{tg}(v) = argmin_x (g(x) + ‖x − v‖²/(2t)), and the checks that do not trust them: the optimality condition
/// (v − x)/t ∈ ∂g(x), tested through a characterization of ∂g that is coded separately from each prox formula, and Moreau's decomposition
/// v = prox_{tg}(v) + t·prox_{g*/t}(v/t) against the conjugate's own closed form. A norm λ‖·‖ has u ∈ ∂g(x) exactly when ‖u‖_* ≤ λ and ⟨u, x⟩ = λ‖x‖,
/// with ‖·‖_* the dual norm; the indicator of a convex set C has w in the normal cone at x ∈ C exactly when the support function σ_C(w) equals ⟨w, x⟩.
/// </summary>
internal static class ProximalRegistry
{
    /// <summary>The relative tolerance of the numerical optimality and Moreau checks.</summary>
    internal const double Tolerance = 1e-9;

    // ---- the proximal operators ---------------------------------------------------------------------------------------------------------------

    internal static double[] Prox(ProxFunction g, double[] v, double t, ProxShape shape)
    {
        if (!(t > 0) || !double.IsFinite(t)) throw new ProxStop("the step t must be positive and finite");
        if (v.Length != shape.Size) throw new ProxStop($"v has {v.Length} entries, but the shape has {shape.Size}");
        return g.Kind switch
        {
            ProxKind.Zero => (double[])v.Clone(),
            ProxKind.L1 => [.. v.Select(x => SoftThreshold(x, t * g.Weight))],
            ProxKind.L2 => Shrink(v, t * g.Weight),
            ProxKind.Linf => Dense.Add(v, ProjectL1Ball(v, t * g.Weight), -1),
            ProxKind.Nuclear => Singular(v, shape, s => Math.Max(s - t * g.Weight, 0)),
            ProxKind.Box => [.. v.Select((x, i) => Math.Min(Math.Max(x, g.Lower![i]), g.Upper![i]))],
            ProxKind.Ball => Dense.Norm(v) <= g.Weight ? (double[])v.Clone() : Dense.Scale(v, g.Weight / Dense.Norm(v)),
            ProxKind.L1Ball => ProjectL1Ball(v, g.Weight),
            ProxKind.Simplex => ProjectSimplex(v, g.Weight),
            ProxKind.Psd => Eigen(v, shape, static l => Math.Max(l, 0)),
            ProxKind.SpectralBall => Singular(v, shape, s => Math.Min(s, g.Weight)),
            _ => QuadraticProx(g, v, t),
        };
    }

    internal static double SoftThreshold(double x, double k) => x > k ? x - k : x < -k ? x + k : 0;

    private static double[] Shrink(double[] v, double k)
    {
        var norm = Dense.Norm(v);
        return norm <= k ? new double[v.Length] : Dense.Scale(v, 1 - k / norm);
    }

    /// <summary>The projection onto {x ≥ 0, Σ xᵢ = r}: sort v decreasingly, find the threshold θ, and clip v − θ at 0 (Parikh and Boyd, §6.2.5).</summary>
    internal static double[] ProjectSimplex(double[] v, double r)
    {
        var u = v.OrderByDescending(static x => x).ToArray();
        var sum = 0.0;
        var theta = 0.0;
        for (var j = 0; j < u.Length; j++)
        {
            sum += u[j];
            var candidate = (sum - r) / (j + 1);
            if (u[j] - candidate > 0) theta = candidate;
        }
        return [.. v.Select(x => Math.Max(x - theta, 0))];
    }

    internal static double[] ProjectL1Ball(double[] v, double r)
    {
        if (v.Sum(Math.Abs) <= r) return (double[])v.Clone();
        var w = ProjectSimplex([.. v.Select(Math.Abs)], r);
        return [.. w.Select((x, i) => Math.Sign(v[i]) * x)];
    }

    private static double[] QuadraticProx(ProxFunction g, double[] v, double t)
    {
        var n = v.Length;
        var m = Dense.Zero(n, n);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                m[i][j] = (i == j ? 1 : 0) + t * g.Q![i][j];
        var l = Dense.Cholesky(m) ?? throw new ProxStop("I + tQ is not positive definite, so g is not convex");
        return Dense.CholeskySolve(l, Dense.Add(v, g.Linear!, -t));
    }

    private static double[][] Rows(double[] v, ProxShape shape) => [.. Enumerable.Range(0, shape.Rows).Select(i => v.Skip(i * shape.Columns).Take(shape.Columns).ToArray())];

    private static double[] Flat(double[][] m) => [.. m.SelectMany(static row => row)];

    /// <summary>The singular values of the matrix v, from a singular value decomposition.</summary>
    internal static double[] SingularValues(double[] v, ProxShape shape) => Svd(v, shape).SingularValues;

    private static Svd Svd(double[] v, ProxShape shape)
    {
        var outcome = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(Rows(v, shape)));
        if (!outcome.IsOk || outcome.Value is not { } svd) throw new ProxStop("the singular value decomposition did not converge");
        return svd;
    }

    /// <summary>U diag(map(σ)) Vᵀ from a singular value decomposition of v.</summary>
    private static double[] Singular(double[] v, ProxShape shape, Func<double, double> map)
    {
        var svd = Svd(v, shape);
        var k = svd.SingularValues.Length;
        var result = new double[shape.Size];
        for (var i = 0; i < shape.Rows; i++)
            for (var j = 0; j < shape.Columns; j++)
            {
                var s = 0.0;
                for (var p = 0; p < k; p++) s += svd.U[i, p] * map(svd.SingularValues[p]) * svd.V[j, p];
                result[i * shape.Columns + j] = s;
            }
        return result;
    }

    /// <summary>Q diag(map(λ)) Qᵀ from an eigendecomposition of the symmetric matrix v.</summary>
    private static double[] Eigen(double[] v, ProxShape shape, Func<double, double> map)
    {
        if (shape.Rows != shape.Columns) throw new ProxStop("the positive semidefinite cone holds square matrices");
        var (values, vectors) = Dense.SymmetricEigen(Rows(v, shape)) ?? throw new ProxStop("the eigendecomposition did not converge");
        var n = shape.Rows;
        var result = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var s = 0.0;
                for (var p = 0; p < n; p++) s += vectors[i][p] * map(values[p]) * vectors[j][p];
                result[i * n + j] = s;
            }
        return result;
    }

    // ---- values -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>g(x), with +∞ for an indicator outside its set by more than the tolerance.</summary>
    internal static double Value(ProxFunction g, double[] x, ProxShape shape) => g.Kind switch
    {
        ProxKind.Zero => 0,
        ProxKind.L1 => g.Weight * x.Sum(Math.Abs),
        ProxKind.L2 => g.Weight * Dense.Norm(x),
        ProxKind.Linf => g.Weight * Dense.NormInf(x),
        ProxKind.Nuclear => g.Weight * SingularValues(x, shape).Sum(),
        ProxKind.Quadratic => 0.5 * Dense.Dot(x, Dense.Times(g.Q!, x)) + Dense.Dot(g.Linear!, x),
        _ => Violation(g, x, shape) <= Tolerance * (1 + Dense.NormInf(x) + g.Weight) ? 0 : double.PositiveInfinity,
    };

    /// <summary>How far x is outside the set of an indicator: 0 inside.</summary>
    internal static double Violation(ProxFunction g, double[] x, ProxShape shape) => g.Kind switch
    {
        ProxKind.Box => x.Select((xi, i) => Math.Max(Math.Max(g.Lower![i] - xi, xi - g.Upper![i]), 0)).DefaultIfEmpty(0).Max(),
        ProxKind.Ball => Math.Max(Dense.Norm(x) - g.Weight, 0),
        ProxKind.L1Ball => Math.Max(x.Sum(Math.Abs) - g.Weight, 0),
        ProxKind.Simplex => Math.Max(Math.Abs(x.Sum() - g.Weight), x.Select(static xi => Math.Max(-xi, 0)).DefaultIfEmpty(0).Max()),
        ProxKind.Psd => Math.Max(Asymmetry(x, shape), Math.Max(-SmallestEigenvalue(x, shape), 0)),
        ProxKind.SpectralBall => Math.Max(SingularValues(x, shape).DefaultIfEmpty(0).Max() - g.Weight, 0),
        _ => 0,
    };

    private static double Asymmetry(double[] x, ProxShape shape)
    {
        var worst = 0.0;
        for (var i = 0; i < shape.Rows; i++)
            for (var j = 0; j < i; j++)
                worst = Math.Max(worst, Math.Abs(x[i * shape.Columns + j] - x[j * shape.Columns + i]));
        return worst;
    }

    private static double SmallestEigenvalue(double[] x, ProxShape shape) => (Dense.SymmetricEigen(Rows(x, shape)) ?? throw new ProxStop("the eigendecomposition did not converge")).Values[0];

    private static double LargestEigenvalue(double[] x, ProxShape shape) => (Dense.SymmetricEigen(Rows(x, shape)) ?? throw new ProxStop("the eigendecomposition did not converge")).Values[^1];

    // ---- the optimality condition --------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// How far (v − x)/t is from ∂g(x), relative to the size of the data, computed without the prox formula: for a norm, the excess of the dual norm of
    /// u = (v − x)/t over λ plus the gap |⟨u, x⟩ − λ‖x‖|; for an indicator, the violation of x plus the gap σ_C(w) − ⟨w, x⟩ with w = v − x (a cone has
    /// σ_K(w) = 0 when w is in the polar cone and +∞ otherwise); for a quadratic, ‖u − (Qx + q)‖; for g = 0, ‖u‖. Small means x is the prox.
    /// </summary>
    internal static double OptimalityResidual(ProxFunction g, double[] v, double[] x, double t, ProxShape shape)
    {
        var w = Dense.Add(v, x, -1);
        var u = Dense.Scale(w, 1 / t);
        var size = 1 + Dense.NormInf(v) + Dense.NormInf(x) + g.Weight;
        switch (g.Kind)
        {
            case ProxKind.Zero:
                return Dense.NormInf(u) / (1 + Dense.NormInf(v) / t);
            case ProxKind.Quadratic:
                return Dense.NormInf(Dense.Add(u, Dense.Add(Dense.Times(g.Q!, x), g.Linear!), -1)) / (1 + Dense.NormInf(v) / t + Dense.NormInf(g.Linear!));
            case ProxKind.L1 or ProxKind.L2 or ProxKind.Linf or ProxKind.Nuclear:
            {
                var (dual, norm) = g.Kind switch
                {
                    ProxKind.L1 => (Dense.NormInf(u), x.Sum(Math.Abs)),
                    ProxKind.L2 => (Dense.Norm(u), Dense.Norm(x)),
                    ProxKind.Linf => (u.Sum(Math.Abs), Dense.NormInf(x)),
                    _ => (SingularValues(u, shape).DefaultIfEmpty(0).Max(), SingularValues(x, shape).Sum()),
                };
                var excess = Math.Max(dual - g.Weight, 0) / (1 + g.Weight);
                var gap = Math.Abs(Dense.Dot(u, x) - g.Weight * norm) / ((1 + dual + g.Weight) * (1 + norm));
                return excess + gap;
            }
            default:
            {
                var violation = Violation(g, x, shape) / size;
                double support;
                switch (g.Kind)
                {
                    case ProxKind.Box:
                        support = 0;
                        for (var i = 0; i < w.Length; i++)
                        {
                            var bound = w[i] > 0 ? g.Upper![i] : w[i] < 0 ? g.Lower![i] : 0;
                            if (double.IsInfinity(bound)) return double.PositiveInfinity;
                            support += w[i] * bound;
                        }
                        break;
                    case ProxKind.Ball: support = g.Weight * Dense.Norm(w); break;
                    case ProxKind.L1Ball: support = g.Weight * Dense.NormInf(w); break;
                    case ProxKind.Simplex: support = g.Weight * w.DefaultIfEmpty(0).Max(); break;
                    case ProxKind.Psd:
                        // The polar of the cone is the negative semidefinite cone: σ_K(w) = 0 when w ⪯ 0, and +∞ otherwise.
                        violation += Math.Max(LargestEigenvalue(Symmetrized(w, shape), shape), 0) / size;
                        support = 0;
                        break;
                    default: support = g.Weight * SingularValues(w, shape).Sum(); break;
                }
                return violation + Math.Abs(support - Dense.Dot(w, x)) / (size * (1 + Dense.NormInf(w)) * (1 + Dense.NormInf(x)));
            }
        }
    }

    private static double[] Symmetrized(double[] w, ProxShape shape)
    {
        var s = new double[w.Length];
        for (var i = 0; i < shape.Rows; i++)
            for (var j = 0; j < shape.Columns; j++)
                s[i * shape.Columns + j] = (w[i * shape.Columns + j] + w[j * shape.Columns + i]) / 2;
        return s;
    }

    // ---- conjugates and Moreau's decomposition -------------------------------------------------------------------------------------------------

    /// <summary>
    /// The conjugate g* when it is in the registry, and whether its prox is computed independently of g's: (λ‖·‖₁)* is the indicator of the box
    /// [−λ, λ]ⁿ, (λ‖·‖₂)* the indicator of the ball of radius λ, (λ‖·‖∞)* the indicator of the ℓ₁ ball of radius λ, (λ‖·‖_*)* the indicator of the
    /// spectral-norm ball of radius λ, 0* the indicator of {0}, and (½xᵀQx + qᵀx)* = ½(y − q)ᵀQ⁻¹(y − q) for Q positive definite. The ℓ∞ prox is
    /// itself computed through the ℓ₁ ball, and the nuclear prox and the spectral-ball projection share one singular value decomposition, so for those
    /// two pairs Moreau's decomposition is a consistency check, not an independent one. The pairs run both ways, since g** = g for g closed and convex:
    /// a box [−λ, λ]ⁿ, a ball, an ℓ₁ ball and a spectral-norm ball have the norms as conjugates. Null when g* is not registered.
    /// </summary>
    internal static (ProxFunction Conjugate, bool Independent)? Conjugate(ProxFunction g, int dimension)
    {
        Rational[] Fill(Rational? r) => r is { } value ? [.. Enumerable.Repeat(value, dimension)] : null!;
        switch (g.Kind)
        {
            case ProxKind.Zero:
                return (new(ProxKind.Box, 0, Rational.Zero, new double[dimension], new double[dimension], Fill(Rational.Zero), Fill(Rational.Zero)), true);
            case ProxKind.L1:
                return (new(ProxKind.Box, g.Weight, g.ExactWeight, [.. Enumerable.Repeat(-g.Weight, dimension)], [.. Enumerable.Repeat(g.Weight, dimension)],
                    g.ExactWeight is { } l ? Fill(-l) : null, g.ExactWeight is { } h ? Fill(h) : null), true);
            case ProxKind.L2: return (new(ProxKind.Ball, g.Weight, g.ExactWeight), true);
            case ProxKind.Linf: return (new(ProxKind.L1Ball, g.Weight, g.ExactWeight), false);
            case ProxKind.Nuclear: return (new(ProxKind.SpectralBall, g.Weight, g.ExactWeight), false);
            case ProxKind.Quadratic:
            {
                var n = g.Q!.Length;
                var factor = Dense.Cholesky(g.Q);
                if (factor is null) return null;
                var inverse = Dense.Zero(n, n);
                for (var j = 0; j < n; j++)
                {
                    var unit = new double[n];
                    unit[j] = 1;
                    var column = Dense.CholeskySolve(factor, unit);
                    for (var i = 0; i < n; i++) inverse[i][j] = column[i];
                }
                // ½(y − q)ᵀQ⁻¹(y − q) = ½yᵀQ⁻¹y − (Q⁻¹q)ᵀy + constant, and a constant does not change a prox.
                return (new(ProxKind.Quadratic, 0, null, Q: inverse, Linear: Dense.Scale(Dense.Times(inverse, g.Linear!), -1)), true);
            }
            case ProxKind.Box when g.Lower!.Zip(g.Upper!).All(static b => b.First == -b.Second) && g.Upper!.Distinct().Count() == 1:
                return (new(ProxKind.L1, g.Upper![0], g.ExactUpper?[0]), true);
            case ProxKind.Ball: return (new(ProxKind.L2, g.Weight, g.ExactWeight), true);
            case ProxKind.L1Ball: return (new(ProxKind.Linf, g.Weight, g.ExactWeight), false);
            case ProxKind.SpectralBall: return (new(ProxKind.Nuclear, g.Weight, g.ExactWeight), false);
            default:
                return null;
        }
    }

    /// <summary>prox_{s·g*}(w) = w − s·prox_{g/s}(w/s), from Moreau's decomposition; this gives the prox of the conjugate of any registered g.</summary>
    internal static double[] ConjugateProx(ProxFunction g, double[] w, double s, ProxShape shape) =>
        Dense.Add(w, Prox(g, Dense.Scale(w, 1 / s), 1 / s, shape), -s);

    /// <summary>‖v − prox_{tg}(v) − t·prox_{g*/t}(v/t)‖∞ relative to ‖v‖∞, with both proxes from their own closed forms.</summary>
    internal static double MoreauResidual(ProxFunction g, ProxFunction conjugate, double[] v, double t, ProxShape shape)
    {
        var first = Prox(g, v, t, shape);
        var second = Dense.Scale(Prox(conjugate, Dense.Scale(v, 1 / t), 1 / t, shape), t);
        return Dense.NormInf(Dense.Add(v, Dense.Add(first, second), -1)) / (1 + Dense.NormInf(v));
    }

    // ---- exact versions ------------------------------------------------------------------------------------------------------------------------

    /// <summary>Whether g has an exact rational prox: its parameters are rational and its prox is piecewise linear with rational breakpoints.</summary>
    internal static bool HasExactProx(ProxFunction g) => g.Kind switch
    {
        ProxKind.Zero => true,
        ProxKind.L1 or ProxKind.Linf or ProxKind.L1Ball or ProxKind.Simplex => g.ExactWeight is not null,
        ProxKind.Box => g.ExactLower is not null && g.ExactUpper is not null && g.Lower!.All(double.IsFinite) && g.Upper!.All(double.IsFinite),
        _ => false,
    };

    /// <summary>The exact prox for the kinds of <see cref="HasExactProx"/>, by the same rules in rational arithmetic.</summary>
    internal static Rational[] ExactProx(ProxFunction g, IReadOnlyList<Rational> v, Rational t) => g.Kind switch
    {
        ProxKind.Zero => [.. v],
        ProxKind.L1 => [.. v.Select(x => ExactSoft(x, t * g.ExactWeight!.Value))],
        ProxKind.Linf => [.. v.Zip(ExactL1Ball(v, t * g.ExactWeight!.Value), static (a, b) => a - b)],
        ProxKind.L1Ball => ExactL1Ball(v, g.ExactWeight!.Value),
        ProxKind.Simplex => ExactSimplex(v, g.ExactWeight!.Value),
        _ => [.. v.Select((x, i) => Max(Min(x, g.ExactUpper![i]), g.ExactLower![i]))],
    };

    /// <summary>
    /// The optimality condition checked exactly, by the same characterization of ∂g as the numerical check: for λ‖·‖₁ and λ‖·‖∞, ‖u‖_* ≤ λ and
    /// ⟨u, x⟩ = λ‖x‖; for the box, the ℓ₁ ball and the simplex, x in the set and σ_C(w) = ⟨w, x⟩; for g = 0, x = v. Null with the reason when it fails.
    /// </summary>
    internal static string? ExactOptimality(ProxFunction g, IReadOnlyList<Rational> v, IReadOnlyList<Rational> x, Rational t)
    {
        var w = v.Zip(x, static (a, b) => a - b).ToArray();
        var u = w.Select(e => e / t).ToArray();
        var inner = Rational.Zero;
        for (var i = 0; i < w.Length; i++) inner += w[i] * x[i];
        switch (g.Kind)
        {
            case ProxKind.Zero:
                return w.All(static e => e == Rational.Zero) ? null : "x ≠ v";
            case ProxKind.L1 or ProxKind.Linf:
            {
                var l1 = g.Kind == ProxKind.L1;
                var dual = l1 ? MaxAbs(u) : SumAbs(u);
                var norm = l1 ? SumAbs(x) : MaxAbs(x);
                var lambda = g.ExactWeight!.Value;
                if (dual > lambda) return $"the dual norm of (v − x)/t is {Convex.ConvexText.Number(dual)}, above λ = {Convex.ConvexText.Number(lambda)}";
                return inner / t == lambda * norm ? null : $"⟨(v − x)/t, x⟩ = {Convex.ConvexText.Number(inner / t)}, not λ‖x‖ = {Convex.ConvexText.Number(lambda * norm)}";
            }
            default:
            {
                Rational support;
                switch (g.Kind)
                {
                    case ProxKind.Box:
                        for (var i = 0; i < x.Count; i++)
                            if (x[i] < g.ExactLower![i] || x[i] > g.ExactUpper![i]) return $"x{i + 1} = {Convex.ConvexText.Number(x[i])} is outside the box";
                        support = Rational.Zero;
                        for (var i = 0; i < w.Length; i++) support += w[i] * (w[i] > Rational.Zero ? g.ExactUpper![i] : g.ExactLower![i]);
                        break;
                    case ProxKind.L1Ball:
                        if (SumAbs(x) > g.ExactWeight!.Value) return "x is outside the ℓ₁ ball";
                        support = g.ExactWeight!.Value * MaxAbs(w);
                        break;
                    default:
                        if (x.Any(static e => e < Rational.Zero) || Sum(x) != g.ExactWeight!.Value) return "x is not in the simplex";
                        support = g.ExactWeight!.Value * w.Aggregate(w.Length == 0 ? Rational.Zero : w[0], Max);
                        break;
                }
                return support == inner ? null : $"σ_C(v − x) = {Convex.ConvexText.Number(support)}, not ⟨v − x, x⟩ = {Convex.ConvexText.Number(inner)}, so v − x is not in the normal cone at x";
            }
        }
    }

    private static Rational ExactSoft(Rational x, Rational k) => x > k ? x - k : x < -k ? x + k : Rational.Zero;

    private static Rational[] ExactSimplex(IReadOnlyList<Rational> v, Rational r)
    {
        var u = v.OrderByDescending(static x => x).ToArray();
        var sum = Rational.Zero;
        var theta = Rational.Zero;
        for (var j = 0; j < u.Length; j++)
        {
            sum += u[j];
            var candidate = (sum - r) / new Rational(j + 1, 1);
            if (u[j] - candidate > Rational.Zero) theta = candidate;
        }
        return [.. v.Select(x => Max(x - theta, Rational.Zero))];
    }

    private static Rational[] ExactL1Ball(IReadOnlyList<Rational> v, Rational r)
    {
        if (SumAbs(v) <= r) return [.. v];
        var w = ExactSimplex([.. v.Select(Abs)], r);
        return [.. w.Select((x, i) => v[i] < Rational.Zero ? -x : x)];
    }

    internal static Rational Abs(Rational x) => x < Rational.Zero ? -x : x;

    private static Rational Max(Rational a, Rational b) => a >= b ? a : b;

    private static Rational Min(Rational a, Rational b) => a <= b ? a : b;

    private static Rational Sum(IEnumerable<Rational> values) => values.Aggregate(Rational.Zero, static (a, b) => a + b);

    private static Rational SumAbs(IEnumerable<Rational> values) => values.Aggregate(Rational.Zero, static (a, b) => a + Abs(b));

    private static Rational MaxAbs(IEnumerable<Rational> values) => values.Aggregate(Rational.Zero, static (a, b) => Max(a, Abs(b)));

    internal static double ToDouble(Rational r) => ConicSolver.ToDouble(r);
}
