using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Conic;

internal enum ConeKind { Free, NonNegative, SecondOrder, RotatedSecondOrder, PositiveSemidefinite, Exponential }

/// <summary>
/// The conventions a cone block can declare. A model uses one convention for each kind of cone; a model that mixes them is rejected with
/// <see cref="Invalid"/>, because the dual of each block is built from the convention it declares.
/// </summary>
internal static class ConeConvention
{
    internal const string Invalid = "invalid:cone-convention";

    /// <summary>The second-order cone {(x, t) : ‖x‖₂ ≤ t}, with t the last coordinate.</summary>
    internal const string SecondOrder = "(x, t)";

    /// <summary>The rotated cone {(x₁, x₂, x₃) : 2 x₁ x₂ ≥ ‖x₃‖², x₁, x₂ ≥ 0}, which is self-dual.</summary>
    internal const string RotatedFactorTwo = "2x1x2";

    /// <summary>The rotated cone {(x₁, x₂, x₃) : x₁ x₂ ≥ ‖x₃‖², x₁, x₂ ≥ 0}, whose dual is {4 y₁ y₂ ≥ ‖y₃‖², y₁, y₂ ≥ 0}.</summary>
    internal const string RotatedNoFactor = "x1x2";

    /// <summary>svec with √2 off the diagonal, so svec(X)ᵀ svec(Y) = tr(XY). Coordinates are stored as the matrix entries, which keeps them rational.</summary>
    internal const string Svec = "svec";

    /// <summary>The upper triangle without scaling, paired by the plain dot product, which is not the trace.</summary>
    internal const string Triangle = "triangle";

    /// <summary>The exponential cone cl{(u, v, w) : v > 0, v e^(u/v) ≤ w}.</summary>
    internal const string Exponential = "(u, v, w)";
}

/// <summary>
/// One block of the cone K. <see cref="Size"/> is the number of coordinates, except for a positive semidefinite block, where it is the matrix order n
/// and the block has n(n + 1)/2 coordinates: the upper triangle read row by row.
/// </summary>
internal sealed record ConeBlock(ConeKind Kind, int Size, string Convention)
{
    internal static ConeBlock Free(int n) => new(ConeKind.Free, n, "");
    internal static ConeBlock NonNegative(int n) => new(ConeKind.NonNegative, n, "");
    internal static ConeBlock SecondOrder(int n) => new(ConeKind.SecondOrder, n, ConeConvention.SecondOrder);
    internal static ConeBlock Rotated(int n, bool factorTwo = true) => new(ConeKind.RotatedSecondOrder, n, factorTwo ? ConeConvention.RotatedFactorTwo : ConeConvention.RotatedNoFactor);
    internal static ConeBlock Psd(int n, bool svec = true) => new(ConeKind.PositiveSemidefinite, n, svec ? ConeConvention.Svec : ConeConvention.Triangle);
    internal static ConeBlock Exponential() => new(ConeKind.Exponential, 3, ConeConvention.Exponential);

    internal int Dimension => Kind == ConeKind.PositiveSemidefinite ? Size * (Size + 1) / 2 : Size;

    /// <summary>The weight of each coordinate in the pairing: 2 off the diagonal of an svec block, so that the pairing is the trace, and 1 otherwise.</summary>
    internal IEnumerable<Rational> Weights()
    {
        if (Kind != ConeKind.PositiveSemidefinite) { for (var k = 0; k < Size; k++) yield return Rational.One; yield break; }
        for (var i = 0; i < Size; i++)
            for (var j = i; j < Size; j++)
                yield return i != j && Convention == ConeConvention.Svec ? new Rational(2, 1) : Rational.One;
    }

    internal string Text => Kind switch
    {
        ConeKind.Free => $"ℝ^{Size} (free)",
        ConeKind.NonNegative => $"ℝ^{Size}₊",
        ConeKind.SecondOrder => $"Q^{Size} = {{(x, t) : ‖x‖ ≤ t}}",
        ConeKind.RotatedSecondOrder => Convention == ConeConvention.RotatedFactorTwo ? $"Q_r^{Size} = {{2 x₁ x₂ ≥ ‖x₃‖², x₁, x₂ ≥ 0}}" : $"{{x₁ x₂ ≥ ‖x₃‖², x₁, x₂ ≥ 0}} in ℝ^{Size}",
        ConeKind.PositiveSemidefinite => $"S^{Size}₊ ({(Convention == ConeConvention.Svec ? "svec with √2 off the diagonal" : "upper triangle without scaling")})",
        _ => "K_exp = cl{(u, v, w) : v > 0, v e^(u/v) ≤ w}",
    };

    internal string DualText => (Kind, Convention) switch
    {
        (ConeKind.Free, _) => $"{{0}}^{Size}",
        (ConeKind.NonNegative, _) => $"ℝ^{Size}₊",
        (ConeKind.SecondOrder, _) => $"Q^{Size} (self-dual)",
        (ConeKind.RotatedSecondOrder, ConeConvention.RotatedFactorTwo) => $"Q_r^{Size} (self-dual)",
        (ConeKind.RotatedSecondOrder, _) => $"{{4 y₁ y₂ ≥ ‖y₃‖², y₁, y₂ ≥ 0}} in ℝ^{Size}",
        (ConeKind.PositiveSemidefinite, ConeConvention.Svec) => $"S^{Size}₊ (self-dual under the trace)",
        (ConeKind.PositiveSemidefinite, _) => $"{{s : S′ ⪰ 0, with S′ᵢᵢ = sᵢᵢ and S′ᵢⱼ = sᵢⱼ/2 off the diagonal}} in ℝ^{Dimension}",
        _ => "K_exp* = cl{(a, b, c) : a < 0, −a e^(b/a) ≤ e c}",
    };
}

/// <summary>
/// A conic program in standard form: minimize ⟨c, x⟩ subject to ⟨aᵢ, x⟩ = bᵢ for each row and x ∈ K, with K the product of <see cref="Cones"/> in order.
/// The pairing ⟨u, v⟩ = Σ wₖ uₖ vₖ uses the weights of the blocks, so it is the standard inner product on the stacked variable, with svec blocks read
/// through their matrix entries. All data are exact rationals.
/// </summary>
internal sealed record ConicModel(ImmutableArray<Rational> C, ImmutableArray<ImmutableArray<Rational>> A, ImmutableArray<Rational> B, ImmutableArray<ConeBlock> Cones)
{
    internal int Variables => C.Length;
    internal int Rows => B.Length;

    internal ImmutableArray<Rational> Weights => [.. Cones.SelectMany(static b => b.Weights())];

    internal Rational Pair(IReadOnlyList<Rational> u, IReadOnlyList<Rational> v)
    {
        var w = Weights;
        var sum = Rational.Zero;
        for (var k = 0; k < w.Length; k++) sum += w[k] * u[k] * v[k];
        return sum;
    }

    /// <summary>The coordinates of each block, as (block, offset) pairs.</summary>
    internal IEnumerable<(ConeBlock Block, int Offset)> Blocks()
    {
        var offset = 0;
        foreach (var block in Cones) { yield return (block, offset); offset += block.Dimension; }
    }

    /// <summary>Why the model is malformed or mixes conventions, or null when it is well formed. A mixed convention starts with <see cref="ConeConvention.Invalid"/>.</summary>
    internal string? Validate()
    {
        foreach (var block in Cones)
        {
            var known = block.Kind switch
            {
                ConeKind.Free or ConeKind.NonNegative => block.Convention.Length == 0,
                ConeKind.SecondOrder => block.Convention == ConeConvention.SecondOrder,
                ConeKind.RotatedSecondOrder => block.Convention is ConeConvention.RotatedFactorTwo or ConeConvention.RotatedNoFactor,
                ConeKind.PositiveSemidefinite => block.Convention is ConeConvention.Svec or ConeConvention.Triangle,
                _ => block.Convention == ConeConvention.Exponential,
            };
            if (!known) return $"{ConeConvention.Invalid}: a {block.Kind} block declares the convention '{block.Convention}', which is not defined for it";
            var minimum = block.Kind switch { ConeKind.RotatedSecondOrder => 2, ConeKind.Exponential => 3, _ => 1 };
            if (block.Size < minimum || (block.Kind == ConeKind.Exponential && block.Size != 3)) return $"a {block.Kind} block of size {block.Size} is not allowed";
        }
        foreach (var kind in new[] { ConeKind.RotatedSecondOrder, ConeKind.PositiveSemidefinite })
        {
            var used = Cones.Where(b => b.Kind == kind).Select(static b => b.Convention).Distinct(StringComparer.Ordinal).ToList();
            if (used.Count > 1)
                return $"{ConeConvention.Invalid}: the model mixes the conventions {string.Join(" and ", used.Select(static u => $"'{u}'"))} for its {(kind == ConeKind.PositiveSemidefinite ? "semidefinite" : "rotated second-order")} blocks";
        }
        var n = Cones.Sum(static b => b.Dimension);
        if (C.Length != n) return $"c has {C.Length} entries, but the cones have {n} coordinates";
        if (A.Length != B.Length) return $"A has {A.Length} rows, but b has {B.Length} entries";
        for (var i = 0; i < A.Length; i++)
            if (A[i].Length != n) return $"row {i + 1} of A has {A[i].Length} entries, but the cones have {n} coordinates";
        return null;
    }
}

/// <summary>Whether coordinates lie in a cone or its dual: true, false, or null when undecided, with the status of the weakest step.</summary>
internal readonly record struct ConeCheck(bool? Holds, AmpStatus Status, string Detail)
{
    internal static ConeCheck Yes(AmpStatus status = AmpStatus.Exact) => new(true, status, "");
    internal static ConeCheck No(string detail, AmpStatus status = AmpStatus.Exact) => new(false, status, detail);
}

/// <summary>
/// Membership in each cone and its dual, and in their interiors, decided exactly for every cone except the exponential cone, whose test needs an
/// exponential: it is exact when the exponent is 0 and otherwise certified from an enclosure. The interior of a free block is the whole space and the
/// relative interior of its dual {0} is {0}, so a free block never blocks strict feasibility.
/// </summary>
internal static class ConeMembership
{
    internal static ConeCheck Member(ConeBlock block, IReadOnlyList<Rational> x, bool interior) => block.Kind switch
    {
        ConeKind.Free => ConeCheck.Yes(),
        ConeKind.NonNegative => Orthant(x, interior),
        ConeKind.SecondOrder => Lorentz(x, interior),
        ConeKind.RotatedSecondOrder => RotatedCone(x, block.Convention == ConeConvention.RotatedFactorTwo ? new Rational(2, 1) : Rational.One, interior),
        ConeKind.PositiveSemidefinite => Semidefinite(Matrix(block, x, dual: false), interior),
        _ => ExponentialCone(x[0], x[1], x[2], interior),
    };

    internal static ConeCheck DualMember(ConeBlock block, IReadOnlyList<Rational> s, bool interior) => block.Kind switch
    {
        ConeKind.Free => s.All(static v => v == Rational.Zero) ? ConeCheck.Yes() : ConeCheck.No("the dual of a free block is {0}, and the slack is not 0"),
        ConeKind.NonNegative => Orthant(s, interior),
        ConeKind.SecondOrder => Lorentz(s, interior),
        ConeKind.RotatedSecondOrder => RotatedCone(s, block.Convention == ConeConvention.RotatedFactorTwo ? new Rational(2, 1) : new Rational(4, 1), interior),
        ConeKind.PositiveSemidefinite => Semidefinite(Matrix(block, s, dual: true), interior),
        _ => DualExponentialCone(s[0], s[1], s[2], interior),
    };

    private static ConeCheck Orthant(IReadOnlyList<Rational> x, bool interior)
    {
        for (var k = 0; k < x.Count; k++)
            if (interior ? x[k] <= Rational.Zero : x[k] < Rational.Zero)
                return ConeCheck.No($"coordinate {k + 1} is {ConvexText.Number(x[k])}, which is not {(interior ? "positive" : "nonnegative")}");
        return ConeCheck.Yes();
    }

    private static ConeCheck Lorentz(IReadOnlyList<Rational> x, bool interior)
    {
        var t = x[^1];
        var norm = Rational.Zero;
        for (var k = 0; k < x.Count - 1; k++) norm += x[k] * x[k];
        if (interior ? t <= Rational.Zero : t < Rational.Zero) return ConeCheck.No($"t = {ConvexText.Number(t)} is not {(interior ? "positive" : "nonnegative")}");
        var gap = t * t - norm;
        return (interior ? gap > Rational.Zero : gap >= Rational.Zero) ? ConeCheck.Yes() : ConeCheck.No($"t² − ‖x‖² = {ConvexText.Number(gap)}, which is not {(interior ? "positive" : "nonnegative")}");
    }

    /// <summary>k x₁ x₂ ≥ ‖x₃‖² with x₁, x₂ ≥ 0, for k = 2 (the self-dual cone), 1 (the cone without the factor 2) or 4 (its dual).</summary>
    private static ConeCheck RotatedCone(IReadOnlyList<Rational> x, Rational k, bool interior)
    {
        if (interior ? x[0] <= Rational.Zero || x[1] <= Rational.Zero : x[0] < Rational.Zero || x[1] < Rational.Zero)
            return ConeCheck.No($"x₁ = {ConvexText.Number(x[0])} and x₂ = {ConvexText.Number(x[1])} are not both {(interior ? "positive" : "nonnegative")}");
        var norm = Rational.Zero;
        for (var j = 2; j < x.Count; j++) norm += x[j] * x[j];
        var gap = k * x[0] * x[1] - norm;
        var factor = k == Rational.One ? "" : $"{ConvexText.Number(k)} ";
        return (interior ? gap > Rational.Zero : gap >= Rational.Zero) ? ConeCheck.Yes() : ConeCheck.No($"{factor}x₁ x₂ − ‖x₃‖² = {ConvexText.Number(gap)}, which is not {(interior ? "positive" : "nonnegative")}");
    }

    /// <summary>The symmetric matrix of a semidefinite block. For the dual of an unscaled triangle block, entries off the diagonal are halved.</summary>
    internal static ExactMatrix Matrix(ConeBlock block, IReadOnlyList<Rational> x, bool dual)
    {
        var n = block.Size;
        var entries = new Rational[n * n];
        var k = 0;
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
            {
                var value = x[k++];
                if (i != j && dual && block.Convention == ConeConvention.Triangle) value /= new Rational(2, 1);
                entries[i * n + j] = value;
                entries[j * n + i] = value;
            }
        return new ExactMatrix(n, n, entries);
    }

    private static ConeCheck Semidefinite(ExactMatrix m, bool interior)
    {
        if (QuadraticForms.Diagonalize(m) is not { } d) return new(null, AmpStatus.Formal, "the matrix was not diagonalized");
        if (d.Inertia.Negative > 0) return ConeCheck.No($"the matrix has inertia {d.Inertia}, with a negative eigenvalue");
        if (interior && d.Inertia.Zero > 0) return ConeCheck.No($"the matrix has inertia {d.Inertia}, so it is singular and lies on the boundary");
        return ConeCheck.Yes();
    }

    /// <summary>(u, v, w) ∈ K_exp: v e^(u/v) ≤ w when v &gt; 0, and u ≤ 0, w ≥ 0 when v = 0. The interior needs v &gt; 0 and a strict inequality.</summary>
    private static ConeCheck ExponentialCone(Rational u, Rational v, Rational w, bool interior)
    {
        if (v < Rational.Zero) return ConeCheck.No($"v = {ConvexText.Number(v)} is negative");
        if (v == Rational.Zero)
        {
            if (interior) return ConeCheck.No("v = 0, which lies on the boundary of K_exp");
            return u <= Rational.Zero && w >= Rational.Zero ? ConeCheck.Yes() : ConeCheck.No($"v = 0 needs u ≤ 0 and w ≥ 0, but u = {ConvexText.Number(u)} and w = {ConvexText.Number(w)}");
        }
        // w − v e^(u/v)
        return Compare(Ex.Sub(Ex.Rat(w), Ex.Mul(Ex.Rat(v), Ex.Fn("exp", Ex.Rat(u / v)))), interior, "w − v e^(u/v)");
    }

    /// <summary>(a, b, c) ∈ K_exp*: −a e^(b/a) ≤ e c, written c + a e^(b/a − 1) ≥ 0, when a &lt; 0, and b ≥ 0, c ≥ 0 when a = 0.</summary>
    private static ConeCheck DualExponentialCone(Rational a, Rational b, Rational c, bool interior)
    {
        if (a > Rational.Zero) return ConeCheck.No($"a = {ConvexText.Number(a)} is positive");
        if (a == Rational.Zero)
        {
            if (interior) return ConeCheck.No("a = 0, which lies on the boundary of K_exp*");
            return b >= Rational.Zero && c >= Rational.Zero ? ConeCheck.Yes() : ConeCheck.No($"a = 0 needs b ≥ 0 and c ≥ 0, but b = {ConvexText.Number(b)} and c = {ConvexText.Number(c)}");
        }
        return Compare(Ex.Add(Ex.Rat(c), Ex.Mul(Ex.Rat(a), Ex.Fn("exp", Ex.Rat(b / a - Rational.One)))), interior, "c + a e^(b/a − 1)");
    }

    /// <summary>The sign of a constant expression against 0: exact when it simplifies to a rational, otherwise a strict sign from an enclosure.</summary>
    private static ConeCheck Compare(ExpressionNode value, bool interior, string what)
    {
        var simplified = VariationalAlgebra.Simplify(value);
        if (Ex.TryRational(simplified, out var exact))
            return (interior ? exact > Rational.Zero : exact >= Rational.Zero) ? ConeCheck.Yes() : ConeCheck.No($"{what} = {ConvexText.Number(exact)}, which is not {(interior ? "positive" : "nonnegative")}");
        var (sign, status) = DisciplinedConvexity.ConstantSign(simplified);
        if (sign.IsPositive) return ConeCheck.Yes(status);
        if (sign.IsNegative) return ConeCheck.No($"{what} is negative", status);
        return new(null, AmpStatus.Formal, $"the sign of {what} = {VariationalAlgebra.Text(simplified)} is not decided");
    }
}
