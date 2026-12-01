using System.Collections.Immutable;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;

namespace VoltaMathEngine.Optimization.Conic;

internal enum FreeVariableHandling
{
    /// <summary>A free variable is kept in a free block, whose dual cone is {0}.</summary>
    FreeBlock,

    /// <summary>A free variable is the difference x⁺ − x⁻ of two nonnegative variables. The dual then needs s = 0 on x⁺ + x⁻, so it has no strictly feasible point.</summary>
    Split,
}

/// <summary>
/// A problem rewritten as a conic program in standard form, with the maps that carry solutions across. <see cref="Lift"/> sends a feasible point of the
/// original problem to a feasible point of the conic program with the same value, and returns null for an infeasible point. <see cref="MapBack"/> sends a
/// conic point to the original variables; a feasible conic point maps to a feasible original point whose value is at most the conic value, with equality
/// when the epigraph variables are tight. The original value at a lifted point is <see cref="Scale"/> · ⟨c, x⟩ + <see cref="Offset"/>, with
/// <see cref="Scale"/> = −1 for a problem that maximizes. <see cref="Steps"/> records each rewriting in order.
/// </summary>
internal sealed record Reformulation(
    string Name,
    ConicModel Model,
    ImmutableArray<string> Steps,
    Rational Scale,
    Rational Offset,
    Func<IReadOnlyList<Rational>, ImmutableArray<Rational>?> Lift,
    Func<IReadOnlyList<Rational>, ImmutableArray<Rational>> MapBack,
    Func<IReadOnlyList<Rational>, string?> Violation,
    Func<IReadOnlyList<Rational>, Rational> Objective)
{
    /// <summary>The original value of a conic objective value.</summary>
    internal Rational OriginalValue(Rational conic) => Scale * conic + Offset;
}

/// <summary>One second-order cone constraint ‖A x + b‖₂ ≤ cᵀx + d.</summary>
internal sealed record SocConstraint(ExactMatrix A, ImmutableArray<Rational> B, ImmutableArray<Rational> C, Rational D);

/// <summary>One linear matrix inequality F₀ + Σ xᵢ Fᵢ ⪰ 0 with symmetric Fᵢ.</summary>
internal sealed record LinearMatrixInequality(ExactMatrix F0, ImmutableArray<ExactMatrix> F);

/// <summary>
/// Reformulations into the standard conic form. Each one is exact: the conic program has the same optimal value as the original, and solutions map both
/// ways. A semidefinite block uses svec stored as matrix entries, so a row that asks for an entry off the diagonal carries the coefficient 1/2 there,
/// because the weighted pairing counts that entry twice.
/// </summary>
internal static class ConicReformulation
{
    /// <summary>
    /// A linear program: minimize (or maximize) cᵀx subject to rows aᵢᵀx (≤, ≥, =) bᵢ, with each variable nonnegative unless marked free. A ≤ row gets a
    /// slack added and a ≥ row a slack subtracted. Free variables are kept in a free block or split, as chosen, and the choice is recorded.
    /// </summary>
    internal static Reformulation Lp(
        IReadOnlyList<Rational> c, IReadOnlyList<LpConstraint> rows, bool maximize = false,
        IReadOnlyList<bool>? free = null, FreeVariableHandling handling = FreeVariableHandling.FreeBlock)
    {
        var n = c.Count;
        for (var i = 0; i < rows.Count; i++)
            if (rows[i].Coefficients.Length != n) throw new ArgumentException($"row {i + 1} has {rows[i].Coefficients.Length} coefficients, but c has {n} entries");
        if (free is not null && free.Count != n) throw new ArgumentException($"free marks {free.Count} variables, but c has {n} entries");
        var isFree = Enumerable.Range(0, n).Select(j => free is not null && free[j]).ToArray();
        var split = handling == FreeVariableHandling.Split;
        // Coordinates: the nonnegative block holds the nonnegative variables, then the split pairs, then the slacks; the free block follows.
        var position = new int[n];
        var negative = new int[n];
        var nn = 0;
        for (var j = 0; j < n; j++) if (!isFree[j]) position[j] = nn++;
        for (var j = 0; j < n; j++) if (isFree[j] && split) { position[j] = nn++; negative[j] = nn++; }
        var slack = new int[rows.Count];
        for (var i = 0; i < rows.Count; i++) slack[i] = rows[i].Relation == LpRelation.Equal ? -1 : nn++;
        var freeCount = 0;
        for (var j = 0; j < n; j++) if (isFree[j] && !split) position[j] = nn + freeCount++;
        var total = nn + freeCount;

        var cost = new Rational[total];
        Array.Fill(cost, Rational.Zero);
        var sign = maximize ? -Rational.One : Rational.One;
        for (var j = 0; j < n; j++)
        {
            cost[position[j]] = sign * c[j];
            if (isFree[j] && split) cost[negative[j]] = -sign * c[j];
        }
        var a = ImmutableArray.CreateBuilder<ImmutableArray<Rational>>();
        for (var i = 0; i < rows.Count; i++)
        {
            var row = Zeros(total);
            for (var j = 0; j < n; j++)
            {
                row[position[j]] = rows[i].Coefficients[j];
                if (isFree[j] && split) row[negative[j]] = -rows[i].Coefficients[j];
            }
            if (slack[i] >= 0) row[slack[i]] = rows[i].Relation == LpRelation.LessOrEqual ? Rational.One : -Rational.One;
            a.Add([.. row]);
        }
        var cones = ImmutableArray.CreateBuilder<ConeBlock>();
        if (nn > 0) cones.Add(ConeBlock.NonNegative(nn));
        if (freeCount > 0) cones.Add(ConeBlock.Free(freeCount));
        var model = new ConicModel([.. cost], a.ToImmutable(), [.. rows.Select(static r => r.Rhs)], cones.ToImmutable());

        var steps = new List<string>();
        if (maximize) steps.Add("maximize cᵀx is written as minimize −cᵀx, so the original value is −1 times the conic value");
        if (rows.Any(static r => r.Relation == LpRelation.LessOrEqual)) steps.Add("each ≤ row gets a slack s ≥ 0 added, so aᵢᵀx + sᵢ = bᵢ");
        if (rows.Any(static r => r.Relation == LpRelation.GreaterOrEqual)) steps.Add("each ≥ row gets a slack s ≥ 0 subtracted, so aᵢᵀx − sᵢ = bᵢ");
        if (isFree.Any(static f => f))
            steps.Add(split
                ? "each free variable is split as x = x⁺ − x⁻ with x⁺, x⁻ ≥ 0; the dual slack must then vanish on x⁺ + x⁻, so the dual has no strictly feasible point"
                : "free variables are kept in a free block, whose dual cone is {0}");

        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != n) return $"x has {x.Count} entries, but the problem has {n} variables";
            for (var j = 0; j < n; j++) if (!isFree[j] && x[j] < Rational.Zero) return $"x{Sub(j + 1)} = {ConvexText.Number(x[j])} is negative";
            for (var i = 0; i < rows.Count; i++)
            {
                var lhs = Dot(rows[i].Coefficients, x);
                var holds = rows[i].Relation switch { LpRelation.LessOrEqual => lhs <= rows[i].Rhs, LpRelation.GreaterOrEqual => lhs >= rows[i].Rhs, _ => lhs == rows[i].Rhs };
                if (!holds) return $"row {i + 1} gives {ConvexText.Number(lhs)}, which does not satisfy the relation with {ConvexText.Number(rows[i].Rhs)}";
            }
            return null;
        }
        ImmutableArray<Rational>? Lift(IReadOnlyList<Rational> x)
        {
            if (Violation(x) is not null) return null;
            var v = Zeros(total);
            for (var j = 0; j < n; j++)
            {
                if (isFree[j] && split) { v[position[j]] = x[j] > Rational.Zero ? x[j] : Rational.Zero; v[negative[j]] = x[j] < Rational.Zero ? -x[j] : Rational.Zero; }
                else v[position[j]] = x[j];
            }
            for (var i = 0; i < rows.Count; i++)
                if (slack[i] >= 0) v[slack[i]] = rows[i].Relation == LpRelation.LessOrEqual ? rows[i].Rhs - Dot(rows[i].Coefficients, x) : Dot(rows[i].Coefficients, x) - rows[i].Rhs;
            return [.. v];
        }
        ImmutableArray<Rational> MapBack(IReadOnlyList<Rational> v) =>
            [.. Enumerable.Range(0, n).Select(j => isFree[j] && split ? v[position[j]] - v[negative[j]] : v[position[j]])];

        return new("linear program", model, [.. steps], sign, Rational.Zero, Lift, MapBack, Violation, x => Dot(c, x));
    }

    /// <summary>
    /// A convex quadratic program: minimize ½xᵀPx + qᵀx + r subject to Gx ≤ h and Ax = b, with x free. P is diagonalized by congruence over ℚ,
    /// TᵀPT = D, so ½xᵀPx = ½ Σ dᵢ zᵢ² with z = T⁻¹x. Each dᵢ &gt; 0 gets an epigraph variable tᵢ ≥ ½ dᵢ zᵢ², written as (tᵢ, 1/dᵢ, zᵢ) in the rotated
    /// cone 2 x₁ x₂ ≥ x₃². A negative dᵢ means the objective is not convex, and the reformulation is refused, because no conic program has its value.
    /// </summary>
    internal static (Reformulation? Reformulation, string? Refusal) Qp(
        ExactMatrix p, IReadOnlyList<Rational> q, Rational r,
        ExactMatrix? g = null, IReadOnlyList<Rational>? h = null, ExactMatrix? a = null, IReadOnlyList<Rational>? b = null)
    {
        var n = q.Count;
        if (p.Rows != n || p.Columns != n) return (null, $"P is {p.Rows} × {p.Columns}, but q has {n} entries");
        if (Shape("G", g, h, "h", n) is { } badG) return (null, badG);
        if (Shape("A", a, b, "b", n) is { } badA) return (null, badA);
        if (QuadraticForms.Diagonalize(p) is not { } diagonal) return (null, "P is not symmetric, so ½xᵀPx has no congruence diagonalization");
        if (diagonal.D.Select((d, i) => (d, i)).FirstOrDefault(static e => e.d < Rational.Zero) is { d: var bad, i: var at } && bad < Rational.Zero)
            return (null, $"TᵀPT = D has the pivot d{Sub(at + 1)} = {ConvexText.Number(bad)} < 0, so the objective is not convex and no conic program preserves its value");
        var inverse = diagonal.P.Inverse();
        if (!inverse.IsOk || inverse.Value is not { } tInverse) return (null, "the congruence T is singular");
        var gRows = g?.Rows ?? 0;
        var aRows = a?.Rows ?? 0;
        var pivots = Enumerable.Range(0, n).Where(i => diagonal.D[i] > Rational.Zero).ToArray();
        var k = pivots.Length;
        var slackStart = 3 * k;
        var freeStart = slackStart + gRows;
        var total = freeStart + n;

        var cost = Zeros(total);
        for (var e = 0; e < k; e++) cost[3 * e] = Rational.One;
        for (var j = 0; j < n; j++) cost[freeStart + j] = q[j];
        var rows = new List<ImmutableArray<Rational>>();
        var rhs = new List<Rational>();
        for (var e = 0; e < k; e++)
        {
            var w = Zeros(total);
            w[3 * e + 1] = Rational.One;
            rows.Add([.. w]);
            rhs.Add(Rational.One / diagonal.D[pivots[e]]);
            var z = Zeros(total);
            z[3 * e + 2] = Rational.One;
            for (var j = 0; j < n; j++) z[freeStart + j] = -tInverse[pivots[e], j];
            rows.Add([.. z]);
            rhs.Add(Rational.Zero);
        }
        for (var i = 0; i < gRows; i++)
        {
            var row = Zeros(total);
            for (var j = 0; j < n; j++) row[freeStart + j] = g![i, j];
            row[slackStart + i] = Rational.One;
            rows.Add([.. row]);
            rhs.Add(h![i]);
        }
        for (var i = 0; i < aRows; i++)
        {
            var row = Zeros(total);
            for (var j = 0; j < n; j++) row[freeStart + j] = a![i, j];
            rows.Add([.. row]);
            rhs.Add(b![i]);
        }
        var cones = ImmutableArray.CreateBuilder<ConeBlock>();
        for (var e = 0; e < k; e++) cones.Add(ConeBlock.Rotated(3));
        if (gRows > 0) cones.Add(ConeBlock.NonNegative(gRows));
        cones.Add(ConeBlock.Free(n));
        var model = new ConicModel([.. cost], [.. rows], [.. rhs], cones.ToImmutable());

        Rational Objective(IReadOnlyList<Rational> x)
        {
            var quadratic = Rational.Zero;
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) quadratic += x[i] * p[i, j] * x[j];
            return quadratic / new Rational(2, 1) + Dot(q, x) + r;
        }
        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != n) return $"x has {x.Count} entries, but the problem has {n} variables";
            for (var i = 0; i < gRows; i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += g![i, j] * x[j];
                if (lhs > h![i]) return $"row {i + 1} of Gx ≤ h gives {ConvexText.Number(lhs)} > {ConvexText.Number(h[i])}";
            }
            for (var i = 0; i < aRows; i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += a![i, j] * x[j];
                if (lhs != b![i]) return $"row {i + 1} of Ax = b gives {ConvexText.Number(lhs)} ≠ {ConvexText.Number(b[i])}";
            }
            return null;
        }
        ImmutableArray<Rational>? Lift(IReadOnlyList<Rational> x)
        {
            if (Violation(x) is not null) return null;
            var v = Zeros(total);
            for (var e = 0; e < k; e++)
            {
                var zi = Rational.Zero;
                for (var j = 0; j < n; j++) zi += tInverse[pivots[e], j] * x[j];
                var d = diagonal.D[pivots[e]];
                v[3 * e] = d * zi * zi / new Rational(2, 1);
                v[3 * e + 1] = Rational.One / d;
                v[3 * e + 2] = zi;
            }
            for (var i = 0; i < gRows; i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += g![i, j] * x[j];
                v[slackStart + i] = h![i] - lhs;
            }
            for (var j = 0; j < n; j++) v[freeStart + j] = x[j];
            return [.. v];
        }
        ImmutableArray<Rational> MapBack(IReadOnlyList<Rational> v) => [.. Enumerable.Range(0, n).Select(j => v[freeStart + j])];

        var steps = ImmutableArray.Create(
            $"P is diagonalized by congruence over ℚ: TᵀPT = D with D = diag({string.Join(", ", diagonal.D.Select(ConvexText.Number))}), so ½xᵀPx = ½ Σ dᵢ zᵢ² with z = T⁻¹x",
            "each positive dᵢ gets an epigraph variable tᵢ ≥ ½ dᵢ zᵢ², written as (tᵢ, 1/dᵢ, zᵢ) in the rotated cone 2 x₁ x₂ ≥ x₃²",
            "Gx ≤ h gets slacks s ≥ 0, x is kept in a free block, and the constant r is carried as an offset");
        return (new("quadratic program", model, steps, Rational.One, r, Lift, MapBack, Violation, Objective), null);
    }

    /// <summary>A second-order cone program: minimize fᵀx subject to ‖Aₖx + bₖ‖ ≤ cₖᵀx + dₖ for each k and Fx = g, with x free.</summary>
    internal static Reformulation Socp(IReadOnlyList<Rational> f, IReadOnlyList<SocConstraint> constraints, ExactMatrix? eq = null, IReadOnlyList<Rational>? eqRhs = null)
    {
        var n = f.Count;
        for (var k = 0; k < constraints.Count; k++)
        {
            var con = constraints[k];
            if (con.A.Columns != n || con.C.Length != n || con.B.Length != con.A.Rows)
                throw new ArgumentException($"constraint {k + 1} has A of size {con.A.Rows} × {con.A.Columns}, b with {con.B.Length} entries and c with {con.C.Length}, but there are {n} variables");
        }
        if (Shape("the equality matrix", eq, eqRhs, "its right side", n) is { } badEq) throw new ArgumentException(badEq);
        var offsets = new int[constraints.Count];
        var at = 0;
        for (var k = 0; k < constraints.Count; k++) { offsets[k] = at; at += constraints[k].A.Rows + 1; }
        var freeStart = at;
        var total = freeStart + n;
        var cost = Zeros(total);
        for (var j = 0; j < n; j++) cost[freeStart + j] = f[j];
        var rows = new List<ImmutableArray<Rational>>();
        var rhs = new List<Rational>();
        for (var k = 0; k < constraints.Count; k++)
        {
            var con = constraints[k];
            for (var i = 0; i < con.A.Rows; i++)
            {
                var row = Zeros(total);
                row[offsets[k] + i] = Rational.One;
                for (var j = 0; j < n; j++) row[freeStart + j] = -con.A[i, j];
                rows.Add([.. row]);
                rhs.Add(con.B[i]);
            }
            var top = Zeros(total);
            top[offsets[k] + con.A.Rows] = Rational.One;
            for (var j = 0; j < n; j++) top[freeStart + j] = -con.C[j];
            rows.Add([.. top]);
            rhs.Add(con.D);
        }
        for (var i = 0; i < (eq?.Rows ?? 0); i++)
        {
            var row = Zeros(total);
            for (var j = 0; j < n; j++) row[freeStart + j] = eq![i, j];
            rows.Add([.. row]);
            rhs.Add(eqRhs![i]);
        }
        var cones = constraints.Select(static con => ConeBlock.SecondOrder(con.A.Rows + 1)).Append(ConeBlock.Free(n));
        var model = new ConicModel([.. cost], [.. rows], [.. rhs], [.. cones]);

        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != n) return $"x has {x.Count} entries, but the problem has {n} variables";
            for (var k = 0; k < constraints.Count; k++)
            {
                var con = constraints[k];
                var norm = Rational.Zero;
                for (var i = 0; i < con.A.Rows; i++)
                {
                    var u = con.B[i];
                    for (var j = 0; j < n; j++) u += con.A[i, j] * x[j];
                    norm += u * u;
                }
                var t = Dot(con.C, x) + con.D;
                if (t < Rational.Zero || t * t < norm) return $"cone constraint {k + 1} fails: ‖Ax + b‖² = {ConvexText.Number(norm)} and cᵀx + d = {ConvexText.Number(t)}";
            }
            for (var i = 0; i < (eq?.Rows ?? 0); i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += eq![i, j] * x[j];
                if (lhs != eqRhs![i]) return $"row {i + 1} of Fx = g gives {ConvexText.Number(lhs)} ≠ {ConvexText.Number(eqRhs[i])}";
            }
            return null;
        }
        ImmutableArray<Rational>? Lift(IReadOnlyList<Rational> x)
        {
            if (Violation(x) is not null) return null;
            var v = Zeros(total);
            for (var k = 0; k < constraints.Count; k++)
            {
                var con = constraints[k];
                for (var i = 0; i < con.A.Rows; i++)
                {
                    var u = con.B[i];
                    for (var j = 0; j < n; j++) u += con.A[i, j] * x[j];
                    v[offsets[k] + i] = u;
                }
                v[offsets[k] + con.A.Rows] = Dot(con.C, x) + con.D;
            }
            for (var j = 0; j < n; j++) v[freeStart + j] = x[j];
            return [.. v];
        }
        ImmutableArray<Rational> MapBack(IReadOnlyList<Rational> v) => [.. Enumerable.Range(0, n).Select(j => v[freeStart + j])];
        var steps = ImmutableArray.Create("each constraint ‖Aₖx + bₖ‖ ≤ cₖᵀx + dₖ gets a block (uₖ, τₖ) in the second-order cone with uₖ = Aₖx + bₖ and τₖ = cₖᵀx + dₖ, and x is kept in a free block");
        return new("second-order cone program", model, steps, Rational.One, Rational.Zero, Lift, MapBack, Violation, x => Dot(f, x));
    }

    /// <summary>
    /// The inequality form of a semidefinite program: minimize cᵀx subject to F₀ + Σ xᵢFᵢ ⪰ 0 for each linear matrix inequality and Gx ≤ h. Each
    /// inequality gets a slack S = F₀ + Σ xᵢFᵢ in its own semidefinite block, so several inequalities are stacked into one block-diagonal cone.
    /// </summary>
    internal static (Reformulation? Reformulation, string? Refusal) Lmi(
        IReadOnlyList<Rational> c, IReadOnlyList<LinearMatrixInequality> lmis, ExactMatrix? g = null, IReadOnlyList<Rational>? h = null)
    {
        var n = c.Count;
        foreach (var (lmi, index) in lmis.Select(static (l, i) => (l, i)))
        {
            if (lmi.F.Length != n) return (null, $"inequality {index + 1} has {lmi.F.Length} matrices Fᵢ, but there are {n} variables");
            if (!lmi.F0.IsSymmetric() || lmi.F.Any(m => !m.IsSymmetric() || m.Rows != lmi.F0.Rows)) return (null, $"inequality {index + 1} has a matrix that is not symmetric or not of the size of F₀");
        }
        if (Shape("G", g, h, "h", n) is { } badG) return (null, badG);
        var gRows = g?.Rows ?? 0;
        var offsets = new int[lmis.Count];
        var at = n;
        for (var k = 0; k < lmis.Count; k++) { offsets[k] = at; at += lmis[k].F0.Rows * (lmis[k].F0.Rows + 1) / 2; }
        var slackStart = at;
        var total = slackStart + gRows;
        var cost = Zeros(total);
        for (var j = 0; j < n; j++) cost[j] = c[j];
        var rows = new List<ImmutableArray<Rational>>();
        var rhs = new List<Rational>();
        for (var k = 0; k < lmis.Count; k++)
        {
            var m = lmis[k].F0.Rows;
            var e = 0;
            for (var i = 0; i < m; i++)
                for (var j = i; j < m; j++, e++)
                {
                    var row = Zeros(total);
                    row[offsets[k] + e] = i == j ? Rational.One : new Rational(1, 2);
                    for (var v = 0; v < n; v++) row[v] = -lmis[k].F[v][i, j];
                    rows.Add([.. row]);
                    rhs.Add(lmis[k].F0[i, j]);
                }
        }
        for (var i = 0; i < gRows; i++)
        {
            var row = Zeros(total);
            for (var j = 0; j < n; j++) row[j] = g![i, j];
            row[slackStart + i] = Rational.One;
            rows.Add([.. row]);
            rhs.Add(h![i]);
        }
        var cones = ImmutableArray.CreateBuilder<ConeBlock>();
        cones.Add(ConeBlock.Free(n));
        foreach (var lmi in lmis) cones.Add(ConeBlock.Psd(lmi.F0.Rows));
        if (gRows > 0) cones.Add(ConeBlock.NonNegative(gRows));
        var model = new ConicModel([.. cost], [.. rows], [.. rhs], cones.ToImmutable());

        ImmutableArray<Rational> Slack(LinearMatrixInequality lmi, IReadOnlyList<Rational> x)
        {
            var m = lmi.F0.Rows;
            var entries = new List<Rational>();
            for (var i = 0; i < m; i++)
                for (var j = i; j < m; j++)
                {
                    var value = lmi.F0[i, j];
                    for (var v = 0; v < n; v++) value += x[v] * lmi.F[v][i, j];
                    entries.Add(value);
                }
            return [.. entries];
        }
        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != n) return $"x has {x.Count} entries, but the problem has {n} variables";
            for (var k = 0; k < lmis.Count; k++)
                if (ConeMembership.Member(ConeBlock.Psd(lmis[k].F0.Rows), Slack(lmis[k], x), interior: false) is { Holds: not true } failed)
                    return $"inequality {k + 1} fails: {failed.Detail}";
            for (var i = 0; i < gRows; i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += g![i, j] * x[j];
                if (lhs > h![i]) return $"row {i + 1} of Gx ≤ h gives {ConvexText.Number(lhs)} > {ConvexText.Number(h[i])}";
            }
            return null;
        }
        ImmutableArray<Rational>? Lift(IReadOnlyList<Rational> x)
        {
            if (Violation(x) is not null) return null;
            var v = Zeros(total);
            for (var j = 0; j < n; j++) v[j] = x[j];
            for (var k = 0; k < lmis.Count; k++)
            {
                var s = Slack(lmis[k], x);
                for (var e = 0; e < s.Length; e++) v[offsets[k] + e] = s[e];
            }
            for (var i = 0; i < gRows; i++)
            {
                var lhs = Rational.Zero;
                for (var j = 0; j < n; j++) lhs += g![i, j] * x[j];
                v[slackStart + i] = h![i] - lhs;
            }
            return [.. v];
        }
        ImmutableArray<Rational> MapBack(IReadOnlyList<Rational> v) => [.. v.Take(n)];
        var steps = ImmutableArray.Create(
            "each inequality F₀ + Σ xᵢFᵢ ⪰ 0 gets a slack S = F₀ + Σ xᵢFᵢ in its own semidefinite block (svec, stored as matrix entries), so the blocks stack into one block-diagonal cone",
            "Gx ≤ h gets slacks s ≥ 0, and x is kept in a free block");
        return (new("semidefinite program in inequality form", model, steps, Rational.One, Rational.Zero, Lift, MapBack, Violation, x => Dot(c, x)), null);
    }

    /// <summary>The standard form of a semidefinite program: minimize tr(CX) subject to tr(AᵢX) = bᵢ and X ⪰ 0. The variable is the upper triangle of X.</summary>
    internal static (Reformulation? Reformulation, string? Refusal) Sdp(ExactMatrix c, IReadOnlyList<ExactMatrix> a, IReadOnlyList<Rational> b)
    {
        if (!c.IsSymmetric() || a.Any(m => !m.IsSymmetric() || m.Rows != c.Rows)) return (null, "C and every Aᵢ must be symmetric and of the same size");
        if (a.Count != b.Count) return (null, $"there are {a.Count} matrices Aᵢ but {b.Count} entries of b");
        var block = ConeBlock.Psd(c.Rows);
        var model = new ConicModel(Entries(c), [.. a.Select(Entries)], [.. b], [block]);
        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != block.Dimension) return $"X has {x.Count} entries, but the upper triangle of an n × n matrix with n = {c.Rows} has {block.Dimension}";
            for (var i = 0; i < a.Count; i++)
                if (model.Pair(model.A[i], x) is var value && value != b[i]) return $"tr(A{Sub(i + 1)}X) = {ConvexText.Number(value)} ≠ {ConvexText.Number(b[i])}";
            var cone = ConeMembership.Member(block, x, interior: false);
            return cone.Holds == true ? null : $"X is not positive semidefinite: {cone.Detail}";
        }
        var steps = ImmutableArray.Create("X is stored as its upper triangle, and the pairing counts entries off the diagonal twice, so ⟨C, X⟩ = tr(CX), which is svec with the √2 scaling");
        return (new("semidefinite program in standard form", model, steps, Rational.One, Rational.Zero,
            x => Violation(x) is null ? [.. x] : null, v => [.. v], Violation, x => model.Pair(model.C, x)), null);
    }

    /// <summary>Why an optional matrix M and right side r do not fit n variables, or null when both are absent or they fit.</summary>
    private static string? Shape(string name, ExactMatrix? m, IReadOnlyList<Rational>? r, string rhsName, int n)
    {
        if (m is null) return r is null || r.Count == 0 ? null : $"{rhsName} is given without {name}";
        if (r is null) return $"{name} is given without {rhsName}";
        if (m.Columns != n) return $"{name} has {m.Columns} columns, but there are {n} variables";
        return r.Count == m.Rows ? null : $"{name} has {m.Rows} rows, but {rhsName} has {r.Count} entries";
    }

    /// <summary>The upper triangle of a symmetric matrix, row by row.</summary>
    internal static ImmutableArray<Rational> Entries(ExactMatrix m)
    {
        var builder = ImmutableArray.CreateBuilder<Rational>();
        for (var i = 0; i < m.Rows; i++)
            for (var j = i; j < m.Columns; j++)
                builder.Add(m[i, j]);
        return builder.ToImmutable();
    }

    private static Rational[] Zeros(int n)
    {
        var v = new Rational[n];
        Array.Fill(v, Rational.Zero);
        return v;
    }

    private static Rational Dot(IReadOnlyList<Rational> a, IReadOnlyList<Rational> x)
    {
        var sum = Rational.Zero;
        for (var j = 0; j < a.Count; j++) sum += a[j] * x[j];
        return sum;
    }

    private static string Sub(int n) => string.Concat(n.ToString(System.Globalization.CultureInfo.InvariantCulture).Select(static ch => (char)('₀' + (ch - '0'))));
}
