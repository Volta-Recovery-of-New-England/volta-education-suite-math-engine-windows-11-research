using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;

namespace VoltaMathEngine.Optimization.Conic;

/// <summary>
/// Whether a point is feasible for the primal or the dual, and its objective value. <see cref="Feasible"/> is null when a cone test was undecided;
/// <see cref="Status"/> is the weakest status of the tests behind the answer.
/// </summary>
internal sealed record PointCheck(bool? Feasible, AmpStatus Status, string Detail, Rational Objective);

internal enum DualityKind
{
    /// <summary>Only weak duality, d* ≤ p*, is claimed.</summary>
    Weak,

    /// <summary>The primal has a verified strictly feasible point, so p* = d*, and the dual optimum is attained when p* is finite.</summary>
    StrongFromPrimalInterior,

    /// <summary>The dual has a verified strictly feasible point, so p* = d*, and the primal optimum is attained when d* is finite.</summary>
    StrongFromDualInterior,

    /// <summary>A feasible primal point and a feasible dual point have equal values, so both are optimal and p* = d*.</summary>
    ZeroGap,
}

/// <summary>
/// What the supplied points prove about duality. Each point is checked first, and a claim uses only points that passed. <see cref="Gap"/> is
/// ⟨c, x⟩ − bᵀy for a feasible pair, which equals ⟨s, x⟩ with s = c − Σ yᵢ aᵢ and is never negative.
/// </summary>
internal sealed record DualityReport(
    PointCheck? Primal, PointCheck? Dual, Rational? Gap,
    PointCheck? PrimalInterior, PointCheck? DualInterior,
    DualityKind Kind, AmpStatus Status, string Claim);

/// <summary>
/// The dual of a conic program in standard form, built block by block from the declared conventions:
/// maximize bᵀy subject to s = c − Σ yᵢ aᵢ ∈ K*, with K* the product of the dual cones. Weak duality, ⟨c, x⟩ − bᵀy = ⟨s, x⟩ ≥ 0 for feasible x and y,
/// always holds. Strong duality is claimed only from a verified strictly feasible point of the primal or the dual (Slater's condition for conic
/// programs), or a posteriori from a feasible pair with a zero gap; it is never assumed. A free block has the whole space as its interior and {0} as its
/// dual, whose relative interior is {0}, so a free block neither helps nor blocks strict feasibility. A model with split free variables has a dual
/// slack that must vanish on the difference of the two halves, so its dual has no strictly feasible point.
/// </summary>
internal static class ConicDuality
{
    /// <summary>s = c − Σ yᵢ aᵢ, the dual slack.</summary>
    internal static ImmutableArray<Rational> Slack(ConicModel model, IReadOnlyList<Rational> y)
    {
        var s = model.C.ToArray();
        for (var i = 0; i < model.Rows; i++)
            for (var k = 0; k < s.Length; k++)
                s[k] -= y[i] * model.A[i][k];
        return [.. s];
    }

    /// <summary>Whether x satisfies ⟨aᵢ, x⟩ = bᵢ exactly and lies in K, or in the interior of K when <paramref name="interior"/> is set.</summary>
    internal static PointCheck CheckPrimal(ConicModel model, IReadOnlyList<Rational> x, bool interior = false)
    {
        if (model.Validate() is { } invalid) return new(false, AmpStatus.Exact, invalid, Rational.Zero);
        if (x.Count != model.Variables) return new(false, AmpStatus.Exact, $"x has {x.Count} entries, but the model has {model.Variables} coordinates", Rational.Zero);
        var objective = model.Pair(model.C, x);
        for (var i = 0; i < model.Rows; i++)
        {
            var value = model.Pair(model.A[i], x);
            if (value != model.B[i]) return new(false, AmpStatus.Exact, $"row {i + 1} gives ⟨a{Sub(i + 1)}, x⟩ = {ConvexText.Number(value)}, but b{Sub(i + 1)} = {ConvexText.Number(model.B[i])}", objective);
        }
        return Membership(model, x, interior, dual: false, objective);
    }

    /// <summary>Whether s = c − Σ yᵢ aᵢ lies in K*, or in its relative interior when <paramref name="interior"/> is set.</summary>
    internal static PointCheck CheckDual(ConicModel model, IReadOnlyList<Rational> y, bool interior = false)
    {
        if (model.Validate() is { } invalid) return new(false, AmpStatus.Exact, invalid, Rational.Zero);
        if (y.Count != model.Rows) return new(false, AmpStatus.Exact, $"y has {y.Count} entries, but the model has {model.Rows} rows", Rational.Zero);
        var objective = Rational.Zero;
        for (var i = 0; i < model.Rows; i++) objective += model.B[i] * y[i];
        return Membership(model, Slack(model, y), interior, dual: true, objective);
    }

    private static PointCheck Membership(ConicModel model, IReadOnlyList<Rational> v, bool interior, bool dual, Rational objective)
    {
        var status = AmpStatus.Exact;
        string? undecided = null;
        var index = 0;
        foreach (var (block, offset) in model.Blocks())
        {
            index++;
            var slice = v.Skip(offset).Take(block.Dimension).ToList();
            var check = dual ? ConeMembership.DualMember(block, slice, interior) : ConeMembership.Member(block, slice, interior);
            status = AmpStatusRules.Weakest(status, check.Status);
            var where = $"block {index} ({(dual ? block.DualText : block.Text)})";
            if (check.Holds == false) return new(false, check.Status, $"{(dual ? "the slack s" : "x")} is not in {(interior ? "the interior of " : "")}{where}: {check.Detail}", objective);
            if (check.Holds is null) undecided ??= $"membership in {where} is not decided: {check.Detail}";
        }
        return undecided is null ? new(true, status, "", objective) : new(null, AmpStatus.Formal, undecided, objective);
    }

    /// <summary>
    /// What the points prove. <paramref name="x"/> and <paramref name="y"/> are candidate feasible points; <paramref name="primalInterior"/> and
    /// <paramref name="dualInterior"/> are candidate strictly feasible points, each checked before it is used.
    /// </summary>
    internal static DualityReport Analyze(
        ConicModel model,
        IReadOnlyList<Rational>? x = null, IReadOnlyList<Rational>? y = null,
        IReadOnlyList<Rational>? primalInterior = null, IReadOnlyList<Rational>? dualInterior = null)
    {
        var primal = x is null ? null : CheckPrimal(model, x);
        var dual = y is null ? null : CheckDual(model, y);
        var pInterior = primalInterior is null ? null : CheckPrimal(model, primalInterior, interior: true);
        var dInterior = dualInterior is null ? null : CheckDual(model, dualInterior, interior: true);

        Rational? gap = null;
        if (primal is { Feasible: true } && dual is { Feasible: true })
        {
            gap = primal.Objective - dual.Objective;
            // ⟨c, x⟩ − bᵀy = ⟨s, x⟩ ≥ 0 is weak duality. A negative gap means one of the cone tests is wrong, and nothing is claimed from the pair.
            if (gap.Value < Rational.Zero)
                return new(primal, dual, gap, pInterior, dInterior, DualityKind.Weak, AmpStatus.Formal,
                    $"the pair has a negative gap {ConvexText.Number(gap.Value)}, which weak duality forbids, so one of the feasibility checks is wrong and no claim is made");
        }

        var claims = new List<string>();
        var kind = DualityKind.Weak;
        var status = AmpStatus.Exact;
        if (gap is { } g && g == Rational.Zero)
        {
            kind = DualityKind.ZeroGap;
            status = AmpStatusRules.Weakest(primal!.Status, dual!.Status);
            claims.Add($"the feasible points have equal values, so both are optimal and p* = d* = {ConvexText.Number(primal.Objective)}");
        }
        if (pInterior is { Feasible: true })
        {
            if (kind == DualityKind.Weak) { kind = DualityKind.StrongFromPrimalInterior; status = pInterior.Status; }
            claims.Add("the primal has a strictly feasible point, so strong duality holds (p* = d*) and the dual optimum is attained when p* is finite");
        }
        if (dInterior is { Feasible: true })
        {
            if (kind == DualityKind.Weak) { kind = DualityKind.StrongFromDualInterior; status = dInterior.Status; }
            claims.Add("the dual has a strictly feasible point, so strong duality holds (p* = d*) and the primal optimum is attained when d* is finite");
        }
        if (kind == DualityKind.Weak)
        {
            var bounds = new List<string>();
            if (dual is { Feasible: true }) bounds.Add($"p* ≥ d* ≥ {ConvexText.Number(dual.Objective)}");
            if (primal is { Feasible: true }) bounds.Add($"d* ≤ p* ≤ {ConvexText.Number(primal.Objective)}");
            if (gap is { } positive) bounds.Add($"the pair has gap {ConvexText.Number(positive)}, which bounds p* − d* but does not show whether the optimal values differ");
            claims.Add("only weak duality is claimed: d* ≤ p*, and no strictly feasible point was verified" + (bounds.Count > 0 ? "; " + string.Join("; ", bounds) : ""));
            if (pInterior is { Feasible: not true } rejected) claims.Add($"the point offered as primal strictly feasible was rejected: {rejected.Detail}");
            if (dInterior is { Feasible: not true } rejectedDual) claims.Add($"the point offered as dual strictly feasible was rejected: {rejectedDual.Detail}");
        }
        return new(primal, dual, gap, pInterior, dInterior, kind, status, string.Join(". ", claims));
    }

    /// <summary>The primal and the dual in words, each block with its cone and dual cone.</summary>
    internal static string Describe(ConicModel model)
    {
        var cones = string.Join(" × ", model.Cones.Select(static b => b.Text));
        var duals = string.Join(" × ", model.Cones.Select(static b => b.DualText));
        return $"primal: minimize ⟨c, x⟩ subject to ⟨aᵢ, x⟩ = bᵢ for i = 1, …, {model.Rows} and x ∈ {cones}; dual: maximize bᵀy subject to s = c − Σ yᵢ aᵢ ∈ {duals}";
    }

    private static string Sub(int n) => string.Concat(n.ToString(System.Globalization.CultureInfo.InvariantCulture).Select(static ch => (char)('₀' + (ch - '0'))));
}
