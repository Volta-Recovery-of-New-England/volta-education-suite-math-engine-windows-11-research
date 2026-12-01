using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;

namespace VoltaMathEngine.Optimization.Conic;

/// <summary>
/// How a certificate of primal infeasibility is written. The model's own convention pairs the rows with the dual slack s = c − Σ yᵢ aᵢ, so a
/// certificate is y with Σ yᵢ aᵢ ∈ K* and bᵀy &lt; 0. Solvers that write the dual as Aᵀy + s = c with s ∈ K* report the same certificate with the
/// opposite sign, −Σ yᵢ aᵢ ∈ K* and bᵀy &gt; 0; such a certificate is negated before it is checked, and the conversion is recorded.
/// </summary>
internal enum FarkasConvention { SumInDualCone, NegatedSumInDualCone }

/// <summary>
/// What the verifier proved about a numerical answer. <see cref="Lower"/> and <see cref="Upper"/> are exact rational bounds on the optimal value,
/// each present only when an exact feasible point proves it: <see cref="Upper"/> from a primal point <see cref="X"/>, and <see cref="Lower"/> from a
/// dual point <see cref="Y"/> by weak duality. <see cref="ValueStatus"/> is <see cref="AmpStatus.Exact"/> only when the two bounds meet, which proves
/// both points optimal; otherwise the value itself stays <see cref="AmpStatus.Numerical"/>, and the bounds are the proven part. For a certificate of
/// infeasibility, <see cref="Verified"/> says whether the exact certificate <see cref="Ray"/> satisfies its defining conditions.
/// </summary>
internal sealed record ConicVerification(
    bool Verified, AmpStatus ValueStatus,
    Rational? Lower, Rational? Upper,
    ImmutableArray<Rational>? X, ImmutableArray<Rational>? Y, ImmutableArray<Rational>? Ray,
    ImmutableArray<string> Notes, string Detail)
{
    internal bool Exact => Lower is { } lower && Upper is { } upper && lower == upper;
}

/// <summary>
/// An independent check of what <see cref="ConicSolver"/> reports, in exact rational arithmetic and through the exact checkers of
/// <see cref="ConicDuality"/> and <see cref="ConeMembership"/>, so nothing of the solver's floating point is trusted. A floating-point point is
/// rounded to rationals with denominators up to 10, 10², …, 10¹², moved exactly onto the affine constraints by the least-squares correction, and then
/// checked: rows exactly, cones exactly. A rational optimum is usually recovered exactly; an irrational optimum, such as the Lovász theta of the
/// 5-cycle, √5, never is, so its value stays numerical and only the bounds that exact feasible points give are proven. A certificate is checked
/// against its own conditions, and the zero vector is never accepted.
/// </summary>
internal static class ConicVerifier
{
    private static readonly int[] Digits = [1, 2, 3, 4, 6, 8, 10, 12];

    /// <summary>Verifies an optimal answer: finds exact feasible points near the solver's x and y and the bounds they prove.</summary>
    internal static ConicVerification VerifyOptimal(ConicModel model, ConicSolution solution)
    {
        if (solution.Outcome != ConicOutcome.Optimal) return Refuse("the answer is not an optimal point, so there is no point to verify");
        ImmutableArray<Rational>? bestX = null, bestY = null;
        Rational? upper = null, lower = null;
        var notes = new List<string>();
        foreach (var digits in Digits)
        {
            var limit = BigInteger.Pow(10, digits);
            if (RepairPrimal(model, solution.X, limit) is { } x && ConicDuality.CheckPrimal(model, x) is { Feasible: true } p
                && (upper is null || p.Objective < upper))
            {
                (bestX, upper) = (x, p.Objective);
            }
            if (RepairDual(model, solution.Y, limit) is { } y && ConicDuality.CheckDual(model, y) is { Feasible: true } d
                && (lower is null || d.Objective > lower))
            {
                (bestY, lower) = (y, d.Objective);
            }
            if (upper is { } u && lower is { } l && u == l)
            {
                notes.Add($"the solver's points rounded to denominators up to 10^{digits} are exactly feasible and have the same objective, so both are optimal");
                break;
            }
        }
        if (upper is null) notes.Add("no rounding of the solver's x was exactly feasible, so no upper bound on the optimal value is proven");
        if (lower is null) notes.Add("no rounding of the solver's y was exactly dual feasible, so no lower bound on the optimal value is proven");
        return Bounds(bestX, bestY, upper, lower, notes);
    }

    /// <summary>Checks an exact primal and dual pair as they are, without rounding: the bounds each feasible one proves, and whether they meet.</summary>
    internal static ConicVerification VerifyPair(ConicModel model, IReadOnlyList<Rational>? x, IReadOnlyList<Rational>? y)
    {
        var notes = new List<string>();
        Rational? upper = null, lower = null;
        if (x is not null)
        {
            var p = ConicDuality.CheckPrimal(model, x);
            if (p.Feasible == true) upper = p.Objective;
            else notes.Add($"the primal point is not feasible: {p.Detail}");
        }
        if (y is not null)
        {
            var d = ConicDuality.CheckDual(model, y);
            if (d.Feasible == true) lower = d.Objective;
            else notes.Add($"the dual point is not feasible: {d.Detail}");
        }
        if (upper is { } u && lower is { } l && l > u)
            throw new InvalidOperationException("an exact feasible pair with a dual objective above the primal objective contradicts weak duality");
        return Bounds(x is null || upper is null ? null : [.. x], y is null || lower is null ? null : [.. y], upper, lower, notes);
    }

    private static ConicVerification Bounds(ImmutableArray<Rational>? x, ImmutableArray<Rational>? y, Rational? upper, Rational? lower, List<string> notes)
    {
        var exact = upper is { } u && lower is { } l && u == l;
        string detail;
        if (exact)
            detail = $"an exact primal point and an exact dual point both have the objective {ConvexText.Number(upper!.Value)}; with weak duality this proves the value optimal and both points optimal, which are the KKT conditions with zero complementarity ⟨s, x⟩ = 0";
        else if (upper is not null && lower is not null)
            detail = $"exact feasible points prove that the optimal value lies in [{ConvexText.Number(lower.Value)}, {ConvexText.Number(upper.Value)}]; the value itself is numerical";
        else if (upper is not null)
            detail = $"an exact primal point proves the optimal value is at most {ConvexText.Number(upper.Value)}; the value itself is numerical";
        else if (lower is not null)
            detail = $"an exact dual point proves the optimal value is at least {ConvexText.Number(lower.Value)}; the value itself is numerical";
        else
            detail = "no exact feasible point was found, so nothing about the optimal value is proven; the value is numerical";
        return new(upper is not null || lower is not null, exact ? AmpStatus.Exact : AmpStatus.Numerical, lower, upper, x, y, null, [.. notes], detail);
    }

    /// <summary>
    /// Verifies a certificate of primal infeasibility: an exact y ≠ 0 with Σ yᵢ aᵢ ∈ K* and bᵀy &lt; 0, scaled to bᵀy = −1. A certificate written in
    /// the negated convention is negated first, and the note says so.
    /// </summary>
    internal static ConicVerification VerifyPrimalInfeasibility(ConicModel model, IReadOnlyList<double> certificate, FarkasConvention convention = FarkasConvention.SumInDualCone)
    {
        var notes = new List<string>();
        var y = certificate.ToArray();
        if (convention == FarkasConvention.NegatedSumInDualCone)
        {
            for (var i = 0; i < y.Length; i++) y[i] = -y[i];
            notes.Add("the certificate was written with −Σ yᵢ aᵢ ∈ K* and bᵀy > 0, and it was negated into the model's convention Σ yᵢ aᵢ ∈ K* and bᵀy < 0 before it was checked");
        }
        if (y.Length != model.Rows) return Refuse($"the certificate has {y.Length} entries, but the model has {model.Rows} rows");
        if (y.All(static v => v == 0)) return Refuse("the zero vector is not a certificate of anything");
        string? last = null;
        foreach (var digits in Digits)
        {
            var rounded = Round(y, BigInteger.Pow(10, digits));
            // The free part of Σ yᵢ aᵢ must vanish, because the dual of a free block is {0}.
            var freeRows = FreeColumns(model).Select(k => (Row: Enumerable.Range(0, model.Rows).Select(i => model.A[i][k]).ToArray(), Rhs: Rational.Zero)).ToList();
            if (Project(rounded, freeRows) is not { } exact) { last = "the free coordinates of Σ yᵢ aᵢ could not be made 0 exactly"; continue; }
            if ((last = CheckFarkas(model, exact)) is null)
            {
                var by = Dot(model.B, exact);
                var scaled = exact.Select(v => v / -by).ToImmutableArray();
                notes.Add($"rounded to denominators up to 10^{digits}");
                return new(true, AmpStatus.Exact, null, null, null, null, scaled, [.. notes],
                    $"the exact y = ({string.Join(", ", scaled.Select(ConvexText.Number))}) has Σ yᵢ aᵢ in K* and bᵀy = −1, so for any x in K with ⟨aᵢ, x⟩ = bᵢ, 0 ≤ ⟨Σ yᵢ aᵢ, x⟩ = bᵀy = −1, a contradiction; the primal has no feasible point");
            }
        }
        return new(false, AmpStatus.Numerical, null, null, null, null, null, [.. notes], $"no rounding of the certificate passed the exact check; the last failure: {last}");
    }

    /// <summary>The conditions on an exact y: not zero, Σ yᵢ aᵢ ∈ K*, bᵀy &lt; 0. Returns the first failure, or null.</summary>
    internal static string? CheckFarkas(ConicModel model, IReadOnlyList<Rational> y)
    {
        if (y.All(static v => v == Rational.Zero)) return "the zero vector is not a certificate of anything";
        var by = Dot(model.B, y);
        if (by >= Rational.Zero) return $"bᵀy = {ConvexText.Number(by)} is not negative";
        var u = new Rational[model.Variables];
        Array.Fill(u, Rational.Zero);
        for (var i = 0; i < model.Rows; i++)
            if (y[i] != Rational.Zero)
                for (var k = 0; k < u.Length; k++) u[k] += y[i] * model.A[i][k];
        var index = 0;
        foreach (var (block, offset) in model.Blocks())
        {
            index++;
            var check = ConeMembership.DualMember(block, u.Skip(offset).Take(block.Dimension).ToList(), interior: false);
            if (check.Holds != true) return $"Σ yᵢ aᵢ is not shown to be in the dual of block {index} ({block.DualText}): {check.Detail}";
        }
        return null;
    }

    /// <summary>Verifies a certificate of dual infeasibility: an exact x ≠ 0 in K with ⟨aᵢ, x⟩ = 0 for every row and ⟨c, x⟩ &lt; 0, scaled to ⟨c, x⟩ = −1.</summary>
    internal static ConicVerification VerifyDualInfeasibility(ConicModel model, IReadOnlyList<double> ray)
    {
        if (ray.Count != model.Variables) return Refuse($"the ray has {ray.Count} entries, but the model has {model.Variables} coordinates");
        if (ray.All(static v => v == 0)) return Refuse("the zero vector is not a certificate of anything");
        var w = model.Weights;
        var rows = Enumerable.Range(0, model.Rows).Select(i => (Row: Enumerable.Range(0, model.Variables).Select(k => w[k] * model.A[i][k]).ToArray(), Rhs: Rational.Zero)).ToList();
        string? last = null;
        foreach (var digits in Digits)
        {
            if (Project(Round(ray, BigInteger.Pow(10, digits)), rows) is not { } exact) { last = "the rows could not be made 0 exactly"; continue; }
            if ((last = CheckRay(model, exact)) is null)
            {
                var cx = model.Pair(model.C, exact);
                var scaled = exact.Select(v => v / -cx).ToImmutableArray();
                return new(true, AmpStatus.Exact, null, null, null, null, scaled, [$"rounded to denominators up to 10^{digits}"],
                    $"the exact x = ({string.Join(", ", scaled.Select(ConvexText.Number))}) is in K with ⟨aᵢ, x⟩ = 0 and ⟨c, x⟩ = −1, so a dual feasible s would give 0 ≤ ⟨s, x⟩ = ⟨c, x⟩ = −1; the dual has no feasible point, and a feasible primal is unbounded along x");
            }
        }
        return new(false, AmpStatus.Numerical, null, null, null, null, null, [], $"no rounding of the ray passed the exact check; the last failure: {last}");
    }

    /// <summary>The conditions on an exact x: not zero, ⟨aᵢ, x⟩ = 0, x ∈ K, ⟨c, x⟩ &lt; 0. Returns the first failure, or null.</summary>
    internal static string? CheckRay(ConicModel model, IReadOnlyList<Rational> x)
    {
        if (x.All(static v => v == Rational.Zero)) return "the zero vector is not a certificate of anything";
        var cx = model.Pair(model.C, x);
        if (cx >= Rational.Zero) return $"⟨c, x⟩ = {ConvexText.Number(cx)} is not negative";
        for (var i = 0; i < model.Rows; i++)
            if (model.Pair(model.A[i], x) != Rational.Zero) return $"row {i + 1} gives ⟨a{i + 1}, x⟩ ≠ 0";
        var index = 0;
        foreach (var (block, offset) in model.Blocks())
        {
            index++;
            var check = ConeMembership.Member(block, x.Skip(offset).Take(block.Dimension).ToList(), interior: false);
            if (check.Holds != true) return $"x is not shown to be in block {index} ({block.Text}): {check.Detail}";
        }
        return null;
    }

    // ---- exact repair ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The rounded x moved exactly onto ⟨aᵢ, x⟩ = bᵢ, or null when the rows cannot be met.</summary>
    private static ImmutableArray<Rational>? RepairPrimal(ConicModel model, IReadOnlyList<double> x, BigInteger limit)
    {
        var w = model.Weights;
        var rows = Enumerable.Range(0, model.Rows).Select(i => (Row: Enumerable.Range(0, model.Variables).Select(k => w[k] * model.A[i][k]).ToArray(), Rhs: model.B[i])).ToList();
        return Project(Round(x, limit), rows) is { } p ? [.. p] : null;
    }

    /// <summary>The rounded y moved exactly so that the free part of s = c − Σ yᵢ aᵢ is 0, or null when that cannot be done.</summary>
    private static ImmutableArray<Rational>? RepairDual(ConicModel model, IReadOnlyList<double> y, BigInteger limit)
    {
        var rows = FreeColumns(model).Select(k => (Row: Enumerable.Range(0, model.Rows).Select(i => model.A[i][k]).ToArray(), Rhs: model.C[k])).ToList();
        return Project(Round(y, limit), rows) is { } p ? [.. p] : null;
    }

    private static IEnumerable<int> FreeColumns(ConicModel model)
    {
        foreach (var (block, offset) in model.Blocks())
            if (block.Kind == ConeKind.Free)
                for (var k = 0; k < block.Dimension; k++) yield return offset + k;
    }

    /// <summary>
    /// p − Rᵀz with (R Rᵀ) z = R p − r, the point closest to p on {v : R v = r}, in exact arithmetic. Dependent rows are allowed when they are
    /// consistent; null when the rows have no solution.
    /// </summary>
    internal static Rational[]? Project(Rational[] p, IReadOnlyList<(Rational[] Row, Rational Rhs)> rows)
    {
        var m = rows.Count;
        if (m == 0) return p;
        var residual = rows.Select(r => Dot(r.Row, p) - r.Rhs).ToArray();
        if (residual.All(static v => v == Rational.Zero)) return p;
        var g = new Rational[m][];
        for (var i = 0; i < m; i++)
        {
            g[i] = new Rational[m + 1];
            for (var j = 0; j < m; j++) g[i][j] = Dot(rows[i].Row, rows[j].Row);
            g[i][m] = residual[i];
        }
        // Gauss–Jordan on the Gram system; a zero pivot column is skipped, and a zero row with a nonzero right side means no solution.
        var pivotOf = new int[m];
        Array.Fill(pivotOf, -1);
        var rank = 0;
        for (var col = 0; col < m && rank < m; col++)
        {
            var pivot = -1;
            for (var i = rank; i < m; i++) if (g[i][col] != Rational.Zero) { pivot = i; break; }
            if (pivot < 0) continue;
            (g[rank], g[pivot]) = (g[pivot], g[rank]);
            var inv = Rational.One / g[rank][col];
            for (var j = col; j <= m; j++) g[rank][j] *= inv;
            for (var i = 0; i < m; i++)
            {
                if (i == rank || g[i][col] == Rational.Zero) continue;
                var f = g[i][col];
                for (var j = col; j <= m; j++) g[i][j] -= f * g[rank][j];
            }
            pivotOf[rank] = col;
            rank++;
        }
        for (var i = rank; i < m; i++) if (g[i][m] != Rational.Zero) return null;
        var z = new Rational[m];
        Array.Fill(z, Rational.Zero);
        for (var i = 0; i < rank; i++) z[pivotOf[i]] = g[i][m];
        var result = (Rational[])p.Clone();
        for (var j = 0; j < m; j++)
            if (z[j] != Rational.Zero)
                for (var k = 0; k < result.Length; k++) result[k] -= z[j] * rows[j].Row[k];
        // The rows of a consistent system must now hold exactly.
        for (var i = 0; i < m; i++) if (Dot(rows[i].Row, result) != rows[i].Rhs) return null;
        return result;
    }

    // ---- rounding ----------------------------------------------------------------------------------------------------------------------------------

    internal static Rational[] Round(IReadOnlyList<double> v, BigInteger limit) => [.. v.Select(value => Nearest(value, limit))];

    /// <summary>The last continued-fraction convergent of <paramref name="value"/> whose denominator is at most <paramref name="limit"/>.</summary>
    internal static Rational Nearest(double value, BigInteger limit)
    {
        if (!double.IsFinite(value)) throw new ArithmeticException("a value that is not finite cannot be rounded to a rational");
        if (value == 0) return Rational.Zero;
        var negative = value < 0;
        var (num, den) = Exact(Math.Abs(value));
        BigInteger p0 = 0, q0 = 1, p1 = 1, q1 = 0;
        while (den != 0)
        {
            var a = BigInteger.DivRem(num, den, out var rem);
            var p2 = a * p1 + p0;
            var q2 = a * q1 + q0;
            if (q2 > limit) break;
            (p0, q0, p1, q1) = (p1, q1, p2, q2);
            (num, den) = (den, rem);
        }
        if (q1 == 0) return new(new BigInteger(negative ? -Math.Round(value) : Math.Round(value)), BigInteger.One);
        var r = new Rational(p1, q1);
        return negative ? -r : r;
    }

    /// <summary>The exact value of a finite double as a dyadic rational, with no rounding.</summary>
    internal static Rational Dyadic(double value)
    {
        if (!double.IsFinite(value)) throw new ArithmeticException("a value that is not finite has no rational value");
        if (value == 0) return Rational.Zero;
        var (num, den) = Exact(Math.Abs(value));
        return new(value < 0 ? -num : num, den);
    }

    /// <summary>The exact dyadic rational of a positive double.</summary>
    private static (BigInteger Num, BigInteger Den) Exact(double value)
    {
        var bits = BitConverter.DoubleToInt64Bits(value);
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++;
        else mantissa |= 1L << 52;
        exponent -= 1075;
        return exponent >= 0 ? (new BigInteger(mantissa) << exponent, BigInteger.One) : (new BigInteger(mantissa), BigInteger.One << -exponent);
    }

    private static Rational Dot(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b)
    {
        var sum = Rational.Zero;
        for (var k = 0; k < a.Count; k++) if (a[k] != Rational.Zero && b[k] != Rational.Zero) sum += a[k] * b[k];
        return sum;
    }

    private static ConicVerification Refuse(string why) => new(false, AmpStatus.Numerical, null, null, null, null, null, [], why);
}
