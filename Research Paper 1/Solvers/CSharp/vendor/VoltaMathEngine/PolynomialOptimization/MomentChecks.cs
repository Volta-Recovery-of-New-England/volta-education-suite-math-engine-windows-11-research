using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The exact verdict for one localizing matrix M_{t−d}(g·y), or the reason it was skipped.</summary>
public sealed record LocalizingCheck(ExactPolynomial Generator, int Order, PsdVerdict? Verdict, int? Rank, string Detail);

/// <summary>
/// The exact analysis of a truncated moment sequence: the PSD verdict of Mₜ(y), the ranks of the leading Mₛ, the leading principal minors, every
/// localizing matrix, and the measure verdict (a flat extension shows a measure exists; a failed recursive-generation test shows none does).
/// </summary>
public sealed record MomentCheckResult(
    int Order,
    ImmutableArray<Monomial> Basis,
    Rational[,] Matrix,
    PsdVerdict Verdict,
    string PsdStatus,
    ImmutableArray<int> Ranks,
    ImmutableArray<Rational> LeadingMinors,
    ImmutableArray<LocalizingCheck> Localizing,
    string MeasureStatus,
    string Detail);

/// <summary>
/// The floating-point analysis of a moment sequence with irrational entries: the ranks of the leading Mₛ at the relative threshold, the eigenvalue
/// gap at each rank cut, the smallest eigenvalue of Mₜ and of every localizing matrix, and the status.
/// </summary>
public sealed record NumericMomentResult(
    int Order,
    ImmutableArray<int> Ranks,
    ImmutableArray<double> Gaps,
    double SmallestEigenvalue,
    double LargestEigenvalue,
    ImmutableArray<(ExactPolynomial Generator, double Smallest)> Localizing,
    string Status,
    string Word,
    string Detail);

/// <summary>
/// Exact moment and localizing matrices from a rational moment sequence listed in graded order. Every verdict is decided in rational arithmetic; no
/// floating-point rank threshold is used.
/// </summary>
public static class MomentChecks
{
    /// <summary>The largest moment matrix the exact checks build.</summary>
    public const int MatrixCap = 120;

    /// <summary>The leading minors reported (the first k of them).</summary>
    public const int MinorCount = 12;

    /// <summary>Checks y, listed as y_α for α in graded order of degree ≤ 2t, against the moment and localizing conditions for K = {g ≥ 0}.</summary>
    public static MomentCheckResult Check(int variables, IReadOnlyList<Rational> moments, IReadOnlyList<ExactPolynomial> generators)
    {
        var order = -1;
        for (var t = 0; Monomial.CountUpTo(variables, 2 * t) <= moments.Count; t++)
            if (Monomial.CountUpTo(variables, 2 * t) == moments.Count) { order = t; break; }
        if (order < 0)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.MomentInconsistent,
                $"{moments.Count} moments do not fill every multi-index of degree ≤ 2t for any t in {variables} variable(s); the counts are C(n + 2t, n) = {string.Join(", ", Enumerable.Range(0, 4).Select(t => Monomial.CountUpTo(variables, 2 * t)))}, …");
        var all = Monomial.UpTo(variables, 2 * order);
        var y = new Dictionary<Monomial, Rational>();
        for (var i = 0; i < all.Length; i++) y[all[i]] = moments[i];
        var basis = Monomial.UpTo(variables, order);
        if (basis.Length > MatrixCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"Mₜ would have {basis.Length} rows; the cap is {MatrixCap}");

        var m = Localize(y, ExactPolynomial.Constant(variables, Rational.One), basis);
        var ldl = ExactPsd.Ldl(m);
        var ranks = Enumerable.Range(0, order + 1).Select(s => ExactPsd.Rank(Leading(m, (int)Monomial.CountUpTo(variables, s)))).ToImmutableArray();
        var minors = Enumerable.Range(1, Math.Min(MinorCount, basis.Length)).Select(k => ExactPsd.Determinant(Leading(m, k))).ToImmutableArray();

        var localizing = new List<LocalizingCheck>();
        foreach (var g in generators)
        {
            var d = (g.Degree + 1) / 2;
            if (order - d < 0)
            {
                localizing.Add(new(g, order - d, null, null, $"skipped: t = {order} is below ⌈deg g / 2⌉ = {d}, so the localizing matrix is empty"));
                continue;
            }
            var lb = Monomial.UpTo(variables, order - d);
            var lm = Localize(y, g, lb);
            var lv = ExactPsd.Ldl(lm);
            localizing.Add(new(g, order - d, lv.Verdict, ExactPsd.Rank(lm), $"M_{order - d}(g·y) is {lv.Verdict} (exact LDLᵀ){(lv.Verdict == PsdVerdict.NotPositiveSemidefinite ? $", failing at step {lv.FailedAt + 1}" : "")}"));
        }

        var psd = ldl.Verdict != PsdVerdict.NotPositiveSemidefinite;
        var psdStatus = psd ? PolynomialOptimizationCodes.MomentPsd : PolynomialOptimizationCodes.MomentNotPsd;
        string measure;
        string detail;
        var failedLocal = localizing.FirstOrDefault(static l => l.Verdict == PsdVerdict.NotPositiveSemidefinite);
        if (!psd)
        {
            measure = PolynomialOptimizationCodes.MomentNotPsd;
            detail = $"Mₜ(y) is not positive semidefinite (exact LDLᵀ fails at step {ldl.FailedAt + 1}), so no measure has these moments: cᵀMₜc = ∫(Σcₐxᵃ)² dμ ≥ 0 for any measure";
        }
        else if (failedLocal is not null)
        {
            measure = PolynomialOptimizationCodes.MomentNotPsd;
            detail = $"Mₜ(y) is positive semidefinite, but the localizing matrix of {failedLocal.Generator} is not, so no measure supported in K has these moments";
        }
        else
        {
            var dk = Math.Max(1, generators.Count == 0 ? 0 : generators.Max(static g => (g.Degree + 1) / 2));
            var flat = order - dk >= 0 && ranks[order] == ranks[order - dk];
            if (flat)
            {
                measure = PolynomialOptimizationCodes.MomentPsd;
                detail = $"Mₜ(y) is positive semidefinite and flat (rank Mₜ = rank M_{order - dk} = {ranks[order]}) with every localizing matrix positive semidefinite, so y has a {ranks[order]}-atomic representing measure supported in K (flat extension theorem, Curto–Fialkow; Laurent Thm 5.20)";
            }
            else if (RecursiveFailure(m, basis, variables, order) is { } failure)
            {
                measure = PolynomialOptimizationCodes.MomentNoMeasure;
                detail = $"Mₜ(y) is positive semidefinite but not recursively generated: {failure}. A representing measure would make every kernel polynomial vanish on its support (pᵀMₜp = ∫p² dμ = 0), so every multiple of degree ≤ t would also lie in the kernel; no measure has these moments";
            }
            else
            {
                measure = PolynomialOptimizationCodes.MomentMeasureUnknown;
                detail = $"Mₜ(y) is positive semidefinite and recursively generated but not flat (ranks {string.Join(", ", ranks)}), so neither existence nor non-existence of a representing measure is decided here";
            }
        }
        return new(order, basis, m, ldl.Verdict, psdStatus, ranks, minors, [.. localizing], measure, detail);
    }

    /// <summary>The relative eigenvalue threshold for a floating-point rank: λ counts when λ &gt; 10⁻⁹·λ_max.</summary>
    public const double RelativeRankThreshold = 1e-9;

    /// <summary>A rank is decisive when the last kept eigenvalue is at least this many times the first dropped one.</summary>
    public const double DecisiveGap = 1e3;

    /// <summary>
    /// The rank of a symmetric matrix at the relative threshold 10⁻⁹·λ_max and the gap λ_r / |λ_{r+1}| at the cut (+∞ when nothing is dropped or
    /// nothing is kept). The rank is decisive only when the gap is at least 10³; the gap is always reported.
    /// </summary>
    public static (int Rank, double Gap, double Smallest, double Largest) NumericRank(double[,] matrix)
    {
        var (values, _) = NumericKernels.SymmetricEigen(matrix);
        var largest = values.Length == 0 ? 0 : values.Max();
        var smallest = values.Length == 0 ? 0 : values.Min();
        var sorted = values.OrderByDescending(static v => v).ToArray();
        var threshold = RelativeRankThreshold * Math.Max(largest, 0);
        var rank = sorted.Count(v => v > threshold);
        var gap = rank == 0 || rank == sorted.Length ? double.PositiveInfinity : sorted[rank - 1] / Math.Max(Math.Abs(sorted[rank]), double.Epsilon);
        return (rank, gap, smallest, largest);
    }

    /// <summary>
    /// Checks a moment sequence with irrational entries in floating point. Mₜ is numerically PSD when its smallest eigenvalue is at least
    /// −10⁻⁹·λ_max; every rank uses the relative threshold and reports its gap. A gap below 10³ at any order makes the ranks indecisive
    /// (rank:numeric-gap-small) and no flatness verdict is given. Nothing here is a proof: the status is numerical.
    /// </summary>
    public static NumericMomentResult CheckNumeric(int variables, IReadOnlyList<double> moments, IReadOnlyList<ExactPolynomial> generators)
    {
        var order = -1;
        for (var t = 0; Monomial.CountUpTo(variables, 2 * t) <= moments.Count; t++)
            if (Monomial.CountUpTo(variables, 2 * t) == moments.Count) { order = t; break; }
        if (order < 0)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.MomentInconsistent,
                $"{moments.Count} moments do not fill every multi-index of degree ≤ 2t for any t in {variables} variable(s)");
        var all = Monomial.UpTo(variables, 2 * order);
        var y = new Dictionary<Monomial, double>();
        for (var i = 0; i < all.Length; i++) y[all[i]] = moments[i];
        var basis = Monomial.UpTo(variables, order);
        if (basis.Length > MatrixCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"Mₜ would have {basis.Length} rows; the cap is {MatrixCap}");
        var m = LocalizeNumeric(y, ExactPolynomial.Constant(variables, Rational.One), basis);
        var ranks = new List<int>();
        var gaps = new List<double>();
        for (var s = 0; s <= order; s++)
        {
            var size = (int)Monomial.CountUpTo(variables, s);
            var lead = new double[size, size];
            for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) lead[i, j] = m[i, j];
            var (rank, gap, _, _) = NumericRank(lead);
            ranks.Add(rank);
            gaps.Add(gap);
        }
        var (_, _, smallest, largest) = NumericRank(m);
        var localizing = new List<(ExactPolynomial, double)>();
        foreach (var g in generators)
        {
            var d = (g.Degree + 1) / 2;
            if (order - d < 0) continue;
            var (_, _, ls, _) = NumericRank(LocalizeNumeric(y, g, Monomial.UpTo(variables, order - d)));
            localizing.Add((g, ls));
        }
        var tolerance = RelativeRankThreshold * Math.Max(largest, 0);
        var minGap = gaps.Min();
        var rankText = $"ranks of the leading Mₛ, s = 0…{order}, at the relative threshold 10⁻⁹·λ_max: ({string.Join(", ", ranks)}); eigenvalue gaps at the cut: ({string.Join(", ", gaps.Select(static g => double.IsPositiveInfinity(g) ? "∞" : g.ToString("G4", System.Globalization.CultureInfo.InvariantCulture)))})";
        if (smallest < -tolerance)
            return new(order, [.. ranks], [.. gaps], smallest, largest, [.. localizing], PolynomialOptimizationCodes.MomentNotPsd, "not psd",
                $"the smallest eigenvalue of Mₜ(y) is {smallest:G6}, below −10⁻⁹·λ_max, so no measure has these moments up to rounding; {rankText}");
        if (localizing.FirstOrDefault(l => l.Item2 < -tolerance) is { Item1: not null } bad)
            return new(order, [.. ranks], [.. gaps], smallest, largest, [.. localizing], PolynomialOptimizationCodes.MomentNotPsd, "not psd",
                $"Mₜ(y) is numerically positive semidefinite, but the localizing matrix of {bad.Item1} has the eigenvalue {bad.Item2:G6}, so no measure supported in K has these moments up to rounding; {rankText}");
        if (minGap < DecisiveGap)
            return new(order, [.. ranks], [.. gaps], smallest, largest, [.. localizing], PolynomialOptimizationCodes.RankGapSmall, "undecided",
                $"the smallest eigenvalue gap {minGap:G4} is below 10³, so the numerical ranks are not decisive and no flatness verdict is given; {rankText}");
        var dk = Math.Max(1, generators.Count == 0 ? 0 : generators.Max(static g => (g.Degree + 1) / 2));
        var flat = order - dk >= 0 && ranks[order] == ranks[order - dk];
        return flat
            ? new(order, [.. ranks], [.. gaps], smallest, largest, [.. localizing], PolynomialOptimizationCodes.MomentPsd, "numerically flat",
                $"Mₜ(y) is numerically positive semidefinite and flat (rank Mₜ = rank M_{order - dk} = {ranks[order]}) with decisive gaps; in exact arithmetic this would give a {ranks[order]}-atomic measure, but floating point proves nothing; {rankText}")
            : new(order, [.. ranks], [.. gaps], smallest, largest, [.. localizing], PolynomialOptimizationCodes.MomentMeasureUnknown, "not flat",
                $"Mₜ(y) is numerically positive semidefinite but not flat, so the existence of a measure is not decided; {rankText}");
    }

    private static double[,] LocalizeNumeric(IReadOnlyDictionary<Monomial, double> y, ExactPolynomial g, ImmutableArray<Monomial> basis)
    {
        var size = basis.Length;
        var m = new double[size, size];
        for (var i = 0; i < size; i++)
            for (var j = i; j < size; j++)
            {
                var s = 0.0;
                foreach (var (gamma, c) in g.Terms)
                {
                    var key = basis[i].Multiply(basis[j]).Multiply(gamma);
                    if (!y.TryGetValue(key, out var value))
                        throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.MomentInconsistent, $"the moment of {SosCertificates.MonomialText(key)} is needed but was not given");
                    s += c.ToDouble() * value;
                }
                m[i, j] = s;
                m[j, i] = s;
            }
        return m;
    }

    /// <summary>The localizing matrix (Σ_γ g_γ y_{α+β+γ}) over the given basis; with g = 1 it is the moment matrix.</summary>
    public static Rational[,] Localize(IReadOnlyDictionary<Monomial, Rational> y, ExactPolynomial g, ImmutableArray<Monomial> basis)
    {
        var size = basis.Length;
        var m = new Rational[size, size];
        for (var i = 0; i < size; i++)
            for (var j = i; j < size; j++)
            {
                var s = Rational.Zero;
                foreach (var (gamma, c) in g.Terms)
                {
                    var key = basis[i].Multiply(basis[j]).Multiply(gamma);
                    if (!y.TryGetValue(key, out var value))
                        throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.MomentInconsistent, $"the moment of {SosCertificates.MonomialText(key)} is needed but was not given");
                    s += c * value;
                }
                m[i, j] = s;
                m[j, i] = s;
            }
        return m;
    }

    private static Rational[,] Leading(Rational[,] m, int k)
    {
        var r = new Rational[k, k];
        for (var i = 0; i < k; i++) for (var j = 0; j < k; j++) r[i, j] = m[i, j];
        return r;
    }

    /// <summary>
    /// The recursive-generation test: for each kernel vector p of Mₜ supported on monomials of degree ≤ t − 1, each xᵢ·p must lie in the kernel too.
    /// Returns a description of the first failure, or null when the test passes.
    /// </summary>
    private static string? RecursiveFailure(Rational[,] m, ImmutableArray<Monomial> basis, int variables, int order)
    {
        if (order == 0) return null;
        var low = (int)Monomial.CountUpTo(variables, order - 1);
        var size = basis.Length;
        var restricted = new Rational[size, low];
        for (var i = 0; i < size; i++) for (var j = 0; j < low; j++) restricted[i, j] = m[i, j];
        var index = basis.Select((b, i) => (b, i)).ToDictionary(static p => p.b, static p => p.i);
        foreach (var p in Nullspace(restricted))
            for (var v = 0; v < variables; v++)
            {
                var shifted = new Rational[size];
                for (var i = 0; i < size; i++) shifted[i] = Rational.Zero;
                for (var j = 0; j < low; j++)
                    if (p[j] != Rational.Zero) shifted[index[basis[j].Multiply(Monomial.Unit(variables, v))]] += p[j];
                for (var r = 0; r < size; r++)
                {
                    var s = Rational.Zero;
                    for (var c = 0; c < size; c++) if (shifted[c] != Rational.Zero) s += m[r, c] * shifted[c];
                    if (s != Rational.Zero)
                        return $"p = {Polynomial(p, basis, low)} is in the kernel of Mₜ, but x{v + 1}·p is not";
                }
            }
        return null;
    }

    private static string Polynomial(Rational[] p, ImmutableArray<Monomial> basis, int count)
    {
        var parts = Enumerable.Range(0, count).Where(j => p[j] != Rational.Zero).Select(j => $"{p[j]}·{SosCertificates.MonomialText(basis[j])}");
        return string.Join(" + ", parts);
    }

    /// <summary>A basis of the exact nullspace of a rational matrix, by reduced row echelon form.</summary>
    public static List<Rational[]> Nullspace(Rational[,] a)
    {
        var rows = a.GetLength(0);
        var cols = a.GetLength(1);
        var m = (Rational[,])a.Clone();
        var pivots = new List<int>();
        var r = 0;
        for (var c = 0; c < cols && r < rows; c++)
        {
            var p = -1;
            for (var i = r; i < rows; i++) if (m[i, c] != Rational.Zero) { p = i; break; }
            if (p < 0) continue;
            if (p != r) for (var j = 0; j < cols; j++) (m[r, j], m[p, j]) = (m[p, j], m[r, j]);
            var inv = Rational.One / m[r, c];
            for (var j = 0; j < cols; j++) m[r, j] *= inv;
            for (var i = 0; i < rows; i++)
            {
                if (i == r || m[i, c] == Rational.Zero) continue;
                var f = m[i, c];
                for (var j = 0; j < cols; j++) m[i, j] -= f * m[r, j];
            }
            pivots.Add(c);
            r++;
        }
        var result = new List<Rational[]>();
        for (var free = 0; free < cols; free++)
        {
            if (pivots.Contains(free)) continue;
            var v = Enumerable.Repeat(Rational.Zero, cols).ToArray();
            v[free] = Rational.One;
            for (var k = 0; k < pivots.Count; k++) v[pivots[k]] = -m[k, free];
            result.Add(v);
        }
        return result;
    }
}
