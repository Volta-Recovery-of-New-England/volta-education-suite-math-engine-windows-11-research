using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>One extracted atom of a flat moment sequence: the point, its weight and, when it snapped to a rational point, that point.</summary>
public sealed record MomentAtom(ImmutableArray<double> Point, double Weight, ImmutableArray<Rational>? Exact);

/// <summary>The numeric ranks of the leading moment matrices M₀ … M_t, the smallest gap between a kept and a dropped eigenvalue, and the flat order.</summary>
public sealed record FlatnessReport(ImmutableArray<int> Ranks, double Threshold, double Gap, bool Flat, int FlatOrder, int Shift, ImmutableArray<double> Gaps)
{
    public bool GapSmall => Gap < MomentChecks.DecisiveGap;

    /// <summary>Whether the rank cut of M_s is decisive, that is its eigenvalue gap is at least 10³.</summary>
    public bool Decisive(int s) => s < 0 || s >= Gaps.Length || Gaps[s] >= MomentChecks.DecisiveGap;
}

/// <summary>The outcome of extraction: the status code, the atoms, the moment refit error and a sentence.</summary>
public sealed record ExtractionResult(string Status, ImmutableArray<MomentAtom> Atoms, double RefitError, string Detail);

/// <summary>A value's evidence kind for the result classifier.</summary>
public enum LowerKind { None, NumericHierarchy, Proven }

public enum UpperKind { None, LocalHeuristic, NumericFeasible, ExactFeasible }

/// <summary>One relaxation of the moment–SOS hierarchy and everything read from it.</summary>
public sealed record RelaxationResult(
    int Order,
    string Status,
    bool SolverConverged,
    double LowerBound,
    double SolverGap,
    ImmutableArray<Monomial> Basis,
    double[,]? Moments,
    FlatnessReport? Flatness,
    ExtractionResult? Extraction,
    double? UpperValue,
    UpperKind UpperKind,
    ImmutableArray<double>? UpperPoint,
    ImmutableArray<Rational>? ExactUpperPoint,
    Rational? ProvenBound,
    GramCertificate? Certificate,
    string Convergence,
    string Detail);

/// <summary>
/// The moment–SOS hierarchy: the SOS side p_t = sup{ρ : f − ρ ∈ M_t(g)} solved in Gram form, the moment matrix read from the dual of the same solve,
/// the flat-extension rank test, Henrion–Lasserre extraction, an independent multistart upper value, an exact certificate attempt, and the
/// result classifier. Every convergence theorem is cited, not computed.
/// </summary>
public static class MomentHierarchy
{
    public const double RankThreshold = 1e-5;
    public const double Tolerance = 1e-6;

    /// <summary>The lowest admissible order max(⌈deg f/2⌉, d_K, 1).</summary>
    public static int MinimumOrder(ExactPolynomial f, SemialgebraicSet set)
        => Math.Max(Math.Max((Math.Max(f.Degree, 0) + 1) / 2, set.DegreeProfile().DK), 1);

    /// <summary>The Gram program of f − ρ ∈ M_t(g) with ρ the single unknown, maximized.</summary>
    public static GramProgram Program(ExactPolynomial f, SemialgebraicSet set, int order, Rational? fixedRho = null, bool margin = false,
        IReadOnlyList<ImmutableArray<Rational>>? zeros = null)
    {
        var n = set.Variables;
        set.GramSize(order);
        var generators = set.ModuleGenerators(splitEquations: true);
        var full = Monomial.UpTo(n, order);
        if (generators.IsEmpty)
        {
            var support = new HashSet<Monomial>(f.Terms.Keys) { Monomial.One(n) };
            full = GramPrograms.Prune(full, support);
        }
        var blocks = new List<GramBlock> { new(ExactPolynomial.Constant(n, Rational.One), full) };
        foreach (var g in generators)
        {
            var reduced = order - (g.Degree + 1) / 2;
            if (reduced < 0) continue;
            blocks.Add(new(g, Monomial.UpTo(n, reduced)));
        }
        if (zeros is { Count: > 0 })
            for (var b = 0; b < blocks.Count; b++)
            {
                var block = blocks[b];
                var vanishing = b == 0 ? zeros : zeros.Where(x => block.Multiplier.Evaluate(x) != Rational.Zero).ToList();
                if (vanishing.Count > 0) blocks[b] = block with { Face = GramPrograms.FaceFor(block.Basis, vanishing.Select(static x => (IReadOnlyList<Rational>)x)) };
            }
        if (fixedRho is { } rho)
            return new(n, 0, [new(f.Subtract(ExactPolynomial.Constant(n, rho)), [], [.. blocks])], [], [], margin);
        return new(n, 1, [new(f, [ExactPolynomial.Constant(n, -Rational.One)], [.. blocks])], [1.0], [], margin);
    }

    /// <summary>Solves one relaxation and reads off moments, flatness, atoms, an upper value, an exact certificate attempt and the status.</summary>
    public static RelaxationResult Relax(ExactPolynomial f, SemialgebraicSet set, int order, bool archimedean, bool certify = true, int seed = 17)
    {
        var minimum = MinimumOrder(f, set);
        if (order < minimum)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the order must be at least {minimum} for this objective and set");
        var convergence = archimedean ? PolynomialOptimizationCodes.ConvergenceAsymptotic : PolynomialOptimizationCodes.ConvergenceNotEstablished;
        var program = Program(f, set, order);
        var basis = program.Identities[0].Blocks[0].Basis;
        var solution = GramPrograms.Solve(program);
        if (solution.Status == NumericalStatus.Unbounded)
            return Empty(order, PolynomialOptimizationCodes.Unbounded, basis, convergence, "the relaxation is unbounded, so it gives no lower bound at this order");
        if (!solution.Converged)
        {
            var upperOnly = Upper(f, set, null, seed);
            return new(order, PolynomialOptimizationCodes.RejectedNotConverged, false, double.NaN, solution.Gap, basis, null, null, null,
                upperOnly?.Value, upperOnly?.Kind ?? UpperKind.None, upperOnly?.Point, upperOnly?.Exact, null, null, convergence,
                $"the semidefinite solver stopped with status {solution.Status}: {solution.Diagnostic}; no bound is reported");
        }
        var lower = solution.Unknowns[0];
        double[,]? moments = null;
        FlatnessReport? flatness = null;
        ExtractionResult? extraction = null;
        if (solution.Duals is { } duals)
        {
            var z = duals[0][0];
            var size = z.GetLength(0);
            if (z[0, 0] > 0)
            {
                moments = new double[size, size];
                for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) moments[i, j] = z[i, j] / z[0, 0];
                var shift = Math.Max(set.DegreeProfile().DK, 1);
                flatness = Flatness(moments, basis, set.Variables, order, Math.Max((Math.Max(f.Degree, 0) + 1) / 2, shift), shift);
                extraction = flatness.Flat
                    ? Extract(moments, basis, set.Variables, flatness.FlatOrder, flatness.Ranks[flatness.FlatOrder], set, f, lower)
                    : new(PolynomialOptimizationCodes.ExtractNotFlat, [], double.NaN, "the rank condition does not hold at any admissible order, so no minimizer is extracted");
                extraction = Indecisive(flatness, extraction, Math.Max((Math.Max(f.Degree, 0) + 1) / 2, shift), order) ?? extraction;
            }
        }
        var upper = Upper(f, set, extraction?.Status == PolynomialOptimizationCodes.ExtractVerified ? extraction.Atoms : null, seed);

        Rational? proven = null;
        GramCertificate? certificate = null;
        var certificateNote = "";
        if (certify)
        {
            (proven, certificate, certificateNote) = Certify(f, set, order, solution, upper, extraction?.Atoms);
        }
        var extracted = extraction?.Status == PolynomialOptimizationCodes.ExtractVerified;
        var upperKind = upper?.Kind ?? UpperKind.None;
        var status = Classify(LowerKind.NumericHierarchy, lower, null, true, upper?.Value, upper?.ExactValue, upperKind, Tolerance);
        if (status == PolynomialOptimizationCodes.OptimalHierarchy && !extracted) status = PolynomialOptimizationCodes.BoundHierarchyFeasible;
        if (proven is { } bound && status != PolynomialOptimizationCodes.RejectedWeakDuality)
        {
            var provenStatus = Classify(LowerKind.Proven, bound.ToDouble(), bound, true, upper?.Value, upper?.ExactValue, upperKind, Tolerance);
            if (provenStatus is PolynomialOptimizationCodes.OptimalProven or PolynomialOptimizationCodes.RejectedWeakDuality) status = provenStatus;
            else if (status != PolynomialOptimizationCodes.OptimalHierarchy) status = provenStatus;
        }
        var detail = $"relaxation of order {order} with Gram side {basis.Length}; solver gap {solution.Gap:G3}" + (certificateNote.Length > 0 ? "; " + certificateNote : "");
        return new(order, status, true, lower, solution.Gap, basis, moments, flatness, extraction, upper?.Value, upper?.Kind ?? UpperKind.None, upper?.Point, upper?.Exact,
            proven, certificate, convergence, detail);
    }

    private static RelaxationResult Empty(int order, string status, ImmutableArray<Monomial> basis, string convergence, string detail)
        => new(order, status, false, double.NaN, double.NaN, basis, null, null, null, null, UpperKind.None, null, null, null, null, convergence, detail);

    // ---- flatness and extraction ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The extraction verdict when a rank decision it rests on is not decisive (eigenvalue gap below 10³): a flat order whose extraction failed
    /// verification, with an indecisive cut at s or s − shift, or no flat order while some cut in the admissible range is indecisive. A verified
    /// extraction is kept, because its atoms are checked independently of the ranks.
    /// </summary>
    public static ExtractionResult? Indecisive(FlatnessReport flatness, ExtractionResult extraction, int lowest, int order)
    {
        static string Text(double g) => g.ToString("G4", System.Globalization.CultureInfo.InvariantCulture);
        if (extraction.Status == PolynomialOptimizationCodes.ExtractVerified) return null;
        if (flatness.Flat)
        {
            var s = flatness.FlatOrder;
            var weak = new[] { s, s - flatness.Shift }.Where(k => !flatness.Decisive(k)).ToList();
            return weak.Count == 0 ? null : new(PolynomialOptimizationCodes.ExtractRankGap, extraction.Atoms, extraction.RefitError,
                $"{extraction.Detail}; the eigenvalue gap at order {weak[0]} is {Text(flatness.Gaps[weak[0]])}, below 10³, so the rank used for flatness is not decisive");
        }
        var range = Enumerable.Range(Math.Max(Math.Max(lowest, flatness.Shift) - flatness.Shift, 0), Math.Max(order - Math.Max(Math.Max(lowest, flatness.Shift) - flatness.Shift, 0) + 1, 0));
        var indecisive = range.Where(k => !flatness.Decisive(k)).ToList();
        return indecisive.Count == 0 ? null : new(PolynomialOptimizationCodes.ExtractRankGap, [], double.NaN,
            $"no flat order at the absolute threshold {RankThreshold:G2}, but the eigenvalue gap at order {indecisive[0]} is {Text(flatness.Gaps[indecisive[0]])}, below 10³, so the ranks and therefore the flatness are not decided");
    }

    /// <summary>The leading principal submatrix of M on the monomials of degree at most s.</summary>
    public static double[,] Leading(double[,] m, int size)
    {
        var r = new double[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) r[i, j] = m[i, j];
        return r;
    }

    /// <summary>
    /// Numeric ranks of M₀ … M_t by eigenvalues above an absolute threshold of 1e-5 (the moment matrix is normalized to y₀ = 1), the smallest ratio
    /// between a kept and a dropped eigenvalue, and the largest s in [lowest, t] with rank M_s = rank M_{s−shift}.
    /// </summary>
    public static FlatnessReport Flatness(double[,] moments, ImmutableArray<Monomial> basis, int variables, int order, int lowest, int shift)
    {
        var ranks = new List<int>();
        var gaps = new List<double>();
        for (var s = 0; s <= order; s++)
        {
            var size = basis.Count(m => m.Degree <= s);
            if (size == 0) { ranks.Add(0); gaps.Add(double.PositiveInfinity); continue; }
            var (values, _) = NumericKernels.SymmetricEigen(Leading(moments, size));
            var sorted = values.OrderByDescending(static v => v).ToArray();
            var rank = sorted.Count(static v => v > RankThreshold);
            ranks.Add(rank);
            gaps.Add(rank > 0 && rank < sorted.Length ? sorted[rank - 1] / Math.Max(Math.Abs(sorted[rank]), 1e-300) : double.PositiveInfinity);
        }
        var flatOrder = -1;
        for (var s = order; s >= Math.Max(lowest, shift); s--)
            if (ranks[s] == ranks[s - shift]) { flatOrder = s; break; }
        return new([.. ranks], RankThreshold, gaps.Min(), flatOrder >= 0, flatOrder, shift, [.. gaps]);
    }

    /// <summary>
    /// Henrion–Lasserre extraction from a flat moment matrix M_s of rank r: a factor V with M_s = VVᵀ, pivot monomials chosen in graded order, the
    /// multiplication matrices on the quotient basis, an orthogonal Schur form of a fixed random combination, and the atoms read from its diagonal.
    /// Weights are refit by least squares on the first column, and the atoms are checked against K, the objective value and the refit error.
    /// </summary>
    public static ExtractionResult Extract(double[,] moments, ImmutableArray<Monomial> basis, int variables, int s, int rank, SemialgebraicSet? set, ExactPolynomial? f, double? value)
    {
        var size = basis.Count(m => m.Degree <= s);
        var ms = Leading(moments, size);
        var (values, vectors) = NumericKernels.SymmetricEigen(ms);
        if (rank < 1) return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "the moment matrix has rank zero");
        var v = new double[size, rank];
        for (var c = 0; c < rank; c++)
        {
            var scale = Math.Sqrt(Math.Max(values[c], 0));
            for (var r = 0; r < size; r++) v[r, c] = vectors[r, c] * scale;
        }
        // Pivot rows in graded order by Gram–Schmidt on the rows of V.
        var pivots = new List<int>();
        var ortho = new List<double[]>();
        var rowScale = Enumerable.Range(0, size).Max(r => Math.Sqrt(Enumerable.Range(0, rank).Sum(c => v[r, c] * v[r, c])));
        for (var r = 0; r < size && pivots.Count < rank; r++)
        {
            var row = Enumerable.Range(0, rank).Select(c => v[r, c]).ToArray();
            foreach (var basisRow in ortho)
            {
                var d = row.Zip(basisRow, static (a, b) => a * b).Sum();
                for (var c = 0; c < rank; c++) row[c] -= d * basisRow[c];
            }
            var norm = Math.Sqrt(row.Sum(static a => a * a));
            if (norm <= 1e-6 * Math.Max(rowScale, 1)) continue;
            pivots.Add(r);
            ortho.Add([.. row.Select(a => a / norm)]);
        }
        if (pivots.Count < rank) return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "no set of independent pivot monomials was found");
        if (pivots.Any(p => basis[p].Degree >= s))
            return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "a pivot monomial has the top degree, so the multiplication matrices are not defined");
        var w = new double[rank, rank];
        for (var i = 0; i < rank; i++) for (var c = 0; c < rank; c++) w[i, c] = v[pivots[i], c];
        var winv = NumericKernels.Inverse(w);
        if (winv is null) return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "the pivot block of the factor is singular");
        var u = new double[size, rank];
        for (var r = 0; r < size; r++)
            for (var c = 0; c < rank; c++)
            {
                var sum = 0.0;
                for (var k = 0; k < rank; k++) sum += v[r, k] * winv[k, c];
                u[r, c] = sum;
            }
        var index = new Dictionary<Monomial, int>();
        for (var i = 0; i < size; i++) index[basis[i]] = i;
        var multiplication = new double[variables][,];
        for (var i = 0; i < variables; i++)
        {
            var n = new double[rank, rank];
            for (var j = 0; j < rank; j++)
            {
                var shifted = basis[pivots[j]].Multiply(Monomial.Unit(variables, i));
                if (!index.TryGetValue(shifted, out var row))
                    return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "a shifted pivot monomial is outside the reduced basis, so the multiplication matrices are not defined");
                for (var c = 0; c < rank; c++) n[j, c] = u[row, c];
            }
            multiplication[i] = n;
        }
        var random = new Random(20261025);
        var weights = Enumerable.Range(0, variables).Select(_ => random.NextDouble() + 0.5).ToArray();
        var total = weights.Sum();
        var combination = new double[rank, rank];
        for (var i = 0; i < variables; i++)
            for (var r = 0; r < rank; r++) for (var c = 0; c < rank; c++) combination[r, c] += weights[i] / total * multiplication[i][r, c];
        var schur = DenseSpectral.Schur(new DenseMatrix(rank, rank, Enumerable.Range(0, rank * rank).Select(k => combination[k / rank, k % rank])));
        if (!schur.IsOk || schur.Value is null) return new(PolynomialOptimizationCodes.ExtractFailed, [], double.NaN, "the Schur decomposition did not converge");
        var q = schur.Value.Q;
        var points = new List<double[]>();
        for (var k = 0; k < rank; k++)
        {
            var point = new double[variables];
            for (var i = 0; i < variables; i++)
            {
                Complex sum = 0;
                for (var r = 0; r < rank; r++)
                {
                    Complex inner = 0;
                    for (var c = 0; c < rank; c++) inner += multiplication[i][r, c] * q[c, k];
                    sum += Complex.Conjugate(q[r, k]) * inner;
                }
                point[i] = sum.Real;
            }
            points.Add(point);
        }
        // Weights: M_s e₀ = Σ w_k v_s(x_k).
        var design = new double[size, rank];
        for (var r = 0; r < size; r++)
            for (var k = 0; k < rank; k++) design[r, k] = MonomialValue(basis[r], points[k]);
        var first = Enumerable.Range(0, size).Select(r => ms[r, 0]).ToArray();
        var fit = NumericKernels.LeastSquares(design, first);
        var refit = 0.0;
        for (var i = 0; i < size; i++)
            for (var j = 0; j < size; j++)
            {
                var sum = 0.0;
                for (var k = 0; k < rank; k++) sum += fit[k] * design[i, k] * design[j, k];
                refit = Math.Max(refit, Math.Abs(sum - ms[i, j]));
            }
        var atoms = points.Select((p, k) => new MomentAtom([.. p], fit[k], Snap(p, set))).ToImmutableArray();
        var problems = new List<string>();
        if (fit.Any(static x => x <= 0)) problems.Add("a refit weight is not positive");
        if (refit > 1e-4) problems.Add($"the moment refit error {refit:G3} is above 1e-4");
        if (set is not null && atoms.Any(a => !Feasible(set, a))) problems.Add("an atom lies outside the set beyond the tolerance");
        if (f is not null && value is { } target && atoms.Any(a => Math.Abs(f.Evaluate(a.Point) - target) > 1e-4 * Math.Max(1, Math.Abs(target))))
            problems.Add("an atom's objective value differs from the relaxation value");
        var detail = $"rank {rank} at order {s}; refit error {refit:G3}";
        return problems.Count == 0
            ? new(PolynomialOptimizationCodes.ExtractVerified, atoms, refit, detail)
            : new(PolynomialOptimizationCodes.ExtractFailed, atoms, refit, detail + "; " + string.Join("; ", problems));
    }

    private static double MonomialValue(Monomial m, IReadOnlyList<double> x)
    {
        var v = 1.0;
        for (var i = 0; i < m.Count; i++) if (m[i] > 0) v *= Math.Pow(x[i], m[i]);
        return v;
    }

    private static bool Feasible(SemialgebraicSet set, MomentAtom atom)
        => atom.Exact is { } exact
            ? set.Member(exact).Status != PolynomialOptimizationCodes.Outside
            : set.Inequalities.All(g => g.Evaluate(atom.Point) >= -1e-6) && set.Equations.All(h => Math.Abs(h.Evaluate(atom.Point)) <= 1e-6);

    /// <summary>Snaps a numeric point to the nearest rationals with denominators up to 10, 100 or 1000 within 1e-6, kept only when it lies in K exactly.</summary>
    public static ImmutableArray<Rational>? Snap(IReadOnlyList<double> point, SemialgebraicSet? set)
    {
        foreach (var limit in new BigInteger[] { 10, 100, 1000 })
        {
            var exact = point.Select(x => GramPrograms.Nearest(x, limit)).ToImmutableArray();
            if (exact.Zip(point).Any(static p => Math.Abs(p.First.ToDouble() - p.Second) > 1e-6)) continue;
            if (set is null || set.Member(exact).Status != PolynomialOptimizationCodes.Outside) return exact;
        }
        return null;
    }

    // ---- upper values --------------------------------------------------------------------------------------------------------------------------

    internal sealed record UpperValue(double Value, Rational? ExactValue, UpperKind Kind, ImmutableArray<double> Point, ImmutableArray<Rational>? Exact);

    /// <summary>
    /// The best feasible value from the extracted atoms (exact when an atom snapped to a rational point of K) and a multistart local search (numeric
    /// feasible when it passes the float membership test).
    /// </summary>
    internal static UpperValue? Upper(ExactPolynomial f, SemialgebraicSet set, ImmutableArray<MomentAtom>? atoms, int seed)
    {
        UpperValue? best = null;
        void Consider(UpperValue candidate)
        {
            // A float-feasible point only beats an exact feasible point by more than its own feasibility noise; within that, the exact value is kept.
            var noise = 1e-8 * Math.Max(1, Math.Abs(candidate.Value));
            if (best is null) { best = candidate; return; }
            var margin = candidate.Kind != best.Kind ? noise : 1e-12;
            if (candidate.Value < best.Value - margin || Math.Abs(candidate.Value - best.Value) <= margin && candidate.Kind > best.Kind) best = candidate;
        }
        foreach (var atom in atoms ?? [])
        {
            if (atom.Exact is { } exact && set.Member(exact).Status != PolynomialOptimizationCodes.Outside)
            {
                var v = f.Evaluate(exact);
                Consider(new(v.ToDouble(), v, UpperKind.ExactFeasible, atom.Point, exact));
            }
            else if (set.MemberFloat(atom.Point, 1e-9).Status != PolynomialOptimizationCodes.Outside)
                Consider(new(f.Evaluate(atom.Point), null, UpperKind.NumericFeasible, atom.Point, null));
        }
        var seeds = (atoms ?? []).Select(static a => a.Point.ToArray()).ToList();
        var local = NumericKernels.LocalMinimum(f, set, 2, 24, seed, seeds);
        if (local is { } found)
        {
            var exact = Snap(found.Point, set);
            if (exact is { } e)
            {
                var v = f.Evaluate(e);
                Consider(new(v.ToDouble(), v, UpperKind.ExactFeasible, [.. found.Point], e));
            }
            Consider(new(found.Value, null, UpperKind.NumericFeasible, [.. found.Point], null));
        }
        return best;
    }

    // ---- exact certificate -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Tries to prove a rational lower bound. With an exact feasible value U the identity f − U ∈ M_t(g) is tried first by snapping the solver's Gram
    /// matrices to small denominators (a semidefinite certificate proves optimality). Otherwise rational targets ρ' just below the numeric value are
    /// tried with the strictly feasible margin program and the rounding procedure.
    /// </summary>
    internal static (Rational?, GramCertificate?, string) Certify(ExactPolynomial f, SemialgebraicSet set, int order, GramSolution solution, UpperValue? upper,
        ImmutableArray<MomentAtom>? atoms = null)
    {
        if (upper is { ExactValue: { } exactUpper } && Math.Abs(exactUpper.ToDouble() - solution.Unknowns[0]) <= 1e-5 * Math.Max(1, Math.Abs(exactUpper.ToDouble())))
        {
            var fixedProgram = Program(f, set, order, exactUpper);
            var shifted = solution with { Unknowns = [] };
            var snapped = GramPrograms.Round(fixedProgram, shifted, null, allowSemidefinite: true,
                roundings: new BigInteger[] { 1, 2, 4, 10, 100, 1000 }.Select(limit => (Func<double, Rational>)(x => GramPrograms.Nearest(x, limit))));
            if (snapped.Certificate is { } exactCertificate)
                return (exactUpper, exactCertificate, $"the bound {exactUpper} is proven by an exact identity, which meets the exact feasible value");
            // Facial reduction: every term of f − U vanishes at each exact minimizer, so each Gram block is restricted to the face its zeros define.
            var zeros = atoms?.Where(a => a.Exact is { } e && f.Evaluate(e) == exactUpper).Select(static a => a.Exact!.Value).ToList() ?? [];
            if (upper.Exact is { } point && f.Evaluate(point) == exactUpper && !zeros.Any(z => z.SequenceEqual(point))) zeros.Add(point);
            if (zeros.Count > 0)
            {
                try
                {
                    var faced = Program(f, set, order, exactUpper, margin: true, zeros);
                    var interior = GramPrograms.Solve(faced, 1e-7);
                    if (interior.Converged && interior.Margin > 0)
                    {
                        var rounded = GramPrograms.Round(faced, interior);
                        if (rounded.Certificate is { } facedCertificate)
                            return (exactUpper, facedCertificate, $"the bound {exactUpper} is proven by an exact identity on the face of the exact minimizers ({rounded.Detail}), which meets the exact feasible value");
                    }
                }
                catch (PolynomialOptimizationRefusal) { }
            }
        }
        var numeric = solution.Unknowns[0];
        foreach (var digits in new[] { 6, 4, 2 })
        {
            var scale = BigInteger.Pow(10, digits);
            var target = Floor(numeric - 1e-6 * Math.Max(1, Math.Abs(numeric)), scale);
            var program = Program(f, set, order, target, margin: true);
            GramSolution interior;
            try { interior = GramPrograms.Solve(program, 1e-6); }
            catch (PolynomialOptimizationRefusal) { continue; }
            if (!interior.Converged || !(interior.Margin > 0)) continue;
            var rounded = GramPrograms.Round(program, interior);
            if (rounded.Certificate is { } certificate) return (target, certificate, $"the bound {target} is proven by an exact identity ({rounded.Detail})");
        }
        return (null, null, "no exact certificate was found, so the bound stays numeric");
    }

    public static Rational Floor(double value, BigInteger scale)
        => new(new BigInteger(Math.Floor(value * (double)scale)), scale);

    // ---- the classifier ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The result classifier: a non-converged bound is rejected, a bound above a feasible value violates weak duality, an exact bound that equals an
    /// exact feasible value is proven optimal, a bound within the tolerance of a feasible value is optimal at hierarchy level, and every other mix is
    /// an interval or a heuristic value. Any optimal label needs a feasible point.
    /// </summary>
    public static string Classify(LowerKind lowerKind, double lower, Rational? exactLower, bool solverOk, double? upper, Rational? exactUpper, UpperKind upperKind, double tolerance)
    {
        if (lowerKind != LowerKind.None && !solverOk) return PolynomialOptimizationCodes.RejectedNotConverged;
        var hasUpper = upperKind != UpperKind.None && upper is not null;
        if (lowerKind != LowerKind.None && hasUpper)
        {
            var violated = exactLower is { } el && exactUpper is { } eu ? el > eu : lower > upper!.Value + tolerance;
            if (violated) return PolynomialOptimizationCodes.RejectedWeakDuality;
        }
        var feasible = upperKind is UpperKind.NumericFeasible or UpperKind.ExactFeasible;
        if (lowerKind == LowerKind.Proven && upperKind == UpperKind.ExactFeasible && exactLower is { } a && exactUpper is { } b && a == b)
            return PolynomialOptimizationCodes.OptimalProven;
        if (lowerKind != LowerKind.None && feasible && Math.Abs(lower - upper!.Value) <= tolerance) return PolynomialOptimizationCodes.OptimalHierarchy;
        if (lowerKind == LowerKind.Proven) return hasUpper ? PolynomialOptimizationCodes.BoundProvenHeuristic : PolynomialOptimizationCodes.BoundProven;
        if (lowerKind == LowerKind.NumericHierarchy) return hasUpper ? PolynomialOptimizationCodes.BoundHierarchyFeasible : PolynomialOptimizationCodes.BoundHierarchy;
        return hasUpper ? PolynomialOptimizationCodes.HeuristicLocalOnly : PolynomialOptimizationCodes.InvalidArgument;
    }
}
