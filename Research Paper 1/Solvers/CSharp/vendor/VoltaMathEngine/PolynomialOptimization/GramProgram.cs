using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Optimization.Conic;

using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>
/// One Gram block: the multiplier g and the monomial basis z of the term g · zᵀXz, X ⪰ 0. With a <see cref="Face"/> N the block is restricted to the
/// face X = N Y Nᵀ, Y ⪰ 0, so its elements are the polynomials (Nᵀz)ₐ and Y is the unknown; this is facial reduction by known zeros.
/// </summary>
public sealed record GramBlock(ExactPolynomial Multiplier, ImmutableArray<Monomial> Basis, Rational[,]? Face = null)
{
    private ExactPolynomial[]? _elements;
    private readonly Dictionary<(int, int), IReadOnlyDictionary<Monomial, Rational>> _products = [];

    public int Size => Face?.GetLength(1) ?? Basis.Length;
    public bool IsPure => Face is null && Multiplier.Degree == 0 && Multiplier.ConstantTerm == Rational.One;

    /// <summary>The a-th element: the monomial zₐ, or Σ_r N[r, a] z_r on a face.</summary>
    public ExactPolynomial Element(int a)
    {
        _elements ??= new ExactPolynomial[Size];
        if (_elements[a] is { } cached) return cached;
        var n = Multiplier.Variables;
        var e = Face is null
            ? ExactPolynomial.Term(Basis[a], Rational.One)
            : new ExactPolynomial(n, Enumerable.Range(0, Basis.Length).Where(r => Face[r, a] != Rational.Zero).Select(r => new KeyValuePair<Monomial, Rational>(Basis[r], Face[r, a])));
        return _elements[a] = e;
    }

    /// <summary>The terms of g · eₐ · e_b.</summary>
    public IReadOnlyDictionary<Monomial, Rational> Product(int a, int b)
    {
        var key = a <= b ? (a, b) : (b, a);
        if (_products.TryGetValue(key, out var cached)) return cached;
        var terms = Element(key.Item1).Multiply(Element(key.Item2)).Multiply(Multiplier).Terms;
        _products[key] = terms;
        return terms;
    }
}

/// <summary>
/// One polynomial identity Constant + Σₖ cₖ·Linear[k] = Σ_b g_b · z_bᵀ X_b z_b, where the cₖ are scalar unknowns shared by every identity of a program.
/// </summary>
public sealed record GramIdentity(ExactPolynomial Constant, ImmutableArray<ExactPolynomial> Linear, ImmutableArray<GramBlock> Blocks);

/// <summary>A bound lower ≤ cₖ ≤ upper on one scalar unknown (either side may be absent).</summary>
public readonly record struct UnknownBound(int Unknown, Rational? Lower, Rational? Upper);

/// <summary>
/// A sum-of-squares program in Gram form: scalar unknowns c, one positive semidefinite Gram matrix per block, exact coefficient matching for every
/// identity, optional bounds on c, and either a linear objective in c to maximize or, with <see cref="MaximizeMargin"/>, the largest λ with every
/// Gram matrix − λI ⪰ 0 (a strictly feasible point for rounding). <see cref="TraceCap"/> bounds the summed trace of the Gram matrices, which keeps a
/// margin program bounded when the certificates form an unbounded cone (as Positivstellensatz multipliers do).
/// </summary>
public sealed record GramProgram(
    int Variables,
    int Unknowns,
    ImmutableArray<GramIdentity> Identities,
    ImmutableArray<double> Objective,
    ImmutableArray<UnknownBound> Bounds,
    bool MaximizeMargin,
    double? TraceCap = null)
{
    public int Order => Identities.Sum(static i => i.Blocks.Sum(static b => b.Size)) + Bounds.Sum(static b => (b.Lower is null ? 0 : 1) + (b.Upper is null ? 0 : 1));
}

/// <summary>The floating-point outcome of one Gram program solve.</summary>
public sealed record GramSolution(
    NumericalStatus Status,
    double Value,
    double UpperBound,
    double Gap,
    ImmutableArray<double> Unknowns,
    ImmutableArray<ImmutableArray<double[,]>> Grams,
    ImmutableArray<ImmutableArray<double[,]>>? Duals,
    double Margin,
    int NewtonSteps,
    int SdpVariables,
    string Diagnostic)
{
    public bool Converged => Status == NumericalStatus.Converged;
}

/// <summary>An exact certificate: rational unknowns and Gram matrices that satisfy every identity exactly and are positive (semi)definite.</summary>
public sealed record GramCertificate(
    ImmutableArray<Rational> Unknowns,
    ImmutableArray<ImmutableArray<Rational[,]>> Grams,
    ImmutableArray<ImmutableArray<LdlResult>> Ldl,
    bool Strict,
    string Rounding)
{
    public Rational MinimumPivot => Ldl.SelectMany(static b => b).Where(static l => l.MinimumPivot is not null).Select(static l => l.MinimumPivot!.Value).DefaultIfEmpty(Rational.Zero).Min();
}

/// <summary>The outcome of rounding: a certificate, or the reason none was found.</summary>
public sealed record RoundingOutcome(string Status, GramCertificate? Certificate, string Detail);

/// <summary>One Gram entry that coefficient matching fixes to a single value.</summary>
public readonly record struct FixedEntry(int Identity, int Block, int Row, int Col, Rational Value);

/// <summary>The exact structure of coefficient matching: the number of free parameters and every Gram entry the equations fix.</summary>
public sealed record GramStructure(int Free, ImmutableArray<FixedEntry> Fixed);

/// <summary>Builds, solves and exactly certifies Gram-form sum-of-squares programs through the semidefinite solver.</summary>
public static class GramPrograms
{
    /// <summary>The denominators tried when rounding a numeric Gram matrix, as in the rounding procedure: 10², 10⁴, … 10¹².</summary>
    public static readonly ImmutableArray<BigInteger> Denominators = [100, 10_000, 1_000_000, 100_000_000, 10_000_000_000, 1_000_000_000_000];

    public static SdpOptions Options(double gap) => new(gap, 800, 1500, 200);

    // ---- the exact linear structure ------------------------------------------------------------------------------------------------------------

    /// <summary>Where one column of the unknown vector lives: a Gram entry (identity, block, row ≤ column) or a scalar unknown.</summary>
    private readonly record struct Column(int Identity, int Block, int Row, int Col, int Unknown);

    /// <summary>An affine expression constant + Σ coefficient·w_f in the free parameters.</summary>
    private sealed class Affine
    {
        public Rational Constant = Rational.Zero;
        public readonly Dictionary<int, Rational> Terms = [];
    }

    private sealed class Structure
    {
        public required List<Column> Columns;
        public required Dictionary<int, Affine> Values;   // column → value in terms of free parameters
        public required List<int> Free;                   // free column indices; parameter f is Free[f]
    }

    /// <summary>
    /// Writes coefficient matching as a sparse linear system and solves it exactly. Pivots are taken first on Gram entries of pure blocks that occur in
    /// one equation only, which needs no elimination; the remaining equations are reduced by Gauss–Jordan. Throws when the system is inconsistent.
    /// </summary>
    private static Structure Build(GramProgram program)
    {
        var columns = new List<Column>();
        var columnOf = new Dictionary<(int, int, int, int), int>();
        for (var i = 0; i < program.Identities.Length; i++)
            for (var b = 0; b < program.Identities[i].Blocks.Length; b++)
            {
                var size = program.Identities[i].Blocks[b].Size;
                for (var r = 0; r < size; r++)
                    for (var s = r; s < size; s++)
                    {
                        columnOf[(i, b, r, s)] = columns.Count;
                        columns.Add(new(i, b, r, s, -1));
                    }
            }
        var unknownColumn = new int[program.Unknowns];
        for (var k = 0; k < program.Unknowns; k++) { unknownColumn[k] = columns.Count; columns.Add(new(-1, -1, -1, -1, k)); }

        var rows = new List<(Dictionary<int, Rational> Coef, Rational Rhs)>();
        for (var i = 0; i < program.Identities.Length; i++)
        {
            var identity = program.Identities[i];
            var byMonomial = new Dictionary<Monomial, (Dictionary<int, Rational> Coef, Rational Rhs)>();
            (Dictionary<int, Rational> Coef, Rational Rhs) Row(Monomial m)
            {
                if (!byMonomial.TryGetValue(m, out var row)) { row = ([], Rational.Zero); byMonomial[m] = row; }
                return row;
            }
            void AddCoef(Monomial m, int column, Rational value)
            {
                var row = Row(m);
                row.Coef[column] = row.Coef.TryGetValue(column, out var old) ? old + value : value;
            }
            for (var b = 0; b < identity.Blocks.Length; b++)
            {
                var block = identity.Blocks[b];
                for (var r = 0; r < block.Size; r++)
                    for (var s = r; s < block.Size; s++)
                    {
                        var weight = r == s ? Rational.One : new Rational(2, 1);
                        foreach (var (m, c) in block.Product(r, s)) AddCoef(m, columnOf[(i, b, r, s)], weight * c);
                    }
            }
            for (var k = 0; k < identity.Linear.Length; k++)
                foreach (var (m, c) in identity.Linear[k].Terms) AddCoef(m, unknownColumn[k], -c);
            foreach (var (m, c) in identity.Constant.Terms)
            {
                var row = Row(m);
                byMonomial[m] = (row.Coef, row.Rhs + c);
            }
            foreach (var row in byMonomial.Values)
            {
                foreach (var key in row.Coef.Where(static p => p.Value == Rational.Zero).Select(static p => p.Key).ToList()) row.Coef.Remove(key);
                rows.Add(row);
            }
        }

        var occurrences = new int[columns.Count];
        foreach (var row in rows) foreach (var c in row.Coef.Keys) occurrences[c]++;
        bool Pure(int c) => columns[c].Unknown < 0 && program.Identities[columns[c].Identity].Blocks[columns[c].Block].IsPure;

        var pivotRows = new Dictionary<int, (Dictionary<int, Rational> Coef, Rational Rhs)>(); // pivot column → row
        var rest = new List<(Dictionary<int, Rational> Coef, Rational Rhs)>();
        foreach (var row in rows)
        {
            if (row.Coef.Count == 0)
            {
                if (row.Rhs != Rational.Zero)
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InfeasibleLinear,
                        "coefficient matching asks a term that no Gram block can produce to equal a nonzero coefficient");
                continue;
            }
            var unique = row.Coef.Keys.Where(c => occurrences[c] == 1 && Pure(c)).OrderBy(c => columns[c].Row == columns[c].Col ? 0 : 1).ToList();
            if (unique.Count > 0) pivotRows[unique[0]] = row;
            else rest.Add(row);
        }

        // Gauss–Jordan on the remaining rows. Their columns never include a pivot column of the first kind, which occurs in one row only.
        var reduced = new List<(int Pivot, Dictionary<int, Rational> Coef, Rational Rhs)>();
        foreach (var original in rest)
        {
            var coef = new Dictionary<int, Rational>(original.Coef);
            var rhs = original.Rhs;
            foreach (var (pivot, pc, prhs) in reduced)
            {
                if (!coef.TryGetValue(pivot, out var factor)) continue;
                foreach (var (c, v) in pc)
                {
                    var nv = (coef.TryGetValue(c, out var old) ? old : Rational.Zero) - factor * v;
                    if (nv == Rational.Zero) coef.Remove(c); else coef[c] = nv;
                }
                rhs -= factor * prhs;
            }
            if (coef.Count == 0)
            {
                if (rhs != Rational.Zero)
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InfeasibleLinear, "the coefficient-matching equations are inconsistent");
                continue;
            }
            var p = coef.Keys.OrderBy(c => columns[c].Unknown >= 0 ? 1 : 0).ThenBy(c => coef[c] == Rational.One || coef[c] == -Rational.One ? 0 : 1).First();
            var scale = coef[p];
            var normalized = coef.ToDictionary(static e => e.Key, e => e.Value / scale);
            rhs /= scale;
            for (var j = 0; j < reduced.Count; j++)
            {
                var (q, qc, qrhs) = reduced[j];
                if (!qc.TryGetValue(p, out var f)) continue;
                foreach (var (c, v) in normalized)
                {
                    var nv = (qc.TryGetValue(c, out var old) ? old : Rational.Zero) - f * v;
                    if (nv == Rational.Zero) qc.Remove(c); else qc[c] = nv;
                }
                reduced[j] = (q, qc, qrhs - f * rhs);
            }
            reduced.Add((p, normalized, rhs));
        }

        var isPivot = new HashSet<int>(pivotRows.Keys.Concat(reduced.Select(static r => r.Pivot)));
        var free = Enumerable.Range(0, columns.Count).Where(c => !isPivot.Contains(c)).ToList();
        var freeIndex = new Dictionary<int, int>();
        for (var f = 0; f < free.Count; f++) freeIndex[free[f]] = f;
        var values = new Dictionary<int, Affine>();
        foreach (var c in free) { var a = new Affine(); a.Terms[freeIndex[c]] = Rational.One; values[c] = a; }
        foreach (var (p, coef, rhs) in reduced)
        {
            var a = new Affine { Constant = rhs };
            foreach (var (c, v) in coef)
            {
                if (c == p) continue;
                a.Terms[freeIndex[c]] = -v;   // after full reduction only free columns remain besides the pivot
            }
            values[p] = a;
        }
        foreach (var (p, row) in pivotRows)
        {
            var scale = row.Coef[p];
            var a = new Affine { Constant = row.Rhs / scale };
            foreach (var (c, v) in row.Coef)
            {
                if (c == p) continue;
                var source = values[c];
                var f = -v / scale;
                a.Constant += f * source.Constant;
                foreach (var (t, tv) in source.Terms) a.Terms[t] = (a.Terms.TryGetValue(t, out var old) ? old : Rational.Zero) + f * tv;
            }
            foreach (var key in a.Terms.Where(static e => e.Value == Rational.Zero).Select(static e => e.Key).ToList()) a.Terms.Remove(key);
            values[p] = a;
        }
        return new Structure { Columns = columns, Values = values, Free = free };
    }

    /// <summary>
    /// Removes basis monomials that must carry a zero Gram row in a sum of squares equal to a polynomial with the given support: when m² is not in
    /// the support and no product of two different basis monomials equals m², the diagonal entry X[m, m] is forced to zero, so its row is zero and
    /// m can be dropped. Repeated to a fixed point. Valid only for a lone Gram block (a pure sum of squares).
    /// </summary>
    public static ImmutableArray<Monomial> Prune(IEnumerable<Monomial> basis, IReadOnlySet<Monomial> support)
    {
        var current = basis.ToList();
        bool changed;
        do
        {
            changed = false;
            foreach (var m in current.ToList())
            {
                var square = m.Multiply(m);
                if (support.Contains(square)) continue;
                var produced = false;
                for (var i = 0; i < current.Count && !produced; i++)
                    for (var j = i + 1; j < current.Count && !produced; j++)
                        if (current[i].Multiply(current[j]).Equals(square)) produced = true;
                if (produced) continue;
                current.Remove(m);
                changed = true;
            }
        } while (changed);
        return [.. current];
    }

    /// <summary>Solves coefficient matching exactly and lists the fixed Gram entries; throws <see cref="PolynomialOptimizationCodes.InfeasibleLinear"/> when inconsistent.</summary>
    public static GramStructure Analyze(GramProgram program)
    {
        var structure = Build(program);
        var fixedEntries = structure.Values
            .Where(p => p.Value.Terms.Count == 0 && structure.Columns[p.Key].Unknown < 0)
            .Select(p => { var c = structure.Columns[p.Key]; return new FixedEntry(c.Identity, c.Block, c.Row, c.Col, p.Value.Constant); })
            .ToImmutableArray();
        return new(structure.Free.Count, fixedEntries);
    }

    /// <summary>
    /// Facial reduction by forced zeros: when coefficient matching fixes a diagonal Gram entry X[m, m] at zero, positive semidefiniteness forces the
    /// whole row of m to zero, so m is dropped from that block's basis and matching is redone, to a fixed point. Without this the feasible set has no
    /// interior and the interior-point solver reports infeasibility for a feasible program. A diagonal fixed below zero makes the program infeasible
    /// (<see cref="PolynomialOptimizationCodes.InfeasibleLinear"/>). Blocks restricted to a face are left as they are.
    /// </summary>
    public static GramProgram DropForcedZeroRows(GramProgram program)
    {
        while (true)
        {
            var diagonals = Analyze(program).Fixed.Where(static e => e.Row == e.Col).ToList();
            if (diagonals.FirstOrDefault(static e => e.Value < Rational.Zero) is { Value: var negative } bad && negative < Rational.Zero)
                throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InfeasibleLinear,
                    $"coefficient matching fixes the diagonal Gram entry of the basis monomial with exponents {program.Identities[bad.Identity].Blocks[bad.Block].Basis[bad.Row]} at {negative}, below zero, so no sum of squares fits");
            var drop = diagonals.Where(e => e.Value == Rational.Zero && program.Identities[e.Identity].Blocks[e.Block].Face is null)
                .GroupBy(static e => (e.Identity, e.Block)).ToDictionary(static g => g.Key, static g => g.Select(static e => e.Row).ToHashSet());
            if (drop.Count == 0) return program;
            program = program with
            {
                Identities = [.. program.Identities.Select((identity, i) => identity with
                {
                    Blocks = [.. identity.Blocks.Select((block, b) => drop.TryGetValue((i, b), out var rows)
                        ? new GramBlock(block.Multiplier, [.. block.Basis.Where((_, r) => !rows.Contains(r))])
                        : block)],
                })],
            };
        }
    }

    // ---- the numeric solve -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Solves the program with the semidefinite solver over the free parameters of coefficient matching, so the returned Gram matrices satisfy every
    /// identity up to floating-point rounding. The moment dual of each block is recovered from the barrier point as μ·F(w)⁻¹, with μ fitted to the
    /// dual equations.
    /// </summary>
    public static GramSolution Solve(GramProgram program, double gap = 1e-8)
    {
        var structure = Build(program);
        var m = structure.Free.Count + (program.MaximizeMargin ? 1 : 0);
        var blockSizes = new List<int>();
        var blockIndex = new Dictionary<(int, int), int>();
        for (var i = 0; i < program.Identities.Length; i++)
            for (var b = 0; b < program.Identities[i].Blocks.Length; b++)
            {
                var size = program.Identities[i].Blocks[b].Size;
                if (size == 0) continue;
                blockIndex[(i, b)] = blockSizes.Count;
                blockSizes.Add(size);
            }
        var gramBlocks = blockSizes.Count;

        var constant = new List<SdpEntry>();
        var coefficients = Enumerable.Range(0, m).Select(static _ => new List<SdpEntry>()).ToArray();
        var objective = new double[m];
        foreach (var (column, value) in structure.Values)
        {
            var col = structure.Columns[column];
            if (col.Unknown >= 0)
            {
                var weight = program.MaximizeMargin || program.Objective.IsDefaultOrEmpty ? 0 : program.Objective[col.Unknown];
                if (weight != 0) foreach (var (f, v) in value.Terms) objective[f] += weight * v.ToDouble();
                continue;
            }
            var block = blockIndex[(col.Identity, col.Block)];
            if (value.Constant != Rational.Zero) constant.Add(new(block, col.Row, col.Col, value.Constant.ToDouble()));
            foreach (var (f, v) in value.Terms) coefficients[f].Add(new(block, col.Row, col.Col, v.ToDouble()));
        }
        var unknownColumns = Enumerable.Range(0, program.Unknowns).Select(k => structure.Columns.FindIndex(c => c.Unknown == k)).ToArray();
        foreach (var bound in program.Bounds)
        {
            var value = structure.Values[unknownColumns[bound.Unknown]];
            if (bound.Lower is { } lo)
            {
                var block = blockSizes.Count;
                blockSizes.Add(1);
                constant.Add(new(block, 0, 0, (value.Constant - lo).ToDouble()));
                foreach (var (f, v) in value.Terms) coefficients[f].Add(new(block, 0, 0, v.ToDouble()));
            }
            if (bound.Upper is { } hi)
            {
                var block = blockSizes.Count;
                blockSizes.Add(1);
                constant.Add(new(block, 0, 0, (hi - value.Constant).ToDouble()));
                foreach (var (f, v) in value.Terms) coefficients[f].Add(new(block, 0, 0, -v.ToDouble()));
            }
        }
        if (program.TraceCap is { } cap)
        {
            var block = blockSizes.Count;
            blockSizes.Add(1);
            var c0 = cap;
            foreach (var (column, value) in structure.Values)
            {
                var col = structure.Columns[column];
                if (col.Unknown >= 0 || col.Row != col.Col) continue;
                var weight = TraceWeight(program.Identities[col.Identity].Blocks[col.Block], col.Row);
                c0 -= weight * value.Constant.ToDouble();
                foreach (var (f, v) in value.Terms) coefficients[f].Add(new(block, 0, 0, -weight * v.ToDouble()));
            }
            constant.Add(new(block, 0, 0, c0));
        }
        if (program.MaximizeMargin)
        {
            var lambda = m - 1;
            for (var block = 0; block < gramBlocks; block++)
                for (var r = 0; r < blockSizes[block]; r++) coefficients[lambda].Add(new(block, r, r, -1));
            objective[lambda] = 1;
        }

        if (m == 0)
            return new(NumericalStatus.InvalidArgument, double.NaN, double.NaN, double.NaN, [], [], null, double.NaN, 0, 0,
                "coefficient matching leaves no free parameter, so there is nothing to optimize");
        var problem = new SdpProblem([.. blockSizes], [.. constant], [.. coefficients.Select(static c => c.ToImmutableArray())], [.. objective]);
        var solution = SemidefiniteProgramming.Maximize(problem, Options(gap));
        if (solution.Y is not { } y)
            return new(solution.Status, double.NaN, double.NaN, double.NaN, [], [], null, double.NaN, solution.NewtonSteps, m, solution.Diagnostic);

        double ValueOf(Affine a)
        {
            var v = a.Constant.ToDouble();
            foreach (var (f, c) in a.Terms) v += c.ToDouble() * y[f];
            return v;
        }
        var unknowns = unknownColumns.Select(c => ValueOf(structure.Values[c])).ToImmutableArray();
        var grams = new List<ImmutableArray<double[,]>>();
        for (var i = 0; i < program.Identities.Length; i++)
        {
            var list = new List<double[,]>();
            foreach (var block in program.Identities[i].Blocks) list.Add(new double[block.Size, block.Size]);
            grams.Add([.. list]);
        }
        foreach (var (column, value) in structure.Values)
        {
            var col = structure.Columns[column];
            if (col.Unknown >= 0) continue;
            var v = ValueOf(value);
            grams[col.Identity][col.Block][col.Row, col.Col] = v;
            grams[col.Identity][col.Block][col.Col, col.Row] = v;
        }
        var margin = program.MaximizeMargin ? y[m - 1] : double.NaN;
        var duals = Duals(problem, y, program, blockIndex);
        return new(solution.Status, solution.Objective, solution.UpperBound, solution.Gap, unknowns, [.. grams], duals, margin, solution.NewtonSteps, m, solution.Diagnostic);
    }

    /// <summary>The weight of a diagonal entry in the trace: 1, or on a face the squared length of that face column, so the cap bounds tr(N Y Nᵀ).</summary>
    private static double TraceWeight(GramBlock block, int row)
    {
        if (block.Face is not { } face) return 1;
        var s = 0.0;
        for (var r = 0; r < face.GetLength(0); r++) { var v = face[r, row].ToDouble(); s += v * v; }
        return s;
    }

    /// <summary>μ·F(y)⁻¹ per Gram block, with μ the least-squares fit of tr(Fᵢ μF⁻¹) = −bᵢ; null when the objective is zero or F is singular.</summary>
    private static ImmutableArray<ImmutableArray<double[,]>>? Duals(SdpProblem problem, ImmutableArray<double> y, GramProgram program, Dictionary<(int, int), int> blockIndex)
    {
        if (problem.Objective.All(static b => b == 0)) return null;
        var sizes = problem.BlockSizes;
        var f = sizes.Select(static s => new double[s, s]).ToArray();
        void Add(SdpEntry e, double scale)
        {
            f[e.Block][e.Row, e.Column] += e.Value * scale;
            if (e.Row != e.Column) f[e.Block][e.Column, e.Row] += e.Value * scale;
        }
        foreach (var e in problem.Constant) Add(e, 1);
        for (var i = 0; i < problem.VariableCount; i++) foreach (var e in problem.Coefficients[i]) Add(e, y[i]);
        var inverse = new double[sizes.Length][,];
        for (var b = 0; b < sizes.Length; b++)
        {
            var inv = Inverse(f[b]);
            if (inv is null) return null;
            inverse[b] = inv;
        }
        double num = 0, den = 0;
        for (var i = 0; i < problem.VariableCount; i++)
        {
            var a = 0.0;
            foreach (var e in problem.Coefficients[i]) a += e.Value * inverse[e.Block][e.Row, e.Column] * (e.Row == e.Column ? 1 : 2);
            num += -problem.Objective[i] * a;
            den += a * a;
        }
        if (den == 0) return null;
        var mu = num / den;
        var result = new List<ImmutableArray<double[,]>>();
        for (var i = 0; i < program.Identities.Length; i++)
        {
            var list = new List<double[,]>();
            for (var b = 0; b < program.Identities[i].Blocks.Length; b++)
            {
                if (!blockIndex.TryGetValue((i, b), out var at)) { list.Add(new double[0, 0]); continue; }
                var inv = inverse[at];
                var n = inv.GetLength(0);
                var z = new double[n, n];
                for (var r = 0; r < n; r++) for (var s = 0; s < n; s++) z[r, s] = mu * inv[r, s];
                list.Add(z);
            }
            result.Add([.. list]);
        }
        return [.. result];
    }

    /// <summary>The inverse of a symmetric positive definite matrix by Cholesky; null when a pivot is not positive.</summary>
    internal static double[,]? Inverse(double[,] a)
    {
        var n = a.GetLength(0);
        var l = new double[n, n];
        for (var j = 0; j < n; j++)
        {
            var d = a[j, j];
            for (var k = 0; k < j; k++) d -= l[j, k] * l[j, k];
            if (!(d > 0)) return null;
            l[j, j] = Math.Sqrt(d);
            for (var i = j + 1; i < n; i++)
            {
                var s = a[i, j];
                for (var k = 0; k < j; k++) s -= l[i, k] * l[j, k];
                l[i, j] = s / l[j, j];
            }
        }
        var inv = new double[n, n];
        for (var c = 0; c < n; c++)
        {
            var x = new double[n];
            for (var i = 0; i < n; i++)
            {
                var s = i == c ? 1.0 : 0.0;
                for (var k = 0; k < i; k++) s -= l[i, k] * x[k];
                x[i] = s / l[i, i];
            }
            for (var i = n - 1; i >= 0; i--)
            {
                var s = x[i];
                for (var k = i + 1; k < n; k++) s -= l[k, i] * x[k];
                x[i] = s / l[i, i];
            }
            for (var i = 0; i < n; i++) inv[i, c] = x[i];
        }
        return inv;
    }

    // ---- exact rounding ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Rounds a numeric solution to an exact certificate. The unknowns are rounded (or taken as given in <paramref name="fixedUnknowns"/>), every Gram
    /// entry is rounded to the denominator, and the residual of each identity is spread evenly over the entries of its pure (multiplier 1) blocks that
    /// produce each term, which is the least-change correction on those blocks. The result is accepted when every identity holds exactly and every Gram
    /// matrix passes the exact LDLᵀ test: positive definite, or positive semidefinite when <paramref name="allowSemidefinite"/>.
    /// </summary>
    public static RoundingOutcome Round(GramProgram program, GramSolution solution, IReadOnlyList<Rational?>? fixedUnknowns = null, bool allowSemidefinite = false,
        IEnumerable<Func<double, Rational>>? roundings = null)
    {
        if (solution.Unknowns.IsDefault || solution.Grams.IsDefault || solution.Grams.IsEmpty && program.Identities.Length > 0)
            return new(PolynomialOptimizationCodes.NoInteriorPoint, null, "the solver returned no point to round");
        var attempts = roundings?.ToList() ?? [.. Denominators.Select(d => (Func<double, Rational>)(v => RoundTo(v, d)))];
        var lastDetail = "";
        var lastStatus = PolynomialOptimizationCodes.NotPositiveDefinite;
        Structure? structure = null;
        var index = 0;
        GramCertificate? Accept(ImmutableArray<Rational> unknowns, List<ImmutableArray<Rational[,]>> grams, string label)
        {
            var ldl = grams.Select(static list => list.Select(ExactPsd.Ldl).ToImmutableArray()).ToImmutableArray();
            var verdicts = ldl.SelectMany(static l => l).ToList();
            if (verdicts.Any(static v => v.Verdict == PsdVerdict.NotPositiveSemidefinite)
                || !allowSemidefinite && verdicts.Any(static v => v.Verdict != PsdVerdict.PositiveDefinite))
            {
                var bad = verdicts.FirstOrDefault(static v => v.Verdict != PsdVerdict.PositiveDefinite);
                lastStatus = PolynomialOptimizationCodes.NotPositiveDefinite;
                lastDetail = bad is null ? "" : bad.Verdict == PsdVerdict.PositiveSemidefinite
                    ? "the rounded Gram matrix has a zero pivot, so it is only semidefinite"
                    : $"the rounded Gram matrix has a negative pivot at step {bad.FailedAt + 1}";
                return null;
            }
            var certificate = new GramCertificate(unknowns, [.. grams], ldl, verdicts.All(static v => v.Verdict == PsdVerdict.PositiveDefinite), label);
            if (Verify(program, certificate)) return certificate;
            lastStatus = PolynomialOptimizationCodes.ProjectionFailed;
            lastDetail = "the exact identity check failed after projection";
            return null;
        }
        foreach (var round in attempts)
        {
            index++;
            var label = roundings is null ? $"denominator {Denominators[index - 1]}" : $"rounding attempt {index}";
            var unknowns = Enumerable.Range(0, program.Unknowns)
                .Select(k => fixedUnknowns is not null && k < fixedUnknowns.Count && fixedUnknowns[k] is { } fixedValue ? fixedValue : round(solution.Unknowns[k])).ToImmutableArray();
            var grams = new List<ImmutableArray<Rational[,]>>();
            var projected = true;
            for (var i = 0; i < program.Identities.Length; i++)
            {
                var identity = program.Identities[i];
                var blocks = identity.Blocks.Select((block, b) => RoundMatrix(solution.Grams[i][b], round)).ToArray();
                if (!Project(identity, unknowns, blocks, out var why)) { projected = false; lastStatus = PolynomialOptimizationCodes.ProjectionFailed; lastDetail = why; break; }
                grams.Add([.. blocks]);
            }
            if (projected && Accept(unknowns, grams, label) is { } orthogonal) return new(PolynomialOptimizationCodes.CertifiedExact, orthogonal, orthogonal.Rounding);
            if (fixedUnknowns is not null) continue;
            // Rounding in the free parameters of coefficient matching: every other entry follows exactly, so the identity holds by construction.
            structure ??= Build(program);
            var (pu, pg) = Parametrized(program, structure, solution, round);
            if (Accept(pu, pg, label + ", free parameters") is { } free) return new(PolynomialOptimizationCodes.CertifiedExact, free, free.Rounding);
        }
        return new(lastStatus, null, lastDetail);
    }

    private static (ImmutableArray<Rational>, List<ImmutableArray<Rational[,]>>) Parametrized(GramProgram program, Structure structure, GramSolution solution, Func<double, Rational> round)
    {
        double Numeric(int column)
        {
            var c = structure.Columns[column];
            return c.Unknown >= 0 ? solution.Unknowns[c.Unknown] : solution.Grams[c.Identity][c.Block][c.Row, c.Col];
        }
        var w = structure.Free.Select(column => round(Numeric(column))).ToArray();
        var unknowns = new Rational[program.Unknowns];
        var grams = program.Identities.Select(static identity => identity.Blocks.Select(static b => new Rational[b.Size, b.Size]).ToArray()).ToArray();
        foreach (var (column, affine) in structure.Values)
        {
            var value = affine.Constant;
            foreach (var (f, coefficient) in affine.Terms) value += coefficient * w[f];
            var c = structure.Columns[column];
            if (c.Unknown >= 0) unknowns[c.Unknown] = value;
            else { grams[c.Identity][c.Block][c.Row, c.Col] = value; grams[c.Identity][c.Block][c.Col, c.Row] = value; }
        }
        return ([.. unknowns], [.. grams.Select(static g => g.ToImmutableArray())]);
    }

    /// <summary>
    /// The face of a Gram block on which every zᵀXz vanishes at the given points: an exact rational basis N of the vectors orthogonal to every z(x*),
    /// so X = N Y Nᵀ. Null when no point is given; a matrix with no columns when the block must be zero.
    /// </summary>
    public static Rational[,]? FaceFor(ImmutableArray<Monomial> basis, IEnumerable<IReadOnlyList<Rational>> zeros)
    {
        var rows = zeros.Select(x => basis.Select(m => Value(m, x)).ToArray()).ToList();
        if (rows.Count == 0) return null;
        var n = basis.Length;
        // Reduced row echelon form of the evaluation matrix.
        var a = rows.Select(static r => (Rational[])r.Clone()).ToList();
        var pivotColumns = new List<int>();
        var rank = 0;
        for (var c = 0; c < n && rank < a.Count; c++)
        {
            var p = -1;
            for (var r = rank; r < a.Count; r++) if (a[r][c] != Rational.Zero) { p = r; break; }
            if (p < 0) continue;
            (a[rank], a[p]) = (a[p], a[rank]);
            var inv = Rational.One / a[rank][c];
            for (var j = 0; j < n; j++) a[rank][j] *= inv;
            for (var r = 0; r < a.Count; r++)
            {
                if (r == rank || a[r][c] == Rational.Zero) continue;
                var f = a[r][c];
                for (var j = 0; j < n; j++) a[r][j] -= f * a[rank][j];
            }
            pivotColumns.Add(c);
            rank++;
        }
        var free = Enumerable.Range(0, n).Where(c => !pivotColumns.Contains(c)).ToList();
        var face = new Rational[n, free.Count];
        for (var k = 0; k < free.Count; k++)
        {
            for (var r = 0; r < n; r++) face[r, k] = Rational.Zero;
            face[free[k], k] = Rational.One;
            for (var r = 0; r < pivotColumns.Count; r++) face[pivotColumns[r], k] = -a[r][free[k]];
        }
        return face;
    }

    private static Rational Value(Monomial m, IReadOnlyList<Rational> x)
    {
        var v = Rational.One;
        for (var i = 0; i < m.Count; i++) for (var e = 0; e < m[i]; e++) v *= x[i];
        return v;
    }

    public static Rational RoundTo(double value, BigInteger denominator)
        => double.IsFinite(value) ? new(new BigInteger(Math.Round(value * (double)denominator)), denominator) : throw new ArithmeticException("a value is not finite");

    public static Rational Nearest(double value, BigInteger limit) => ConicVerifier.Nearest(value, limit);

    private static Rational[,] RoundMatrix(double[,] a, Func<double, Rational> round)
    {
        var n = a.GetLength(0);
        var r = new Rational[n, n];
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
            {
                r[i, j] = round(0.5 * (a[i, j] + a[j, i]));
                r[j, i] = r[i, j];
            }
        return r;
    }

    /// <summary>The exact residual Constant + Σ cₖLinearₖ − Σ g_b z_bᵀX_b z_b of one identity.</summary>
    public static Dictionary<Monomial, Rational> Residual(GramIdentity identity, IReadOnlyList<Rational> unknowns, IReadOnlyList<Rational[,]> grams)
    {
        var r = new Dictionary<Monomial, Rational>();
        void Add(Monomial m, Rational v)
        {
            var nv = (r.TryGetValue(m, out var old) ? old : Rational.Zero) + v;
            if (nv == Rational.Zero) r.Remove(m); else r[m] = nv;
        }
        foreach (var (m, c) in identity.Constant.Terms) Add(m, c);
        for (var k = 0; k < identity.Linear.Length; k++)
            if (unknowns[k] != Rational.Zero) foreach (var (m, c) in identity.Linear[k].Terms) Add(m, c * unknowns[k]);
        for (var b = 0; b < identity.Blocks.Length; b++)
        {
            var block = identity.Blocks[b];
            for (var i = 0; i < block.Size; i++)
                for (var j = 0; j < block.Size; j++)
                {
                    var q = grams[b][i, j];
                    if (q == Rational.Zero) continue;
                    foreach (var (m, c) in block.Product(i, j)) Add(m, -q * c);
                }
        }
        return r;
    }

    private static bool Project(GramIdentity identity, IReadOnlyList<Rational> unknowns, Rational[][,] blocks, out string why)
    {
        var residual = Residual(identity, unknowns, blocks);
        why = "";
        if (residual.Count == 0) return true;
        var producers = new Dictionary<Monomial, List<(int Block, int Row, int Col)>>();
        for (var b = 0; b < identity.Blocks.Length; b++)
        {
            var block = identity.Blocks[b];
            if (!block.IsPure) continue;
            for (var i = 0; i < block.Size; i++)
                for (var j = 0; j < block.Size; j++)
                {
                    var m = block.Basis[i].Multiply(block.Basis[j]);
                    if (!producers.TryGetValue(m, out var list)) producers[m] = list = [];
                    list.Add((b, i, j));
                }
        }
        foreach (var (m, r) in residual)
        {
            if (!producers.TryGetValue(m, out var list))
            {
                why = $"the term with exponents {m} cannot be corrected by any square";
                return false;
            }
            var delta = r / new Rational(list.Count, 1);
            foreach (var (b, i, j) in list) blocks[b][i, j] += delta;
        }
        return true;
    }

    /// <summary>Checks a certificate exactly: every identity holds term by term and every Gram matrix passes the exact LDLᵀ test.</summary>
    public static bool Verify(GramProgram program, GramCertificate certificate)
    {
        for (var i = 0; i < program.Identities.Length; i++)
            if (Residual(program.Identities[i], certificate.Unknowns, certificate.Grams[i]).Count != 0) return false;
        return certificate.Grams.SelectMany(static g => g).All(g => ExactPsd.Ldl(g).Verdict != PsdVerdict.NotPositiveSemidefinite);
    }

    /// <summary>The polynomial zᵀXz for an exact Gram matrix.</summary>
    public static ExactPolynomial Square(GramBlock block, Rational[,] gram, int variables)
    {
        var result = ExactPolynomial.Zero(variables);
        for (var i = 0; i < block.Size; i++)
            for (var j = 0; j < block.Size; j++)
                if (gram[i, j] != Rational.Zero) result = result.Add(block.Element(i).Multiply(block.Element(j)).Scale(gram[i, j]));
        return result;
    }
}
