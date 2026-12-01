using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.LinearSystems;

/// <summary>
/// Calculator calls for systems of linear equations A x = b: normalization of typed equations, exact solution by fraction-free elimination, the
/// floating-point solve with its backward error and condition number, rank classification, uniqueness, parametrized solution sets, overdetermined
/// systems and least squares, a single symbolic parameter, singular and near-singular matrices, and verification of a proposed solution. A system is
/// given either as equations with an optional unknown list, vector(2X + Y = 8, …) with vector(X, Y), or as a matrix and a right-hand side.
/// </summary>
internal static class LinearSystemOperations
{
    internal const string SystemName = "linear-system-solve";
    internal const string NormalizeName = "linear-normalize";
    internal const string ExactName = "linear-exact";
    internal const string NumericName = "linear-numeric";
    internal const string ClassifyName = "linear-classify";
    internal const string UniqueName = "linear-unique";
    internal const string FamilyName = "linear-family";
    internal const string OverdeterminedName = "linear-overdetermined";
    internal const string ParametricName = "linear-parametric";
    internal const string SingularName = "linear-singular";
    internal const string VerifyName = "linear-verify";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (SystemName, "Solves a system of linear equations: exact data by exact elimination, decimal data in floating point with its backward error; one symbolic parameter is classified case by case: linsystem(vector(eq1, eq2, …), vector(X, Y, …)) or linsystem(A, b), with an optional mode auto, exact or numerical", (e, _) => Guard(e, SystemName, "linsystem", 1, 4, LinSystem)),
        (NormalizeName, "Rewrites linear equations as A x = b with constants moved to b, naming any term that makes an equation nonlinear: linnormal(vector(eq1, eq2, …), vector(X, Y, …))", (e, _) => Guard(e, NormalizeName, "linnormal", 1, 2, LinNormal)),
        (ExactName, "The exact solution set of A x = b by fraction-free elimination: a particular solution, a nullspace basis and the determinant: linexact(A, b) or linexact(vector(eq1, …), vector(X, …))", (e, _) => Guard(e, ExactName, "linexact", 1, 3, LinExact)),
        (NumericName, "Solves a square system in double precision by LU with partial pivoting, with the exact backward error of the answer, the condition number and an optional iterative refinement: linnumeric(A, b) or linnumeric(A, b, refine)", (e, _) => Guard(e, NumericName, "linnumeric", 1, 4, LinNumeric)),
        (ClassifyName, "Whether A x = b has a unique solution, infinitely many or none, from rank A and rank [A | b]: linclassify(A, b) or linclassify(vector(eq1, …), vector(X, …))", (e, _) => Guard(e, ClassifyName, "linclassify", 1, 3, LinClassify)),
        (UniqueName, "Whether the solution of a consistent system is unique, with a witness: the determinant, a nonzero minor of order n, or a nonzero kernel vector: linunique(A, b)", (e, _) => Guard(e, UniqueName, "linunique", 1, 3, LinUnique)),
        (FamilyName, "The solution set x_p + ker A of a system with free unknowns, written in the free unknowns: linfamily(A, b) or linfamily(vector(eq1, …), vector(X, …))", (e, _) => Guard(e, FamilyName, "linfamily", 1, 3, LinFamily)),
        (OverdeterminedName, "Whether an overdetermined system is consistent; if not, the least-squares point, labelled as such and never as a solution, with its residual norm; add core for a minimal set of jointly inconsistent equations: linoverdet(A, b)", (e, _) => Guard(e, OverdeterminedName, "linoverdet", 1, 4, LinOverdetermined)),
        (ParametricName, "Solves A(a) x = b(a) in one parameter: the generic solution, and the class of the system at every value of a where a rank can change: linparam(A, b, a)", (e, _) => Guard(e, ParametricName, "linparam", 3, 4, LinParametric)),
        (SingularName, "Whether a matrix is singular: its exact rank, its numerical rank with the tolerance τ = max(m, n)·σ₁·ε, the smallest singular value and κ₂: linsingular(A)", (e, _) => Guard(e, SingularName, "linsingular", 1, 1, LinSingular)),
        (VerifyName, "Checks a proposed solution x of A x = b: the exact residual, an explicit perturbation ΔA with (A + ΔA)x = b, the backward error and a forward-error estimate: linverify(A, b, x) with an optional threshold", (e, _) => Guard(e, VerifyName, "linverify", 3, 4, LinVerify)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (LinearSystemRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- reporting ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Report(string operation, ExpressionNode answer, string status, IEnumerable<string?> notes)
    {
        var list = new List<string> { $"status: {status}" };
        list.AddRange(notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)));
        return ApproximationOperations.Report(operation, answer, Strength(status), list.Distinct(StringComparer.Ordinal));
    }

    private static ApproximationStatus Strength(string status) => status switch
    {
        LinearSystemCodes.Exact or LinearSystemCodes.Inconsistent or LinearSystemCodes.InconsistentSystem or LinearSystemCodes.Certified
            or LinearSystemCodes.NonlinearTerm or LinearSystemCodes.UnknownNotFound => ApproximationStatus.Exact,
        LinearSystemCodes.Numerical or LinearSystemCodes.RankDeficientLeastSquares or LinearSystemCodes.NearSingular or LinearSystemCodes.ForwardErrorUnbounded => ApproximationStatus.Numerical,
        _ => ApproximationStatus.Unverified,
    };

    private static ExpressionNode Word(string text) => LiteralExpression.Text(text);

    private static string G(double value) => double.IsPositiveInfinity(value) ? "∞" : value.ToString("G6", CultureInfo.InvariantCulture);

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return double.IsPositiveInfinity(value) ? Ex.Sym("infinity") : Ex.Sym("undefined");
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        return Ex.Literal(value);
    }

    private static string Text(Rational[] v) => $"({string.Join(", ", v.Select(static x => x.ToString()))})";
    private static string Text(double[] v) => $"({string.Join(", ", v.Select(G))})";
    private static string Text(ExpressionNode node) => ReadableMathFormatter.Format(node);

    private static ExpressionNode Vector(IEnumerable<ExpressionNode> items) => new FunctionExpression("vector", items);
    private static ExpressionNode Vector(Rational[] v) => Vector(v.Select(Ex.Rat));
    private static ExpressionNode Vector(double[] v) => Vector(v.Select(Num));

    /// <summary>c₀ + Σ cₖ·tₖ written with the free names, skipping zero terms.</summary>
    private static ExpressionNode Affine(ExpressionNode? constant, IEnumerable<(ExpressionNode Coefficient, bool Negative, bool IsOne, string Name)> terms)
    {
        var sum = constant;
        foreach (var (c, negative, one, name) in terms)
        {
            ExpressionNode term = one ? Ex.Sym(name) : new BinaryExpression("*", c, Ex.Sym(name));
            sum = sum is null ? (negative ? new UnaryExpression("-", term) : term) : new BinaryExpression(negative ? "-" : "+", sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static ExpressionNode Parametrization(Rational[] particular, ImmutableArray<Rational[]> basis, ImmutableArray<int> free, ImmutableArray<string> names)
    {
        var items = new ExpressionNode[particular.Length];
        for (var j = 0; j < particular.Length; j++)
        {
            if (free.Contains(j)) { items[j] = Ex.Sym(names[j]); continue; }
            var terms = new List<(ExpressionNode, bool, bool, string)>();
            for (var k = 0; k < free.Length; k++)
            {
                var c = basis[k][j];
                if (c == Rational.Zero) continue;
                var magnitude = LinearSystemNumerics.Abs(c);
                terms.Add((Ex.Rat(magnitude), c < Rational.Zero, magnitude == Rational.One, names[free[k]]));
            }
            items[j] = Affine(particular[j] == Rational.Zero && terms.Count > 0 ? null : Ex.Rat(particular[j]), terms);
        }
        return Vector(items);
    }

    private static ExpressionNode Parametrization(RatFunc[] particular, ImmutableArray<RatFunc[]> basis, ImmutableArray<int> free, ImmutableArray<string> names, string parameter)
    {
        var items = new ExpressionNode[particular.Length];
        for (var j = 0; j < particular.Length; j++)
        {
            if (free.Contains(j)) { items[j] = Ex.Sym(names[j]); continue; }
            var terms = new List<(ExpressionNode, bool, bool, string)>();
            for (var k = 0; k < free.Length; k++)
            {
                var c = basis[k][j];
                if (c.IsZero) continue;
                var negative = c.IsPolynomial && c.Numerator.IsConstant && c.Numerator.Lead < Rational.Zero;
                var shown = negative ? c.Neg() : c;
                var one = shown.SameAs(RatFunc.One);
                terms.Add((shown.ToExpression(parameter), negative, one, names[free[k]]));
            }
            items[j] = Affine(particular[j].IsZero && terms.Count > 0 ? null : particular[j].ToExpression(parameter), terms);
        }
        return Vector(items);
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private sealed record SystemData(Rational[,] A, Rational[] B, ImmutableArray<string> Names, bool Floating, NormalizedSystem? Normalized, ImmutableArray<string> Options);

    private static readonly ImmutableHashSet<string> OptionWords = ["auto", "exact", "numerical", "refine", "core"];

    private static bool IsOption(ExpressionNode node, IReadOnlySet<string> allowed) => node is SymbolExpression { Name: var n } && allowed.Contains(n);

    /// <summary>
    /// Reads a system from the arguments starting at <paramref name="start"/>: a matrix and a right-hand side with optional unknown names, or equations
    /// with optional unknowns (by default every symbol, in order of first appearance). Trailing option words are collected. Parameters are refused unless
    /// <paramref name="allowParameters"/> is set, and nonlinear equations are refused unless <paramref name="allowRejects"/> is set.
    /// </summary>
    private static SystemData ReadSystem(FunctionExpression f, IReadOnlySet<string> allowed, bool allowParameters = false, bool allowRejects = false)
    {
        var args = f.Arguments;
        var options = new List<string>();
        var end = args.Length;
        while (end > 1 && IsOption(args[end - 1], allowed)) options.Insert(0, ((SymbolExpression)args[--end]).Name);
        if (args[0] is MatrixExpression)
        {
            if (end < 2) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "a matrix needs its right-hand side: give A and b");
            if (end > 3) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"unexpected argument {Text(args[3])}");
            var a = LinearSystemInput.Matrix(args[0], "matrix");
            var b = LinearSystemInput.Vector(args[1], "right-hand side", a.GetLength(0));
            var names = end == 3 ? LinearSystemInput.Names(args[2], "unknowns") : LinearSystemInput.Indexed(a.GetLength(1));
            if (names.Length != a.GetLength(1)) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{names.Length} unknown names were given for {a.GetLength(1)} columns");
            return new(a, b, names, LinearSystemInput.HasDecimal(args[0]) || LinearSystemInput.HasDecimal(args[1]), null, [.. options]);
        }
        if (end > 2) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"unexpected argument {Text(args[2])}; equations take an optional unknown list and option words");
        var equations = LinearSystemInput.Items(args[0]);
        var unknowns = end == 2 ? LinearSystemInput.Names(args[1], "unknowns") : LinearSystemInput.FirstAppearance(equations);
        if (unknowns.Length > LinearSystemInput.MaximumSize) throw new LinearSystemRefusal(LinearSystemCodes.ResourceLimited, $"at most {LinearSystemInput.MaximumSize} unknowns are accepted");
        var normalized = LinearSystemInput.Normalize(equations, unknowns);
        if (!allowRejects && normalized.Rejected.Length > 0)
        {
            var first = normalized.Rejected[0];
            throw new LinearSystemRefusal(LinearSystemCodes.Nonlinear, $"equation {first.Index + 1}, {first.Equation}, is not linear in {string.Join(", ", unknowns)}: it contains {first.Term}");
        }
        if (!allowParameters && normalized.HasParameters)
            throw new LinearSystemRefusal(LinearSystemCodes.NonFieldCoefficients, $"the coefficients involve {string.Join(", ", normalized.Parameters)}, which {(normalized.Parameters.Length == 1 ? "is not an unknown" : "are not unknowns")}; list it among the unknowns, or use linparam for a parameter");
        var (ra, rb) = normalized.HasParameters ? (new Rational[0, unknowns.Length], Array.Empty<Rational>()) : normalized.ToRational();
        return new(ra, rb, unknowns, normalized.Floating, normalized, [.. options]);
    }

    private static string Mode(SystemData data, string fallback) => data.Options.FirstOrDefault(static o => o is "auto" or "exact" or "numerical") ?? fallback;

    /// <summary>Notes on the equations themselves: zero rows, contradictions 0 = c, repeated or proportional equations, unknowns that never occur.</summary>
    private static IEnumerable<string> EquationNotes(SystemData data)
    {
        var a = data.A;
        var b = data.B;
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        string Label(int i) => data.Normalized is { } s ? $"equation {s.Rows[i].Index + 1}" : $"row {i + 1}";
        for (var i = 0; i < m; i++)
        {
            var zero = Enumerable.Range(0, n).All(j => a[i, j] == Rational.Zero);
            if (zero && b[i] == Rational.Zero) yield return $"{Label(i)} reduces to 0 = 0; it is kept as a zero row and constrains nothing";
            else if (zero) yield return $"{Label(i)} reduces to 0 = {b[i]}, which no values satisfy, so the system is inconsistent";
        }
        for (var i = 0; i < m; i++)
            for (var k = i + 1; k < m; k++)
            {
                var pivot = Enumerable.Range(0, n).FirstOrDefault(j => a[i, j] != Rational.Zero, -1);
                if (pivot < 0 || a[k, pivot] == Rational.Zero) continue;
                var ratio = a[k, pivot] / a[i, pivot];
                if (Enumerable.Range(0, n).All(j => a[k, j] == ratio * a[i, j]) && b[k] == ratio * b[i])
                    yield return ratio == Rational.One ? $"{Label(k)} repeats {Label(i)}" : $"{Label(k)} is {ratio} times {Label(i)}, so it adds no condition";
            }
        if (data.Normalized is { MissingUnknowns.Length: > 0 } normalized)
            yield return $"{LinearSystemCodes.UnknownNotFound}: {string.Join(", ", normalized.MissingUnknowns)} {(normalized.MissingUnknowns.Length == 1 ? "occurs" : "occur")} in no equation, so {(normalized.MissingUnknowns.Length == 1 ? "it is" : "they are")} free";
    }

    private static string ClassText(ExactSolution s) => !s.Consistent ? "no solution (inconsistent)" : s.Unique ? "a unique solution" : $"infinitely many solutions, an affine space of dimension {s.Unknowns - s.RankA}";

    private static string RankText(int rankA, int rankAb, int n) => $"rank A = {rankA}, rank [A | b] = {rankAb}, {n} unknown{(n == 1 ? "" : "s")}";

    private static ExpressionNode ExactAnswer(ExactSolution s, ImmutableArray<string> names)
        => !s.Consistent ? Word("no solution") : s.Unique ? Vector(s.Particular!) : Parametrization(s.Particular!, s.NullspaceBasis, s.FreeColumns, names);

    // ---- solve -------------------------------------------------------------------------------------------------------------------------------------

    private static readonly ImmutableHashSet<string> SystemOptions = ["auto", "exact", "numerical"];

    private static SymbolicResult LinSystem(FunctionExpression f)
    {
        var data = ReadSystem(f, SystemOptions, allowParameters: true);
        if (data.Normalized is { HasParameters: true } parametric)
        {
            if (parametric.Parameters.Length > 1)
                throw new LinearSystemRefusal(LinearSystemCodes.MultiParameter, $"the coefficients involve the parameters {string.Join(", ", parametric.Parameters)}; only systems in a single parameter are classified, because with several parameters rank drops can lie on curves and surfaces of parameter values");
            var p = parametric.Parameters[0];
            var (pa, pb) = ToRatFunc(parametric, p);
            return ParametricReport(SystemName, pa, pb, data.Names, p, ["routed to the case analysis in one parameter, because the coefficients involve " + p]);
        }
        var mode = Mode(data, "auto");
        var numeric = mode == "numerical" || (mode == "auto" && data.Floating);
        return numeric ? NumericRoute(SystemName, data) : ExactRoute(SystemName, data, mode == "auto" ? "exact data, so the exact route was used" : null);
    }

    private static SymbolicResult ExactRoute(string operation, SystemData data, string? routeNote)
    {
        var s = ExactLinearSolver.Solve(data.A, data.B);
        var status = operation == ExactName && !s.Consistent ? LinearSystemCodes.Inconsistent : LinearSystemCodes.Exact;
        return Report(operation, ExactAnswer(s, data.Names), status,
        [
            routeNote,
            data.Floating ? "the decimals were read as the exact decimal fractions they denote" : null,
            $"classification: {ClassText(s)}",
            RankText(s.RankA, s.RankAugmented, s.Unknowns),
            $"unknowns in order: {string.Join(", ", data.Names)}",
            s.Determinant is { } det ? $"det A = {det}" : null,
            s.Consistent ? $"residual A·x − b = 0, checked exactly{(s.Unique ? "" : " for the particular solution and every nullspace vector")}" : null,
            .. EquationNotes(data),
        ]);
    }

    private static SymbolicResult NumericRoute(string operation, SystemData data)
    {
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        if (m == 0 || n == 0) return ExactRoute(operation, data, "the system has no equations or no unknowns, so it was classified exactly");
        if (m == n) return NumericReport(operation, data, refine: false);
        // a non-square system in floating point: numerical ranks decide the class, the SVD gives the minimum-norm point
        var ad = LinearSystemNumerics.Round(data.A);
        var bd = LinearSystemNumerics.Round(data.B);
        var rankA = LinearSystemNumerics.Rank(ad);
        var rankAb = LinearSystemNumerics.Rank(Augment(ad, bd));
        var status = rankA.NearTolerance || rankAb.NearTolerance ? LinearSystemCodes.Unverified : LinearSystemCodes.Numerical;
        if (rankAb.Rank > rankA.Rank)
            return Report(operation, Word("no solution"), status, ["classification: no solution (numerically inconsistent)", RankText(rankA.Rank, rankAb.Rank, n) + " (numerical ranks)", TauText(rankA, m, n), "linoverdet gives the least-squares point"]);
        var (x, _, _, residual) = LinearSystemNumerics.LeastSquares(ad, bd);
        return Report(operation, Vector(x), status,
        [
            rankA.Rank == n ? "classification: a unique solution (numerical rank)" : $"classification: infinitely many solutions, dimension {n - rankA.Rank} (numerical rank); the minimum-norm one is shown",
            RankText(rankA.Rank, rankAb.Rank, n) + " (numerical ranks)",
            TauText(rankA, m, n),
            $"‖b − A·x‖₂ = {G(residual)} for the rounded data",
        ]);
    }

    private static string TauText(NumericalRank r, int m, int n) => $"tolerance τ = max(m, n)·σ₁·ε = {Math.Max(m, n)}·{G(r.SigmaMax)}·2⁻⁵² = {G(r.Tau)}";

    private static double[,] Augment(double[,] a, double[] b)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var r = new double[m, n + 1];
        for (var i = 0; i < m; i++)
        {
            for (var j = 0; j < n; j++) r[i, j] = a[i, j];
            r[i, n] = b[i];
        }
        return r;
    }

    private static Rational[,] Augment(Rational[,] a, Rational[] b)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var r = new Rational[m, n + 1];
        for (var i = 0; i < m; i++)
        {
            for (var j = 0; j < n; j++) r[i, j] = a[i, j];
            r[i, n] = b[i];
        }
        return r;
    }

    // ---- normalize ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinNormal(FunctionExpression f)
    {
        if (f.Arguments[0] is MatrixExpression) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "linnormal reads equations, such as vector(X + 2Y = 3, 2X = Y − 5)");
        var data = ReadSystem(f, ImmutableHashSet<string>.Empty, allowParameters: true, allowRejects: true);
        var s = data.Normalized!;
        var n = s.Unknowns.Length;
        ExpressionNode matrix = s.Rows.Length == 0 || n == 0 || s.Rows.Length > MatrixExpression.MaxDimension || n > MatrixExpression.MaxDimension
            ? Word(s.Rows.Length == 0 ? "no accepted equations" : $"a {s.Rows.Length} × {n} matrix")
            : new MatrixExpression(s.Rows.Length, n, s.Rows.SelectMany(static r => r.Coefficients.Select(static c => c.ToExpression())));
        var rhs = Vector(s.Rows.Select(static r => r.RightHandSide.ToExpression()));
        var status = s.Rejected.Length > 0 ? LinearSystemCodes.NonlinearTerm : s.MissingUnknowns.Length > 0 ? LinearSystemCodes.UnknownNotFound : LinearSystemCodes.Exact;
        var zeroNotes = s.HasParameters ? [] : EquationNotes(data).Where(static t => !t.StartsWith(LinearSystemCodes.UnknownNotFound, StringComparison.Ordinal));
        return Report(NormalizeName, Vector([matrix, rhs]), status,
        [
            $"unknowns in order: {string.Join(", ", s.Unknowns)}",
            s.HasParameters ? $"parameters kept inside the coefficients: {string.Join(", ", s.Parameters)}" : null,
            $"{s.Rows.Length} of {s.EquationCount} equation{(s.EquationCount == 1 ? "" : "s")} accepted; each was checked to re-expand to its left side minus its right side",
            .. s.Rejected.Select(static r => $"{LinearSystemCodes.NonlinearTerm}: equation {r.Index + 1}, {r.Equation}, contains the term {r.Term}"),
            s.MissingUnknowns.Length > 0 ? $"{LinearSystemCodes.UnknownNotFound}: {string.Join(", ", s.MissingUnknowns)} {(s.MissingUnknowns.Length == 1 ? "occurs" : "occur")} in no accepted equation, so its column is zero" : null,
            s.Rows.Length > MatrixExpression.MaxDimension || n > MatrixExpression.MaxDimension ? $"the matrix is larger than {MatrixExpression.MaxDimension} × {MatrixExpression.MaxDimension} and is not shown" : null,
            .. zeroNotes,
        ]);
    }

    // ---- exact -------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinExact(FunctionExpression f)
    {
        var data = ReadSystem(f, ImmutableHashSet<string>.Empty);
        var s = ExactLinearSolver.Solve(data.A, data.B);
        var pivots = string.Join(", ", s.Pivots.Select(static p => p.ToString(CultureInfo.InvariantCulture)));
        return Report(ExactName, ExactAnswer(s, data.Names), s.Consistent ? LinearSystemCodes.Exact : LinearSystemCodes.Inconsistent,
        [
            data.Floating ? "the decimals were read as the exact decimal fractions they denote" : null,
            $"classification: {ClassText(s)}",
            RankText(s.RankA, s.RankAugmented, s.Unknowns),
            s.Determinant is { } det ? $"det A = {det}" : null,
            s.Particular is { } p ? $"particular solution (free unknowns 0): {Text(p)}" : null,
            s.NullspaceBasis.Length > 0 ? $"nullspace basis: {string.Join(", ", s.NullspaceBasis.Select(Text))}" : null,
            $"pivot columns: {(s.PivotColumns.Length == 0 ? "none" : string.Join(", ", s.PivotColumns.Select(c => data.Names[c])))}",
            pivots.Length <= 400 ? $"fraction-free pivots of the integer-scaled [A | b]: {pivots}" : $"the fraction-free pivots have up to {s.Pivots.Max(static p => p.GetBitLength())} bits",
            $"largest entry during elimination: {s.LargestEntryBits} bits (limit {IntegerRing.DefaultMaximumBits})",
            s.Consistent ? "A·x_p = b and A·v = 0 for every basis vector, checked exactly" : null,
            .. EquationNotes(data),
        ]);
    }

    // ---- numeric -----------------------------------------------------------------------------------------------------------------------------------

    private static readonly ImmutableHashSet<string> NumericOptions = ["refine"];

    private static SymbolicResult LinNumeric(FunctionExpression f)
    {
        var data = ReadSystem(f, NumericOptions);
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        if (m != n || n == 0) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"LU with partial pivoting needs a nonempty square system; this one is {m} × {n} (linoverdet treats non-square systems)");
        return NumericReport(NumericName, data, data.Options.Contains("refine"));
    }

    private static SymbolicResult NumericReport(string operation, SystemData data, bool refine)
    {
        var s = LinearSystemNumerics.Solve(data.A, data.B, refine);
        if (s.X is null)
            return Report(operation, Word("singular to working precision"), LinearSystemCodes.SingularToWorkingPrecision,
            [
                "LU with partial pivoting met a zero pivot in the rounded matrix",
                s.Diagnostic,
                $"κ₂ = {G(s.Kappa2)} for the rounded matrix",
                "linsingular compares the exact and numerical ranks; linclassify classifies the typed system exactly",
            ]);
        return Report(operation, Vector(s.X), s.Status,
        [
            "solved in double precision by LU with partial pivoting",
            data.Floating ? null : "the exact data were rounded to double first; that rounding is part of the error",
            $"normwise backward error ‖r‖∞ / (‖A‖∞‖x‖∞ + ‖b‖∞) = {G(s.BackwardError)}, computed exactly from the returned x and the rounded data",
            s.BackwardErrorTyped != s.BackwardError ? $"against the typed (unrounded) data the backward error is {G(s.BackwardErrorTyped)}" : null,
            $"κ∞(A) = {G(s.KappaInfinity)}, κ₂(A) = {G(s.Kappa2)}",
            $"forward-error estimate κ∞·backward error = {G(s.ForwardEstimate)} (an estimate, not a bound)",
            $"‖b − A·x‖∞ = {G(s.ResidualInfinity)}",
            s.Status == LinearSystemCodes.IllConditioned ? $"κ∞·u = {G(s.KappaInfinity * LinearSystemNumerics.UnitRoundoff)} > 10⁻² with u = 2⁻⁵³, so no correct digits of x are promised" : null,
            refine ? $"iterative refinement with exact residuals: {s.RefinementSteps} correction{(s.RefinementSteps == 1 ? "" : "s")}, backward error {G(s.BackwardErrorBeforeRefinement ?? double.NaN)} before and {G(s.BackwardError)} after" : null,
        ]);
    }

    // ---- classify ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinClassify(FunctionExpression f)
    {
        var data = ReadSystem(f, ImmutableHashSet<string>.Empty);
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        var rankA = ExactLinearSolver.Rank(data.A);
        var rankAb = ExactLinearSolver.Rank(Augment(data.A, data.B));
        string Kind(int r, int rb) => r < rb ? "no solution" : r == n ? "unique solution" : "infinitely many solutions";
        if (!data.Floating)
            return Report(ClassifyName, Word(Kind(rankA, rankAb)), LinearSystemCodes.Exact,
            [
                RankText(rankA, rankAb, n),
                rankA == rankAb && rankA < n ? $"free dimension n − rank A = {n - rankA}" : null,
                "the ranks are exact (fraction-free elimination over Q), so no tolerance enters the verdict",
                .. EquationNotes(data),
            ]);
        var ad = LinearSystemNumerics.Round(data.A);
        var nA = LinearSystemNumerics.Rank(ad);
        var nAb = LinearSystemNumerics.Rank(Augment(ad, LinearSystemNumerics.Round(data.B)));
        var near = nA.NearTolerance || nAb.NearTolerance;
        return Report(ClassifyName, Word(Kind(nA.Rank, nAb.Rank)), near ? LinearSystemCodes.Unverified : LinearSystemCodes.Numerical,
        [
            RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks of the rounded data)",
            nA.Rank == nAb.Rank && nA.Rank < n ? $"free dimension n − rank A = {n - nA.Rank}" : null,
            TauText(nA, m, n),
            $"tolerance for [A | b]: {G(nAb.Tau)}",
            near ? "a singular value lies within a factor of 10 of its tolerance, so the numerical rank is not settled" : null,
            Kind(rankA, rankAb) != Kind(nA.Rank, nAb.Rank) ? $"the typed decimals read exactly give {RankText(rankA, rankAb, n)}: {Kind(rankA, rankAb)}" : $"the typed decimals read exactly give the same class ({RankText(rankA, rankAb, n)})",
        ]);
    }

    // ---- unique ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinUnique(FunctionExpression f)
    {
        var data = ReadSystem(f, ImmutableHashSet<string>.Empty);
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        if (data.Floating)
        {
            var ad = LinearSystemNumerics.Round(data.A);
            var nA = LinearSystemNumerics.Rank(ad);
            var nAb = LinearSystemNumerics.Rank(Augment(ad, LinearSystemNumerics.Round(data.B)));
            if (nA.Rank < nAb.Rank)
                return Report(UniqueName, Word("no solution"), LinearSystemCodes.InconsistentSystem, [RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks)", TauText(nA, m, n), "the system has no solution, so no uniqueness question arises"]);
            var witness = nA.Rank < n ? LinearSystemNumerics.NullBasis(ad, nA.Tau).FirstOrDefault() : null;
            return Report(UniqueName, Word(nA.Rank == n ? "unique" : "not unique"), nA.NearTolerance || nAb.NearTolerance ? LinearSystemCodes.Unverified : LinearSystemCodes.Numerical,
            [
                RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks of the rounded data)",
                TauText(nA, m, n),
                nA.Rank == n ? $"smallest singular value {G(nA.SigmaMin)} > τ, a numerical rank-{n} certificate" : null,
                witness is not null ? $"numerical kernel vector (singular value ≤ τ): {Text(witness)}" : null,
            ]);
        }
        var s = ExactLinearSolver.Solve(data.A, data.B);
        if (!s.Consistent)
            return Report(UniqueName, Word("no solution"), LinearSystemCodes.InconsistentSystem, [RankText(s.RankA, s.RankAugmented, n), "the system has no solution, so no uniqueness question arises", .. EquationNotes(data)]);
        if (s.Unique)
        {
            string certificate;
            if (m == n) certificate = $"witness: det A = {s.Determinant} ≠ 0";
            else
            {
                var rows = IndependentRows(data.A);
                var minor = new Rational[n, n];
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++) minor[i, j] = data.A[rows[i], j];
                var det = ExactLinearSolver.Solve(minor, new Rational[n].Select(static _ => Rational.Zero).ToArray()).Determinant;
                certificate = $"witness: the {n} × {n} minor on rows {string.Join(", ", rows.Select(static r => r + 1))} has determinant {det} ≠ 0, so rank A = {n}";
            }
            return Report(UniqueName, Word("unique"), LinearSystemCodes.Exact, [certificate, $"solution: {Text(s.Particular!)}", RankText(s.RankA, s.RankAugmented, n)]);
        }
        var kernel = s.NullspaceBasis[0];
        return Report(UniqueName, Word("not unique"), LinearSystemCodes.Exact,
        [
            $"witness: the nonzero kernel vector {Text(kernel)} has A·v = 0 (checked exactly), so x + t·v solves the system for every t",
            m == n ? $"det A = {s.Determinant}" : null,
            n > m ? "a system with more unknowns than equations is never unique" : null,
            RankText(s.RankA, s.RankAugmented, n),
        ]);
    }

    /// <summary>The first rows of A that are linearly independent, picked greedily by exact rank.</summary>
    private static List<int> IndependentRows(Rational[,] a)
    {
        var n = a.GetLength(1);
        var chosen = new List<int>();
        for (var i = 0; i < a.GetLength(0) && chosen.Count < n; i++)
        {
            var trial = chosen.Append(i).ToList();
            var sub = new Rational[trial.Count, n];
            for (var r = 0; r < trial.Count; r++)
                for (var j = 0; j < n; j++) sub[r, j] = a[trial[r], j];
            if (ExactLinearSolver.Rank(sub) == trial.Count) chosen = trial;
        }
        return chosen;
    }

    // ---- family ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinFamily(FunctionExpression f)
    {
        var data = ReadSystem(f, ImmutableHashSet<string>.Empty);
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        if (data.Floating && m > 0 && n > 0)
        {
            var ad = LinearSystemNumerics.Round(data.A);
            var bd = LinearSystemNumerics.Round(data.B);
            var nA = LinearSystemNumerics.Rank(ad);
            var nAb = LinearSystemNumerics.Rank(Augment(ad, bd));
            var near = nA.NearTolerance || nAb.NearTolerance ? LinearSystemCodes.Unverified : LinearSystemCodes.Numerical;
            if (nA.Rank < nAb.Rank)
                return Report(FamilyName, Word("no solution"), near, [RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks)", TauText(nA, m, n)]);
            var (x, _, _, residual) = LinearSystemNumerics.LeastSquares(ad, bd);
            var basis = LinearSystemNumerics.NullBasis(ad, nA.Tau);
            var names = Enumerable.Range(1, basis.Length).Select(static k => $"t{k}").ToImmutableArray();
            var items = Enumerable.Range(0, n).Select(j => Affine(Num(x[j]), basis.Select((v, k) => (Num(Math.Abs(v[j])), v[j] < 0, Math.Abs(v[j]) == 1, names[k])).Where(t => t.Item1 is not LiteralExpression { Value: "0" }))).ToList();
            return Report(FamilyName, Vector(items), near,
            [
                $"particular solution (minimum norm): {Text(x)}",
                basis.Length > 0 ? $"numerical nullspace basis (right singular vectors with σ ≤ τ): {string.Join(", ", basis.Select(Text))}; free parameters {string.Join(", ", names)}" : "the numerical nullspace is {0}, so the solution is unique",
                RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks)",
                TauText(nA, m, n),
                $"‖b − A·x_p‖₂ = {G(residual)} for the rounded data",
            ]);
        }
        var s = ExactLinearSolver.Solve(data.A, data.B);
        if (!s.Consistent)
            return Report(FamilyName, Word("no solution"), LinearSystemCodes.Inconsistent, [RankText(s.RankA, s.RankAugmented, n), .. EquationNotes(data)]);
        return Report(FamilyName, ExactAnswer(s, data.Names), LinearSystemCodes.Exact,
        [
            s.FreeColumns.Length == 0 ? "no free unknowns: the solution is unique" : $"free unknowns (non-pivot columns of the reduced echelon form): {string.Join(", ", s.FreeColumns.Select(c => data.Names[c]))}",
            $"particular solution (free unknowns 0): {Text(s.Particular!)}",
            s.NullspaceBasis.Length > 0 ? $"nullspace basis: {string.Join(", ", s.NullspaceBasis.Select(Text))}" : null,
            s.NullspaceBasis.Length > 0 ? "A·x_p = b and A·v = 0 for each basis vector, checked exactly, so the parametrization satisfies A x = b identically in the free unknowns" : null,
            RankText(s.RankA, s.RankAugmented, n),
            .. EquationNotes(data),
        ]);
    }

    // ---- overdetermined ----------------------------------------------------------------------------------------------------------------------------

    private static readonly ImmutableHashSet<string> OverOptions = ["core"];

    private static SymbolicResult LinOverdetermined(FunctionExpression f)
    {
        var data = ReadSystem(f, OverOptions);
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        if (m == 0 || n == 0) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the system needs at least one equation and one unknown");
        var shape = m > n ? null : $"this system has {m} equation{(m == 1 ? "" : "s")} and {n} unknown{(n == 1 ? "" : "s")}, so it is not overdetermined; it is analyzed the same way";
        var core = data.Options.Contains("core");
        if (data.Floating)
        {
            var ad = LinearSystemNumerics.Round(data.A);
            var bd = LinearSystemNumerics.Round(data.B);
            var nA = LinearSystemNumerics.Rank(ad);
            var nAb = LinearSystemNumerics.Rank(Augment(ad, bd));
            var (x, rank, tau, residual) = LinearSystemNumerics.LeastSquares(ad, bd);
            var consistent = nA.Rank == nAb.Rank;
            var deficient = rank < n;
            var status = nA.NearTolerance || nAb.NearTolerance ? LinearSystemCodes.Unverified : deficient ? LinearSystemCodes.RankDeficientLeastSquares : LinearSystemCodes.Numerical;
            return Report(OverdeterminedName, Vector(x), status,
            [
                shape,
                consistent ? (deficient ? "consistent (numerical ranks); the minimum-norm solution is shown" : "consistent (numerical ranks); this is the solution") : "inconsistent (numerical ranks): no solution exists; this is the least-squares point, not a solution",
                deficient ? $"{LinearSystemCodes.RankDeficientLeastSquares}: rank A = {rank} < {n}, so the minimizer is not unique; the minimum-norm one is returned" : null,
                $"residual norm ‖b − A·x‖₂ = {G(residual)} for the rounded data",
                RankText(nA.Rank, nAb.Rank, n) + " (numerical ranks)",
                $"tolerance τ = {G(tau)}",
                core ? CoreNote(data) : null,
            ]);
        }
        var s = ExactLinearSolver.Solve(data.A, data.B);
        if (s.Consistent)
            return Report(OverdeterminedName, ExactAnswer(s, data.Names), LinearSystemCodes.Exact,
            [
                shape,
                s.Unique ? "consistent: b lies in the column space of A, and this is the exact solution (not a least-squares point)" : "consistent with free unknowns: the exact solution set is shown",
                RankText(s.RankA, s.RankAugmented, n),
            ]);
        // inconsistent: the exact least-squares minimizer from the normal equations Aᵀ A x = Aᵀ b
        var at = Transpose(data.A);
        var ata = Multiply(at, data.A);
        var atb = Multiply(at, data.B);
        var normal = ExactLinearSolver.Solve(ata, atb);
        var xp = normal.Particular!;
        var lsStatus = LinearSystemCodes.Exact;
        if (normal.RankA < n)
        {
            // minimum norm: remove the component of x_p in ker A = ker AᵀA, x = x_p − N (NᵀN)⁻¹ Nᵀ x_p
            var nb = normal.NullspaceBasis;
            var k = nb.Length;
            var gram = new Rational[k, k];
            var proj = new Rational[k];
            for (var i = 0; i < k; i++)
            {
                for (var j = 0; j < k; j++) gram[i, j] = Dot(nb[i], nb[j]);
                proj[i] = Dot(nb[i], xp);
            }
            var c = ExactLinearSolver.Solve(gram, proj).Particular!;
            xp = [.. xp.Select((v, j) => v - Enumerable.Range(0, k).Aggregate(Rational.Zero, (acc, i) => acc + c[i] * nb[i][j]))];
            lsStatus = LinearSystemCodes.RankDeficientLeastSquares;
        }
        var r = LinearSystemNumerics.Residual(data.A, data.B, xp);
        var squared = LinearSystemNumerics.SquaredNorm(r);
        var normText = PolynomialFactoring.TryRationalSquareRoot(squared, out var root) ? root.ToString() : $"√({squared})";
        return Report(OverdeterminedName, Vector(xp), lsStatus,
        [
            shape,
            "inconsistent: b is not in the column space of A, so the system has no solution",
            "this is the least-squares point (it minimizes ‖b − A·x‖₂), not a solution of the system; it solves the exact normal equations Aᵀ A x = Aᵀ b",
            lsStatus == LinearSystemCodes.RankDeficientLeastSquares ? $"{LinearSystemCodes.RankDeficientLeastSquares}: rank A = {normal.RankA} < {n}, so the minimizer is not unique; the minimum-norm one is returned (exactly)" : null,
            $"residual norm ‖b − A·x‖₂ = {normText} ≈ {G(Math.Sqrt(LinearSystemInput.ToDouble(squared)))}",
            RankText(s.RankA, s.RankAugmented, n),
            core ? CoreNote(data) : null,
        ]);
    }

    /// <summary>A minimal set of jointly inconsistent equations by deletion: drop each equation in turn and keep it dropped while the rest stay inconsistent.</summary>
    private static string CoreNote(SystemData data)
    {
        var m = data.A.GetLength(0);
        var n = data.A.GetLength(1);
        bool Inconsistent(List<int> rows)
        {
            var a = new Rational[rows.Count, n];
            var b = new Rational[rows.Count];
            for (var i = 0; i < rows.Count; i++)
            {
                for (var j = 0; j < n; j++) a[i, j] = data.A[rows[i], j];
                b[i] = data.B[rows[i]];
            }
            return ExactLinearSolver.Rank(a) < ExactLinearSolver.Rank(Augment(a, b));
        }
        var keep = Enumerable.Range(0, m).ToList();
        if (!Inconsistent(keep)) return "the equations are consistent (read exactly), so there is no inconsistent subset";
        foreach (var i in Enumerable.Range(0, m))
        {
            var trial = keep.Where(k => k != i).ToList();
            if (Inconsistent(trial)) keep = trial;
        }
        string Label(int i) => data.Normalized is { } s ? $"{s.Rows[i].Index + 1}" : $"{i + 1}";
        return $"minimal inconsistent subset (read exactly): equations {string.Join(", ", keep.Select(Label))}; removing any one of them leaves a consistent system";
    }

    private static Rational Dot(Rational[] a, Rational[] b)
    {
        var s = Rational.Zero;
        for (var i = 0; i < a.Length; i++) s += a[i] * b[i];
        return s;
    }

    private static Rational[,] Transpose(Rational[,] a)
    {
        var t = new Rational[a.GetLength(1), a.GetLength(0)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++) t[j, i] = a[i, j];
        return t;
    }

    private static Rational[,] Multiply(Rational[,] a, Rational[,] b)
    {
        var r = new Rational[a.GetLength(0), b.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < b.GetLength(1); j++)
            {
                var s = Rational.Zero;
                for (var k = 0; k < a.GetLength(1); k++) s += a[i, k] * b[k, j];
                r[i, j] = s;
            }
        return r;
    }

    private static Rational[] Multiply(Rational[,] a, Rational[] v)
    {
        var r = new Rational[a.GetLength(0)];
        for (var i = 0; i < r.Length; i++)
        {
            var s = Rational.Zero;
            for (var k = 0; k < v.Length; k++) s += a[i, k] * v[k];
            r[i] = s;
        }
        return r;
    }

    // ---- one parameter -----------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinParametric(FunctionExpression f)
    {
        var args = f.Arguments;
        if (args[0] is MatrixExpression am)
        {
            if (args[2] is not SymbolExpression { Name: var p }) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the parameter must be a name, such as a");
            var a = new RatFunc[am.Rows, am.Columns];
            for (var i = 0; i < am.Rows; i++)
                for (var j = 0; j < am.Columns; j++) a[i, j] = RatFunc.Read(am[i, j], p, $"entry ({i + 1}, {j + 1}) of the matrix");
            var items = args[1] is FunctionExpression { Name: "vector", Arguments: var bv } ? bv : throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the right-hand side must be a vector, written vector(…)");
            if (items.Length != am.Rows) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"the right-hand side has {items.Length} entries but {am.Rows} are needed");
            var b = items.Select((e, i) => RatFunc.Read(e, p, $"entry {i + 1} of the right-hand side")).ToArray();
            var names = args.Length == 4 ? LinearSystemInput.Names(args[3], "unknowns") : LinearSystemInput.Indexed(am.Columns);
            if (names.Length != am.Columns) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{names.Length} unknown names were given for {am.Columns} columns");
            if (names.Contains(p)) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{p} is both the parameter and an unknown");
            return ParametricReport(ParametricName, a, b, names, p, []);
        }
        // equations: linparam(vector(eq…), vector(X, …), a)
        if (args.Length != 3 || args[2] is not SymbolExpression { Name: var parameter }) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "give linparam(A, b, a) or linparam(vector(eq1, …), vector(X, …), a)");
        var unknowns = LinearSystemInput.Names(args[1], "unknowns");
        if (unknowns.Contains(parameter)) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{parameter} is both the parameter and an unknown");
        var normalized = LinearSystemInput.Normalize(LinearSystemInput.Items(args[0]), unknowns);
        if (normalized.Rejected.Length > 0)
        {
            var first = normalized.Rejected[0];
            throw new LinearSystemRefusal(LinearSystemCodes.Nonlinear, $"equation {first.Index + 1}, {first.Equation}, is not linear in {string.Join(", ", unknowns)}: it contains {first.Term}");
        }
        var extra = normalized.Parameters.Where(q => q != parameter).ToList();
        if (extra.Count > 0)
            throw new LinearSystemRefusal(LinearSystemCodes.MultiParameter, $"the coefficients involve {string.Join(", ", extra)} as well as {parameter}; only systems in a single parameter are classified, because with several parameters rank drops can lie on curves and surfaces of parameter values");
        var (ra, rb) = ToRatFunc(normalized, parameter);
        return ParametricReport(ParametricName, ra, rb, unknowns, parameter, []);
    }

    private static (RatFunc[,] A, RatFunc[] B) ToRatFunc(NormalizedSystem s, string parameter)
    {
        RatFunc Convert(MPoly p)
        {
            var result = RatFunc.Zero;
            foreach (var (mono, c) in p.Terms)
            {
                var term = RatFunc.Constant(c);
                foreach (var (name, e) in mono)
                {
                    if (name != parameter) throw new LinearSystemRefusal(LinearSystemCodes.MultiParameter, $"the coefficients involve {name} as well as {parameter}");
                    for (var i = 0; i < e; i++) term = term.Mul(RatFunc.Parameter);
                }
                result = result.Add(term);
            }
            return result;
        }
        var a = new RatFunc[s.Rows.Length, s.Unknowns.Length];
        var b = new RatFunc[s.Rows.Length];
        for (var i = 0; i < s.Rows.Length; i++)
        {
            for (var j = 0; j < s.Unknowns.Length; j++) a[i, j] = Convert(s.Rows[i].Coefficients[j]);
            b[i] = Convert(s.Rows[i].RightHandSide);
        }
        return (a, b);
    }

    private static SymbolicResult ParametricReport(string operation, RatFunc[,] a, RatFunc[] b, ImmutableArray<string> names, string p, IEnumerable<string> lead)
    {
        if (a.GetLength(0) == 0 || a.GetLength(1) == 0) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the parametric system needs at least one equation and one unknown");
        var report = ParametricSystems.Analyze(a, b);
        var n = report.Unknowns;
        string Class(int r, int rb) => r < rb ? "no solution" : r == n ? "a unique solution" : $"infinitely many solutions (dimension {n - r})";
        ExpressionNode answer = report.GenericParticular is null
            ? Word("no solution for generic " + p)
            : Parametrization(report.GenericParticular, report.GenericNullspace, report.GenericFree, names, p);
        var cases = new List<string>();
        foreach (var c in report.Cases)
        {
            var where = c.Value is { } v ? $"{p} = {v}" : $"the {c.Factor.Degree} roots of {Text(c.Factor.ToExpression(p))} = 0 ({c.RealRoots} real)";
            var exceptional = c.RankA != report.GenericRankA || c.RankAugmented != report.GenericRankAugmented;
            var solution = c.Particular is null ? "" : $": {Text(Parametrization(c.Particular, c.Nullspace, c.FreeColumns, names, p))}";
            if (c.Value is null && c.Particular is not null) solution += $", where {Text(c.Factor.ToExpression(p))} = 0";
            cases.Add($"at {where}: {RankText(c.RankA, c.RankAugmented, n)}, {Class(c.RankA, c.RankAugmented)}{solution}{(exceptional ? "" : " (the generic class holds here)")}");
        }
        var determinant = report.Determinant is { } det
            ? $"det A({p}) = {Text(det.ToExpression(p))}{FactoredText(det, p)}"
            : null;
        return Report(operation, answer, LinearSystemCodes.Exact,
        [
            .. lead,
            $"generic case ({p} outside the values listed): {RankText(report.GenericRankA, report.GenericRankAugmented, n)}, {Class(report.GenericRankA, report.GenericRankAugmented)}",
            determinant,
            report.GenericParticular is not null ? $"the generic solution was checked by substituting it into A({p})·x − b({p}), which is 0 identically" : null,
            report.UndefinedAt.IsConstant ? null : $"undefined where {Text(report.UndefinedAt.ToExpression(p))} = 0, because an entry has a denominator vanishing there",
            report.Cases.Count(c => c.RankA != report.GenericRankA || c.RankAugmented != report.GenericRankAugmented) is var k && k == 0
                ? (report.Cases.Length == 0 ? "no value of the parameter changes a rank" : "every candidate value keeps the generic class")
                : $"{k} exceptional case{(k == 1 ? "" : "s")}",
            .. cases,
            "candidates are the roots of every fraction-free pivot and of the denominators of the generic solution; each was classified by exact rank, over Q or over Q[" + p + "]/(q) with splitting",
        ]);
    }

    private static string FactoredText(RatFunc det, string p)
    {
        if (det.IsZero || !det.IsPolynomial || det.Numerator.IsConstant) return "";
        var factorization = PolynomialFactoring.Factor(det.Numerator);
        var parts = factorization.Factors.Concat(factorization.Unfactored).Select(fa => fa.Multiplicity == 1 ? $"({Text(fa.Poly.ToExpression(p))})" : $"({Text(fa.Poly.ToExpression(p))})^{fa.Multiplicity}");
        var lead = factorization.Lead == Rational.One ? "" : factorization.Lead == -Rational.One ? "−" : $"{factorization.Lead}·";
        return $" = {lead}{string.Join("·", parts)}";
    }

    // ---- singular ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinSingular(FunctionExpression f)
    {
        var a = LinearSystemInput.Matrix(f.Arguments[0], "matrix");
        var floating = LinearSystemInput.HasDecimal(f.Arguments[0]);
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var exactRank = ExactLinearSolver.Rank(a);
        var full = Math.Min(m, n);
        var nr = LinearSystemNumerics.Rank(LinearSystemNumerics.Round(a));
        var sigmaMin = nr.Sigma.Length == full ? nr.SigmaMin : 0;
        var kappa = sigmaMin == 0 ? double.PositiveInfinity : nr.SigmaMax / sigmaMin;
        Rational? det = m == n ? ExactLinearSolver.Solve(a, Enumerable.Repeat(Rational.Zero, m).ToArray()).Determinant : null;
        // the rounded data read exactly: when rounding alone lowers the rank, the loss is a fact about the data, not about conditioning
        var roundedRank = ExactLinearSolver.Rank(LinearSystemNumerics.Exact(LinearSystemNumerics.Round(a)));
        string status;
        string verdict;
        if (nr.Rank != exactRank && (nr.Rank > exactRank || roundedRank < exactRank))
        {
            status = LinearSystemCodes.ExactNumericalMismatch;
            verdict = $"exact rank {exactRank}, numerical rank {nr.Rank}";
        }
        else if (nr.Rank < exactRank || (exactRank == full && kappa * LinearSystemNumerics.Epsilon >= 1))
        {
            // κ₂·ε ≥ 1 already puts σ_min below τ, so with the default tolerance this branch is reached through the rank comparison
            status = LinearSystemCodes.NearSingular;
            verdict = "near-singular";
        }
        else
        {
            status = floating ? LinearSystemCodes.Numerical : LinearSystemCodes.Exact;
            verdict = exactRank == full ? (m == n ? "nonsingular" : "full rank") : (m == n ? "singular" : "rank-deficient");
        }
        return Report(SingularName, Word(verdict), status,
        [
            $"exact rank {exactRank} of the {(floating ? "typed decimals read exactly" : "exact data")}{(m == n ? $", det A = {det}" : "")}",
            $"numerical rank {nr.Rank} of the matrix rounded to double",
            TauText(nr, m, n),
            $"σ_min = {G(sigmaMin)}, κ₂ = σ₁/σ_min = {G(kappa)}",
            $"exact rank {roundedRank} of the matrix rounded to double, read exactly",
            status == LinearSystemCodes.ExactNumericalMismatch ? (roundedRank < exactRank
                ? "the two ranks differ, so no merged verdict is given: rounding the data to double already lowers the exact rank, so the loss comes from the data, not from conditioning"
                : "the two ranks differ, so no merged verdict is given: the rounded matrix has numerically more independent directions than the exact one") : null,
            status == LinearSystemCodes.NearSingular ? $"the rounded matrix still has exact rank {roundedRank}, but singular values below τ make it numerically rank {nr.Rank}: the matrix is ill-conditioned (near-singular), not singular" : null,
            nr.NearTolerance ? "a singular value lies within a factor of 10 of τ, so the numerical rank is sensitive to the tolerance" : null,
            kappa * LinearSystemNumerics.Epsilon >= 1 && status == LinearSystemCodes.NearSingular ? "κ₂·ε ≥ 1 with ε = 2⁻⁵²: in double precision the matrix cannot be told apart from a singular one" : null,
        ]);
    }

    // ---- verify ------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult LinVerify(FunctionExpression f)
    {
        var a = LinearSystemInput.Matrix(f.Arguments[0], "matrix");
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        if (m == 0 || n == 0) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the matrix must have at least one row and one column");
        var b = LinearSystemInput.Vector(f.Arguments[1], "right-hand side", m);
        var x = LinearSystemInput.Vector(f.Arguments[2], "proposed solution", n);
        var floating = f.Arguments.Take(3).Any(LinearSystemInput.HasDecimal);
        double threshold;
        string thresholdText;
        if (f.Arguments.Length == 4)
        {
            if (!Ex.TryRational(f.Arguments[3], out var t) || t <= Rational.Zero) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, "the threshold must be a positive number");
            threshold = LinearSystemInput.ToDouble(t);
            thresholdText = $"threshold {G(threshold)} (given)";
        }
        else
        {
            threshold = 10 * Math.Max(m, n) * LinearSystemNumerics.UnitRoundoff;
            thresholdText = $"threshold 10·max(m, n)·u = {G(threshold)} (default, the backward-stability scale of LU with u = 2⁻⁵³)";
        }

        var r = LinearSystemNumerics.Residual(a, b, x);
        var r2 = LinearSystemNumerics.Norm2(r);
        var x2sq = LinearSystemNumerics.SquaredNorm(x);
        var x2 = Math.Sqrt(LinearSystemInput.ToDouble(x2sq));
        var b2 = LinearSystemNumerics.Norm2(b);
        var sigma = LinearSystemNumerics.Sigma(LinearSystemNumerics.Round(a));
        var aNorm = sigma[0];
        var sigmaMin = sigma.Length == Math.Min(m, n) ? sigma[^1] : 0;
        var kappa = m >= n && sigmaMin > 0 ? aNorm / sigmaMin : double.PositiveInfinity;
        var zeroResidual = r.All(static v => v == Rational.Zero);

        var notes = new List<string?>();
        double eta;
        if (x2sq == Rational.Zero)
        {
            eta = b2 == 0 ? 0 : 1;
            notes.Add("x = 0, so the rank-one ΔA is undefined; r = b, and x solves A x = b + Δb exactly with Δb = −b");
            notes.Add($"backward error in b alone: ‖Δb‖₂/‖b‖₂ = {(b2 == 0 ? "0" : "1")}");
        }
        else
        {
            // ΔA = r xᵀ / (xᵀx), formed and checked exactly: (A + ΔA) x = b
            for (var i = 0; i < m; i++)
            {
                var s = Rational.Zero;
                for (var j = 0; j < n; j++) s += (a[i, j] + r[i] * x[j] / x2sq) * x[j];
                if (s != b[i]) throw new InvalidOperationException("The rank-one perturbation failed its exact check (A + ΔA)·x = b.");
            }
            var deltaNorm = Math.Sqrt(LinearSystemInput.ToDouble(LinearSystemNumerics.SquaredNorm(r) / x2sq));
            var etaA = aNorm * x2 == 0 ? double.PositiveInfinity : r2 / (aNorm * x2);
            eta = r2 / (aNorm * x2 + b2);
            notes.Add($"ΔA = r·xᵀ/(xᵀx) is rank one and (A + ΔA)·x = b holds exactly (checked in rational arithmetic)");
            notes.Add($"‖ΔA‖₂ = ‖r‖₂/‖x‖₂ = {G(deltaNorm)}, ‖ΔA‖₂/‖A‖₂ = {G(etaA)}");
        }
        // componentwise backward error ω = maxᵢ |rᵢ| / (|A||x| + |b|)ᵢ, to flag rows of very different scales
        double omega = 0;
        for (var i = 0; i < m; i++)
        {
            var d = LinearSystemNumerics.Abs(b[i]);
            for (var j = 0; j < n; j++) d += LinearSystemNumerics.Abs(a[i, j]) * LinearSystemNumerics.Abs(x[j]);
            var ri = LinearSystemNumerics.Abs(r[i]);
            if (ri == Rational.Zero) continue;
            omega = d == Rational.Zero ? double.PositiveInfinity : Math.Max(omega, LinearSystemInput.ToDouble(ri / d));
        }

        string status;
        if (zeroResidual && !floating) status = LinearSystemCodes.Certified;
        else if (eta > threshold) status = LinearSystemCodes.BackwardErrorLarge;
        else if (kappa * LinearSystemNumerics.Epsilon >= 1) status = LinearSystemCodes.ForwardErrorUnbounded;
        else status = LinearSystemCodes.Numerical;

        return Report(VerifyName, Word(status switch
        {
            LinearSystemCodes.Certified => "exact solution",
            LinearSystemCodes.BackwardErrorLarge => "backward error too large",
            LinearSystemCodes.ForwardErrorUnbounded => "small residual, forward error unbounded",
            _ => "backward stable",
        }), status,
        [
            zeroResidual ? "the residual r = b − A·x is exactly 0" : $"residual r = b − A·x, exactly: {Text(r)}",
            $"‖r‖₂ = {G(r2)}",
            .. notes,
            $"normwise backward error ‖r‖₂/(‖A‖₂‖x‖₂ + ‖b‖₂) = {G(eta)} with ‖A‖₂ = σ₁ = {G(aNorm)}",
            thresholdText,
            $"κ₂(A) = {G(kappa)}; forward-error estimate κ₂·backward error = {G(kappa * eta)} (an estimate, not a bound)",
            kappa * LinearSystemNumerics.Epsilon >= 1 ? "κ₂·ε ≥ 1, so a small residual does not bound the error of x" : null,
            omega > 100 * eta && omega > threshold ? $"caveat: the componentwise backward error is {G(omega)}, much larger than the normwise one, so some rows are fitted far worse than the norms suggest" : $"componentwise backward error {G(omega)}",
            floating && zeroResidual ? "the residual of the typed decimals is exactly 0, but decimal data are treated as floating point, so this is not a certificate" : null,
            "the residual and ΔA were computed in exact rational arithmetic, which is more precise than any fixed number of digits",
        ]);
    }
}
