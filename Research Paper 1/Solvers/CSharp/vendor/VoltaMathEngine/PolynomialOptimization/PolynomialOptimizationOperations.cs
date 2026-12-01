using System.Collections.Immutable;
using System.Globalization;
using System.Text.RegularExpressions;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>
/// Calculator calls for global polynomial optimization: sums of squares, quadratic modules and the Positivstellensatz, the moment–SOS hierarchy,
/// truncated moment sequences, finite convergence, correlative sparsity, Lyapunov functions and copositivity. A set K is written as a vector of
/// constraints g ≥ 0, g ≤ h or g = h (a bare polynomial means g ≥ 0). Certificates are identities checked in exact rational arithmetic; values from
/// the semidefinite solver are labelled numerical.
/// </summary>
internal static partial class PolynomialOptimizationOperations
{
    internal const string MemberName = "semialgebraic-member";
    internal const string SosName = "sos-decide";
    internal const string Hilbert17Name = "hilbert17-certificate";
    internal const string ArchimedeanName = "archimedean-certificate";
    internal const string PsatzName = "positivstellensatz";
    internal const string RelaxName = "lasserre-relaxation";
    internal const string MomentName = "moment-sequence-check";
    internal const string NieName = "finite-convergence-check";
    internal const string SparseName = "sparse-relaxation";
    internal const string RipName = "correlative-sparsity";
    internal const string LyapunovName = "sos-lyapunov";
    internal const string CopositiveName = "copositive-exact";
    internal const string PolyaName = "polya-certificate";
    internal const string ParriloName = "parrilo-level";
    internal const string ClassifyName = "bound-classify";
    internal const string RoundName = "sos-round";
    internal const string LyapunovSamplesName = "lyapunov-samples";
    internal const string ModuleMemberName = "qmodule-member";
    internal const string RelaxSequenceName = "lasserre-sequence";
    internal const string PreorderingMemberName = "preordering-member";

    /// <summary>The most variables a call accepts.</summary>
    internal const int MaximumVariables = 8;

    /// <summary>The largest relaxation order and the largest Pólya or Hilbert exponent a call accepts.</summary>
    internal const int MaximumOrder = 6;
    internal const int MaximumLevel = 60;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (MemberName, "Whether a point lies inside, on the boundary of, or outside K = {g ≥ 0, h = 0}, decided exactly: posetmember(vector(a, b), vector(g1, …), vector(x, y))", (e, _) => Guard(e, MemberName, "posetmember", 3, 3, Member)),
        (SosName, "Whether a polynomial is a sum of squares: an exact decomposition, a proof that none exists, or a point where it is negative: sosdecide(p, vector(x, y))", (e, _) => Guard(e, SosName, "sosdecide", 2, 2, Sos)),
        (Hilbert17Name, "The least k ≤ kmax with (x₁² + … + xₙ²)ᵏ·p a certified sum of squares, which proves p ≥ 0: hilbert17(p, vector(x, y), kmax)", (e, _) => Guard(e, Hilbert17Name, "hilbert17", 3, 3, Hilbert17)),
        (ArchimedeanName, "Whether the quadratic module of K is Archimedean: an exact identity N − Σxᵢ² ∈ M, a ray proving K unbounded, or unknown: archimedean(vector(g1, …), vector(x, y)) with an optional order", (e, _) => Guard(e, ArchimedeanName, "archimedean", 2, 3, Archimedean)),
        (PsatzName, "Positivstellensatz certificates at order t: psatz(vector(g1, …), vector(x, y), t) proves K empty, psatz(p, vector(g1, …), vector(x, y), t) proves p ≥ 0 on K; add preordering to use products of the gⱼ, stengle for p·f = p²ᵏ + g, or vanishing for −p²ᵏ in the preordering (p = 0 on K)", (e, _) => Guard(e, PsatzName, "psatz", 3, 5, Psatz)),
        (ModuleMemberName, "Whether p lies in the quadratic module Mₜ of K, with every Gram block of the certificate: qmodule(p, vector(g1, …), vector(x, y), t)", (e, _) => Guard(e, ModuleMemberName, "qmodule", 4, 4, f => ModuleMember(f, preordering: false))),
        (PreorderingMemberName, "Whether p lies in the preordering Tₜ of K (products of the gⱼ included), with every Gram block of the certificate: preordering(p, vector(g1, …), vector(x, y), t)", (e, _) => Guard(e, PreorderingMemberName, "preordering", 4, 4, f => ModuleMember(f, preordering: true))),
        (RelaxName, "One relaxation of Lasserre's moment–SOS hierarchy for min f on K at order t, with a feasible upper value, minimizer extraction and an exact bound when one is recovered: porelax(f, vector(g1, …), vector(x, y), t)", (e, _) => Guard(e, RelaxName, "porelax", 4, 4, Relax)),
        (RelaxSequenceName, "Lasserre's hierarchy for min f on K at every order from the lowest admissible one up to tmax, with the bound and status per order, a monotonicity check, and a stop at the first order with an exact optimum or a verified extraction: porelaxseq(f, vector(g1, …), vector(x, y), tmax)", (e, _) => Guard(e, RelaxSequenceName, "porelaxseq", 4, 4, RelaxSequence)),
        (MomentName, "Exact checks of a truncated moment sequence listed in graded order: moment-matrix PSD, ranks, leading minors, localizing matrices and whether a representing measure exists: pomoment(vector(y), vector(x, y)) or pomoment(vector(y), vector(x, y), vector(g1, …))", (e, _) => Guard(e, MomentName, "pomoment", 2, 3, Moment)),
        (NieName, "Nie's conditions for finite convergence of the hierarchy at given minimizers (constraint qualification, strict complementarity, second-order sufficiency, Archimedean module): ponie(f, vector(g1, …), vector(x, y), vector(vector(a, b), …))", (e, _) => Guard(e, NieName, "ponie", 4, 4, Nie)),
        (SparseName, "The correlatively sparse relaxation at order t compared with the dense one: posparse(f, vector(g1, …), vector(x1, …), t)", (e, _) => Guard(e, SparseName, "posparse", 4, 4, Sparse)),
        (RipName, "The correlative sparsity graph, a chordal extension, its maximal cliques and the running intersection property: porip(f, vector(g1, …), vector(x1, …))", (e, _) => Guard(e, RipName, "porip", 3, 3, Rip)),
        (LyapunovName, "A sum-of-squares Lyapunov function of the given even degree for x' = f(x) at the origin, maximizing the decrease margin: soslyap(vector(f1, f2), vector(x, y), degree), optionally with homogeneous", (e, _) => Guard(e, LyapunovName, "soslyap", 3, 4, SosLyapunov)),
        (LyapunovSamplesName, "min V and max V' over deterministic sample points on the sphere of the given radius, a numeric check of a Lyapunov function and never a certificate: lyapsamples(vector(f1, f2), vector(x, y), V, radius)", (e, _) => Guard(e, LyapunovSamplesName, "lyapsamples", 4, 4, LyapunovSamples)),
        (CopositiveName, "Whether a symmetric matrix is copositive (xᵀAx ≥ 0 for x ≥ 0), decided exactly with the minimum of xᵀAx on the simplex: copositive(A)", (e, _) => Guard(e, CopositiveName, "copositive", 1, 1, Copositive)),
        (PolyaName, "The least Pólya level r ≤ rmax at which (Σxᵢ)ʳ·xᵀAx has only nonnegative coefficients, which proves copositivity: polya(A, rmax) or polya(q, vector(x, y), rmax) for a form q", (e, _) => Guard(e, PolyaName, "polya", 2, 3, Polya)),
        (ParriloName, "Parrilo's sum-of-squares level r for copositivity, the largest margin λ with (Σxᵢ²)ʳ·(Σ Aᵢⱼxᵢ²xⱼ² − λ(Σxᵢ²)²) a sum of squares: parrilo(A, r)", (e, _) => Guard(e, ParriloName, "parrilo", 2, 2, Parrilo)),
        (ClassifyName, "The status of a lower bound and an upper value: poclassify(lower, numeric|proven, upper, local|numeric|exact), with an optional failed solver flag", (e, _) => Guard(e, ClassifyName, "poclassify", 4, 5, Classify)),
        (RoundName, "An exact rational Gram matrix for a sum-of-squares polynomial, rounded from the numeric solution and checked by exact LDLᵀ: sosround(p, vector(x, y))", (e, _) => Guard(e, RoundName, "sosround", 2, 2, Round)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (PolynomialOptimizationRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- reporting ---------------------------------------------------------------------------------------------------------------------------------

    private static readonly Regex Indexed = new(@"(?<![\p{L}\p{N}_])x(\d+)(?![\p{N}_])", RegexOptions.CultureInvariant);

    /// <summary>The engine numbers variables x1, …, xn; this renames them to the variables the user gave.</summary>
    private static string Rename(string text, IReadOnlyList<string> names)
        => Indexed.Replace(text, m => int.TryParse(m.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var i) && i >= 1 && i <= names.Count ? names[i - 1] : m.Value);

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IReadOnlyList<string>? names, IEnumerable<string?> notes)
    {
        var list = notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)).Select(n => names is null ? n : Rename(n, names)).Distinct(StringComparer.Ordinal);
        return ApproximationOperations.Report(operation, answer, status, list);
    }

    private static ExpressionNode Word(string text) => LiteralExpression.Text(text);

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static ExpressionNode Number(double value) => Ex.Literal(value);

    private static ExpressionNode Value(Rational? exact, double? numeric) => exact is { } r ? Ex.Rat(r) : numeric is { } v ? Number(v) : Word("none");

    /// <summary>Σ wᵢ·mᵢ·rᵢ² as an expression.</summary>
    private static ExpressionNode SumOfSquares(IEnumerable<WeightedSquare> squares, IReadOnlyList<string> names)
    {
        ExpressionNode? sum = null;
        foreach (var s in squares)
        {
            if (s.Weight == Rational.Zero || s.Root.IsZero) continue;
            var square = Ex.Pow(s.Root.ToExpression(names), 2);
            var multiplier = s.Multiplier.ConstantTerm == Rational.One && s.Multiplier.Terms.Count == 1 ? null : s.Multiplier.ToExpression(names);
            var term = multiplier is null ? square : Ex.Mul(multiplier, square);
            if (s.Weight != Rational.One) term = Ex.Mul(Ex.Rat(s.Weight), term);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static string SquaresText(IEnumerable<WeightedSquare> squares, IReadOnlyList<string> names)
    {
        var parts = squares.Where(static s => s.Weight != Rational.Zero && !s.Root.IsZero).Select(s =>
        {
            var weight = s.Weight == Rational.One ? "" : $"{s.Weight}·";
            var multiplier = s.Multiplier.ConstantTerm == Rational.One && s.Multiplier.Terms.Count == 1 ? "" : $"({s.Multiplier.ToText(names)})·";
            return $"{weight}{multiplier}({s.Root.ToText(names)})²";
        }).ToList();
        return parts.Count == 0 ? "0" : string.Join(" + ", parts);
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static ImmutableArray<string> Names(ExpressionNode node)
    {
        var items = node is FunctionExpression { Name: "vector", Arguments: var a } ? a : [node];
        if (items.Length == 0 || items.Any(static i => i is not SymbolExpression))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the variables must be a symbol or a vector of symbols, such as vector(x, y)");
        var names = items.Select(static i => ((SymbolExpression)i).Name).ToImmutableArray();
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "a variable is listed twice");
        if (names.Length > MaximumVariables)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"{names.Length} variables were given; at most {MaximumVariables} are accepted");
        return names;
    }

    private static ExactPolynomial Poly(ExpressionNode node, IReadOnlyList<string> names) => ExactPolynomial.FromExpression(node, names);

    private static ImmutableArray<ExpressionNode> Items(ExpressionNode node)
        => node is FunctionExpression { Name: "vector", Arguments: var a } ? a : [node];

    /// <summary>K from a vector of constraints: g ≥ 0 (bare), a ≥ b, a ≤ b, a = b. Strict inequalities are refused: K is a closed set.</summary>
    private static SemialgebraicSet Set(ExpressionNode node, ImmutableArray<string> names)
    {
        var inequalities = new List<ExactPolynomial>();
        var equations = new List<ExactPolynomial>();
        foreach (var item in Items(node))
        {
            switch (item)
            {
                case BinaryExpression { Operator: ">=" } c: inequalities.Add(Poly(Ex.Sub(c.Left, c.Right), names)); break;
                case BinaryExpression { Operator: "<=" } c: inequalities.Add(Poly(Ex.Sub(c.Right, c.Left), names)); break;
                case BinaryExpression { Operator: "=" or "==" } c: equations.Add(Poly(Ex.Sub(c.Left, c.Right), names)); break;
                case BinaryExpression { Operator: ">" or "<" or "!=" }:
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "strict inequalities are not accepted: K is the closed set {g ≥ 0, h = 0}; write g ≥ 0");
                default: inequalities.Add(Poly(item, names)); break;
            }
        }
        return SemialgebraicSet.Create(names, inequalities, equations);
    }

    private static Rational Exact(ExpressionNode node, string what)
    {
        if (Ex.TryRational(node, out var value)) return value;
        if (node is LiteralExpression { LiteralKind: LiteralKind.Decimal })
            return ExactPolynomial.FromExpression(node, []).ConstantTerm;
        if (NumericalOperations.TryConstant(node, out _))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InexactCoefficient, $"the {what} is not a rational number; write it as a fraction or a typed decimal");
        throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the {what} must be a number");
    }

    private static int Integer(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!Ex.TryRational(node, out var value) || value.Denominator != 1 || value < new Rational(minimum, 1) || value > new Rational(maximum, 1))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the {what} must be a whole number from {minimum} to {maximum}");
        return (int)value.Numerator;
    }

    private static ImmutableArray<Rational> Point(ExpressionNode node, int n, string what)
    {
        var items = Items(node);
        if (items.Length != n)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the {what} needs {n} coordinate(s)");
        return [.. items.Select((item, i) => Exact(item, $"coordinate {i + 1} of the {what}"))];
    }

    private static Rational[,] Symmetric(ExpressionNode node)
    {
        if (node is not MatrixExpression m || m.Rows != m.Columns)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the matrix must be square, written matrix(row(…), …)");
        var a = new Rational[m.Rows, m.Rows];
        for (var i = 0; i < m.Rows; i++) for (var j = 0; j < m.Rows; j++) a[i, j] = Exact(m[i, j], $"entry ({i + 1}, {j + 1})");
        for (var i = 0; i < m.Rows; i++)
            for (var j = i + 1; j < m.Rows; j++)
                if (a[i, j] != a[j, i])
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the matrix is not symmetric: entries ({i + 1}, {j + 1}) and ({j + 1}, {i + 1}) differ");
        return a;
    }

    private static string Join(IEnumerable<Rational> values) => "(" + string.Join(", ", values) + ")";

    private static string Join(IEnumerable<double> values) => "(" + string.Join(", ", values.Select(G)) + ")";

    // ---- posetmember -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Member(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        var items = Items(f.Arguments[0]);
        if (items.Length != names.Length)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the point needs {names.Length} coordinate(s)");
        var notes = new List<string?>(set.Warnings);
        if (items.All(static i => Ex.TryRational(i, out _) || i is LiteralExpression { LiteralKind: LiteralKind.Decimal }))
        {
            var r = set.Member(Point(f.Arguments[0], names.Length, "point"));
            notes.Insert(0, r.Status);
            notes.Add($"g values {Join(r.InequalityValues)}; h values {Join(r.EquationValues)} (exact)");
            var word = r.Status == PolynomialOptimizationCodes.Inside ? "inside" : r.Status == PolynomialOptimizationCodes.Boundary ? "boundary" : "outside";
            return Report(MemberName, Word(word), ApproximationStatus.Exact, names, notes);
        }
        var point = items.Select((item, i) => NumericalOperations.TryConstant(item, out var v) && double.IsFinite(v) ? v
            : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"coordinate {i + 1} of the point must be a finite number")).ToArray();
        var fr = set.MemberFloat(point);
        notes.Insert(0, fr.Status);
        notes.Add($"g values {Join(fr.InequalityValues)}; h values {Join(fr.EquationValues)} (floating point; a value within 1e-9 of zero leaves the verdict undecided)");
        var floatWord = fr.Status == PolynomialOptimizationCodes.Inside ? "inside" : fr.Status == PolynomialOptimizationCodes.Outside ? "outside" : "undecided";
        return Report(MemberName, Word(floatWord), ApproximationStatus.Numerical, names, notes);
    }

    // ---- sosdecide, hilbert17, sosround ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Sos(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var p = Poly(f.Arguments[0], names);
        var d = SosCertificates.Decide(p);
        var notes = new List<string?> { d.Status, d.Detail };
        if (d.Witness is { } w) notes.Add($"p({string.Join(", ", w)}) = {p.Evaluate(w)} < 0");
        if (d.Status == PolynomialOptimizationCodes.SosCertified && d.Outcome is { Certificate: { } certificate } outcome)
        {
            var squares = SosCertificates.Squares(outcome.Program, certificate);
            notes.Add($"p = {SquaresText(squares, names)}, checked coefficient by coefficient in exact arithmetic");
            return Report(SosName, SumOfSquares(squares, names), ApproximationStatus.Exact, names, notes);
        }
        return d.Status switch
        {
            PolynomialOptimizationCodes.SosProvedNotSos or PolynomialOptimizationCodes.NonnegRefutedByDegree or PolynomialOptimizationCodes.NonnegRefutedByWitness
                => Report(SosName, Word("not sos"), ApproximationStatus.Exact, names, notes),
            PolynomialOptimizationCodes.SosNumericFeasible => Report(SosName, Word("numerically sos"), ApproximationStatus.Numerical, names, [.. notes, RationalNote]),
            _ => Report(SosName, Word("undecided"), ApproximationStatus.Unverified, names, notes),
        };
    }

    private static SymbolicResult Hilbert17(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var p = Poly(f.Arguments[0], names);
        var kmax = Integer(f.Arguments[2], "largest exponent kmax", 0, MaximumOrder);
        var r = SosCertificates.Hilbert17(p, kmax);
        var notes = new List<string?> { r.Status, r.Decision.Detail };
        notes.AddRange(r.Attempts);
        if (r.Status == PolynomialOptimizationCodes.Hilbert17Certified && r.K is { } k && r.Decision.Outcome is { Certificate: { } certificate } outcome)
        {
            var squares = SosCertificates.Squares(outcome.Program, certificate);
            notes.Add($"(Σxᵢ²)^{k}·p = {SquaresText(squares, names)}, checked exactly; since Σxᵢ² > 0 away from the origin and p is continuous, p ≥ 0 everywhere");
            return Report(Hilbert17Name, Ex.Int(k), ApproximationStatus.Exact, names, notes);
        }
        return Report(Hilbert17Name, Word("not found"), ApproximationStatus.Exact, names, notes);
    }

    /// <summary>Attached whenever the solver found a numeric certificate but no exact rational one was recovered.</summary>
    private const string RationalNote = PolynomialOptimizationCodes.RationalMayNotExist + ": the semidefinite solver found a numeric certificate, but rounding did not recover a rational one; a real certificate may exist with no rational Gram matrix, and whether one exists over the rationals is not decided here";

    private static SymbolicResult Round(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var p = Poly(f.Arguments[0], names);
        var d = SosCertificates.Decide(p);
        var notes = new List<string?> { d.Status, d.Detail };
        if (d.Outcome is not { Certificate: { } certificate } outcome)
        {
            if (d.Status == PolynomialOptimizationCodes.SosNumericFeasible) notes.Add(RationalNote);
            return Report(RoundName, Word("none"), d.Status is PolynomialOptimizationCodes.SosUndecided or PolynomialOptimizationCodes.SosNumericFeasible ? ApproximationStatus.Unverified : ApproximationStatus.Exact, names, notes);
        }
        var gram = certificate.Grams[0][0];
        var block = outcome.Program.Identities[0].Blocks[0];
        var size = gram.GetLength(0);
        var entries = new List<ExpressionNode>();
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) entries.Add(Ex.Rat(gram[i, j]));
        notes.Add(block.Face is null
            ? $"Q is indexed by the monomials {string.Join(", ", block.Basis.Select(SosCertificates.MonomialText))}; p = mᵀQm"
            : $"Q is written in a face basis of the monomials {string.Join(", ", block.Basis.Select(SosCertificates.MonomialText))} chosen to vanish at the zeros of p");
        var ldl = certificate.Ldl[0][0];
        notes.Add($"exact LDLᵀ pivots ({string.Join(", ", ldl.Pivots)}): Q is {ldl.Verdict}; rounding route: {certificate.Rounding}");
        notes.Add($"p = {SquaresText(SosCertificates.Squares(outcome.Program, certificate), names)}");
        return Report(RoundName, new MatrixExpression(size, size, entries), ApproximationStatus.Exact, names, notes);
    }

    // ---- archimedean, psatz ------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Archimedean(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var set = Set(f.Arguments[0], names);
        var order = f.Arguments.Length == 3 ? Integer(f.Arguments[2], "order", 1, MaximumOrder) : 2;
        var r = QuadraticModules.Archimedean(set, order);
        var notes = new List<string?> { r.Status, r.Detail };
        notes.AddRange(set.Warnings);
        if (r.Status == PolynomialOptimizationCodes.ArchimedeanCertified && r.N is { } n)
        {
            if (r.Identity is { } identity) notes.Add($"{n} − Σxᵢ² = {SquaresText(identity.Terms, names)}");
            return Report(ArchimedeanName, Ex.Rat(n), ApproximationStatus.Exact, names, notes);
        }
        if (r.Status == PolynomialOptimizationCodes.ArchimedeanRefuted)
        {
            if (r.Ray is { } ray) notes.Add($"every gⱼ stays ≥ 0 along the ray s·{Join(ray)}, s → ∞, so K is unbounded and no N − Σxᵢ² can lie in the module");
            return Report(ArchimedeanName, Word("not archimedean"), ApproximationStatus.Exact, names, notes);
        }
        if (r.NumericN is { } numeric) notes.Add($"numeric N ≈ {G(numeric)}, with no exact identity");
        return Report(ArchimedeanName, Word("unknown"), ApproximationStatus.Unverified, names, notes);
    }

    private static SymbolicResult Psatz(FunctionExpression f)
    {
        var args = f.Arguments;
        var form = args[^1] is SymbolExpression { Name: "preordering" or "stengle" or "vanishing" } option ? option.Name : null;
        var preordering = form is not null;
        var count = args.Length - (preordering ? 1 : 0);
        if (count is not (3 or 4))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "write psatz(gens, vars, t) or psatz(p, gens, vars, t), optionally followed by preordering, stengle or vanishing");
        if (form is "stengle" or "vanishing" && count != 4)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the {form} form needs a polynomial: psatz(p, gens, vars, t, {form})");
        var offset = count == 4 ? 1 : 0;
        var names = Names(args[offset + 1]);
        var set = Set(args[offset], names);
        var order = Integer(args[offset + 2], "order", 1, MaximumOrder);
        if (form is "stengle" or "vanishing") return StengleForm(Poly(args[0], names), set, names, order, form == "vanishing");
        var r = count == 4 ? QuadraticModules.Positive(Poly(args[0], names), set, order, preordering) : QuadraticModules.Infeasible(set, order, preordering);
        var notes = new List<string?> { r.Status, r.Detail };
        notes.AddRange(r.Notes);
        notes.AddRange(set.Warnings);
        if (r.NumericBound is { } b) notes.Add($"numeric Putinar bound: p ≥ {G(b)} on K at order {order}");
        if (r.Identity is { } identity)
        {
            notes.Add($"{(count == 4 ? "p" : "−1")} = {SquaresText(identity.Terms, names)}, checked exactly");
            if (count == 3 && set.EmptyByConstant) return Report(PsatzName, Word("K is empty"), ApproximationStatus.Exact, names, notes);
            return Report(PsatzName, SumOfSquares(identity.Terms, names), ApproximationStatus.Exact, names, notes);
        }
        if (r.Status == PolynomialOptimizationCodes.PsatzInfeasible)
            return Report(PsatzName, Word("K is empty"), ApproximationStatus.Exact, names, notes);
        return r.Status == PolynomialOptimizationCodes.PsatzNumeric
            ? Report(PsatzName, Word("numeric only"), ApproximationStatus.Numerical, names, [.. notes, RationalNote])
            : Report(PsatzName, Word("none at this order"), ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult StengleForm(ExactPolynomial p, SemialgebraicSet set, ImmutableArray<string> names, int order, bool vanishing)
    {
        var r = vanishing ? QuadraticModules.Vanishing(p, set, order) : QuadraticModules.Stengle(p, set, order);
        var notes = new List<string?> { r.Status, r.Detail };
        notes.AddRange(r.Notes);
        notes.AddRange(set.Warnings);
        if (r.Identity is { } identity)
        {
            var power = p.Degree > 0 ? identity.Target.Degree / p.Degree : 1;
            var left = set.EmptyByConstant || p.IsZero ? identity.Target.ToText(names) : $"{(vanishing ? "−" : "")}({p.ToText(names)})^{power}";
            notes.Add($"{left} = {SquaresText(identity.Terms, names)}, checked exactly");
            return Report(PsatzName, SumOfSquares(identity.Terms, names), ApproximationStatus.Exact, names, notes);
        }
        var numeric = r.Status is PolynomialOptimizationCodes.PsatzNumeric or PolynomialOptimizationCodes.MemberNumeric;
        return numeric
            ? Report(PsatzName, Word("numeric only"), ApproximationStatus.Numerical, names, [.. notes, RationalNote])
            : Report(PsatzName, Word("none at this order"), ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult ModuleMember(FunctionExpression f, bool preordering)
    {
        var operation = preordering ? PreorderingMemberName : ModuleMemberName;
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        var p = Poly(f.Arguments[0], names);
        var order = Integer(f.Arguments[3], "order", 1, MaximumOrder);
        var r = QuadraticModules.Member(p, set, order, preordering);
        var notes = new List<string?> { r.Status, r.Detail };
        notes.AddRange(set.Warnings);
        foreach (var b in r.Blocks)
        {
            var basis = string.Join(", ", b.Basis.Select(SosCertificates.MonomialText));
            var gram = b.Gram is not { } q ? "" : b.FaceBasis
                ? $"; exact Gram matrix of side {q.GetLength(0)} in a face basis chosen to vanish at the zeros of p"
                : $"; exact Gram matrix {GramText(q)}";
            notes.Add($"block for the multiplier {b.Multiplier.ToText(names)}: basis ({basis}){gram}");
        }
        if (r.Identity is { } identity)
        {
            notes.Add($"p = {SquaresText(identity.Terms, names)}, checked exactly");
            return Report(operation, SumOfSquares(identity.Terms, names), ApproximationStatus.Exact, names, notes);
        }
        return r.Status == PolynomialOptimizationCodes.MemberNumeric
            ? Report(operation, Word("numeric only"), ApproximationStatus.Numerical, names, [.. notes, RationalNote])
            : Report(operation, Word("not found at this order"), ApproximationStatus.Exact, names, notes);
    }

    private static string GramText(Rational[,] q)
        => "[" + string.Join("; ", Enumerable.Range(0, q.GetLength(0)).Select(i => string.Join(", ", Enumerable.Range(0, q.GetLength(1)).Select(j => q[i, j])))) + "]";

    // ---- porelax, ponie, pomoment ------------------------------------------------------------------------------------------------------------------

    /// <summary>The answer on a set that is empty by a constant generator: the minimum over the empty set is +∞ and nothing further is computed.</summary>
    private static SymbolicResult EmptySet(string operation, SemialgebraicSet set, ImmutableArray<string> names)
        => Report(operation, Word("K is empty"), ApproximationStatus.Exact, names,
            [set.EmptyNote, "the infimum of f over the empty set is +∞, so there is no bound to compute and no minimizer", .. set.Warnings]);

    private static SymbolicResult Relax(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        if (set.EmptyByConstant) return EmptySet(RelaxName, set, names);
        var objective = Poly(f.Arguments[0], names);
        var order = Integer(f.Arguments[3], "order", 1, MaximumOrder);
        var archimedean = set.Inequalities.Length + set.Equations.Length > 0 && QuadraticModules.Archimedean(set, 2).Status == PolynomialOptimizationCodes.ArchimedeanCertified;
        var r = MomentHierarchy.Relax(objective, set, order, archimedean);
        var notes = new List<string?> { r.Status, r.Detail, r.Convergence };
        notes.AddRange(set.Warnings);
        if (r.UpperValue is { } upper)
            notes.Add($"upper value {G(upper)} ({r.UpperKind}){(r.ExactUpperPoint is { } xp ? $" at the exact point {Join(xp)}" : r.UpperPoint is { } p ? $" at {Join(p)}" : "")}");
        if (r.Flatness is { } flat) notes.Add(FlatnessNote(flat));
        if (r.Extraction is { } extraction)
        {
            notes.Add($"{extraction.Status}: {extraction.Detail}");
            foreach (var atom in extraction.Atoms)
                notes.Add($"minimizer {(atom.Exact is { } e ? Join(e) : Join(atom.Point))} with weight {G(atom.Weight)}");
        }
        if (!r.SolverConverged)
            return Report(RelaxName, Word("no bound"), ApproximationStatus.Unverified, names, notes);
        if (r.ProvenBound is { } proven)
        {
            notes.Add($"numeric relaxation value {G(r.LowerBound)}; the exact bound {proven} is certified by an identity f − ({proven}) ∈ M at order {order}");
            return Report(RelaxName, Ex.Rat(proven), ApproximationStatus.Exact, names, notes);
        }
        return Report(RelaxName, Number(r.LowerBound), ApproximationStatus.Numerical, names, notes);
    }

    private static string FlatnessNote(FlatnessReport flat)
        => $"moment ranks ({string.Join(", ", flat.Ranks)}) at the absolute eigenvalue threshold {flat.Threshold:G2}, flat: {(flat.Flat ? "yes" : "no")}; eigenvalue gaps at the cut ({string.Join(", ", flat.Gaps.Select(static g => double.IsPositiveInfinity(g) ? "∞" : G(g)))}), decisive when at least 10³";

    private static SymbolicResult RelaxSequence(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        if (set.EmptyByConstant) return EmptySet(RelaxSequenceName, set, names);
        var objective = Poly(f.Arguments[0], names);
        var top = Integer(f.Arguments[3], "largest order", 1, MaximumOrder);
        var lowest = MomentHierarchy.MinimumOrder(objective, set);
        if (top < lowest)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the largest order must be at least {lowest}, the lowest admissible order for this objective and set");
        var archimedean = set.Inequalities.Length + set.Equations.Length > 0 && QuadraticModules.Archimedean(set, 2).Status == PolynomialOptimizationCodes.ArchimedeanCertified;
        var notes = new List<string?>();
        var answers = new List<ExpressionNode>();
        var bounds = new List<(int Order, double Value)>();
        string? stop = null;
        var convergence = archimedean ? PolynomialOptimizationCodes.ConvergenceAsymptotic : PolynomialOptimizationCodes.ConvergenceNotEstablished;
        var exact = true;
        for (var t = lowest; t <= top; t++)
        {
            var r = MomentHierarchy.Relax(objective, set, t, archimedean);
            var value = !r.SolverConverged ? "no bound" : r.ProvenBound is { } pb ? $"{pb} (exact)" : G(r.LowerBound);
            notes.Add($"t = {t}: {value}; {r.Status}{(r.Flatness is { } flat ? $"; ranks ({string.Join(", ", flat.Ranks)})" : "")}{(r.Extraction is { } e ? $"; {e.Status}" : "")}");
            if (!r.SolverConverged) { answers.Add(Word("no bound")); exact = false; continue; }
            if (r.ProvenBound is { } proven) answers.Add(Ex.Rat(proven));
            else { answers.Add(Number(r.LowerBound)); exact = false; }
            bounds.Add((t, r.ProvenBound?.ToDouble() ?? r.LowerBound));
            if (r.Status == PolynomialOptimizationCodes.OptimalProven)
            {
                stop = $"stopped at t = {t}: the exact bound equals an exact feasible value, so the minimum is proven and higher orders cannot change it";
                break;
            }
            if (r.Extraction?.Status == PolynomialOptimizationCodes.ExtractVerified)
            {
                stop = $"stopped at t = {t}: the moment matrix is flat and the extracted minimizers are verified, so the relaxation is exact at this order (flat extension theorem, Curto–Fialkow; Lasserre)";
                break;
            }
        }
        notes.Insert(0, convergence);
        notes.Insert(1, stop ?? $"no order up to {top} reached a proven optimum or a verified flat extraction; the last bound is a lower bound only");
        for (var i = 1; i < bounds.Count; i++)
        {
            var (t0, b0) = bounds[i - 1];
            var (t1, b1) = bounds[i];
            if (b1 < b0 - MomentHierarchy.Tolerance * Math.Max(1, Math.Abs(b0)))
                notes.Add($"monotonicity violated: the bound at t = {t1} ({G(b1)}) is below the bound at t = {t0} ({G(b0)}); the hierarchy is nondecreasing in exact arithmetic, so this is solver error and the lower value is not a sharper bound");
        }
        if (!notes.Any(static n => n is not null && n.StartsWith("monotonicity violated", StringComparison.Ordinal)) && bounds.Count > 1)
            notes.Add($"the bounds are nondecreasing within the tolerance {MomentHierarchy.Tolerance:G2}, as the hierarchy requires");
        notes.AddRange(set.Warnings);
        return Report(RelaxSequenceName, new FunctionExpression("vector", [.. answers]), exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical, names, notes);
    }

    private static SymbolicResult Nie(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        if (set.EmptyByConstant) return EmptySet(NieName, set, names);
        var objective = Poly(f.Arguments[0], names);
        var items = Items(f.Arguments[3]);
        var points = new List<ImmutableArray<Rational>>();
        if (f.Arguments[3] is MatrixExpression m)
            for (var i = 0; i < m.Rows; i++)
                points.Add(Point(new FunctionExpression("vector", [.. Enumerable.Range(0, m.Columns).Select(j => m[i, j])]), names.Length, $"point {i + 1}"));
        else if (items.All(static i => i is FunctionExpression { Name: "vector" }))
            points.AddRange(items.Select((item, i) => Point(item, names.Length, $"point {i + 1}")));
        else points.Add(Point(f.Arguments[3], names.Length, "point"));
        var r = NieConditions.Check(objective, set, points);
        var notes = new List<string?> { r.Status, r.Detail, r.ArchimedeanStatus };
        foreach (var c in r.Points)
            notes.Add($"at {Join(c.Point)}: f = {c.Value}; {c.Detail}");
        var holds = r.Status == PolynomialOptimizationCodes.FiniteHolds;
        return Report(NieName, Word(holds ? "finite convergence" : "not claimed"), holds ? ApproximationStatus.Conditional : ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult Moment(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var items = Items(f.Arguments[0]);
        var generators = f.Arguments.Length == 3 ? Set(f.Arguments[2], names) : SemialgebraicSet.Create(names, [], []);
        var irrational = items.Any(static item => !Ex.TryRational(item, out _) && item is not LiteralExpression { LiteralKind: LiteralKind.Decimal } && NumericalOperations.TryConstant(item, out _));
        if (irrational)
        {
            var values = items.Select((item, i) => NumericalOperations.TryConstant(item, out var v) ? v
                : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"moment {i + 1} must be a number")).ToList();
            var numeric = MomentChecks.CheckNumeric(names.Length, values, QuadraticModules.Generators(generators, preordering: false));
            var floatNotes = new List<string?> { numeric.Status, numeric.Detail, "a moment is irrational, so the checks run in floating point with a reported eigenvalue gap; no verdict here is exact" };
            floatNotes.Add($"eigenvalues of Mₜ range from {G(numeric.SmallestEigenvalue)} to {G(numeric.LargestEigenvalue)}");
            foreach (var (g, smallest) in numeric.Localizing) floatNotes.Add($"smallest eigenvalue of the localizing matrix of {g.ToText(names)}: {G(smallest)}");
            return Report(MomentName, Word(numeric.Word), ApproximationStatus.Numerical, names, floatNotes);
        }
        var moments = items.Select((item, i) => Exact(item, $"moment {i + 1}")).ToList();
        var r = MomentChecks.Check(names.Length, moments, QuadraticModules.Generators(generators, preordering: false));
        var notes = new List<string?> { r.MeasureStatus, r.PsdStatus, r.Detail };
        notes.Add($"Mₜ for t = {r.Order} is {r.Verdict}; ranks of the leading Mₛ, s = 0…{r.Order}: ({string.Join(", ", r.Ranks)})");
        notes.Add($"leading principal minors: {string.Join(", ", r.LeadingMinors)}");
        foreach (var l in r.Localizing) notes.Add($"localizing matrix of {l.Generator}: {l.Detail}");
        var word = r.MeasureStatus == PolynomialOptimizationCodes.MomentPsd ? "measure exists"
            : r.MeasureStatus == PolynomialOptimizationCodes.MomentMeasureUnknown ? "undecided" : "no measure";
        return Report(MomentName, Word(word), ApproximationStatus.Exact, names, notes);
    }

    // ---- posparse, porip ---------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Sparse(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        if (set.EmptyByConstant) return EmptySet(SparseName, set, names);
        var objective = Poly(f.Arguments[0], names);
        var order = Integer(f.Arguments[3], "order", 1, MaximumOrder);
        var r = Sparsity.Relax(objective, set, order);
        var notes = new List<string?> { r.Status, r.Detail };
        notes.Add($"cliques {string.Join(" ", r.Structure.Cliques.Select(c => "{" + string.Join(", ", c.Select(i => names[i])) + "}"))}; sparse Gram blocks ({string.Join(", ", r.SparseBlockSizes)}) against one dense block of side {r.DenseBlockSize}");
        if (r.Dense is { } dense) notes.Add($"dense bound {G(dense)}{(r.DenseExact is { } de ? $", exact {de}" : "")}");
        if (r.Local is { } local) notes.Add($"local search value {G(local)} (an upper value, not a certificate)");
        if (r.SparseExact is { } exact)
        {
            notes.Add($"numeric sparse bound {G(r.Sparse ?? double.NaN)}; the exact bound {exact} is certified by a sparse identity");
            return Report(SparseName, Ex.Rat(exact), ApproximationStatus.Exact, names, notes);
        }
        return r.Sparse is { } s
            ? Report(SparseName, Number(s), ApproximationStatus.Numerical, names, notes)
            : Report(SparseName, Word("no bound"), ApproximationStatus.Unverified, names, notes);
    }

    private static SymbolicResult Rip(FunctionExpression f)
    {
        var names = Names(f.Arguments[2]);
        var set = Set(f.Arguments[1], names);
        var objective = Poly(f.Arguments[0], names);
        var s = Sparsity.Structure(objective, QuadraticModules.Generators(set, preordering: false));
        string Pair((int, int) e) => $"{names[e.Item1]}–{names[e.Item2]}";
        var notes = new List<string?>
        {
            s.RunningIntersection ? PolynomialOptimizationCodes.SparseOk : PolynomialOptimizationCodes.SparseNoRip,
            $"edges: {(s.Edges.IsEmpty ? "none" : string.Join(", ", s.Edges.Select(Pair)))}",
            $"fill-in of the greedy minimum-degree chordal extension (not a minimum fill-in): {(s.Fill.IsEmpty ? "none" : string.Join(", ", s.Fill.Select(Pair)))}",
            s.RunningIntersection && s.Order is { } order
                ? $"running intersection property holds for the clique order ({string.Join(", ", order.Select(i => i + 1))})"
                : "no ordering of the cliques has the running intersection property",
        };
        var answer = new FunctionExpression("vector", [.. s.Cliques.Select(c => (ExpressionNode)new FunctionExpression("vector", [.. c.Select(i => Ex.Sym(names[i]))]))]);
        return Report(RipName, answer, ApproximationStatus.Exact, names, notes);
    }

    // ---- soslyap -----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult SosLyapunov(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var field = Items(f.Arguments[0]).Select(item => Poly(item, names)).ToImmutableArray();
        if (field.Length != names.Length)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the field has {field.Length} component(s) for {names.Length} variable(s)");
        var degree = Integer(f.Arguments[2], "degree of V", 2, 8);
        var homogeneous = false;
        if (f.Arguments.Length == 4)
        {
            homogeneous = f.Arguments[3] switch
            {
                SymbolExpression { Name: "homogeneous" } => true,
                SymbolExpression { Name: "mixed" } => false,
                _ => throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the fourth argument is homogeneous or mixed"),
            };
        }
        var r = Lyapunov.Search(field, degree, homogeneous);
        var notes = new List<string?> { r.Status, r.Detail };
        if (r.ExactV is { } v)
        {
            notes.Add($"V = {v.ToText(names)}; V' = {Lyapunov.Derivative(v, field).ToText(names)}");
            return Report(LyapunovName, v.ToExpression(names), ApproximationStatus.Exact, names, notes);
        }
        if (r.Status == PolynomialOptimizationCodes.LyapunovNumeric)
        {
            ExpressionNode? sum = null;
            for (var i = 0; i < r.Monomials.Length; i++)
            {
                if (Math.Abs(r.Coefficients[i]) < 1e-12) continue;
                var term = Ex.Mul(Number(r.Coefficients[i]), ExactPolynomial.Term(r.Monomials[i], Rational.One).ToExpression(names));
                sum = sum is null ? term : Ex.Add(sum, term);
            }
            return Report(LyapunovName, sum ?? Ex.Int(0), ApproximationStatus.Numerical, names, notes);
        }
        if (r.Status == PolynomialOptimizationCodes.LyapunovMarginSmall)
            return Report(LyapunovName, Word("margin too small"), ApproximationStatus.Numerical, names, notes);
        return Report(LyapunovName, Word(r.Status == PolynomialOptimizationCodes.NotConverged ? "no value" : "none found"),
            r.Status == PolynomialOptimizationCodes.NotConverged ? ApproximationStatus.Unverified : ApproximationStatus.Numerical, names, notes);
    }

    private static SymbolicResult LyapunovSamples(FunctionExpression f)
    {
        var names = Names(f.Arguments[1]);
        var field = Items(f.Arguments[0]).Select(item => Poly(item, names)).ToImmutableArray();
        if (field.Length != names.Length)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the field has {field.Length} component(s) for {names.Length} variable(s)");
        var v = Poly(f.Arguments[2], names);
        var radius = NumericalOperations.TryConstant(f.Arguments[3], out var r) && double.IsFinite(r) && r > 0 ? r
            : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the radius must be a positive finite number");
        var s = Lyapunov.Samples(v, field, radius);
        var notes = new List<string?>
        {
            $"min V = {G(s.MinV)} at {Join(s.MinPoint)}; max V' = {G(s.MaxDerivative)} at {Join(s.MaxPoint)}, over {s.Count} deterministic points on the sphere of radius {G(radius)}",
            $"V' = {Lyapunov.Derivative(v, field).ToText(names)}",
            s.MinV > 0 && s.MaxDerivative < 0
                ? "on these samples V > 0 and V' < 0, which agrees with V being a Lyapunov function on this sphere; samples are never a certificate"
                : "on these samples V ≤ 0 or V' ≥ 0 somewhere, so V is not a strict Lyapunov function on this sphere: the sample point is a counterexample",
            "The answer is (min V, max V').",
        };
        return Report(LyapunovSamplesName, new FunctionExpression("vector", [Number(s.MinV), Number(s.MaxDerivative)]), ApproximationStatus.Numerical, names, notes);
    }

    // ---- copositive, polya, parrilo ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Copositive(FunctionExpression f)
    {
        var a = Symmetric(f.Arguments[0]);
        var r = Copositivity.Exact(a);
        var notes = new List<string?> { r.Status, r.Detail, $"min of xᵀAx on the simplex is {r.Minimum} at {Join(r.Argmin)}; {r.Supports} supports checked, {r.SingularSupports} singular; A is {r.Psd}" };
        var answer = r.Status == PolynomialOptimizationCodes.CopositiveYes ? LiteralExpression.Boolean(true)
            : r.Status == PolynomialOptimizationCodes.CopositiveNo ? LiteralExpression.Boolean(false) : Word("undecided");
        return Report(CopositiveName, answer, r.Status == PolynomialOptimizationCodes.CopositiveConditional ? ApproximationStatus.Conditional : ApproximationStatus.Exact, null, notes);
    }

    private static SymbolicResult Polya(FunctionExpression f)
    {
        PolyaResult r;
        ImmutableArray<string>? names = null;
        if (f.Arguments.Length == 2)
            r = Copositivity.Polya(Symmetric(f.Arguments[0]), Integer(f.Arguments[1], "largest level rmax", 0, MaximumLevel));
        else
        {
            names = Names(f.Arguments[1]);
            r = Copositivity.PolyaForm(Poly(f.Arguments[0], names), Integer(f.Arguments[2], "largest level rmax", 0, MaximumLevel));
        }
        var notes = new List<string?> { r.Status, r.Detail, $"{r.Checked} level(s) checked" };
        return Report(PolyaName, r.Level is { } level ? Ex.Int(level) : Word("none"), ApproximationStatus.Exact, names, notes);
    }

    private static SymbolicResult Parrilo(FunctionExpression f)
    {
        var a = Symmetric(f.Arguments[0]);
        var r = Copositivity.Parrilo(a, Integer(f.Arguments[1], "level r", 0, 4));
        var notes = new List<string?> { r.Status, r.Detail, $"Gram side {r.GramSize}" };
        if (r.Lambda is { } l) notes.Add($"numeric margin λ = {G(l)}");
        if (r.ExactLambda is { } exact) return Report(ParriloName, Ex.Rat(exact), ApproximationStatus.Exact, null, notes);
        return r.Lambda is { } lambda
            ? Report(ParriloName, Number(lambda), ApproximationStatus.Numerical, null, notes)
            : Report(ParriloName, Word("no value"), ApproximationStatus.Unverified, null, notes);
    }

    // ---- poclassify --------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Classify(FunctionExpression f)
    {
        var args = f.Arguments;
        var lowerKind = args[1] switch
        {
            SymbolExpression { Name: "numeric" } => LowerKind.NumericHierarchy,
            SymbolExpression { Name: "proven" } => LowerKind.Proven,
            SymbolExpression { Name: "none" } => LowerKind.None,
            _ => throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the lower bound kind is numeric, proven or none"),
        };
        var upperKind = args[3] switch
        {
            SymbolExpression { Name: "local" } => UpperKind.LocalHeuristic,
            SymbolExpression { Name: "numeric" } => UpperKind.NumericFeasible,
            SymbolExpression { Name: "exact" } => UpperKind.ExactFeasible,
            SymbolExpression { Name: "none" } => UpperKind.None,
            _ => throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the upper value kind is local, numeric, exact or none"),
        };
        var solverOk = true;
        if (args.Length == 5)
            solverOk = args[4] is SymbolExpression { Name: "failed" } ? false
                : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the fifth argument, when given, is failed");
        Rational? exactLower = null;
        double lower = double.NaN;
        if (lowerKind != LowerKind.None)
        {
            if (lowerKind == LowerKind.Proven) { exactLower = Exact(args[0], "lower bound"); lower = exactLower.Value.ToDouble(); }
            else lower = NumericalOperations.TryConstant(args[0], out var v) && double.IsFinite(v) ? v
                : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the lower bound must be a finite number");
        }
        Rational? exactUpper = null;
        double? upper = null;
        if (upperKind != UpperKind.None)
        {
            if (upperKind == UpperKind.ExactFeasible) { exactUpper = Exact(args[2], "upper value"); upper = exactUpper.Value.ToDouble(); }
            else upper = NumericalOperations.TryConstant(args[2], out var v) && double.IsFinite(v) ? v
                : throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the upper value must be a finite number");
        }
        var status = MomentHierarchy.Classify(lowerKind, lower, exactLower, solverOk, upper, exactUpper, upperKind, MomentHierarchy.Tolerance);
        var notes = new List<string?>
        {
            status,
            $"lower {(lowerKind == LowerKind.None ? "none" : exactLower?.ToString() ?? G(lower))} ({lowerKind}), upper {(upper is null ? "none" : exactUpper?.ToString() ?? G(upper.Value))} ({upperKind}), solver {(solverOk ? "converged" : "failed")}, tolerance {G(MomentHierarchy.Tolerance)}",
        };
        return Report(ClassifyName, Word(status), ApproximationStatus.Exact, null, notes);
    }
}
