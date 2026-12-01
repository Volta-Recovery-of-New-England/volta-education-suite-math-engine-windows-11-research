using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Convex;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Conic;

/// <summary>
/// A problem to rewrite in conic form: minimize a convex objective, or maximize a concave one, over a declared domain and a list of constraints. The
/// domain is read by <see cref="ConvexDomainParser"/> and must have an interior, because the composition rules read signs from it. The constraints may
/// cut out a set with no interior: each is an affine equality, or an inequality whose one side minus the other has a composition derivation of the
/// right curvature on the domain.
/// </summary>
internal sealed record DcpProblem(
    ExpressionNode Objective, bool Maximize, ImmutableArray<string> Variables,
    ImmutableArray<ExpressionNode> Domain, ImmutableArray<ExpressionNode> Constraints);

/// <summary>An epigraph or hypograph variable added by the canonicalizer, with the value that makes its cone constraint tight.</summary>
internal sealed record DcpAuxiliary(string Name, string Text, ExpressionNode Tight);

/// <summary>
/// A disciplined convex problem rewritten as a conic program in standard form. The free block holds the original variables and then the auxiliary
/// variables; every cone coordinate is a separate column tied by a row to an affine form in the free columns, and every inequality has a slack in the
/// final nonnegative block. At a point where each auxiliary variable takes its tight value the conic objective equals the original objective, and at any
/// feasible conic point it is at least the original value, so the two programs have the same optimal value. A strict inequality of the domain or of a
/// constraint is replaced by its closure (<see cref="ClosedStrict"/>). Then the conic optimum is the infimum of the original problem only when the original
/// problem has a feasible point: x² &lt; 0 has none, but its closure x² ≤ 0 holds at x = 0.
/// </summary>
internal sealed class DcpConicForm
{
    private readonly ImmutableArray<(int Column, Lin Form)> _ties;
    private readonly int _freeCount;
    private readonly Func<IReadOnlyList<Rational>, string?> _violation;
    private readonly ExpressionNode _objective;
    private readonly ImmutableArray<string> _symbols;

    internal DcpConicForm(
        ConicModel model, ImmutableArray<string> steps, Rational scale, Rational offset, ImmutableArray<string> variables,
        ImmutableArray<DcpAuxiliary> auxiliaries, ImmutableArray<string> columns, ImmutableArray<string> rows, ImmutableArray<string> certificates,
        AmpStatus status, ImmutableArray<(int Column, Lin Form)> ties, ImmutableArray<string> symbols, ExpressionNode objective,
        Func<IReadOnlyList<Rational>, string?> violation, bool closedStrict)
    {
        ClosedStrict = closedStrict;
        Model = model; Steps = steps; Scale = scale; Offset = offset; Variables = variables; Auxiliaries = auxiliaries;
        Columns = columns; Rows = rows; Certificates = certificates; Status = status;
        _ties = ties; _freeCount = variables.Length + auxiliaries.Length; _symbols = symbols; _objective = objective; _violation = violation;
    }

    internal ConicModel Model { get; }
    internal ImmutableArray<string> Steps { get; }
    internal Rational Scale { get; }
    internal Rational Offset { get; }
    internal ImmutableArray<string> Variables { get; }
    internal ImmutableArray<DcpAuxiliary> Auxiliaries { get; }

    /// <summary>A label for each column of the model, in order.</summary>
    internal ImmutableArray<string> Columns { get; }

    /// <summary>A label for each row of the model, in order.</summary>
    internal ImmutableArray<string> Rows { get; }

    /// <summary>The composition certificates of the objective and of each nonlinear constraint, each replayed before it was used.</summary>
    internal ImmutableArray<string> Certificates { get; }

    /// <summary>True when a strict inequality was replaced by its closure, so the optimal values agree only if the original problem is feasible.</summary>
    internal bool ClosedStrict { get; }

    /// <summary>The weakest status of the derivations, which can be certified rather than exact when a sign was proven from an enclosure.</summary>
    internal AmpStatus Status { get; }

    /// <summary>The original value of a conic objective value.</summary>
    internal Rational OriginalValue(Rational conic) => Scale * conic + Offset;

    /// <summary>The conic point with these values in the free columns (original variables, then auxiliary variables). Feasibility is not checked.</summary>
    internal ImmutableArray<Rational> Assemble(IReadOnlyList<Rational> free)
    {
        var v = new Rational[Model.Variables];
        Array.Fill(v, Rational.Zero);
        for (var j = 0; j < _freeCount; j++) v[j] = free[j];
        foreach (var (column, form) in _ties) v[column] = form.At(free);
        return [.. v];
    }

    /// <summary>
    /// Lifts a point of the original problem: each auxiliary variable takes its tight value, or the value given for its name, and the cone columns
    /// follow. A tight value that is not rational, such as e at x = 1, has no exact lift; the reason names the variable, and a rational bound can be given
    /// for it instead. The lifted point is checked against the conic program before it is returned.
    /// </summary>
    internal (ImmutableArray<Rational>? Point, string? Why) TryLift(IReadOnlyList<Rational> x, IReadOnlyDictionary<string, Rational>? values = null)
    {
        if (x.Count != Variables.Length) return (null, $"x has {x.Count} entries, but the problem has {Variables.Length} variables");
        if (Violation(x) is { } violation) return (null, violation);
        var free = new List<Rational>(x);
        for (var k = 0; k < Auxiliaries.Length; k++)
        {
            var auxiliary = Auxiliaries[k];
            if (values is not null && values.TryGetValue(auxiliary.Name, out var given)) { free.Add(given); continue; }
            var value = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(auxiliary.Tight, [.. _symbols.Take(free.Count)], [.. free.Select(Ex.Rat)]));
            if (!TryExact(value, out var exact))
                return (null, $"the tight value of {auxiliary.Name} ({auxiliary.Text}) is {VariationalAlgebra.Text(value)}, which is not rational; give a rational bound for {auxiliary.Name}");
            free.Add(exact);
        }
        var point = Assemble(free);
        var check = ConicDuality.CheckPrimal(Model, point);
        return check.Feasible == true ? (point, null) : (null, check.Detail);
    }

    /// <summary>A rational value, reading max and min of rational arguments, which the simplifier leaves as they are.</summary>
    private static bool TryExact(ExpressionNode value, out Rational exact)
    {
        if (Ex.TryRational(value, out exact)) return true;
        if (value is FunctionExpression { Name: "max" or "min" } call && call.Arguments.Any())
        {
            var values = new List<Rational>();
            foreach (var argument in call.Arguments)
            {
                if (!TryExact(VariationalAlgebra.Simplify(argument), out var v)) return false;
                values.Add(v);
            }
            exact = call.Name == "max" ? values.Max() : values.Min();
            return true;
        }
        return false;
    }

    /// <summary>The original variables of a conic point.</summary>
    internal ImmutableArray<Rational> MapBack(IReadOnlyList<Rational> v) => [.. v.Take(Variables.Length)];

    /// <summary>Why a point violates the original domain or constraints, including strict inequalities, or null when it satisfies them.</summary>
    internal string? Violation(IReadOnlyList<Rational> x) => _violation(x);

    /// <summary>The exact original objective at a point, simplified; it is irrational in general.</summary>
    internal ExpressionNode Objective(IReadOnlyList<Rational> x) =>
        VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(_objective, Variables, [.. x.Select(Ex.Rat)]));
}

/// <summary>An affine form Σ aⱼ zⱼ + c over the free columns.</summary>
internal sealed class Lin
{
    internal ImmutableDictionary<int, Rational> Terms { get; }
    internal Rational Constant { get; }

    private Lin(ImmutableDictionary<int, Rational> terms, Rational constant) { Terms = terms; Constant = constant; }

    internal static Lin Of(Rational constant) => new(ImmutableDictionary<int, Rational>.Empty, constant);

    internal static Lin Column(int j) => new(ImmutableDictionary<int, Rational>.Empty.Add(j, Rational.One), Rational.Zero);

    internal Lin Plus(Lin other, Rational? scale = null)
    {
        var k = scale ?? Rational.One;
        var builder = Terms.ToBuilder();
        foreach (var (j, a) in other.Terms) builder[j] = (builder.TryGetValue(j, out var existing) ? existing : Rational.Zero) + k * a;
        return new(builder.ToImmutable(), Constant + k * other.Constant);
    }

    internal Lin Times(Rational k) => new(Terms.ToImmutableDictionary(static p => p.Key, p => p.Value * k), Constant * k);

    internal Rational At(IReadOnlyList<Rational> z)
    {
        var sum = Constant;
        foreach (var (j, a) in Terms) sum += a * z[j];
        return sum;
    }

    internal ExpressionNode ToExpression(IReadOnlyList<string> symbols)
    {
        ExpressionNode result = Ex.Rat(Constant);
        foreach (var (j, a) in Terms.OrderBy(static p => p.Key))
            if (a != Rational.Zero) result = Ex.Add(result, Ex.Mul(Ex.Rat(a), Ex.Sym(symbols[j])));
        return result;
    }

    internal string Text(IReadOnlyList<string> names)
    {
        var parts = new List<string>();
        foreach (var (j, a) in Terms.OrderBy(static p => p.Key))
        {
            if (a == Rational.Zero) continue;
            var coefficient = a == Rational.One ? "" : a == -Rational.One ? "−" : ConvexText.Number(a).Replace("-", "−", StringComparison.Ordinal) + "·";
            parts.Add(coefficient + names[j]);
        }
        if (Constant != Rational.Zero || parts.Count == 0) parts.Add(ConvexText.Number(Constant).Replace("-", "−", StringComparison.Ordinal));
        return string.Join(" + ", parts).Replace("+ −", "− ", StringComparison.Ordinal);
    }
}

/// <summary>
/// Rewrites a disciplined convex problem as a conic program. The objective and each nonlinear constraint are first derived by the composition rules
/// (<see cref="DisciplinedConvexity"/>), and each certificate is replayed (<see cref="DcpReplay"/>) before the rewriting uses it. The rewriting then walks
/// the recorded steps: an affine step gives an exact affine form, a convex step an upper bound through a new epigraph variable, and a concave step a
/// lower bound through a hypograph variable. Each atom checks that its arguments are bounded on the side its monotonicity needs, independently of the
/// derivation. The atoms are squares, square roots and reciprocals (rotated cones), u²/v (a rotated cone), exp, ln and u ln u (exponential cones), |u|,
/// max and min (linear inequalities), Euclidean norms (second-order cones), log-sum-exp and cosh (exponential cones). Every other rule is refused by name.
/// All data is rational, so an irrational constant, or a power with a variable exponent and a base other than e, is refused.
/// </summary>
internal static class DcpCanonicalizer
{
    private enum Bound { Exact, Upper, Lower }

    internal static (DcpConicForm? Form, string? Refusal) Canonicalize(DcpProblem problem)
    {
        var parsed = ConvexDomainParser.Parse(problem.Objective, problem.Variables, problem.Domain.IsEmpty ? [Ex.Sym("real")] : problem.Domain);
        if (parsed.Domain is not { } domain) return (null, $"the domain is refused: {parsed.Refusal}");
        var builder = new Builder(problem.Variables);
        var status = AmpStatus.Exact;
        var certificates = new List<string>();

        // The domain becomes rows, because the signs that justify each epigraph are read from it.
        foreach (var range in domain.Ranges)
        {
            if (range.Lower is { } lo) builder.Nonnegative(Lin.Column(builder.IndexOf(range.Name)).Plus(Lin.Of(-lo)), $"{range.Name} {(range.LowerClosed ? "≥" : ">")} {ConvexText.Number(lo)}", strict: !range.LowerClosed);
            if (range.Upper is { } hi) builder.Nonnegative(Lin.Of(hi).Plus(Lin.Column(builder.IndexOf(range.Name)), -Rational.One), $"{range.Name} {(range.UpperClosed ? "≤" : "<")} {ConvexText.Number(hi)}", strict: !range.UpperClosed);
        }
        var box = ConvexDomain.Box(domain.Ranges);
        foreach (var constraint in domain.Constraints)
        {
            var (form, refusal, constraintStatus) = Inequality(builder, constraint.G, box, constraint.Text, certificates);
            if (refusal is not null) return (null, $"the domain part {constraint.Text} is refused: {refusal}");
            status = AmpStatusRules.Weakest(status, constraintStatus);
            builder.Nonnegative(form!.Times(-Rational.One), constraint.Text, constraint.Strict);
        }
        foreach (var matrix in domain.PositiveDefinite)
        {
            var entries = new List<Lin>();
            for (var i = 0; i < matrix.Rows; i++)
                for (var j = i; j < matrix.Columns; j++)
                    entries.Add(builder.Affine(AffineForm.TryRead(matrix[i, j], problem.Variables)!));
            builder.Cone(ConeBlock.Psd(matrix.Rows), entries, $"{VariationalAlgebra.Text(matrix)} ≻ 0");
            builder.Close();
            builder.Step($"{VariationalAlgebra.Text(matrix)} ≻ 0 is closed to a positive semidefinite block whose entries are tied to the affine entries of the matrix");
        }

        // Constraints: affine equalities, and inequalities with a convex side.
        var equalities = new List<(AffineForm Form, string Text)>();
        var inequalities = new List<(ExpressionNode G, bool Strict, string Text)>();
        foreach (var part in problem.Constraints)
        {
            var text = VariationalAlgebra.Text(part);
            if (Ex.FreeSymbols(part).FirstOrDefault(s => !problem.Variables.Contains(s)) is { } stranger)
                return (null, $"the constraint {text} uses {stranger}, which is not a variable");
            switch (part)
            {
                case BinaryExpression { Operator: "=" or "==" } equality:
                    {
                        if (AffineForm.TryRead(Ex.Sub(equality.Left, equality.Right), problem.Variables) is not { } affine)
                            return (null, $"the equality {text} is not affine, and only an affine equality describes a convex set");
                        if (affine.IsConstant)
                        {
                            if (affine.Constant != Rational.Zero) return (null, $"the equality {text} is false, so the feasible set is empty");
                            continue;
                        }
                        equalities.Add((affine, text));
                        builder.Equality(builder.Affine(affine), text);
                        break;
                    }
                case BinaryExpression { Operator: "<" or "<=" or "≤" or ">" or ">=" or "≥" } relation:
                    {
                        var lessThan = relation.Operator is "<" or "<=" or "≤";
                        var strict = relation.Operator is "<" or ">";
                        var g = lessThan ? Ex.Sub(relation.Left, relation.Right) : Ex.Sub(relation.Right, relation.Left);
                        var (form, refusal, constraintStatus) = Inequality(builder, g, domain, text, certificates);
                        if (refusal is not null) return (null, $"the constraint {text} is refused: {refusal}");
                        status = AmpStatusRules.Weakest(status, constraintStatus);
                        inequalities.Add((g, strict, text));
                        builder.Nonnegative(form!.Times(-Rational.One), text, strict);
                        break;
                    }
                default:
                    return (null, $"write each constraint as an equality or an inequality; {text} is neither");
            }
        }

        // The objective.
        var derivation = DisciplinedConvexity.Derive(problem.Objective, domain);
        var wanted = problem.Maximize ? derivation.Curvature.IsConcave() : derivation.Curvature.IsConvex();
        var objectiveText = VariationalAlgebra.Text(problem.Objective);
        if (!wanted) return (null, CurvatureRefusal(problem.Objective, domain, derivation, problem.Maximize ? "concave" : "convex", "the objective"));
        if (Replay(problem.Objective, domain, derivation) is { } replayFailure) return (null, $"the composition certificate of the objective does not replay: {replayFailure}");
        certificates.Add(DisciplinedConvexity.Write(derivation));
        status = AmpStatusRules.Weakest(status, derivation.Status);
        var (objective, objectiveBound, objectiveRefusal) = builder.Walk(derivation);
        if (objectiveRefusal is not null) return (null, $"the objective {objectiveText} is not rewritten: {objectiveRefusal}");
        if (objectiveBound == (problem.Maximize ? Bound.Upper : Bound.Lower))
            return (null, $"the objective {objectiveText} is bounded on the wrong side");
        var scale = problem.Maximize ? -Rational.One : Rational.One;
        if (problem.Maximize) builder.StepFirst("maximize f is written as minimize −f, so the original value is −1 times the conic value");

        var variables = problem.Variables;
        string? Violation(IReadOnlyList<Rational> x)
        {
            if (x.Count != variables.Length) return $"x has {x.Count} entries, but the problem has {variables.Length} variables";
            foreach (var range in domain.Ranges)
            {
                var value = x[variables.IndexOf(range.Name)];
                if (!range.Contains(value)) return $"{range.Name} = {ConvexText.Number(value)} is outside the domain {range.Text}";
            }
            foreach (var constraint in domain.Constraints)
                if (Sublevel(constraint.G, constraint.Strict, constraint.Text, variables, x) is { } failed) return failed;
            foreach (var matrix in domain.PositiveDefinite)
            {
                var values = new Rational[matrix.Rows * matrix.Columns];
                for (var i = 0; i < matrix.Rows; i++)
                    for (var j = 0; j < matrix.Columns; j++)
                        values[i * matrix.Columns + j] = AffineForm.TryRead(matrix[i, j], variables)!.ToExpression() is var e && Ex.TryRational(VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(e, variables, [.. x.Select(Ex.Rat)])), out var r) ? r : Rational.Zero;
                var definite = ConeMembership.Member(ConeBlock.Psd(matrix.Rows), Upper(values, matrix.Rows), interior: true);
                if (definite.Holds != true) return $"{VariationalAlgebra.Text(matrix)} is not positive definite there: {definite.Detail}";
            }
            foreach (var (form, text) in equalities)
            {
                var value = form.Constant;
                foreach (var (name, a) in form.Coefficients) value += a * x[variables.IndexOf(name)];
                if (value != Rational.Zero) return $"the equality {text} fails: the difference of its sides is {ConvexText.Number(value)}";
            }
            foreach (var (g, strict, text) in inequalities)
                if (Sublevel(g, strict, text, variables, x) is { } failed) return failed;
            return null;
        }

        var conic = builder.Build(objective!.Times(scale), scale, objective.Constant, certificates, status, problem.Objective, Violation);
        return (conic, null);
    }

    private static ImmutableArray<Rational> Upper(Rational[] values, int n)
    {
        var builder = ImmutableArray.CreateBuilder<Rational>();
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
                builder.Add(values[i * n + j]);
        return builder.ToImmutable();
    }

    /// <summary>g ≤ 0 (or g &lt; 0) at x, decided exactly when g(x) is rational and from a certified sign otherwise; text when it fails or is undecided.</summary>
    private static string? Sublevel(ExpressionNode g, bool strict, string text, IReadOnlyList<string> variables, IReadOnlyList<Rational> x)
    {
        var value = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(g, variables, [.. x.Select(Ex.Rat)]));
        if (Ex.TryRational(value, out var exact))
            return (strict ? exact < Rational.Zero : exact <= Rational.Zero) ? null : $"{text} fails: the left side minus the right side is {ConvexText.Number(exact)}";
        var (sign, _) = DisciplinedConvexity.ConstantSign(value);
        if (strict ? sign.IsNegative : sign.IsNonPositive) return null;
        if (sign.IsPositive || (strict && sign.IsNonNegative)) return $"{text} fails: the left side minus the right side, {VariationalAlgebra.Text(value)}, is {sign.Word}";
        return $"whether {text} holds is not decided: the sign of {VariationalAlgebra.Text(value)} is not proven";
    }

    /// <summary>An upper bound for g with g convex on the domain, from a replayed derivation, or the reason it is refused.</summary>
    private static (Lin? Form, string? Refusal, AmpStatus Status) Inequality(Builder builder, ExpressionNode g, ConvexDomain domain, string text, List<string> certificates)
    {
        var derivation = DisciplinedConvexity.Derive(g, domain);
        if (!derivation.Curvature.IsConvex()) return (null, CurvatureRefusal(g, domain, derivation, "convex", "the side that must be at most 0,"), AmpStatus.Exact);
        if (Replay(g, domain, derivation) is { } failure) return (null, $"its composition certificate does not replay: {failure}", AmpStatus.Exact);
        if (derivation.Curvature != Curvature.Constant && derivation.Curvature != Curvature.Affine) certificates.Add(DisciplinedConvexity.Write(derivation));
        var (form, bound, refusal) = builder.Walk(derivation);
        if (refusal is not null) return (null, refusal, AmpStatus.Exact);
        if (bound == Bound.Lower) return (null, $"{VariationalAlgebra.Text(g)} is bounded on the wrong side", AmpStatus.Exact);
        if (form!.Terms.Values.All(static a => a == Rational.Zero) && form.Constant > Rational.Zero && bound == Bound.Exact)
            return (null, $"{text} is false, so the feasible set is empty", AmpStatus.Exact);
        return (form, null, derivation.Status);
    }

    private static string? Replay(ExpressionNode f, ConvexDomain domain, DcpDerivation derivation)
    {
        var replay = DcpReplay.Verify(f, domain, DisciplinedConvexity.Write(derivation));
        return replay.Verdict == VerificationVerdict.Valid ? null : replay.Reason;
    }

    private static string CurvatureRefusal(ExpressionNode f, ConvexDomain domain, DcpDerivation derivation, string wanted, string what)
    {
        var text = VariationalAlgebra.Text(f);
        var where = derivation.FirstFailure is { } failure ? $": {failure.Note} at {VariationalAlgebra.Text(failure.Node)}" : "";
        if (derivation.Curvature != Curvature.Unknown)
            return $"{what} {text} is {derivation.Curvature.Word()} by the composition rules, not {wanted}";
        // A function with no composition derivation can still be convex by its Hessian; that is not nonconvexity, but the conic form needs the rules.
        var oriented = wanted == "concave" ? Ex.Neg(f) : f;
        if (Convexity.Certify(oriented, domain) is ({ Convex.IsProven: true }, _))
            return $"{what} {text} is {wanted} by a second-order certificate, but it has no composition derivation, which the conic form is built from{where}";
        return $"{what} {text} is not shown to be {wanted} by the composition rules{where}";
    }

    private sealed class Builder
    {
        private readonly ImmutableArray<string> _variables;
        private readonly List<DcpAuxiliary> _auxiliaries = [];
        private readonly List<string> _names = [];
        private readonly List<string> _symbols = [];
        private readonly List<(ConeBlock Block, List<Lin> Entries, string Label)> _cones = [];
        private readonly List<(Lin Form, string Label)> _nonnegative = [];
        private readonly List<(Lin Form, string Label)> _equalities = [];
        private readonly List<string> _steps = [];
        private bool _closed;

        internal Builder(ImmutableArray<string> variables)
        {
            _variables = variables;
            _names.AddRange(variables);
            _symbols.AddRange(variables);
        }

        internal int IndexOf(string variable) => _variables.IndexOf(variable);

        internal Lin Affine(AffineForm form)
        {
            var lin = Lin.Of(form.Constant);
            foreach (var (name, a) in form.Coefficients) lin = lin.Plus(Lin.Column(IndexOf(name)), a);
            return lin;
        }

        internal void Step(string text) => _steps.Add(text);

        internal void StepFirst(string text) => _steps.Insert(0, text);

        internal void Nonnegative(Lin form, string label, bool strict)
        {
            _nonnegative.Add((form, label));
            if (strict) Close();
        }

        /// <summary>Records that a strict inequality, scalar or matrix, was replaced by its closure.</summary>
        internal void Close()
        {
            if (!_closed)
            {
                _closed = true;
                _steps.Add("each strict inequality is replaced by its closure. When the original problem has a feasible point, the conic optimum is its infimum, which may be attained only on the boundary that the original problem excludes; when it has none, the closed program can still be feasible, so a conic point is checked against the strict inequalities before it is read as a point of the original problem");
            }
        }

        internal void Equality(Lin form, string label) => _equalities.Add((form, label));

        internal void Cone(ConeBlock block, List<Lin> entries, string label) => _cones.Add((block, entries, label));

        private Lin Auxiliary(string text, Func<IReadOnlyList<string>, ExpressionNode> tight)
        {
            var index = _names.Count;
            var name = "t" + Sub(_auxiliaries.Count + 1);
            var symbol = $"zz_conic_auxiliary_{_auxiliaries.Count + 1}";
            _auxiliaries.Add(new(name, text.Replace("{t}", name, StringComparison.Ordinal), tight(_symbols)));
            _names.Add(name);
            _symbols.Add(symbol);
            return Lin.Column(index);
        }

        private string T(Lin form) => form.Text(_names);

        private ExpressionNode E(Lin form) => form.ToExpression(_symbols);

        /// <summary>Walks a derivation from its root. Each step gives an affine form in the free columns and whether it is exact or a bound.</summary>
        internal (Lin? Form, Bound Bound, string? Refusal) Walk(DcpDerivation derivation)
        {
            var memo = new Dictionary<int, (Lin, Bound)>();
            try
            {
                var (form, bound) = Visit(derivation, derivation.Root, memo);
                return (form, bound, null);
            }
            catch (CanonicalRefusal refusal)
            {
                return (null, Bound.Exact, refusal.Message);
            }
        }

        private (Lin Form, Bound Bound) Visit(DcpDerivation d, int index, Dictionary<int, (Lin, Bound)> memo)
        {
            if (memo.TryGetValue(index, out var known)) return known;
            var result = Rule(d, d.Steps[index], memo);
            memo[index] = result;
            return result;
        }

        private (Lin, Bound) Rule(DcpDerivation d, DcpStep step, Dictionary<int, (Lin, Bound)> memo)
        {
            (Lin Form, Bound Bound) Arg(int i) => Visit(d, step.Arguments[i], memo);
            var node = VariationalAlgebra.Text(step.Node);
            switch (step.Rule)
            {
                case "constant":
                    if (!Ex.TryRational(step.Node, out var constant))
                        throw new CanonicalRefusal($"the constant {node} is not rational, and the conic model has rational data");
                    return (Lin.Of(constant), Bound.Exact);
                case "variable" or "affine":
                    return (Affine(AffineForm.TryRead(step.Node, _variables)!), Bound.Exact);
                case "identity":
                    return Arg(0);
                case "negate":
                    {
                        var (a, bound) = Arg(0);
                        return (a.Times(-Rational.One), Flip(bound));
                    }
                case "sum" or "difference":
                    {
                        var (a, ba) = Arg(0);
                        var (b, bb) = Arg(1);
                        if (step.Rule == "difference") bb = Flip(bb);
                        return (a.Plus(b, step.Rule == "difference" ? -Rational.One : Rational.One), Join(ba, bb, node));
                    }
                case "scale":
                    {
                        var constantArgument = step.Arguments.FirstOrDefault(i => d.Steps[i].Rule == "constant", -1);
                        if (constantArgument < 0 || !Ex.TryRational(d.Steps[constantArgument].Node, out var c))
                            throw new CanonicalRefusal($"the factor in {node} is not a rational constant, and the conic model has rational data");
                        var other = step.Arguments.First(i => i != constantArgument);
                        var (g, bound) = Visit(d, other, memo);
                        return (g.Times(c), c < Rational.Zero ? Flip(bound) : c == Rational.Zero ? Bound.Exact : bound);
                    }
                case "scale-divide":
                    {
                        if (!Ex.TryRational(d.Steps[step.Arguments[1]].Node, out var c) || c == Rational.Zero)
                            throw new CanonicalRefusal($"the divisor in {node} is not a nonzero rational constant");
                        var (g, bound) = Arg(0);
                        return (g.Times(Rational.One / c), c < Rational.Zero ? Flip(bound) : bound);
                    }
                case "power":
                    {
                        if (!step.Note.StartsWith("exponent ", StringComparison.Ordinal) || !ConvexText.TryParseNumber(step.Note["exponent ".Length..], out var p))
                            throw new CanonicalRefusal($"the exponent of {node} is not read");
                        if (p == Rational.One) return Arg(0);
                        if (p == new Rational(2, 1)) return Square(Arg(0), d.Steps[step.Arguments[0]].Sign, node);
                        if (p == new Rational(1, 2)) return Root(Arg(0), node);
                        if (p == -Rational.One) return Reciprocal(Arg(0), node);
                        throw new CanonicalRefusal($"{node} has the exponent {ConvexText.Number(p)}; only the exponents 2, 1/2 and −1 are rewritten with rotated cones, and other exponents need a power cone, which this model does not have");
                    }
                case "sqrt":
                    return Root(Arg(0), node);
                case "reciprocal":
                    {
                        if (!Ex.TryRational(d.Steps[step.Arguments[0]].Node, out var c))
                            throw new CanonicalRefusal($"the numerator in {node} is not a rational constant");
                        if (!d.Steps[step.Arguments[1]].Sign.IsPositive)
                            throw new CanonicalRefusal($"{node} has a negative denominator; write it as −c/(−g) with a positive denominator");
                        var (r, bound) = Reciprocal(Arg(1), node);
                        return (r.Times(c), c < Rational.Zero ? Flip(bound) : bound);
                    }
                case "quad-over-lin":
                    {
                        var (u, bu) = Arg(0);
                        var (v, bv) = Arg(1);
                        Need(bu, node, Bound.Exact);
                        Need(bv, node, Bound.Exact, Bound.Lower);
                        var q = Auxiliary($"{{t}} ≥ ({T(u)})²/({T(v)})", s => Ex.Div(Ex.Pow(u.ToExpression(s), 2), v.ToExpression(s)));
                        Cone(ConeBlock.Rotated(3), [v, q.Times(new Rational(1, 2)), u], $"{T(q)} ≥ ({T(u)})²/({T(v)})");
                        _steps.Add($"{node} ≤ {T(q)} is written as ({T(v)}, {T(q)}/2, {T(u)}) in the rotated cone 2 x₁ x₂ ≥ x₃²");
                        return (q, Bound.Upper);
                    }
                case "exp":
                    return Exponential(Arg(0), node);
                case "exp-base":
                    if (step.Node is not BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } })
                        throw new CanonicalRefusal($"{node} has a rational base other than e, so it is exp(g ln c) with ln c irrational, and the conic model has rational data");
                    return Exponential(Arg(0), node);
                case "ln":
                    {
                        var (s, bound) = Arg(0);
                        Need(bound, node, Bound.Exact, Bound.Lower);
                        var r = Auxiliary($"{{t}} ≤ ln({T(s)})", sy => Ex.Fn("ln", s.ToExpression(sy)));
                        Cone(ConeBlock.Exponential(), [r, Lin.Of(Rational.One), s], $"{T(r)} ≤ ln({T(s)})");
                        _steps.Add($"{T(r)} ≤ {node} is written as ({T(r)}, 1, {T(s)}) ∈ K_exp, that is, e^{T(r)} ≤ {T(s)}");
                        return (r, Bound.Lower);
                    }
                case "x-ln-x":
                    {
                        var (u, bound) = Arg(0);
                        Need(bound, node, Bound.Exact);
                        var t = Auxiliary($"{{t}} ≥ ({T(u)}) ln({T(u)})", s => Ex.Mul(u.ToExpression(s), Ex.Fn("ln", u.ToExpression(s))));
                        Cone(ConeBlock.Exponential(), [t.Times(-Rational.One), u, Lin.Of(Rational.One)], $"{T(t)} ≥ u ln u");
                        _steps.Add($"{node} ≤ {T(t)} is written as (−{T(t)}, {T(u)}, 1) ∈ K_exp, that is, u e^(−{T(t)}/u) ≤ 1 with u = {T(u)}");
                        return (t, Bound.Upper);
                    }
                case "abs":
                    {
                        var (a, bound) = Arg(0);
                        NeedBySign(bound, d.Steps[step.Arguments[0]].Sign, node);
                        var t = Auxiliary($"{{t}} ≥ |{T(a)}|", s => Ex.Fn("abs", a.ToExpression(s)));
                        _nonnegative.Add((t.Plus(a, -Rational.One), $"{T(t)} ≥ {T(a)}"));
                        _nonnegative.Add((t.Plus(a), $"{T(t)} ≥ −({T(a)})"));
                        _steps.Add($"{node} ≤ {T(t)} is written as {T(t)} ≥ {T(a)} and {T(t)} ≥ −({T(a)})");
                        return (t, Bound.Upper);
                    }
                case "cosh":
                    {
                        var (a, bound) = Arg(0);
                        NeedBySign(bound, d.Steps[step.Arguments[0]].Sign, node);
                        var up = Auxiliary($"{{t}} ≥ e^({T(a)})", s => Ex.Fn("exp", a.ToExpression(s)));
                        var down = Auxiliary($"{{t}} ≥ e^(−({T(a)}))", s => Ex.Fn("exp", Ex.Neg(a.ToExpression(s))));
                        Cone(ConeBlock.Exponential(), [a, Lin.Of(Rational.One), up], $"{T(up)} ≥ e^({T(a)})");
                        Cone(ConeBlock.Exponential(), [a.Times(-Rational.One), Lin.Of(Rational.One), down], $"{T(down)} ≥ e^(−({T(a)}))");
                        _steps.Add($"{node} ≤ ({T(up)} + {T(down)})/2 with ({T(a)}, 1, {T(up)}) and (−({T(a)}), 1, {T(down)}) in K_exp");
                        return (up.Plus(down).Times(new Rational(1, 2)), Bound.Upper);
                    }
                case "max" or "min":
                    {
                        var max = step.Rule == "max";
                        var arguments = step.Arguments.Select(i => Visit(d, i, memo)).ToList();
                        foreach (var (_, bound) in arguments) Need(bound, node, Bound.Exact, max ? Bound.Upper : Bound.Lower);
                        var t = Auxiliary($"{{t}} {(max ? "≥" : "≤")} {step.Rule}({string.Join(", ", arguments.Select(a => T(a.Item1)))})",
                            s => Ex.Fn(step.Rule, [.. arguments.Select(a => a.Item1.ToExpression(s))]));
                        foreach (var (a, _) in arguments) _nonnegative.Add((max ? t.Plus(a, -Rational.One) : a.Plus(t, -Rational.One), $"{T(t)} {(max ? "≥" : "≤")} {T(a)}"));
                        _steps.Add($"{node} {(max ? "≤" : "≥")} {T(t)} is written as {T(t)} {(max ? "≥" : "≤")} each argument");
                        return (t, max ? Bound.Upper : Bound.Lower);
                    }
                case "norm":
                    {
                        var arguments = step.Arguments.Select(i => (Bound: Visit(d, i, memo), Sign: d.Steps[i].Sign)).ToList();
                        foreach (var (argument, sign) in arguments) NeedBySign(argument.Bound, sign, node);
                        var t = Auxiliary($"{{t}} ≥ ‖({string.Join(", ", arguments.Select(a => T(a.Bound.Form)))})‖",
                            s => Ex.Fn("sqrt", arguments.Select(a => Ex.Pow(a.Bound.Form.ToExpression(s), 2)).Aggregate(Ex.Add)));
                        Cone(ConeBlock.SecondOrder(arguments.Count + 1), [.. arguments.Select(static a => a.Bound.Form), t], $"{T(t)} ≥ ‖…‖");
                        _steps.Add($"{node} ≤ {T(t)} is written as a second-order cone block (…, {T(t)})");
                        return (t, Bound.Upper);
                    }
                case "log-sum-exp":
                    return LogSumExp(d, step, memo, node);
                default:
                    throw new CanonicalRefusal(step.Rule == "unknown"
                        ? $"{node} has no composition derivation: {step.Note}"
                        : $"the rule {step.Rule} at {node} is not rewritten in conic form by this model");
            }
        }

        private (Lin, Bound) Square((Lin Form, Bound Bound) argument, Sign sign, string node)
        {
            NeedBySign(argument.Bound, sign, node);
            var a = argument.Form;
            var q = Auxiliary($"{{t}} ≥ ({T(a)})²", s => Ex.Pow(a.ToExpression(s), 2));
            Cone(ConeBlock.Rotated(3), [q, Lin.Of(new Rational(1, 2)), a], $"{T(q)} ≥ ({T(a)})²");
            _steps.Add($"{node} ≤ {T(q)} is written as ({T(q)}, 1/2, {T(a)}) in the rotated cone 2 x₁ x₂ ≥ x₃²");
            return (q, Bound.Upper);
        }

        private (Lin, Bound) Root((Lin Form, Bound Bound) argument, string node)
        {
            Need(argument.Bound, node, Bound.Exact, Bound.Lower);
            var s = argument.Form;
            var r = Auxiliary($"{{t}} ≤ √({T(s)})", sy => Ex.Fn("sqrt", s.ToExpression(sy)));
            Cone(ConeBlock.Rotated(3), [s, Lin.Of(new Rational(1, 2)), r], $"{T(r)} ≤ √({T(s)})");
            _steps.Add($"{T(r)} ≤ {node} is written as ({T(s)}, 1/2, {T(r)}) in the rotated cone, that is, {T(r)}² ≤ {T(s)}");
            return (r, Bound.Lower);
        }

        private (Lin, Bound) Reciprocal((Lin Form, Bound Bound) argument, string node)
        {
            Need(argument.Bound, node, Bound.Exact, Bound.Lower);
            var s = argument.Form;
            var r = Auxiliary($"{{t}} ≥ 1/({T(s)})", sy => Ex.Div(Ex.Int(1), s.ToExpression(sy)));
            Cone(ConeBlock.Rotated(3), [r, s.Times(new Rational(1, 2)), Lin.Of(Rational.One)], $"{T(r)} ≥ 1/({T(s)})");
            _steps.Add($"1/({T(s)}) ≤ {T(r)} in {node} is written as ({T(r)}, ({T(s)})/2, 1) in the rotated cone, that is, {T(r)}·({T(s)}) ≥ 1");
            return (r, Bound.Upper);
        }

        private (Lin, Bound) Exponential((Lin Form, Bound Bound) argument, string node)
        {
            Need(argument.Bound, node, Bound.Exact, Bound.Upper);
            var a = argument.Form;
            var w = Auxiliary($"{{t}} ≥ e^({T(a)})", s => Ex.Fn("exp", a.ToExpression(s)));
            Cone(ConeBlock.Exponential(), [a, Lin.Of(Rational.One), w], $"{T(w)} ≥ e^({T(a)})");
            _steps.Add($"{node} ≤ {T(w)} is written as ({T(a)}, 1, {T(w)}) ∈ K_exp");
            return (w, Bound.Upper);
        }

        private (Lin, Bound) LogSumExp(DcpDerivation d, DcpStep step, Dictionary<int, (Lin, Bound)> memo, string node)
        {
            var arguments = step.Arguments.Select(i => Visit(d, i, memo)).ToList();
            foreach (var (_, bound) in arguments) Need(bound, node, Bound.Exact, Bound.Upper);
            // The constant c ≥ 0 inside ln(Σ e^(uᵢ) + c).
            var c = Rational.Zero;
            if (step.Node is not FunctionExpression { Arguments: [var sum] })
                throw new CanonicalRefusal($"the sum inside {node} is not read");
            foreach (var term in Terms(sum))
            {
                if (term is FunctionExpression { Name: "exp" } or BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } }) continue;
                if (Ex.TryRational(term, out var value) && value > Rational.Zero) { c += value; continue; }
                throw new CanonicalRefusal($"the term {VariationalAlgebra.Text(term)} inside {node} is neither an exponential nor a positive rational constant");
            }
            var forms = arguments.Select(static a => a.Item1).ToList();
            var t = Auxiliary($"{{t}} ≥ {node}", s => Ex.Fn("ln", forms.Select(f => Ex.Fn("exp", f.ToExpression(s))).Append(Ex.Rat(c)).Aggregate(Ex.Add)));
            var budget = Lin.Of(Rational.One);
            foreach (var u in forms)
            {
                var z = Auxiliary($"{{t}} ≥ e^({T(u)} − {T(t)})", s => Ex.Fn("exp", Ex.Sub(u.ToExpression(s), t.ToExpression(s))));
                Cone(ConeBlock.Exponential(), [u.Plus(t, -Rational.One), Lin.Of(Rational.One), z], $"{T(z)} ≥ e^({T(u)} − {T(t)})");
                budget = budget.Plus(z, -Rational.One);
            }
            if (c > Rational.Zero)
            {
                var z = Auxiliary($"{{t}} ≥ e^(−{T(t)})", s => Ex.Fn("exp", Ex.Neg(t.ToExpression(s))));
                Cone(ConeBlock.Exponential(), [t.Times(-Rational.One), Lin.Of(Rational.One), z], $"{T(z)} ≥ e^(−{T(t)})");
                budget = budget.Plus(z, -c);
            }
            _nonnegative.Add((budget, $"the exponentials of {node} sum to at most 1"));
            _steps.Add($"{node} ≤ {T(t)} is written as Σ e^(uᵢ − {T(t)}){(c > Rational.Zero ? $" + {ConvexText.Number(c)} e^(−{T(t)})" : "")} ≤ 1, with one K_exp block for each exponential");
            return (t, Bound.Upper);

            static IEnumerable<ExpressionNode> Terms(ExpressionNode n) =>
                n is BinaryExpression { Operator: "+" } s ? Terms(s.Left).Concat(Terms(s.Right)) : [n];
        }

        private static Bound Flip(Bound b) => b switch { Bound.Upper => Bound.Lower, Bound.Lower => Bound.Upper, _ => Bound.Exact };

        private static Bound Join(Bound a, Bound b, string node) => (a, b) switch
        {
            (Bound.Exact, _) => b,
            (_, Bound.Exact) => a,
            _ when a == b => a,
            _ => throw new CanonicalRefusal($"{node} adds an upper bound to a lower bound, which bounds neither side"),
        };

        private static void Need(Bound bound, string node, params Bound[] allowed)
        {
            if (!allowed.Contains(bound))
                throw new CanonicalRefusal($"an argument of {node} is bounded {(bound == Bound.Upper ? "above" : "below")}, but the atom needs {(allowed.Contains(Bound.Upper) ? "an upper bound" : allowed.Contains(Bound.Lower) ? "a lower bound" : "an exact affine form")}");
        }

        /// <summary>An atom that is nondecreasing for a nonnegative argument and nonincreasing for a nonpositive one, such as x², |x|, cosh and norms.</summary>
        private static void NeedBySign(Bound bound, Sign sign, string node)
        {
            if (bound == Bound.Exact) return;
            if (bound == Bound.Upper && sign.IsNonNegative) return;
            if (bound == Bound.Lower && sign.IsNonPositive) return;
            throw new CanonicalRefusal($"an argument of {node} is a bound whose sign does not make the atom monotone in it");
        }

        internal DcpConicForm Build(Lin objective, Rational scale, Rational constant, List<string> certificates, AmpStatus status, ExpressionNode original,
            Func<IReadOnlyList<Rational>, string?> violation)
        {
            var free = _names.Count;
            var columns = new List<string>(_names);
            var cones = ImmutableArray.CreateBuilder<ConeBlock>();
            cones.Add(ConeBlock.Free(free));
            var ties = new List<(int Column, Lin Form)>();
            var rows = new List<(Dictionary<int, Rational> Coefficients, Rational Rhs, string Label)>();
            foreach (var (form, label) in _equalities)
                rows.Add((Coefficients(form), -form.Constant, label));
            var blockNumber = 1;
            foreach (var (block, entries, label) in _cones)
            {
                blockNumber++;
                var weights = block.Weights().ToList();
                cones.Add(block);
                for (var e = 0; e < entries.Count; e++)
                {
                    var column = columns.Count;
                    columns.Add($"block {blockNumber} ({ShortName(block.Kind)}) coordinate {e + 1}");
                    ties.Add((column, entries[e]));
                    // ⟨row, x⟩ counts the column with its weight, so the coefficient 1/w makes the row read column = form.
                    var coefficients = Coefficients(entries[e].Times(-Rational.One));
                    coefficients[column] = Rational.One / weights[e];
                    rows.Add((coefficients, entries[e].Constant, $"block {blockNumber} coordinate {e + 1} = {T(entries[e])} ({label})"));
                }
            }
            if (_nonnegative.Count > 0)
            {
                cones.Add(ConeBlock.NonNegative(_nonnegative.Count));
                foreach (var (form, label) in _nonnegative)
                {
                    var column = columns.Count;
                    columns.Add($"slack of {label}");
                    ties.Add((column, form));
                    var coefficients = Coefficients(form);
                    coefficients[column] = -Rational.One;
                    rows.Add((coefficients, -form.Constant, $"{label}: {T(form)} ≥ 0"));
                }
            }
            var total = columns.Count;
            var c = new Rational[total];
            Array.Fill(c, Rational.Zero);
            foreach (var (j, a) in objective.Terms) c[j] += a;
            var matrixRows = rows.Select(r =>
            {
                var row = new Rational[total];
                Array.Fill(row, Rational.Zero);
                foreach (var (j, v) in r.Coefficients) row[j] += v;
                return ImmutableArray.Create(row);
            }).ToImmutableArray();
            var model = new ConicModel([.. c], matrixRows, [.. rows.Select(static r => r.Rhs)], cones.ToImmutable());
            var steps = new List<string> { "the original variables and the epigraph and hypograph variables are kept in a free block; each cone coordinate is a column tied by a row to an affine form in them, and each inequality has a slack" };
            steps.AddRange(_steps);
            return new DcpConicForm(model, [.. steps], scale, constant, _variables, [.. _auxiliaries], [.. columns], [.. rows.Select(static r => r.Label)],
                [.. certificates], status, [.. ties], [.. _symbols], original, violation, _closed);
        }

        private static string ShortName(ConeKind kind) => kind switch
        {
            ConeKind.Free => "free",
            ConeKind.NonNegative => "nonnegative",
            ConeKind.SecondOrder => "second-order",
            ConeKind.RotatedSecondOrder => "rotated",
            ConeKind.PositiveSemidefinite => "semidefinite",
            _ => "exponential",
        };

        private static Dictionary<int, Rational> Coefficients(Lin form) => form.Terms.ToDictionary(static p => p.Key, static p => p.Value);
    }

    private sealed class CanonicalRefusal(string message) : Exception(message);

    private static string Sub(int n) => string.Concat(n.ToString(CultureInfo.InvariantCulture).Select(static ch => (char)('₀' + (ch - '0'))));
}
