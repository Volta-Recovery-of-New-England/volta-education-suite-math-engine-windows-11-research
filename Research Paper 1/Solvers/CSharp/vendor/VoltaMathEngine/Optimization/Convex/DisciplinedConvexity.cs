using System.Collections.Immutable;
using System.Globalization;
using System.Text;
using VoltaMathEngine.Calculus;
using AmpStatus = VoltaMathEngine.Calculus.Amp.AmpStatus;
using AmpStatusRules = VoltaMathEngine.Calculus.Amp.AmpStatusRules;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Optimization.Convex;

internal enum Monotone { Increasing, Decreasing, None }

/// <summary>One recorded rule application: the subexpression it concludes about, the rule, the steps of its arguments and what it concludes.</summary>
internal sealed record DcpStep(int Index, string Rule, ImmutableArray<int> Arguments, Curvature Curvature, Sign Sign, ExpressionNode Node, string Note);

/// <summary>A summand c·h(a·v + b) with h strictly convex (or strictly concave) in one variable v, which makes the sum strict in v.</summary>
internal sealed record DcpStrictTerm(int Step, string Variable);

/// <summary>A disciplined convex derivation of the curvature of f on a domain, with the steps in an order where every argument comes first.</summary>
internal sealed record DcpDerivation(ImmutableArray<string> Variables, ImmutableArray<DcpStep> Steps, int Root, ImmutableArray<DcpStrictTerm> StrictConvex,
    ImmutableArray<DcpStrictTerm> StrictConcave, AmpStatus Status)
{
    internal Curvature Curvature => Steps[Root].Curvature;

    internal bool StrictlyConvex => Curvature.IsConvex() && Variables.All(v => StrictConvex.Any(t => t.Variable == v));

    internal bool StrictlyConcave => Curvature.IsConcave() && Variables.All(v => StrictConcave.Any(t => t.Variable == v));

    /// <summary>The first step that could not be derived, which is why the curvature is unknown.</summary>
    internal DcpStep? FirstFailure => Steps.FirstOrDefault(static s => s.Rule == "unknown");

    internal Sign Sign => Steps[Root].Sign;
}

/// <summary>
/// Disciplined convex derivations (Boyd and Vandenberghe, Convex Optimization, Section 3.2.4, the composition rules). Atoms carry a curvature, a
/// monotonicity in each argument that may depend on the argument's sign, and a domain requirement. h(g₁, …, gₖ) is convex when h is convex and each gᵢ is
/// affine, or convex where h is nondecreasing in it, or concave where h is nonincreasing in it; concave likewise. A step that no rule covers is unknown,
/// which never means nonconvex.
/// </summary>
internal static class DisciplinedConvexity
{
    internal const string Format = "amp.convexity.dcp";
    internal const int Version = 1;

    internal static DcpDerivation Derive(ExpressionNode f, ConvexDomain domain)
    {
        var builder = new Builder(domain);
        var root = builder.Visit(f);
        var (convex, concave) = builder.StrictTerms(f);
        return new(domain.Variables, [.. builder.Steps], root, convex, concave, builder.Status);
    }

    /// <summary>The certificate in canonical text, which <see cref="DcpReplay"/> checks against f and the domain without using this class.</summary>
    internal static string Write(DcpDerivation derivation)
    {
        var sb = new StringBuilder();
        sb.Append("format: ").Append(Format).Append('\n');
        sb.Append("version: ").Append(Version.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("variables: ").Append(string.Join(",", derivation.Variables)).Append('\n');
        foreach (var step in derivation.Steps)
            sb.Append("step: ").Append(step.Index.ToString(CultureInfo.InvariantCulture))
                .Append(" | ").Append(step.Rule)
                .Append(" | args=").Append(string.Join(",", step.Arguments.Select(static a => a.ToString(CultureInfo.InvariantCulture))))
                .Append(" | curvature=").Append(step.Curvature.Word())
                .Append(" | sign=").Append(step.Sign.Code)
                .Append(" | node=").Append(step.Node.CanonicalForm).Append('\n');
        sb.Append("result: ").Append(derivation.Root.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("strict-convex: ").Append(string.Join(",", derivation.StrictConvex.Select(static t => $"{t.Step}:{t.Variable}"))).Append('\n');
        sb.Append("strict-concave: ").Append(string.Join(",", derivation.StrictConcave.Select(static t => $"{t.Step}:{t.Variable}"))).Append('\n');
        return sb.ToString();
    }

    /// <summary>Readable lines for the derivation, one per rule application that is not a plain variable, constant or affine leaf.</summary>
    internal static IEnumerable<string> Explain(DcpDerivation derivation) =>
        derivation.Steps.Where(static s => s.Rule is not ("variable" or "constant" or "affine"))
            .Select(static s => $"{VariationalAlgebra.Text(s.Node)} is {s.Curvature.Word()} and {s.Sign.Word} ({s.Rule}{(s.Note.Length > 0 ? ": " + s.Note : "")})");

    private sealed class Builder(ConvexDomain domain)
    {
        internal List<DcpStep> Steps { get; } = [];
        internal AmpStatus Status { get; private set; } = AmpStatus.Exact;
        private readonly Dictionary<ExpressionNode, int> _stepOf = new(ReferenceEqualityComparer.Instance);

        private int Add(ExpressionNode node, string rule, IEnumerable<int> arguments, Curvature curvature, Sign sign, string note = "")
        {
            var step = new DcpStep(Steps.Count, rule, [.. arguments], curvature, sign, node, note);
            Steps.Add(step);
            _stepOf[node] = step.Index;
            return step.Index;
        }

        private DcpStep At(int index) => Steps[index];

        private bool IsConstant(ExpressionNode node) => !domain.Variables.Any(v => Ex.Mentions(node, v));

        internal int Visit(ExpressionNode node)
        {
            if (IsConstant(node))
            {
                var (sign, status) = ConstantSign(node);
                if (sign != Sign.Unknown) Status = AmpStatusRules.Weakest(Status, status);
                return Add(node, "constant", [], Curvature.Constant, sign);
            }
            if (node is SymbolExpression { Name: var name } && domain.Variables.Contains(name))
                return Add(node, "variable", [], Curvature.Affine, AffineForm.TryRead(node, domain.Variables)!.SignOn(domain.Ranges));
            if (AffineForm.TryRead(node, domain.Variables) is { } affine)
                return Add(node, "affine", [], Curvature.Affine, affine.SignOn(domain.Ranges));

            switch (node)
            {
                case UnaryExpression { Operator: "-", Operand: var operand }:
                    {
                        var a = At(Visit(operand));
                        return Add(node, "negate", [a.Index], a.Curvature.Negate(), a.Sign.Negate());
                    }
                case UnaryExpression { Operator: "+", Operand: var operand }:
                    {
                        var a = At(Visit(operand));
                        return Add(node, "identity", [a.Index], a.Curvature, a.Sign);
                    }
                case BinaryExpression { Operator: "+" } sum:
                    {
                        var (a, b) = (At(Visit(sum.Left)), At(Visit(sum.Right)));
                        return Add(node, "sum", [a.Index, b.Index], CurvatureRules.Sum(a.Curvature, b.Curvature), a.Sign + b.Sign);
                    }
                case BinaryExpression { Operator: "-" } difference:
                    {
                        var (a, b) = (At(Visit(difference.Left)), At(Visit(difference.Right)));
                        return Add(node, "difference", [a.Index, b.Index], CurvatureRules.Sum(a.Curvature, b.Curvature.Negate()), a.Sign + b.Sign.Negate());
                    }
                case BinaryExpression { Operator: "*" } product:
                    return Product(node, product.Left, product.Right);
                case BinaryExpression { Operator: "/" } quotient:
                    return Quotient(node, quotient.Left, quotient.Right);
                case BinaryExpression { Operator: "^" } power:
                    return Power(node, power.Left, power.Right);
                case FunctionExpression call:
                    return Function(node, call);
                default:
                    return Unknown(node, "no rule covers this kind of expression");
            }
        }

        private int Unknown(ExpressionNode node, string why, IEnumerable<int>? arguments = null, Sign? sign = null) =>
            Add(node, "unknown", arguments ?? [], Curvature.Unknown, sign ?? Sign.Unknown, why);

        private int Product(ExpressionNode node, ExpressionNode left, ExpressionNode right)
        {
            if (IsConstant(left) || IsConstant(right))
            {
                var (c, g) = IsConstant(left) ? (At(Visit(left)), At(Visit(right))) : (At(Visit(right)), At(Visit(left)));
                var args = IsConstant(left) ? new[] { c.Index, g.Index } : [g.Index, c.Index];
                return Add(node, "scale", args, Scaled(g.Curvature, c.Sign), c.Sign * g.Sign);
            }
            // u·ln(u) with u affine: convex on u > 0 (x log x).
            foreach (var (u, l) in new[] { (left, right), (right, left) })
            {
                if (l is FunctionExpression { Name: "ln" or "log", Arguments: [var inner] } && inner.CanonicalForm == u.CanonicalForm && AffineForm.TryRead(u, domain.Variables) is not null)
                {
                    var a = At(Visit(u));
                    if (!a.Sign.IsPositive) return Unknown(node, "u·ln(u) needs u positive on the domain", [a.Index]);
                    return Add(node, "x-ln-x", [a.Index], Curvature.Convex, Sign.Unknown);
                }
            }
            var (p, q) = (At(Visit(left)), At(Visit(right)));
            return Unknown(node, "no rule covers a product of two factors that both depend on the variables", [p.Index, q.Index], p.Sign * q.Sign);
        }

        private int Quotient(ExpressionNode node, ExpressionNode left, ExpressionNode right)
        {
            if (IsConstant(right))
            {
                var (g, c) = (At(Visit(left)), At(Visit(right)));
                if (c.Sign.Zero) return Unknown(node, "the divisor is not known to be nonzero", [g.Index, c.Index]);
                return Add(node, "scale-divide", [g.Index, c.Index], Scaled(g.Curvature, c.Sign), g.Sign * c.Sign);
            }
            if (left is BinaryExpression { Operator: "^", Left: var u, Right: var two } && Ex.TryRational(two, out var exponent) && exponent == new Rational(2, 1)
                && AffineForm.TryRead(u, domain.Variables) is { IsConstant: false })
            {
                var (a, v) = (At(Visit(u)), At(Visit(right)));
                if (!v.Sign.IsPositive) return Unknown(node, "u²/v needs v positive on the domain", [a.Index, v.Index]);
                var curvature = Compose(Curvature.Convex, [(a.Curvature, Monotone.None), (v.Curvature, Monotone.Decreasing)]);
                return Add(node, "quad-over-lin", [a.Index, v.Index], curvature, Sign.NonNegative,
                    curvature == Curvature.Unknown ? "u²/v is convex and nonincreasing in v, so v must be concave" : "");
            }
            if (IsConstant(left))
            {
                var (c, g) = (At(Visit(left)), At(Visit(right)));
                Curvature inverse;
                if (g.Sign.IsPositive) inverse = Compose(Curvature.Convex, [(g.Curvature, Monotone.Decreasing)]);
                else if (g.Sign.IsNegative) inverse = Compose(Curvature.Concave, [(g.Curvature, Monotone.Decreasing)]);
                else return Unknown(node, "1/g needs g of one strict sign on the domain", [c.Index, g.Index]);
                var sign = c.Sign * (g.Sign.IsPositive ? Sign.PositiveOnly : Sign.PositiveOnly.Negate());
                return Add(node, "reciprocal", [c.Index, g.Index], Scaled(inverse, c.Sign), sign);
            }
            var (p, q) = (At(Visit(left)), At(Visit(right)));
            return Unknown(node, "no rule covers a quotient of two expressions that both depend on the variables", [p.Index, q.Index],
                q.Sign.Zero ? Sign.Unknown : p.Sign * new Sign(q.Sign.Negative, false, q.Sign.Positive));
        }

        private int Power(ExpressionNode node, ExpressionNode baseNode, ExpressionNode exponentNode)
        {
            if (IsConstant(exponentNode) && Ex.TryRational(exponentNode, out var p))
            {
                // (u₁ ⋯ uₖ)^(1/k): the geometric mean, concave and nondecreasing in each uᵢ ≥ 0.
                var factors = Factors(baseNode);
                if (factors.Count >= 2 && p == new Rational(1, factors.Count) && factors.All(f => !IsConstant(f)))
                    return GeometricMean(node, factors);
                var b = At(Visit(baseNode));
                var (atom, monotone, sign, failure) = PowerAtom(p, b.Sign);
                if (failure is not null) return Unknown(node, failure, [b.Index]);
                return Add(node, "power", [b.Index], Compose(atom, [(b.Curvature, monotone)]), sign, $"exponent {ConvexText.Number(p)}");
            }
            if (IsConstant(baseNode) && !IsConstant(exponentNode))
            {
                // c^g = exp(g ln c): convex, nondecreasing in g for c ≥ 1 and nonincreasing for 0 < c ≤ 1.
                Monotone monotone;
                if (baseNode is NamedConstantExpression { Name: "e" }) monotone = Monotone.Increasing;
                else if (Ex.TryRational(baseNode, out var c) && c > Rational.Zero) monotone = c >= Rational.One ? Monotone.Increasing : Monotone.Decreasing;
                else return Unknown(node, "a power with a variable exponent needs a positive rational base or e");
                var g = At(Visit(exponentNode));
                return Add(node, "exp-base", [g.Index], Compose(Curvature.Convex, [(g.Curvature, monotone)]), Sign.PositiveOnly);
            }
            return Unknown(node, "no rule covers a power whose exponent is not a rational constant");
        }

        private int GeometricMean(ExpressionNode node, IReadOnlyList<ExpressionNode> factors)
        {
            var steps = factors.Select(f => At(Visit(f))).ToList();
            if (steps.Any(static s => !s.Sign.IsNonNegative)) return Unknown(node, "the geometric mean needs every factor nonnegative on the domain", steps.Select(static s => s.Index));
            var curvature = Compose(Curvature.Concave, steps.Select(static s => (s.Curvature, Monotone.Increasing)).ToList());
            return Add(node, "geo-mean", steps.Select(static s => s.Index), curvature, Sign.NonNegative);
        }

        private int Function(ExpressionNode node, FunctionExpression call)
        {
            switch (call)
            {
                case { Name: "exp", Arguments: [var u] }:
                    {
                        var a = At(Visit(u));
                        return Add(node, "exp", [a.Index], Compose(Curvature.Convex, [(a.Curvature, Monotone.Increasing)]), Sign.PositiveOnly);
                    }
                case { Name: "ln" or "log", Arguments: [FunctionExpression { Name: "det", Arguments: [MatrixExpression matrix] }] }:
                    return LogDet(node, matrix);
                case { Name: "ln" or "log", Arguments: [var u] } when LogSumExpTerms(u) is { } terms:
                    {
                        var steps = terms.Select(t => At(Visit(t))).ToList();
                        var curvature = Compose(Curvature.Convex, steps.Select(static s => (s.Curvature, Monotone.Increasing)).ToList());
                        return Add(node, "log-sum-exp", steps.Select(static s => s.Index), curvature, Sign.Unknown);
                    }
                case { Name: "ln" or "log", Arguments: [var u] }:
                    {
                        var a = At(Visit(u));
                        if (!a.Sign.IsPositive) return Unknown(node, "ln(u) needs u positive on the domain", [a.Index]);
                        return Add(node, "ln", [a.Index], Compose(Curvature.Concave, [(a.Curvature, Monotone.Increasing)]), Sign.Unknown);
                    }
                case { Name: "sqrt", Arguments: [var u] }:
                    {
                        var a = At(Visit(u));
                        if (!a.Sign.IsNonNegative) return Unknown(node, "√u needs u nonnegative on the domain", [a.Index]);
                        return Add(node, "sqrt", [a.Index], Compose(Curvature.Concave, [(a.Curvature, Monotone.Increasing)]), a.Sign.IsPositive ? Sign.PositiveOnly : Sign.NonNegative);
                    }
                case { Name: "abs", Arguments: [var u] }:
                    {
                        var a = At(Visit(u));
                        return Add(node, "abs", [a.Index], Compose(Curvature.Convex, [(a.Curvature, BySign(a.Sign))]), a.Sign.Zero ? Sign.NonNegative : Sign.PositiveOnly);
                    }
                case { Name: "cosh", Arguments: [var u] }:
                    {
                        var a = At(Visit(u));
                        return Add(node, "cosh", [a.Index], Compose(Curvature.Convex, [(a.Curvature, BySign(a.Sign))]), Sign.PositiveOnly);
                    }
                case { Name: "max" or "min", Arguments.Length: >= 2 }:
                    {
                        var steps = call.Arguments.Select(a => At(Visit(a))).ToList();
                        var max = call.Name == "max";
                        var curvature = Compose(max ? Curvature.Convex : Curvature.Concave, steps.Select(static s => (s.Curvature, Monotone.Increasing)).ToList());
                        var sign = max
                            ? new Sign(steps.All(static s => s.Sign.Negative), steps.Any(static s => s.Sign.Zero) || (steps.Any(static s => s.Sign.Negative) && steps.Any(static s => s.Sign.Positive)), steps.Any(static s => s.Sign.Positive))
                            : new Sign(steps.Any(static s => s.Sign.Negative), steps.Any(static s => s.Sign.Zero) || (steps.Any(static s => s.Sign.Negative) && steps.Any(static s => s.Sign.Positive)), steps.All(static s => s.Sign.Positive));
                        return Add(node, call.Name, steps.Select(static s => s.Index), curvature, sign);
                    }
                case { Name: "norm", Arguments: [FunctionExpression { Name: "vector" } vector] }:
                    {
                        var steps = vector.Arguments.Select(a => At(Visit(a))).ToList();
                        var curvature = Compose(Curvature.Convex, steps.Select(s => (s.Curvature, BySign(s.Sign))).ToList());
                        return Add(node, "norm", steps.Select(static s => s.Index), curvature, Sign.NonNegative);
                    }
                default:
                    return Unknown(node, $"{call.Name} is not in the atom library");
            }
        }

        private int LogDet(ExpressionNode node, MatrixExpression matrix)
        {
            if (matrix.Rows != matrix.Columns) return Unknown(node, "log det needs a square matrix");
            if (!domain.PositiveDefinite.Any(m => m.CanonicalForm == matrix.CanonicalForm))
                return Unknown(node, "log det needs the domain to declare the matrix positive definite, as posdef(M)");
            for (var i = 0; i < matrix.Rows; i++)
                for (var j = 0; j < matrix.Columns; j++)
                    if (AffineForm.TryRead(matrix[i, j], domain.Variables) is null || matrix[i, j].CanonicalForm != matrix[j, i].CanonicalForm)
                        return Unknown(node, "log det needs a symmetric matrix whose entries are affine in the variables");
            return Add(node, "log-det", [], Curvature.Concave, Sign.Unknown, "log det is concave on the positive definite matrices, and the matrix is affine");
        }

        /// <summary>The exponents of ln(Σ exp(uᵢ) + c) with c ≥ 0 a constant, or null when u is not such a sum.</summary>
        private List<ExpressionNode>? LogSumExpTerms(ExpressionNode u)
        {
            var terms = new List<ExpressionNode>();
            var exponents = new List<ExpressionNode>();
            Flatten(u, terms);
            if (terms.Count < 2) return null;
            foreach (var term in terms)
            {
                if (term is FunctionExpression { Name: "exp", Arguments: [var e] }) exponents.Add(e);
                else if (term is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" }, Right: var e2 }) exponents.Add(e2);
                else if (!(Ex.TryRational(term, out var c) && c > Rational.Zero)) return null;
            }
            return exponents.Count == 0 ? null : exponents;

            static void Flatten(ExpressionNode n, List<ExpressionNode> into)
            {
                if (n is BinaryExpression { Operator: "+" } s) { Flatten(s.Left, into); Flatten(s.Right, into); }
                else into.Add(n);
            }
        }

        private static List<ExpressionNode> Factors(ExpressionNode node)
        {
            var into = new List<ExpressionNode>();
            Walk(node);
            return into;
            void Walk(ExpressionNode n)
            {
                if (n is BinaryExpression { Operator: "*" } m) { Walk(m.Left); Walk(m.Right); }
                else into.Add(n);
            }
        }

        // ---- strict terms ---------------------------------------------------------------------------------------------------------------------

        internal (ImmutableArray<DcpStrictTerm> Convex, ImmutableArray<DcpStrictTerm> Concave) StrictTerms(ExpressionNode f)
        {
            var convex = new List<DcpStrictTerm>();
            var concave = new List<DcpStrictTerm>();
            foreach (var (term, sign) in Summands(f, 1))
            {
                if (!_stepOf.TryGetValue(term, out var index)) continue;
                var step = At(index);
                if (step.Arguments.Length != 1) continue;
                var argument = At(step.Arguments[0]);
                if (AffineForm.TryRead(argument.Node, domain.Variables) is not { } affine || affine.Variables.ToList() is not [var variable]) continue;
                var strictness = StrictAtom(step, argument.Sign);
                if (strictness == 0) continue;
                if (strictness * sign > 0) convex.Add(new(index, variable));
                else concave.Add(new(index, variable));
            }
            return ([.. convex], [.. concave]);
        }

        /// <summary>+1 for a strictly convex atom, −1 for a strictly concave one, 0 otherwise.</summary>
        private static int StrictAtom(DcpStep step, Sign argument)
        {
            switch (step.Rule)
            {
                case "exp" or "exp-base" or "cosh" or "x-ln-x":
                    return 1;
                case "ln" or "sqrt":
                    return -1;
                case "power":
                    if (!step.Note.StartsWith("exponent ", StringComparison.Ordinal) || !ConvexText.TryParseNumber(step.Note["exponent ".Length..], out var p)) return 0;
                    return PowerAtom(p, argument) is { Failure: null } atom && p != Rational.One && p != Rational.Zero ? (atom.Atom == Curvature.Convex ? 1 : -1) : 0;
                default:
                    return 0;
            }
        }

        private IEnumerable<(ExpressionNode Term, int Sign)> Summands(ExpressionNode node, int sign)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "+" } s:
                    return Summands(s.Left, sign).Concat(Summands(s.Right, sign));
                case BinaryExpression { Operator: "-" } d:
                    return Summands(d.Left, sign).Concat(Summands(d.Right, -sign));
                case UnaryExpression { Operator: "-", Operand: var o }:
                    return Summands(o, -sign);
                case BinaryExpression { Operator: "*" } m when Ex.TryRational(m.Left, out var c) && c != Rational.Zero:
                    return Summands(m.Right, c > Rational.Zero ? sign : -sign);
                case BinaryExpression { Operator: "*" } m when Ex.TryRational(m.Right, out var c) && c != Rational.Zero:
                    return Summands(m.Left, c > Rational.Zero ? sign : -sign);
                case BinaryExpression { Operator: "/" } q when Ex.TryRational(q.Right, out var c) && c != Rational.Zero:
                    return Summands(q.Left, c > Rational.Zero ? sign : -sign);
                default:
                    return [(node, sign)];
            }
        }
    }

    // ---- atom facts -------------------------------------------------------------------------------------------------------------------------

    internal static Monotone BySign(Sign argument) =>
        argument.IsNonNegative ? Monotone.Increasing : argument.IsNonPositive ? Monotone.Decreasing : Monotone.None;

    /// <summary>
    /// x^p on the sign of its base: for an even p ≥ 2 convex everywhere; for p ≥ 1 otherwise convex and nondecreasing on x ≥ 0, and for an odd integer p ≥ 3
    /// concave and nondecreasing on x ≤ 0; for 0 &lt; p &lt; 1 concave and nondecreasing on x ≥ 0; for p &lt; 0 convex and nonincreasing on x &gt; 0, and on
    /// x &lt; 0 for an integer p convex and nondecreasing (p even) or concave and nonincreasing (p odd).
    /// </summary>
    internal static (Curvature Atom, Monotone Monotone, Sign Sign, string? Failure) PowerAtom(Rational p, Sign b)
    {
        var integer = p.Denominator.IsOne;
        var even = integer && p.Numerator.IsEven;
        if (p == Rational.Zero) return (Curvature.Constant, Monotone.None, Sign.PositiveOnly, null);
        if (p == Rational.One) return (Curvature.Affine, Monotone.Increasing, b, null);
        if (p > Rational.One)
        {
            if (even) return (Curvature.Convex, BySign(b), b.Zero ? Sign.NonNegative : Sign.PositiveOnly, null);
            if (b.IsNonNegative) return (Curvature.Convex, Monotone.Increasing, b, null);
            if (integer && b.IsNonPositive) return (Curvature.Concave, Monotone.Increasing, b, null);
            return (Curvature.Unknown, Monotone.None, Sign.Unknown, $"u^{ConvexText.Number(p)} needs u of one sign on the domain (nonnegative{(integer ? " or nonpositive" : "")})");
        }
        if (p > Rational.Zero)
            return b.IsNonNegative
                ? (Curvature.Concave, Monotone.Increasing, b, null)
                : (Curvature.Unknown, Monotone.None, Sign.Unknown, $"u^{ConvexText.Number(p)} needs u nonnegative on the domain");
        if (b.IsPositive) return (Curvature.Convex, Monotone.Decreasing, Sign.PositiveOnly, null);
        if (integer && b.IsNegative)
            return even ? (Curvature.Convex, Monotone.Increasing, Sign.PositiveOnly, null) : (Curvature.Concave, Monotone.Decreasing, Sign.PositiveOnly.Negate(), null);
        return (Curvature.Unknown, Monotone.None, Sign.Unknown, $"u^{ConvexText.Number(p)} needs u of one strict sign on the domain");
    }

    /// <summary>The composition rule for an atom of the given curvature applied to arguments with their curvature and the atom's monotonicity in each.</summary>
    internal static Curvature Compose(Curvature atom, IReadOnlyList<(Curvature Argument, Monotone Monotone)> arguments)
    {
        if (atom is Curvature.Unknown || arguments.Any(static a => a.Argument == Curvature.Unknown)) return Curvature.Unknown;
        if (arguments.All(static a => a.Argument == Curvature.Constant)) return Curvature.Constant;
        if (atom is Curvature.Constant) return Curvature.Constant;
        if (atom is Curvature.Affine) return arguments.Count == 1 ? (arguments[0].Monotone == Monotone.Decreasing ? arguments[0].Argument.Negate() : arguments[0].Argument) : Curvature.Unknown;
        bool Fits(Curvature argument, Monotone monotone, bool convex) =>
            argument is Curvature.Constant or Curvature.Affine
            || (argument == (convex ? Curvature.Convex : Curvature.Concave) && monotone == Monotone.Increasing)
            || (argument == (convex ? Curvature.Concave : Curvature.Convex) && monotone == Monotone.Decreasing);
        var isConvex = atom == Curvature.Convex;
        return arguments.All(a => Fits(a.Argument, a.Monotone, isConvex)) ? atom : Curvature.Unknown;
    }

    /// <summary>c·g: the curvature of g for c ≥ 0, flipped for c ≤ 0, and unknown for a constant of unknown sign unless g is affine.</summary>
    internal static Curvature Scaled(Curvature g, Sign c)
    {
        if (g is Curvature.Constant) return Curvature.Constant;
        if (c is { Negative: false, Zero: true, Positive: false }) return Curvature.Constant;
        if (c.IsNonNegative) return g;
        if (c.IsNonPositive) return g.Negate();
        return g == Curvature.Affine ? Curvature.Affine : Curvature.Unknown;
    }

    /// <summary>The sign of an expression without variables: exact for a rational, otherwise from an interval enclosure.</summary>
    internal static (Sign Sign, AmpStatus Status) ConstantSign(ExpressionNode node)
    {
        var (sign, status) = SecondVariation.ConstantSign(node);
        return sign is { } s ? (Sign.Of(s), status) : (Sign.Unknown, AmpStatus.Formal);
    }
}
