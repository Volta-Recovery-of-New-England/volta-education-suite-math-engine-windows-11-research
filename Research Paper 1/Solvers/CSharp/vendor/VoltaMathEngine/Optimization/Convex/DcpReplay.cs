using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// Checks a disciplined convex certificate against f and the domain without using <see cref="DisciplinedConvexity"/>. Every step must name a subexpression
/// of f, cite argument steps that come before it and are the node's operands, and conclude no more than its own rule tables allow: the curvature must be the
/// one the composition rule gives (or unknown, which claims nothing), and the sign must allow every sign the rule allows. The last step must be f itself.
/// A strict term must be a summand of f, with the right sign, of a strictly convex or strictly concave atom of an affine function of one variable.
/// </summary>
internal static class DcpReplay
{
    private enum M { Up, Down, Neither }

    internal static VerificationResult Verify(ExpressionNode f, ConvexDomain domain, string certificate)
    {
        try { return Check(f, domain, certificate); }
        catch (Exception ex) when (ex is FormatException or InvalidOperationException or ArgumentException or KeyNotFoundException or IndexOutOfRangeException)
        {
            return Invalid($"the certificate is malformed: {ex.Message}");
        }
    }

    private static VerificationResult Invalid(string reason) => new(VerificationVerdict.Invalid, reason);

    private static VerificationResult Check(ExpressionNode f, ConvexDomain domain, string certificate)
    {
        var lines = certificate.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        string Field(string key) => lines.Single(l => l.StartsWith(key + ": ", StringComparison.Ordinal))[(key.Length + 2)..];
        if (Field("format") != DisciplinedConvexity.Format) return Invalid("the format is not a disciplined convex certificate");
        if (Field("version") != DisciplinedConvexity.Version.ToString(CultureInfo.InvariantCulture)) return Invalid("the version is not supported");
        if (Field("variables") != string.Join(",", domain.Variables)) return Invalid("the variables do not match the domain");

        var nodes = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        foreach (var node in f.TraversePreOrder()) nodes.TryAdd(node.CanonicalForm, node);

        var steps = new List<(string Rule, int[] Args, Curvature Curvature, Sign Sign, ExpressionNode Node)>();
        foreach (var line in lines.Where(static l => l.StartsWith("step: ", StringComparison.Ordinal)))
        {
            var parts = line["step: ".Length..].Split(" | ");
            if (parts.Length != 6) return Invalid($"step {steps.Count} does not have six fields");
            if (int.Parse(parts[0], CultureInfo.InvariantCulture) != steps.Count) return Invalid($"step {steps.Count} is out of order");
            var rule = parts[1];
            var args = parts[2]["args=".Length..].Split(',', StringSplitOptions.RemoveEmptyEntries).Select(a => int.Parse(a, CultureInfo.InvariantCulture)).ToArray();
            if (args.Any(a => a < 0 || a >= steps.Count)) return Invalid($"step {steps.Count} cites a step that does not come before it");
            if (!CurvatureRules.TryParse(parts[3]["curvature=".Length..], out var curvature)) return Invalid($"step {steps.Count} has an unreadable curvature");
            if (!Sign.TryParse(parts[4]["sign=".Length..], out var sign)) return Invalid($"step {steps.Count} has an unreadable sign");
            var canonical = parts[5]["node=".Length..];
            if (!nodes.TryGetValue(canonical, out var node)) return Invalid($"step {steps.Count} names an expression that is not part of f");
            var operands = args.Select(a => steps[a]).ToList();
            var (expected, allowed, failure) = Rule(rule, node, operands.Select(o => (o.Node, o.Curvature, o.Sign)).ToList(), domain);
            if (failure is not null) return Invalid($"step {steps.Count} ({rule}): {failure}");
            if (curvature != Curvature.Unknown && curvature != expected) return Invalid($"step {steps.Count} ({rule}) claims {curvature.Word()} but the rule gives {expected.Word()}");
            if (!Covers(sign, allowed)) return Invalid($"step {steps.Count} ({rule}) claims the sign {sign.Code} but the rule allows {allowed.Code}");
            steps.Add((rule, args, curvature, sign, node));
        }
        if (steps.Count == 0) return Invalid("the certificate has no steps");
        var root = int.Parse(Field("result"), CultureInfo.InvariantCulture);
        if (root != steps.Count - 1 || steps[root].Node.CanonicalForm != f.CanonicalForm) return Invalid("the last step is not f");

        var summands = Summands(f, 1).ToList();
        foreach (var (key, convex) in new[] { ("strict-convex", true), ("strict-concave", false) })
            foreach (var item in Field(key).Split(',', StringSplitOptions.RemoveEmptyEntries))
            {
                var pair = item.Split(':');
                var index = int.Parse(pair[0], CultureInfo.InvariantCulture);
                var variable = pair[1];
                if (index < 0 || index >= steps.Count) return Invalid($"strict term {item} cites no step");
                var step = steps[index];
                var atom = StrictAtom(step.Rule, step.Node, step.Args.Select(a => steps[a].Sign).ToList());
                if (atom == 0 || step.Args.Length != 1) return Invalid($"strict term {item} is not a strictly convex or strictly concave atom");
                if (Affine(steps[step.Args[0]].Node, domain) is not { } affine || affine.Variables.Count() != 1 || affine.Variables.Single() != variable)
                    return Invalid($"strict term {item} is not an atom of an affine function of {variable} alone");
                var match = summands.Where(s => s.Node.CanonicalForm == step.Node.CanonicalForm).ToList();
                if (match.Count == 0 || match.Any(s => s.Sign * atom != (convex ? 1 : -1))) return Invalid($"strict term {item} is not a summand of f with the right sign");
            }
        return new(VerificationVerdict.Valid, $"{steps.Count} steps replayed");
    }

    private static bool Covers(Sign claimed, Sign allowed) =>
        (claimed.Negative || !allowed.Negative) && (claimed.Zero || !allowed.Zero) && (claimed.Positive || !allowed.Positive);

    private static readonly Sign Any = new(true, true, true);
    private static readonly Sign Pos = new(false, false, true);
    private static readonly Sign NonNeg = new(false, true, true);

    /// <summary>The curvature and sign a rule gives, or why the rule does not apply to this node and these operands.</summary>
    private static (Curvature Curvature, Sign Sign, string? Failure) Rule(string rule, ExpressionNode node, List<(ExpressionNode Node, Curvature Curvature, Sign Sign)> a, ConvexDomain domain)
    {
        bool Operands(params ExpressionNode[] expected) => expected.Length == a.Count && expected.Zip(a).All(p => p.First.CanonicalForm == p.Second.Node.CanonicalForm);
        (Curvature, Sign, string?) Fail(string why) => (Curvature.Unknown, Any, why);
        var isConstant = !domain.Variables.Any(v => Ex.Mentions(node, v));
        switch (rule)
        {
            case "constant":
                {
                    if (!isConstant || a.Count != 0) return Fail("the node depends on a variable");
                    var (s, _) = SecondVariation.ConstantSign(node);
                    return (Curvature.Constant, s is { } k ? new Sign(k < 0, k == 0, k > 0) : Any, null);
                }
            case "variable" or "affine":
                {
                    if (a.Count != 0 || Affine(node, domain) is not { } form) return Fail("the node is not affine");
                    if (rule == "variable" && node is not SymbolExpression) return Fail("the node is not a variable");
                    return (Curvature.Affine, AffineSign(form, domain), null);
                }
            case "negate" when node is UnaryExpression { Operator: "-", Operand: var o } && Operands(o):
                return (Flip(a[0].Curvature), new(a[0].Sign.Positive, a[0].Sign.Zero, a[0].Sign.Negative), null);
            case "identity" when node is UnaryExpression { Operator: "+", Operand: var o } && Operands(o):
                return (a[0].Curvature, a[0].Sign, null);
            case "sum" when node is BinaryExpression { Operator: "+", Left: var l, Right: var r } && Operands(l, r):
                return (Add(a[0].Curvature, a[1].Curvature), Plus(a[0].Sign, a[1].Sign), null);
            case "difference" when node is BinaryExpression { Operator: "-", Left: var l, Right: var r } && Operands(l, r):
                return (Add(a[0].Curvature, Flip(a[1].Curvature)), Plus(a[0].Sign, new(a[1].Sign.Positive, a[1].Sign.Zero, a[1].Sign.Negative)), null);
            case "scale" when node is BinaryExpression { Operator: "*", Left: var l, Right: var r } && (Operands(l, r) || Operands(r, l)):
                {
                    var (c, g) = a[0].Curvature == Curvature.Constant ? (a[0], a[1]) : (a[1], a[0]);
                    if (c.Curvature != Curvature.Constant) return Fail("neither factor is constant");
                    return (Scale(g.Curvature, c.Sign), Times(c.Sign, g.Sign), null);
                }
            case "scale-divide" when node is BinaryExpression { Operator: "/", Left: var l, Right: var r } && Operands(l, r):
                if (a[1].Curvature != Curvature.Constant || a[1].Sign.Zero) return Fail("the divisor is not a nonzero constant");
                return (Scale(a[0].Curvature, a[1].Sign), Times(a[0].Sign, a[1].Sign), null);
            case "reciprocal" when node is BinaryExpression { Operator: "/", Left: var l, Right: var r } && Operands(l, r):
                {
                    if (a[0].Curvature != Curvature.Constant) return Fail("the numerator is not constant");
                    var g = a[1];
                    Curvature inverse;
                    Sign sign;
                    if (!g.Sign.Negative && !g.Sign.Zero) (inverse, sign) = (Compose(Curvature.Convex, (g.Curvature, M.Down)), Pos);
                    else if (!g.Sign.Positive && !g.Sign.Zero) (inverse, sign) = (Compose(Curvature.Concave, (g.Curvature, M.Down)), new(true, false, false));
                    else return Fail("the denominator is not of one strict sign");
                    return (Scale(inverse, a[0].Sign), Times(a[0].Sign, sign), null);
                }
            case "power" when node is BinaryExpression { Operator: "^", Left: var b, Right: var e } && Operands(b) && Ex.TryRational(e, out var p):
                {
                    var (atom, mono, sign) = Power(p, a[0].Sign);
                    if (atom == Curvature.Unknown) return Fail("the base does not have the sign this power needs");
                    return (Compose(atom, (a[0].Curvature, mono)), sign, null);
                }
            case "exp-base" when node is BinaryExpression { Operator: "^", Left: var b, Right: var e } && Operands(e):
                {
                    M mono;
                    if (b is NamedConstantExpression { Name: "e" }) mono = M.Up;
                    else if (Ex.TryRational(b, out var c) && c > Rational.Zero) mono = c >= Rational.One ? M.Up : M.Down;
                    else return Fail("the base is not e or a positive rational");
                    return (Compose(Curvature.Convex, (a[0].Curvature, mono)), Pos, null);
                }
            case "exp" when node is FunctionExpression { Name: "exp", Arguments: [var u] } && Operands(u):
                return (Compose(Curvature.Convex, (a[0].Curvature, M.Up)), Pos, null);
            case "ln" when node is FunctionExpression { Name: "ln" or "log", Arguments: [var u] } && Operands(u):
                if (a[0].Sign.Negative || a[0].Sign.Zero) return Fail("the argument is not positive");
                return (Compose(Curvature.Concave, (a[0].Curvature, M.Up)), Any, null);
            case "sqrt" when node is FunctionExpression { Name: "sqrt", Arguments: [var u] } && Operands(u):
                if (a[0].Sign.Negative) return Fail("the argument is not nonnegative");
                return (Compose(Curvature.Concave, (a[0].Curvature, M.Up)), a[0].Sign.Zero ? NonNeg : Pos, null);
            case "abs" when node is FunctionExpression { Name: "abs", Arguments: [var u] } && Operands(u):
                return (Compose(Curvature.Convex, (a[0].Curvature, BySign(a[0].Sign))), a[0].Sign.Zero ? NonNeg : Pos, null);
            case "cosh" when node is FunctionExpression { Name: "cosh", Arguments: [var u] } && Operands(u):
                return (Compose(Curvature.Convex, (a[0].Curvature, BySign(a[0].Sign))), Pos, null);
            case "max" or "min" when node is FunctionExpression { Name: var name, Arguments: var args } && name == rule && args.Length >= 2 && Operands([.. args]):
                {
                    var curvature = Compose(rule == "max" ? Curvature.Convex : Curvature.Concave, [.. a.Select(static x => (x.Curvature, M.Up))]);
                    var mixed = a.Any(static x => x.Sign.Zero) || (a.Any(static x => x.Sign.Negative) && a.Any(static x => x.Sign.Positive));
                    var sign = rule == "max"
                        ? new Sign(a.All(static x => x.Sign.Negative), mixed, a.Any(static x => x.Sign.Positive))
                        : new Sign(a.Any(static x => x.Sign.Negative), mixed, a.All(static x => x.Sign.Positive));
                    return (curvature, sign, null);
                }
            case "norm" when node is FunctionExpression { Name: "norm", Arguments: [FunctionExpression { Name: "vector", Arguments: var items }] } && Operands([.. items]):
                return (Compose(Curvature.Convex, [.. a.Select(static x => (x.Curvature, BySign(x.Sign)))]), NonNeg, null);
            case "log-sum-exp" when node is FunctionExpression { Name: "ln" or "log", Arguments: [var u] } && Exponents(u) is { } exponents && Operands([.. exponents]):
                return (Compose(Curvature.Convex, [.. a.Select(static x => (x.Curvature, M.Up))]), Any, null);
            case "geo-mean" when Mean(node) is { } factors && Operands([.. factors]):
                if (a.Any(static x => x.Sign.Negative)) return Fail("a factor is not nonnegative");
                return (Compose(Curvature.Concave, [.. a.Select(static x => (x.Curvature, M.Up))]), NonNeg, null);
            case "x-ln-x" when node is BinaryExpression { Operator: "*", Left: var l, Right: var r }:
                {
                    var (u, log) = r is FunctionExpression { Name: "ln" or "log" } ? (l, r) : (r, l);
                    if (log is not FunctionExpression { Name: "ln" or "log", Arguments: [var inner] } || inner.CanonicalForm != u.CanonicalForm || !Operands(u) || Affine(u, domain) is null)
                        return Fail("the node is not u·ln(u) with u affine");
                    if (a[0].Sign.Negative || a[0].Sign.Zero) return Fail("u is not positive");
                    return (Curvature.Convex, Any, null);
                }
            case "quad-over-lin" when node is BinaryExpression { Operator: "/", Left: BinaryExpression { Operator: "^", Left: var u, Right: var two }, Right: var v }
                                      && Ex.TryRational(two, out var t) && t == new Rational(2, 1) && Operands(u, v):
                if (Affine(u, domain) is not { } fu || fu.IsConstant) return Fail("u is not a nonconstant affine function");
                if (a[1].Sign.Negative || a[1].Sign.Zero) return Fail("v is not positive");
                return (Compose(Curvature.Convex, (a[0].Curvature, M.Neither), (a[1].Curvature, M.Down)), NonNeg, null);
            case "log-det" when node is FunctionExpression { Name: "ln" or "log", Arguments: [FunctionExpression { Name: "det", Arguments: [MatrixExpression matrix] }] } && a.Count == 0:
                {
                    if (!domain.PositiveDefinite.Any(m => m.CanonicalForm == matrix.CanonicalForm)) return Fail("the domain does not declare the matrix positive definite");
                    for (var i = 0; i < matrix.Rows; i++)
                        for (var j = 0; j < matrix.Columns; j++)
                            if (Affine(matrix[i, j], domain) is null || matrix[i, j].CanonicalForm != matrix[j, i].CanonicalForm) return Fail("the matrix is not affine and symmetric");
                    return (Curvature.Concave, Any, null);
                }
            case "unknown":
                {
                    var sign = node switch
                    {
                        BinaryExpression { Operator: "*", Left: var l, Right: var r } when a.Count == 2 && Operands(l, r) => Times(a[0].Sign, a[1].Sign),
                        BinaryExpression { Operator: "/", Left: var l, Right: var r } when a.Count == 2 && Operands(l, r) && !a[1].Sign.Zero =>
                            Times(a[0].Sign, new Sign(a[1].Sign.Negative, false, a[1].Sign.Positive)),
                        _ => Any,
                    };
                    return (Curvature.Unknown, sign, null);
                }
            default:
                return Fail("the rule does not apply to this node and these operands");
        }
    }

    // ---- independent rule tables ------------------------------------------------------------------------------------------------------------

    private static Curvature Flip(Curvature c) => c == Curvature.Convex ? Curvature.Concave : c == Curvature.Concave ? Curvature.Convex : c;

    private static Curvature Add(Curvature x, Curvature y)
    {
        if (x == Curvature.Unknown || y == Curvature.Unknown) return Curvature.Unknown;
        if (x == Curvature.Constant) return y;
        if (y == Curvature.Constant) return x;
        if (x == Curvature.Affine) return y;
        if (y == Curvature.Affine) return x;
        return x == y ? x : Curvature.Unknown;
    }

    private static Sign Plus(Sign x, Sign y) =>
        new(x.Negative || y.Negative, (x.Zero && y.Zero) || (x.Negative && y.Positive) || (x.Positive && y.Negative), x.Positive || y.Positive);

    private static Sign Times(Sign x, Sign y) =>
        new((x.Negative && y.Positive) || (x.Positive && y.Negative), x.Zero || y.Zero, (x.Positive && y.Positive) || (x.Negative && y.Negative));

    private static Curvature Scale(Curvature g, Sign c)
    {
        if (g == Curvature.Constant || (!c.Negative && !c.Positive)) return Curvature.Constant;
        if (!c.Negative) return g;
        if (!c.Positive) return Flip(g);
        return g == Curvature.Affine ? Curvature.Affine : Curvature.Unknown;
    }

    private static M BySign(Sign s) => !s.Negative ? M.Up : !s.Positive ? M.Down : M.Neither;

    private static Curvature Compose(Curvature atom, params (Curvature Argument, M Monotone)[] arguments)
    {
        if (atom == Curvature.Unknown || arguments.Any(static x => x.Argument == Curvature.Unknown)) return Curvature.Unknown;
        if (atom == Curvature.Constant || arguments.All(static x => x.Argument == Curvature.Constant)) return Curvature.Constant;
        if (atom == Curvature.Affine)
            return arguments.Length == 1 ? (arguments[0].Monotone == M.Down ? Flip(arguments[0].Argument) : arguments[0].Argument) : Curvature.Unknown;
        foreach (var (argument, monotone) in arguments)
        {
            if (argument is Curvature.Constant or Curvature.Affine) continue;
            var same = argument == atom;
            if (same && monotone == M.Up) continue;
            if (!same && monotone == M.Down) continue;
            return Curvature.Unknown;
        }
        return atom;
    }

    private static (Curvature Atom, M Monotone, Sign Sign) Power(Rational p, Sign b)
    {
        var integer = p.Denominator.IsOne;
        var even = integer && p.Numerator.IsEven;
        var negative = new Sign(true, false, false);
        if (p == Rational.Zero) return (Curvature.Constant, M.Neither, Pos);
        if (p == Rational.One) return (Curvature.Affine, M.Up, b);
        if (p > Rational.One)
        {
            if (even) return (Curvature.Convex, BySign(b), b.Zero ? NonNeg : Pos);
            if (!b.Negative) return (Curvature.Convex, M.Up, b);
            if (integer && !b.Positive) return (Curvature.Concave, M.Up, b);
            return (Curvature.Unknown, M.Neither, Any);
        }
        if (p > Rational.Zero) return !b.Negative ? (Curvature.Concave, M.Up, b) : (Curvature.Unknown, M.Neither, Any);
        if (!b.Negative && !b.Zero) return (Curvature.Convex, M.Down, Pos);
        if (integer && !b.Positive && !b.Zero) return even ? (Curvature.Convex, M.Up, Pos) : (Curvature.Concave, M.Down, negative);
        return (Curvature.Unknown, M.Neither, Any);
    }

    private static int StrictAtom(string rule, ExpressionNode node, List<Sign> argumentSigns)
    {
        switch (rule)
        {
            case "exp" or "exp-base" or "cosh" or "x-ln-x": return 1;
            case "ln" or "sqrt": return -1;
            case "power" when node is BinaryExpression { Right: var e } && Ex.TryRational(e, out var p) && argumentSigns.Count == 1 && p != Rational.Zero && p != Rational.One:
                {
                    var (atom, _, _) = Power(p, argumentSigns[0]);
                    return atom == Curvature.Convex ? 1 : atom == Curvature.Concave ? -1 : 0;
                }
            default: return 0;
        }
    }

    /// <summary>The affine form of a node in the variables, or null when it is not affine.</summary>
    private static AffineForm? Affine(ExpressionNode node, ConvexDomain domain) =>
        Ex.FreeSymbols(node).Any(s => !domain.Variables.Contains(s)) ? null : AffineForm.TryRead(node, domain.Variables);

    /// <summary>The signs an affine function takes on the box of the ranges, from its infimum and supremum and whether they are attained.</summary>
    private static Sign AffineSign(AffineForm form, ConvexDomain domain)
    {
        Rational? low = form.Constant, high = form.Constant;
        bool lowAttained = true, highAttained = true;
        foreach (var (v, c) in form.Coefficients)
        {
            if (c == Rational.Zero) continue;
            var r = domain.Ranges.Single(x => x.Name == v);
            var (lo, loClosed, hi, hiClosed) = c > Rational.Zero ? (r.Lower, r.LowerClosed, r.Upper, r.UpperClosed) : (r.Upper, r.UpperClosed, r.Lower, r.LowerClosed);
            low = low is { } l && lo is { } x1 ? l + c * x1 : null;
            high = high is { } h && hi is { } x2 ? h + c * x2 : null;
            lowAttained &= loClosed;
            highAttained &= hiClosed;
        }
        var negative = low is not { } a || a < Rational.Zero;
        var positive = high is not { } b || b > Rational.Zero;
        var zero = (low is not { } a2 || a2 < Rational.Zero || (a2 == Rational.Zero && lowAttained)) && (high is not { } b2 || b2 > Rational.Zero || (b2 == Rational.Zero && highAttained));
        return new(negative, zero, positive);
    }

    private static List<ExpressionNode>? Exponents(ExpressionNode u)
    {
        var terms = new List<ExpressionNode>();
        void Flatten(ExpressionNode n) { if (n is BinaryExpression { Operator: "+" } s) { Flatten(s.Left); Flatten(s.Right); } else terms.Add(n); }
        Flatten(u);
        if (terms.Count < 2) return null;
        var exponents = new List<ExpressionNode>();
        foreach (var t in terms)
        {
            if (t is FunctionExpression { Name: "exp", Arguments: [var e] }) exponents.Add(e);
            else if (t is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" }, Right: var e2 }) exponents.Add(e2);
            else if (!(Ex.TryRational(t, out var c) && c > Rational.Zero)) return null;
        }
        return exponents.Count == 0 ? null : exponents;
    }

    private static List<ExpressionNode>? Mean(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "^", Left: var b, Right: var e } || !Ex.TryRational(e, out var p)) return null;
        var factors = new List<ExpressionNode>();
        void Walk(ExpressionNode n) { if (n is BinaryExpression { Operator: "*" } m) { Walk(m.Left); Walk(m.Right); } else factors.Add(n); }
        Walk(b);
        return factors.Count >= 2 && p == new Rational(1, factors.Count) ? factors : null;
    }

    private static IEnumerable<(ExpressionNode Node, int Sign)> Summands(ExpressionNode node, int sign)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+", Left: var l, Right: var r }:
                foreach (var s in Summands(l, sign).Concat(Summands(r, sign))) yield return s;
                break;
            case BinaryExpression { Operator: "-", Left: var l, Right: var r }:
                foreach (var s in Summands(l, sign).Concat(Summands(r, -sign))) yield return s;
                break;
            case UnaryExpression { Operator: "-", Operand: var o }:
                foreach (var s in Summands(o, -sign)) yield return s;
                break;
            case BinaryExpression { Operator: "*", Left: var l, Right: var r } when Ex.TryRational(l, out var c) && c != Rational.Zero:
                foreach (var s in Summands(r, c > Rational.Zero ? sign : -sign)) yield return s;
                break;
            case BinaryExpression { Operator: "*", Left: var l, Right: var r } when Ex.TryRational(r, out var c) && c != Rational.Zero:
                foreach (var s in Summands(l, c > Rational.Zero ? sign : -sign)) yield return s;
                break;
            case BinaryExpression { Operator: "/", Left: var l, Right: var r } when Ex.TryRational(r, out var c) && c != Rational.Zero:
                foreach (var s in Summands(l, c > Rational.Zero ? sign : -sign)) yield return s;
                break;
            default:
                yield return (node, sign);
                break;
        }
    }
}
