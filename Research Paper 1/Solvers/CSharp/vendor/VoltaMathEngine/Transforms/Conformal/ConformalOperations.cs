using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>
/// Calculator calls for counting and locating the zeros of an analytic function inside a contour (<c>argcount</c>, <c>argcountrect</c>, <c>rouche</c>,
/// <c>zeroisolate</c>, <c>delveslyness</c>) and for conformal maps (<c>confmobius3</c>, <c>confstd</c>, <c>confpower</c>, <c>confstrip</c>, <c>confcompose</c>,
/// <c>scprevert</c>, <c>scmap</c>, <c>scinverse</c>). Contour counts are floating point and never certified; a refusal starts with its machine code.
/// </summary>
internal static class ConformalOperations
{
    internal const string ArgumentCircleOperation = "argument-principle-circle";
    internal const string ArgumentRectangleOperation = "argument-principle-rectangle";
    internal const string RoucheOperation = "rouche-theorem";
    internal const string IsolateOperation = "zero-isolation";
    internal const string DelvesLynessOperation = "delves-lyness-zeros";
    internal const string MobiusOperation = "conformal-mobius-three-points";
    internal const string StandardOperation = "conformal-standard-map";
    internal const string PowerOperation = "conformal-power-map";
    internal const string StripOperation = "conformal-exp-map";
    internal const string ComposeOperation = "conformal-compose";
    internal const string PrevertexOperation = "schwarz-christoffel-prevertices";
    internal const string ScMapOperation = "schwarz-christoffel-map";
    internal const string ScInverseOperation = "schwarz-christoffel-inverse";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (ArgumentCircleOperation, "Zeros minus poles of f inside a circle by the argument principle, tracking the phase of f once around it", (e, _) => Run(e, "argcount", ArgumentCircleOperation, 5, 6, args => ArgumentCount(args, rectangle: false, ArgumentCircleOperation))),
        (ArgumentRectangleOperation, "Zeros minus poles of f inside a rectangle by the argument principle, tracking the phase of f once around it", (e, _) => Run(e, "argcountrect", ArgumentRectangleOperation, 6, 7, args => ArgumentCount(args, rectangle: true, ArgumentRectangleOperation))),
        (RoucheOperation, "Rouché's theorem for a pair f, g on a circle: checks |f - g| < |g| and gives the common zero count", (e, _) => Run(e, "rouche", RoucheOperation, 6, 6, Rouche)),
        (IsolateOperation, "Locates every zero of an analytic f in a rectangle by subdividing with the argument principle and refining each by Newton's method", (e, _) => Run(e, "zeroisolate", IsolateOperation, 6, 6, Isolate)),
        (DelvesLynessOperation, "Zeros of an analytic f inside a circle from the contour moments of f'/f, as an independent cross-check on isolation", (e, _) => Run(e, "delveslyness", DelvesLynessOperation, 5, 5, DelvesLyness)),
        (MobiusOperation, "The Möbius map through three point pairs in exact arithmetic, w = (az + b)/(cz + d), with inf allowed as a point", (e, _) => Run(e, "confmobius3", MobiusOperation, 6, 6, Mobius)),
        (StandardOperation, "A standard conformal map (cayley, cayleyinv, joukowski, expstrip, logupper, sqrtupper, squarequad) evaluated at a point of its domain", (e, _) => Run(e, "confstd", StandardOperation, 3, 3, Standard)),
        (PowerOperation, "The power map z^p from the sector lo·π < arg z < hi·π, evaluated at a point of the sector", (e, _) => Run(e, "confpower", PowerOperation, 5, 5, PowerCall)),
        (StripOperation, "The exponential map from the strip lo·π < Im z < hi·π onto a sector, evaluated at a point of the strip", (e, _) => Run(e, "confstrip", StripOperation, 4, 4, StripCall)),
        (ComposeOperation, "The composite of two standard conformal maps, refused unless the range of the first provably lies in the domain of the second", (e, _) => Run(e, "confcompose", ComposeOperation, 4, 4, Compose)),
        (PrevertexOperation, "Schwarz-Christoffel prevertices of a bounded simple polygon, solved numerically on the upper half-plane with the last corner at infinity", (e, _) => AtLeast(e, "scprevert", PrevertexOperation, 3, Prevertices)),
        (ScMapOperation, "The Schwarz-Christoffel map from the upper half-plane onto a polygon, evaluated at a point of the half-plane", (e, _) => AtLeast(e, "scmap", ScMapOperation, 4, ScMap)),
        (ScInverseOperation, "The inverse Schwarz-Christoffel map of a point inside a polygon, by Newton's method on the forward map", (e, _) => AtLeast(e, "scinverse", ScInverseOperation, 4, ScInverse)),
    ];

    internal static readonly string[] CallNames = ["argcount", "argcountrect", "rouche", "zeroisolate", "delveslyness", "confmobius3", "confstd", "confpower", "confstrip", "confcompose", "scprevert", "scmap", "scinverse"];

    // ---- plumbing ---------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int min, int max, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length >= min && call.Arguments.Length <= max
            ? Guard(operation, () => body(call.Arguments))
            : SymbolicResult.Failed(min == max ? $"The {operation} operation expects {name} with {min} arguments." : $"The {operation} operation expects {name} with {min} to {max} arguments.", operation);

    private static SymbolicResult AtLeast(ExpressionNode expression, string name, string operation, int minimum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length >= minimum
            ? Guard(operation, () => body(call.Arguments))
            : SymbolicResult.Failed($"The {operation} operation expects {name} with at least {minimum} arguments.", operation);

    private static SymbolicResult Guard(string operation, Func<SymbolicResult> body)
    {
        try
        {
            return body();
        }
        catch (ConformalRefusal refusal)
        {
            return Refused(refusal.Code, refusal.Detail, operation);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException or DivideByZeroException)
        {
            return Refused("unsupported:expression", exception.Message, operation);
        }
    }

    private static SymbolicResult Refused(string code, string message, string operation, IEnumerable<string>? notes = null)
    {
        var text = message.StartsWith(code, StringComparison.Ordinal) ? message : $"{code}: {message}";
        var failed = SymbolicResult.Failed(text, operation);
        var list = notes?.ToList();
        return list is { Count: > 0 } ? failed with { Notes = list } : failed;
    }

    private static SymbolicResult Done(string operation, ExpressionNode answer, ApproximationStatus status, params string[] notes) => ApproximationOperations.Report(operation, answer, status, notes);

    private static ExpressionNode Number(double value) => NumericalOperations.Number(value);

    private static ExpressionNode Point(Complex value) => Ex.Fn("vector", Number(value.Real), Number(value.Imaginary));

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static double Constant(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) ? value : throw new ConformalRefusal("invalid:argument", $"{what} must be a finite real number.");

    private static Rational Exact(ExpressionNode node, string what)
        => Ex.TryRational(node, out var value) ? value : throw new ConformalRefusal("invalid:argument", $"{what} must be an exact rational number.");

    private static Func<Complex, Complex> Function(ExpressionNode body, ExpressionNode variable, out string name)
    {
        if (variable is not SymbolExpression symbol) throw new ConformalRefusal("invalid:argument", "The second argument must be the variable name.");
        name = symbol.Name;
        var variableName = symbol.Name;
        body = RewriteQuotients(body);
        try { ComplexAnalysisOperations.EvalSample(body, variableName, new Complex(0.37, 0.23)); }
        catch (Exception exception) when (exception is not ConformalRefusal) { throw new ConformalRefusal("unsupported:expression", "The function can use + - * / powers exp ln sqrt sin cos tan cot sinh cosh tanh and constants only."); }
        return z => ComplexAnalysisOperations.EvalSample(body, variableName, z);
    }

    /// <summary>Writes tan, cot and tanh as quotients of functions the sampler evaluates, so that the poles of a quotient are found as poles.</summary>
    private static ExpressionNode RewriteQuotients(ExpressionNode node) => IntegrationEngine.Replace(node, n =>
    {
        if (n is not FunctionExpression { Arguments.Length: 1 } call) return null;
        var inner = RewriteQuotients(call.Arguments[0]);
        return call.Name switch
        {
            "tan" => Ex.Div(Ex.Fn("sin", inner), Ex.Fn("cos", inner)),
            "cot" => Ex.Div(Ex.Fn("cos", inner), Ex.Fn("sin", inner)),
            "tanh" => Ex.Div(Ex.Fn("sinh", inner), Ex.Fn("cosh", inner)),
            _ => null,
        };
    });

    /// <summary>True for an expression built only from the variable, constants, + - *, non-negative integer powers, exp, sin, cos, sinh and cosh, which is analytic everywhere.</summary>
    internal static bool IsEntire(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case LiteralExpression or NumericValueExpression or NamedConstantExpression: return true;
            case SymbolExpression s: return s.Name == variable || s.Name == "i";
            case UnaryExpression { Operator: "-" or "+", Operand: var o }: return IsEntire(o, variable);
            case BinaryExpression { Operator: "+" or "-" or "*" } b: return IsEntire(b.Left, variable) && IsEntire(b.Right, variable);
            case BinaryExpression { Operator: "^" } p: return Ex.TryRational(p.Right, out var e) && e.Denominator.IsOne && e.Numerator >= 0 && IsEntire(p.Left, variable);
            case FunctionExpression { Name: "exp" or "sin" or "cos" or "sinh" or "cosh", Arguments.Length: 1 } f: return IsEntire(f.Arguments[0], variable);
            default: return false;
        }
    }

    // ---- argument principle -----------------------------------------------------------------------------------------------------------

    private static SymbolicResult ArgumentCount(ImmutableArray<ExpressionNode> args, bool rectangle, string operation)
    {
        var f = Function(args[0], args[1], out var variable);
        var contour = rectangle
            ? Contour.Rectangle(Constant(args[2], "x0"), Constant(args[3], "y0"), Constant(args[4], "x1"), Constant(args[5], "y1"))
            : Contour.Circle(new Complex(Constant(args[2], "The centre real part"), Constant(args[3], "The centre imaginary part")), Constant(args[4], "The radius"));
        var extra = rectangle ? 6 : 5;
        int? stated = null;
        if (args.Length > extra)
        {
            var p = Exact(args[extra], "The pole count");
            if (!p.Denominator.IsOne || p < Rational.Zero || p > new Rational(1_000_000, 1)) throw new ConformalRefusal("invalid:argument", "The pole count must be a non-negative integer.");
            stated = (int)p.Numerator;
        }
        var entire = IsEntire(args[0], variable);
        var poles = stated ?? (entire ? 0 : (int?)null);
        var result = ArgumentPrinciple.ZerosMinusPoles(f, contour, poles);
        if (result.IsRefused) return Refused(result.Refusal!, result.Message, operation);
        var status = result.Status;
        var notes = new List<string> { result.Message };
        ExpressionNode answer;
        if (result.Zeros is { } zeros)
        {
            answer = Ex.Int(zeros);
            notes.Add(entire && stated is null
                ? $"The function is entire by its form, so it has no poles and the winding number {result.ZerosMinusPoles} is the number of zeros, with multiplicity."
                : $"Zeros = winding number {result.ZerosMinusPoles} + the stated pole count {poles}. The pole count was supplied, not checked, so the zero count holds if it is right.");
            if (!(entire && stated is null)) status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
        }
        else
        {
            answer = Ex.Int(result.ZerosMinusPoles);
            notes.Add("This is the number of zeros minus the number of poles, counted with multiplicity. Add the pole count as the last argument to get the zeros.");
        }
        notes.Add("The count is the phase winding of f along the contour. A zero or pole very close to the contour is reported as inconclusive, not guessed.");
        return Done(operation, answer, status, [.. notes]);
    }

    private static SymbolicResult Rouche(ImmutableArray<ExpressionNode> args)
    {
        var f = Function(args[0], args[2], out var variable);
        var g = Function(args[1], args[2], out _);
        var contour = Contour.Circle(new Complex(Constant(args[3], "The centre real part"), Constant(args[4], "The centre imaginary part")), Constant(args[5], "The radius"));
        RoucheResult? result = null;
        if (RPoly.TryParse(args[0], variable, out var fp) && RPoly.TryParse(args[1], variable, out var gp)
            && Ex.TryRational(args[3], out var cx) && Ex.TryRational(args[4], out var cy) && cy == Rational.Zero && Ex.TryRational(args[5], out var r))
            result = RoucheTheorem.ExactPair(Coefficients(fp), Coefficients(gp), cx, r);
        result ??= RoucheTheorem.Numerical(f, g, contour);
        if (result.IsRefused) return Refused(result.Refusal!, result.Message, RoucheOperation);
        return Done(RoucheOperation, Ex.Int(result.Zeros), result.Status, result.Message, $"Method: {result.Method}.");
    }

    private static Rational[] Coefficients(RPoly p) => Enumerable.Range(0, p.Degree + 1).Select(i => p[i]).ToArray();

    private static SymbolicResult Isolate(ImmutableArray<ExpressionNode> args)
    {
        var f = Function(args[0], args[1], out _);
        var found = ZeroLocalization.Isolate(f, null, Constant(args[2], "x0"), Constant(args[3], "y0"), Constant(args[4], "x1"), Constant(args[5], "y1"));
        return Located(found, IsolateOperation);
    }

    private static SymbolicResult DelvesLyness(ImmutableArray<ExpressionNode> args)
    {
        var f = Function(args[0], args[1], out _);
        var contour = Contour.Circle(new Complex(Constant(args[2], "The centre real part"), Constant(args[3], "The centre imaginary part")), Constant(args[4], "The radius"));
        return Located(ZeroLocalization.DelvesLyness(f, null, contour), DelvesLynessOperation);
    }

    private static SymbolicResult Located(ZeroSearchResult found, string operation)
    {
        if (found.IsRefused) return Refused(found.Refusal!, found.Message, operation);
        var entries = found.Zeros.Select(z => Ex.Fn("vector", Number(z.Location.Real), Number(z.Location.Imaginary), Ex.Int(z.Multiplicity)));
        var notes = new List<string> { found.Message };
        notes.AddRange(found.Zeros.Where(z => !string.IsNullOrEmpty(z.Note)).Select(z => z.Note));
        notes.AddRange(found.Unresolved);
        notes.Add("Each entry is vector(re, im, multiplicity).");
        return Done(operation, Ex.Fn("vector", [.. entries]), found.Status, [.. notes]);
    }

    // ---- conformal maps ---------------------------------------------------------------------------------------------------------------

    private static ComplexRational? GaussianPoint(ExpressionNode node, string what)
    {
        if (node is SymbolExpression { Name: "inf" }) return null;
        if (node is FunctionExpression { Name: "vector", Arguments.Length: 2 } v) return new(Exact(v.Arguments[0], what), Exact(v.Arguments[1], what));
        throw new ConformalRefusal("invalid:argument", $"{what} must be vector(x, y) with exact rational parts, or inf.");
    }

    private static SymbolicResult Mobius(ImmutableArray<ExpressionNode> args)
    {
        var z = new ComplexRational?[3];
        var w = new ComplexRational?[3];
        for (var k = 0; k < 3; k++) { z[k] = GaussianPoint(args[2 * k], $"Source point {k + 1}"); w[k] = GaussianPoint(args[2 * k + 1], $"Image point {k + 1}"); }
        var result = ConformalMaps.MobiusFromPoints(z, w);
        if (result.IsRefused) return Refused(result.Refusal!, result.Message, MobiusOperation);
        var map = result.Map!;
        var m = map.Matrix!.Value;
        var matrix = Ex.Fn("vector", Entry(m.A), Entry(m.B), Entry(m.C), Entry(m.D));
        var worst = 0.0;
        for (var k = 0; k < 3; k++)
        {
            if (z[k] is { } zk && w[k] is { } wk)
                worst = Math.Max(worst, (map.Forward(Mat2.ToComplex(zk)) - Mat2.ToComplex(wk)).Magnitude);
        }
        return Done(MobiusOperation, matrix, ApproximationStatus.Exact, map.Formula,
            $"The answer is vector(a, b, c, d), each entry vector(re, im), up to a common nonzero factor. Matrix {m}.",
            $"Determinant {Mat2.Text(m.Determinant)} is nonzero, so the map is a bijection of the sphere. The matrix comes from exact Gaussian-rational arithmetic; the largest check error on the finite pairs is {worst:G3}.");
    }

    private static ExpressionNode Entry(ComplexRational c) => Ex.Fn("vector", Ex.Rat(c.Re), Ex.Rat(c.Im));

    private static SymbolicResult MapAt(ConformalMap map, ExpressionNode xNode, ExpressionNode yNode, string operation, params string[] extra)
    {
        var probe = new Complex(Constant(xNode, "The point's real part"), Constant(yNode, "The point's imaginary part"));
        if (!map.Domain.Contains(probe)) return Refused("invalid:outside-domain", $"The point is not in the domain of the map, which is {map.Domain.Description}.", operation);
        var image = map.Forward(probe);
        var check = ConformalMaps.Check(map);
        var status = check.Passed ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        var notes = new List<string> { $"{map.Name}: {map.Formula}", $"Domain: {map.Domain.Description}. Range: {map.Range.Description}.", $"Derivative at the point: {Fmt(map.Derivative(probe))}.", check.Message };
        notes.AddRange(extra);
        if (!check.Passed) notes.Add("A sample check failed, so this map is not trusted.");
        return Done(operation, Point(image), status, [.. notes]);
    }

    private static string Fmt(Complex c) => $"{G(c.Real)}{(c.Imaginary < 0 ? "-" : "+")}{G(Math.Abs(c.Imaginary))}i";

    private static SymbolicResult Standard(ImmutableArray<ExpressionNode> args)
    {
        if (args[0] is not SymbolExpression name) throw new ConformalRefusal("invalid:argument", "The first argument must be a map name.");
        var made = ConformalMaps.NamedResult(name.Name);
        if (made.IsRefused) return Refused(made.Refusal!, made.Message, StandardOperation);
        return MapAt(made.Map!, args[1], args[2], StandardOperation);
    }

    private static SymbolicResult PowerCall(ImmutableArray<ExpressionNode> args)
    {
        var made = ConformalMaps.Power(Exact(args[0], "The exponent"), Exact(args[1], "The lower angle"), Exact(args[2], "The upper angle"));
        if (made.IsRefused) return Refused(made.Refusal!, made.Message, PowerOperation);
        return MapAt(made.Map!, args[3], args[4], PowerOperation);
    }

    private static SymbolicResult StripCall(ImmutableArray<ExpressionNode> args)
    {
        // Two angle arguments, then the point; the point's two parts follow, so this takes lo, hi, x and y.
        var made = ConformalMaps.Exponential(Exact(args[0], "The lower angle"), Exact(args[1], "The upper angle"));
        if (made.IsRefused) return Refused(made.Refusal!, made.Message, StripOperation);
        return MapAt(made.Map!, args[2], args[3], StripOperation);
    }

    private static SymbolicResult Compose(ImmutableArray<ExpressionNode> args)
    {
        if (args[0] is not SymbolExpression a || args[1] is not SymbolExpression b) throw new ConformalRefusal("invalid:argument", "The first two arguments must be map names.");
        var first = ConformalMaps.NamedResult(a.Name);
        if (first.IsRefused) return Refused(first.Refusal!, first.Message, ComposeOperation);
        var second = ConformalMaps.NamedResult(b.Name);
        if (second.IsRefused) return Refused(second.Refusal!, second.Message, ComposeOperation);
        var composed = ConformalMaps.Compose(first.Map!, second.Map!);
        if (composed.IsRefused) return Refused(composed.Refusal!, composed.Message, ComposeOperation);
        return MapAt(composed.Map!, args[2], args[3], ComposeOperation);
    }

    // ---- Schwarz-Christoffel ----------------------------------------------------------------------------------------------------------

    private static List<Complex> Corners(ImmutableArray<ExpressionNode> args, int from)
    {
        var corners = new List<Complex>();
        for (var k = from; k < args.Length; k++)
        {
            if (args[k] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } v) throw new ConformalRefusal("invalid:argument", "Every corner must be vector(x, y).");
            corners.Add(new Complex(Constant(v.Arguments[0], "A corner's x"), Constant(v.Arguments[1], "A corner's y")));
        }
        return corners;
    }

    /// <summary>The largest miss, relative to the polygon's diameter, that a preimage rounded to doubles may have and still be returned as the answer.</summary>
    private const double UnrepresentableMiss = 1e-9;

    /// <summary>
    /// The largest relative change in a gap that rounding the prevertex positions to doubles may cause for the positions to be returned as the answer:
    /// below it every gap keeps at least six digits in the listed positions. The full-precision gaps are always in the notes.
    /// </summary>
    private const double ListedGapError = 1e-6;

    private static SchwarzChristoffelResult SolveOrThrow(List<Complex> corners, string operation, out SymbolicResult? failure)
    {
        var solved = SchwarzChristoffel.Solve(corners);
        failure = solved.IsRefused ? Refused(solved.Refusal!, solved.Message, operation) : null;
        return solved;
    }

    private static string[] SolveNotes(SchwarzChristoffelResult s) =>
    [
        s.Message,
        $"Largest side-length condition left: {s.SideResidual:G3}. Largest corner miss: {s.VertexResidual:G3} of the polygon size. Doubling the quadrature nodes changed the conditions by {s.QuadratureDifference:G3}.",
        "The polygon is taken counterclockwise with its last corner at infinity; the first two prevertices are -1 and 1.",
    ];

    private static SymbolicResult Prevertices(ImmutableArray<ExpressionNode> args)
    {
        var solved = SolveOrThrow(Corners(args, 0), PrevertexOperation, out var failure);
        if (failure is not null) return failure;
        var map = solved.Map!;
        var gaps = $"Gaps between neighbouring prevertices: {string.Join(", ", map.Gaps.Select((g, k) => $"x{k + 2} - x{k + 1} = {g.ToString("R", CultureInfo.InvariantCulture)}"))}.";
        var gapError = map.RoundedGapError();
        if (gapError > ListedGapError)
            return Refused("resource-limited:prevertex-unrepresentable",
                $"The prevertices were solved, but they crowd together so closely that their positions rounded to doubles change a gap by up to {gapError:G3} of itself, so a list of positions would not determine the map. The gaps, which keep full precision, are in the notes.",
                PrevertexOperation, [.. SolveNotes(solved), gaps]);
        var notes = new List<string>(SolveNotes(solved)) { gaps, $"The answer lists the {map.Prevertices.Count} finite prevertices; the last corner's prevertex is at infinity." };
        if (!map.PositionsExact)
            notes.Add($"Each listed position is the nearest double to the prevertex, but the prevertices crowd together, so a gap recomputed from the list is off by up to {gapError:G3} of itself; the gaps above keep full precision.");
        return Done(PrevertexOperation, Ex.Fn("vector", [.. map.Prevertices.Select(Number)]), solved.Status, [.. notes]);
    }

    private static SymbolicResult ScMap(ImmutableArray<ExpressionNode> args)
    {
        if (args[0] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } p) throw new ConformalRefusal("invalid:argument", "The point must be vector(x, y).");
        var z = new Complex(Constant(p.Arguments[0], "The point's x"), Constant(p.Arguments[1], "The point's y"));
        if (z.Imaginary < 0) return Refused("invalid:outside-domain", "The point must be in the closed upper half-plane.", ScMapOperation);
        var solved = SolveOrThrow(Corners(args, 1), ScMapOperation, out var failure);
        if (failure is not null) return failure;
        var image = solved.Map!.Evaluate(z);
        return Done(ScMapOperation, Point(image), solved.Status, [.. SolveNotes(solved), $"Image of the point {Fmt(z)} is {Fmt(image)}."]);
    }

    private static SymbolicResult ScInverse(ImmutableArray<ExpressionNode> args)
    {
        if (args[0] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } p) throw new ConformalRefusal("invalid:argument", "The point must be vector(x, y).");
        var w = new Complex(Constant(p.Arguments[0], "The point's x"), Constant(p.Arguments[1], "The point's y"));
        var corners = Corners(args, 1);
        var solved = SolveOrThrow(corners, ScInverseOperation, out var failure);
        if (failure is not null) return failure;
        var map = solved.Map!;
        if (Contour.WindingAbout(map.Vertices, w) == 0) return Refused("invalid:outside-domain", "The point is not inside the polygon.", ScInverseOperation);
        var found = map.InverseAnchored(w);
        if (found is null) return Refused("failed:no-convergence", "Following the segment from a visible corner to the point by Newton's method on the forward map did not converge.", ScInverseOperation);
        var anchored = $"Preimage x{found.Anchor + 1} + ({found.Offset.Real.ToString("R", CultureInfo.InvariantCulture)} + {found.Offset.Imaginary.ToString("R", CultureInfo.InvariantCulture)}i), relative to the nearest prevertex; the forward map returns the target from it to within {found.Residual:G3} of the polygon size.";
        if (found.RoundTrip > UnrepresentableMiss)
            return Refused("resource-limited:preimage-unrepresentable",
                $"The preimage was found, but it lies so close to a prevertex that rounding it to doubles moves its image by {found.RoundTrip:G3} of the polygon size. It is given relative to the prevertex in the notes.",
                ScInverseOperation, [.. SolveNotes(solved), anchored]);
        return Done(ScInverseOperation, Point(found.Absolute), solved.Status, [.. SolveNotes(solved), anchored, $"Preimage {Fmt(found.Absolute)} rounded to doubles; the forward map returns the target from it to within {found.RoundTrip:G3} of the polygon size."]);
    }
}
