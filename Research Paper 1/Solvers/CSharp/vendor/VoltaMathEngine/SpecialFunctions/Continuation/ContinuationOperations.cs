using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.SpecialFunctions.Continuation;

/// <summary>
/// Calculator calls for analytic continuation: <c>monodromy</c> and <c>genus</c> for an algebraic function P(z, y) = 0, and <c>dmonodromy</c> and
/// <c>dtransition</c> for a linear equation with polynomial coefficients. A complex number is written <c>vector(re, im)</c>; complex results in a matrix
/// are written <c>a + b*i</c>. Every value is a floating point result and says so; a refusal starts with its code.
/// </summary>
internal static class ContinuationOperations
{
    internal const string MonodromyOperation = "algebraic-monodromy";
    internal const string GenusOperation = "algebraic-genus";
    internal const string DMonodromyOperation = "ode-monodromy";
    internal const string DTransitionOperation = "ode-continuation";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (MonodromyOperation, "Monodromy permutations of the branches of the algebraic function P(z, y) = 0 around each branch point and infinity, with the irreducibility test", (e, _) => Run(e, "monodromy", MonodromyOperation, 3, Monodromy)),
        (GenusOperation, "Genus of the Riemann surface of the algebraic function P(z, y) = 0, from the monodromy and the Riemann-Hurwitz formula", (e, _) => Run(e, "genus", GenusOperation, 3, Genus)),
        (DMonodromyOperation, "Monodromy matrix of a linear equation with polynomial coefficients around one of its singular points, from a base point", (e, _) => AtLeast(e, "dmonodromy", DMonodromyOperation, 5, DMonodromy)),
        (DTransitionOperation, "Transition matrix of a linear equation with polynomial coefficients along the straight path between two points", (e, _) => AtLeast(e, "dtransition", DTransitionOperation, 5, DTransition)),
    ];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int arguments, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length == arguments
            ? Guard(operation, () => body(call.Arguments))
            : SymbolicResult.Failed($"The {operation} operation expects {name} with {arguments} argument{(arguments == 1 ? "" : "s")}.", operation);

    private static SymbolicResult AtLeast(ExpressionNode expression, string name, string operation, int minimum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length >= minimum
            ? Guard(operation, () => body(call.Arguments))
            : SymbolicResult.Failed($"The {operation} operation expects {name} with at least {minimum} arguments.", operation);

    private static SymbolicResult Guard(string operation, Func<SymbolicResult> body)
    {
        try { return body(); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException or IndexOutOfRangeException)
        {
            return SymbolicResult.Failed($"{ContinuationCodes.Invalid}: {exception.Message}", operation);
        }
    }

    internal static SymbolicResult Refused(string code, string? detail, string operation, IEnumerable<string>? notes = null)
    {
        var failed = SymbolicResult.Failed(string.IsNullOrEmpty(detail) ? code : $"{code}: {detail}", operation);
        var list = notes?.ToList();
        return list is { Count: > 0 } ? failed with { Notes = list } : failed;
    }

    internal static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    internal static string Text(Complex z) => Math.Abs(z.Imaginary) < 1e-12 * Math.Max(1, Complex.Abs(z))
        ? G(z.Real)
        : $"{G(z.Real)} {(z.Imaginary < 0 ? "-" : "+")} {G(Math.Abs(z.Imaginary))}i";

    internal static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return Ex.Sym("undefined");
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        if (Math.Abs(value) < 1e15 && Math.Abs(value) >= 1e-27
            && decimal.TryParse(value.ToString("G15", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d != 0)
            return d < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-d)) : LiteralExpression.Decimal(d);
        return Ex.Literal(value);
    }

    internal static ExpressionNode ComplexNode(Complex z, double scale)
    {
        var small = 1e-12 * Math.Max(1, scale);
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return Num(re);
        ExpressionNode unit = Math.Abs(im) == 1 ? Ex.Sym("i") : new BinaryExpression("*", Num(Math.Abs(im)), Ex.Sym("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", unit) : unit;
        return new BinaryExpression(im < 0 ? "-" : "+", Num(re), unit);
    }

    private static bool TryName(ExpressionNode node, out string name)
    {
        name = node is SymbolExpression s ? s.Name : string.Empty;
        return name.Length > 0;
    }

    /// <summary>A complex number as vector(re, im), or a real constant.</summary>
    internal static bool TryComplex(ExpressionNode node, out Complex value)
    {
        value = default;
        if (node is FunctionExpression { Name: "vector", Arguments.Length: 2 } pair
            && NumericalOperations.TryConstant(pair.Arguments[0], out var re) && NumericalOperations.TryConstant(pair.Arguments[1], out var im)
            && double.IsFinite(re) && double.IsFinite(im))
        {
            value = new Complex(re, im);
            return true;
        }
        if (NumericalOperations.TryConstant(node, out var real) && double.IsFinite(real))
        {
            value = real;
            return true;
        }
        return false;
    }

    private static SymbolicResult? ReadCurve(ImmutableArray<ExpressionNode> args, string operation, out AlgebraicCurve? curve)
    {
        curve = null;
        if (!TryName(args[1], out var z) || !TryName(args[2], out var y) || z == y)
            return Refused(ContinuationCodes.Invalid, "The second and third arguments must be two different variable names, z then y.", operation);
        if (!BivariatePolynomial.TryParse(args[0], z, y, out var polynomial))
            return Refused(ContinuationCodes.Invalid, "P must be a polynomial in z and y with rational coefficients.", operation);
        curve = AlgebraicCurve.FromBivariate(polynomial.Terms);
        return curve is null ? Refused(ContinuationCodes.Invalid, "P must have degree 1 or more in y.", operation) : null;
    }

    private static List<string> Describe(AlgebraicMonodromy m)
    {
        var notes = new List<string>
        {
            $"Method: the roots y were tracked along loops from the base point {Text(m.BasePoint)}; each loop runs straight to a small circle about a branch point, turns once counterclockwise and returns. Infinity is the loop around everything taken clockwise.",
            $"Sheets are numbered 1 to {m.Degree} by the real part, then the imaginary part, of y at the base point: {string.Join("; ", m.BaseRoots.Select((r, i) => $"{i + 1}: {Text(r)}"))}.",
            AlgebraicMonodromy.CompositionOrder,
        };
        foreach (var local in m.Finite)
            notes.Add($"z = {Text(local.Position)}: {Cycles(local)}, cycle type {string.Join(" ", local.CycleType)}.");
        if (m.Infinity is { } infinity) notes.Add($"z = infinity: {Cycles(infinity)}, cycle type {string.Join(" ", infinity.CycleType)}.");
        notes.Add(m.RelationHolds ? "The product of all loops, infinity last, is the identity." : "The product of all loops, infinity last, is not the identity.");
        notes.Add($"The sheets form {m.Orbits.Length} group{(m.Orbits.Length == 1 ? "" : "s")} under the generated group{(m.Orbits.Length == 1 ? ", so P is irreducible over the complex numbers" : "")}.");
        return notes;

        static string Cycles(LocalMonodromy l) =>
            string.Join("", LocalMonodromy.Cycles(l.Permutation).Select(static c => "(" + string.Join(" ", c.Select(static s => s + 1)) + ")"));
    }

    private static SymbolicResult Monodromy(ImmutableArray<ExpressionNode> args)
    {
        if (ReadCurve(args, MonodromyOperation, out var curve) is { } refused) return refused;
        var result = AlgebraicContinuation.Analyse(curve!);
        if (result.Refusal is { } code)
            return Refused(code, result.Detail, MonodromyOperation, result.Finite.Count > 0 || result.Infinity is not null ? Describe(result) : null);
        var rows = result.Finite.Append(result.Infinity!).ToList();
        var entries = rows.SelectMany(r => r.Permutation.Select(s => (ExpressionNode)Ex.Int(s + 1))).ToArray();
        ExpressionNode node = new MatrixExpression(rows.Count, result.Degree, entries);
        var notes = Describe(result);
        notes.Insert(0, $"Each row of the matrix is one loop in the order listed in the notes, the last row being infinity; entry j of a row is the sheet reached from sheet j.");
        if (result.Genus is { } genus) notes.Add($"Genus {genus}.");
        return ApproximationOperations.Report(MonodromyOperation, node, result.Status, notes);
    }

    private static SymbolicResult Genus(ImmutableArray<ExpressionNode> args)
    {
        if (ReadCurve(args, GenusOperation, out var curve) is { } refused) return refused;
        var result = AlgebraicContinuation.Analyse(curve!);
        if (result.Refusal is { } code)
            return Refused(code, result.Detail, GenusOperation, result.Finite.Count > 0 || result.Infinity is not null ? Describe(result) : null);
        var total = result.Finite.Sum(static l => l.Ramification) + result.Infinity!.Ramification;
        var notes = Describe(result);
        notes.Add($"Riemann-Hurwitz: 2g - 2 = -2*{result.Degree} + {total}, so g = {result.Genus}.");
        return ApproximationOperations.Report(GenusOperation, Ex.Int(result.Genus!.Value), result.Status, notes);
    }

    /// <summary>Reads z, then the coefficient polynomials of y, y', ..., y^(r), starting at <paramref name="first"/>.</summary>
    private static (LinearOde? Ode, string? Problem) ReadOde(ImmutableArray<ExpressionNode> args, int first)
    {
        if (!TryName(args[0], out var z)) return (null, "The first argument must be the variable name.");
        var coefficients = new List<Complex[]>();
        for (var i = first; i < args.Length; i++)
        {
            if (!RPoly.TryParse(args[i], z, out var p)) return (null, $"Argument {i + 1} must be a polynomial in {z} with rational coefficients.");
            coefficients.Add([.. p.Coefficients.Select(r => new Complex(ComplexPolynomials.ToDouble(r), 0))]);
        }
        try { return (new LinearOde(coefficients), null); }
        catch (ArgumentException exception) { return (null, exception.Message); }
    }

    private static SymbolicResult TransitionResult(string operation, DFiniteTransition transition, IEnumerable<string> notes)
    {
        if (transition.Matrix is null) return Refused(transition.Refusal ?? ContinuationCodes.NearSingularity, transition.Detail, operation);
        var r = transition.Matrix.GetLength(0);
        var scale = Enumerable.Range(0, r).SelectMany(i => Enumerable.Range(0, r).Select(j => Complex.Abs(transition.Matrix[i, j]))).Max();
        var entries = new ExpressionNode[r * r];
        for (var i = 0; i < r; i++)
            for (var j = 0; j < r; j++) entries[i * r + j] = ComplexNode(transition.Matrix[i, j], scale);
        var all = new List<string>
        {
            "Row i, column j of the matrix is the i-th member of the state (y, y', ..., y^(order-1)) at the end of the path for the solution whose state at the start is the j-th unit vector.",
            $"{transition.Steps} Taylor steps, each at most half the distance to the nearest singular point. The error estimate is {G(transition.ErrorEstimate)}; it is an estimate from the cut Taylor tails, not a bound.",
        };
        all.AddRange(notes);
        return ApproximationOperations.Report(operation, new MatrixExpression(r, r, entries), transition.Status, all);
    }

    private static SymbolicResult DMonodromy(ImmutableArray<ExpressionNode> args)
    {
        var (ode, problem) = ReadOde(args, 3);
        if (ode is null) return Refused(ContinuationCodes.Invalid, problem, DMonodromyOperation);
        if (!TryComplex(args[1], out var basePoint) || !TryComplex(args[2], out var point))
            return Refused(ContinuationCodes.Invalid, "The base point and the singular point must be numbers, or vector(re, im) for a complex one.", DMonodromyOperation);
        if (Complex.Abs(basePoint - point) < 1e-9)
            return Refused(ContinuationCodes.Invalid, "The base point must differ from the point the loop goes around.", DMonodromyOperation);
        if (ode.SingularPoints.Any(s => Complex.Abs(s - basePoint) < 1e-9 * Math.Max(1, Complex.Abs(s))))
            return Refused(ContinuationCodes.NearSingularity, "The base point is a singular point of the equation.", DMonodromyOperation);
        var result = DFiniteContinuation.Monodromy(ode, basePoint, point);
        var notes = new List<string>
        {
            $"A loop from {Text(basePoint)} straight toward {Text(point)}, once counterclockwise around a circle of radius {G(result.Radius)} about it, and back. The radius is 0.4 times the distance to the nearest other singular point or the base point.",
        };
        if (result.Transition.Matrix is not null)
            notes.Add(result.IsTrivial
                ? "The matrix is the identity within its error estimate, so the point is not a singularity of the solutions: it is an apparent singularity of the equation, or an ordinary point. This is an estimate, not a proof."
                : "The matrix is not the identity, so the solutions are branched or singular at this point.");
        return TransitionResult(DMonodromyOperation, result.Transition, notes);
    }

    private static SymbolicResult DTransition(ImmutableArray<ExpressionNode> args)
    {
        var (ode, problem) = ReadOde(args, 3);
        if (ode is null) return Refused(ContinuationCodes.Invalid, problem, DTransitionOperation);
        if (!TryComplex(args[1], out var from) || !TryComplex(args[2], out var to))
            return Refused(ContinuationCodes.Invalid, "The two end points must be numbers, or vector(re, im) for a complex one.", DTransitionOperation);
        if (Complex.Abs(from - to) == 0) return Refused(ContinuationCodes.Invalid, "The path has no length.", DTransitionOperation);
        var transition = DFiniteContinuation.Transition(ode, ContinuationPath.Polyline(from, to));
        return TransitionResult(DTransitionOperation, transition, [$"The straight path from {Text(from)} to {Text(to)}."]);
    }
}
