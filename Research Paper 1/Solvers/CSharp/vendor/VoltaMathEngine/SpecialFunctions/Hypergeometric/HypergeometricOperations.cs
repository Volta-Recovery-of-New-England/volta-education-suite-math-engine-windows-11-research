using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Continuation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.SpecialFunctions.Hypergeometric;

/// <summary>
/// Calculator calls for the generalized hypergeometric function (<c>hyper</c>, <c>hyperreg</c>), Kummer's M and Tricomi's U (<c>kummerm</c>, <c>kummeru</c>), the
/// Whittaker functions (<c>whittm</c>, <c>whittw</c>) and the Meijer G function (<c>meijerg</c>). A list of parameters is <c>vector(...)</c>, written <c>vector()</c> or
/// <c>none</c> when empty; a complex number is <c>vector(re, im)</c>. A last argument <c>above</c> or <c>below</c> names the side of a branch cut.
/// </summary>
internal static class HypergeometricOperations
{
    internal const string HyperOperation = "hypergeometric";
    internal const string RegularizedOperation = "hypergeometric-regularized";
    internal const string KummerMOperation = "kummer-m";
    internal const string KummerUOperation = "kummer-u";
    internal const string WhittakerMOperation = "whittaker-m";
    internal const string WhittakerWOperation = "whittaker-w";
    internal const string MeijerOperation = "meijer-g";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (HyperOperation, "Generalized hypergeometric function pFq(a; b; z): exact for a terminating series, otherwise a floating point value with its route and error estimate", (e, _) => Run(e, "hyper", HyperOperation, 3, 4, args => Hyper(args, HyperOperation, false))),
        (RegularizedOperation, "Regularized hypergeometric function pFq(a; b; z) divided by the product of the gamma functions of the lower parameters (DLMF 16.2.5)", (e, _) => Run(e, "hyperreg", RegularizedOperation, 3, 4, args => Hyper(args, RegularizedOperation, true))),
        (KummerMOperation, "Kummer's confluent hypergeometric function M(a, c, z), also written 1F1(a; c; z)", (e, _) => Run(e, "kummerm", KummerMOperation, 3, 3, args => Hyper([Vector(args[0]), Vector(args[1]), args[2]], KummerMOperation, false))),
        (KummerUOperation, "Tricomi's confluent hypergeometric function U(a, b, z) on the principal branch", (e, _) => Run(e, "kummeru", KummerUOperation, 3, 4, args => Confluent(args, KummerUOperation, ConfluentFunctions.TricomiU))),
        (WhittakerMOperation, "Whittaker function M(kappa, mu, z) on the principal branch", (e, _) => Run(e, "whittm", WhittakerMOperation, 3, 4, args => Confluent(args, WhittakerMOperation, ConfluentFunctions.WhittakerM))),
        (WhittakerWOperation, "Whittaker function W(kappa, mu, z) on the principal branch", (e, _) => Run(e, "whittw", WhittakerWOperation, 3, 4, args => Confluent(args, WhittakerWOperation, ConfluentFunctions.WhittakerW))),
        (MeijerOperation, "Meijer G function G^{m,n}_{p,q}(z; a; b) by its Mellin-Barnes integral, with a cross-check between contours", (e, _) => Run(e, "meijerg", MeijerOperation, 5, 6, Meijer)),
    ];

    private static ExpressionNode Vector(ExpressionNode node) => new FunctionExpression("vector", [node]);

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int minimum, int maximum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || call.Name != name || call.Arguments.Length < minimum || call.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString() : $"{minimum} or {maximum}")} arguments.", operation);
        try { return body(call.Arguments); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException or IndexOutOfRangeException or DivideByZeroException)
        {
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, exception.Message, operation);
        }
    }

    private static bool TryList(ExpressionNode node, out Complex[] values, out Rational[]? exact)
    {
        values = [];
        exact = [];
        if (node is SymbolExpression { Name: "none" }) return true;
        if (node is not FunctionExpression { Name: "vector" } vector) return false;
        var list = new Complex[vector.Arguments.Length];
        var rationals = new Rational[vector.Arguments.Length];
        var allExact = true;
        for (var i = 0; i < list.Length; i++)
        {
            if (!NumericalOperations.TryConstant(vector.Arguments[i], out var d)) return false;
            list[i] = d;
            if (Ex.TryRational(vector.Arguments[i], out rationals[i])) continue;
            allExact = false;
        }
        values = list;
        exact = allExact ? rationals : null;
        return true;
    }

    private static bool TrySide(ImmutableArray<ExpressionNode> args, int index, out CutSide side, out bool series, out string? problem)
    {
        side = CutSide.None;
        series = false;
        problem = null;
        if (args.Length <= index) return true;
        if (args[index] is SymbolExpression symbol)
        {
            switch (symbol.Name)
            {
                case "above": side = CutSide.Above; return true;
                case "below": side = CutSide.Below; return true;
                case "series": series = true; return true;
            }
        }
        problem = "The last argument must be above, below or (for hyper) series.";
        return false;
    }

    private static List<string> Notes(HypergeometricValue value, IEnumerable<string>? first = null)
    {
        var notes = new List<string>();
        if (first is not null) notes.AddRange(first);
        foreach (var label in value.Labels) notes.Add($"Label: {label}.");
        notes.Add($"Route: {value.Route}.");
        if (value.Detail is { } detail) notes.Add(detail);
        notes.Add($"Error estimate {ContinuationOperations.G(value.Error)}; an estimate, not a bound.");
        return notes;
    }

    private static SymbolicResult Report(string operation, HypergeometricValue value, IEnumerable<string>? first = null)
    {
        if (value.Refused) return ContinuationOperations.Refused(value.Refusal!, value.Detail, operation, value.Labels.Select(static l => $"Label: {l}."));
        var node = ContinuationOperations.ComplexNode(value.Value, Complex.Abs(value.Value));
        return ApproximationOperations.Report(operation, node, value.Status, Notes(value, first));
    }

    private static SymbolicResult Hyper(ImmutableArray<ExpressionNode> args, string operation, bool regularized)
    {
        if (!TryList(args[0], out var a, out var exactA) || !TryList(args[1], out var b, out var exactB))
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "The parameters must be written vector(...) of numbers, or none when there are none.", operation);
        if (!TrySide(args, 3, out var side, out var series, out var problem)) return ContinuationOperations.Refused(HypergeometricCodes.Invalid, problem, operation);
        if (exactA is not null && exactB is not null && HypergeometricExact.Coefficients(exactA, exactB, regularized) is { } coefficients)
        {
            // A rational terminating series: a polynomial in z, exactly.
            if (args[2] is SymbolExpression variable && variable.Name is not ("above" or "below" or "series" or "none"))
            {
                ExpressionNode sum = Ex.Int(0);
                for (var k = 0; k < coefficients.Length; k++)
                {
                    if (coefficients[k] == Rational.Zero) continue;
                    ExpressionNode term = k == 0 ? Ex.Rat(coefficients[k]) : Ex.Mul(Ex.Rat(coefficients[k]), k == 1 ? variable : Ex.Pow(variable, k));
                    sum = Ex.IsZero(sum) ? term : Ex.Add(sum, term);
                }
                return ApproximationOperations.Report(operation, sum, ApproximationStatus.Exact,
                    [$"The series stops after the term of degree {coefficients.Length - 1}, so it is a polynomial and its coefficients are exact rational numbers.", "Label: terminating."]);
            }
            if (Ex.TryRational(args[2], out var point))
            {
                var total = Rational.Zero;
                for (var k = coefficients.Length - 1; k >= 0; k--) total = total * point + coefficients[k];
                return ApproximationOperations.Report(operation, Ex.Rat(total), ApproximationStatus.Exact,
                    [$"The series stops after the term of degree {coefficients.Length - 1}; the value is an exact rational number.", "Label: terminating."]);
            }
        }
        if (!ContinuationOperations.TryComplex(args[2], out var z))
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "z must be a number, or vector(re, im) for a complex one.", operation);
        return Report(operation, Hypergeometric.Evaluate(a, b, z, regularized, side, series));
    }

    private static SymbolicResult Confluent(ImmutableArray<ExpressionNode> args, string operation, Func<Complex, Complex, Complex, CutSide, HypergeometricValue> function)
    {
        if (!ContinuationOperations.TryComplex(args[0], out var first) || !ContinuationOperations.TryComplex(args[1], out var second) || !ContinuationOperations.TryComplex(args[2], out var z))
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "The parameters and z must be numbers, or vector(re, im) for a complex one.", operation);
        if (!TrySide(args, 3, out var side, out var series, out var problem) || series) return ContinuationOperations.Refused(HypergeometricCodes.Invalid, problem ?? "The last argument must be above or below.", operation);
        return Report(operation, function(first, second, z, side));
    }

    private static SymbolicResult Meijer(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[0], out var mValue) || !NumericalOperations.TryConstant(args[1], out var nValue) || mValue != Math.Floor(mValue) || nValue != Math.Floor(nValue))
            return ContinuationOperations.Refused(HypergeometricCodes.InvalidMeijer, "m and n must be whole numbers.", MeijerOperation);
        if (!TryList(args[2], out var a, out _) || !TryList(args[3], out var b, out _))
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "The parameters must be written vector(...) of numbers, or none when there are none.", MeijerOperation);
        if (!ContinuationOperations.TryComplex(args[4], out var z))
            return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "z must be a number, or vector(re, im) for a complex one.", MeijerOperation);
        if (!TrySide(args, 5, out var side, out var series, out var problem) || series) return ContinuationOperations.Refused(HypergeometricCodes.Invalid, problem ?? "The last argument must be above or below.", MeijerOperation);
        if (z == Complex.Zero) return ContinuationOperations.Refused(HypergeometricCodes.Invalid, "z must be nonzero.", MeijerOperation);
        var logZ = ConfluentFunctions.Logarithm(z, side);
        if (logZ is null)
            return ContinuationOperations.Refused(HypergeometricCodes.AmbiguousSide, "z lies on the negative real axis, the branch cut of G; say whether the value is the limit from above or from below.", MeijerOperation);
        var result = MeijerG.EvaluateLog((int)mValue, (int)nValue, a, b, logZ.Value);
        if (result.Refused) return ContinuationOperations.Refused(result.Code!, result.Detail, MeijerOperation);
        var value = new HypergeometricValue(result.Value, result.Error, result.Status, result.Route, null, result.Detail, []);
        return Report(MeijerOperation, value, ["Argument order follows DLMF 16.17.1: G^{m,n}_{p,q}(z; a; b)."]);
    }
}
