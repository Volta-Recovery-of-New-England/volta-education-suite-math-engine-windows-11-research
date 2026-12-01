using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Continuation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>
/// Calculator calls for the Mellin transform (<c>mellin</c>), its inverse along a vertical line (<c>mellininv</c>) and the Hankel transform with its inverse
/// (<c>hankel</c>, <c>hankelinv</c>). A complex number is <c>vector(re, im)</c>. Every result states its convention and its strip or order, and carries the
/// label of its weakest part; none is certified.
/// </summary>
internal static class MellinHankelOperations
{
    internal const string MellinOperation = "mellin-transform";
    internal const string MellinInverseOperation = "mellin-inverse";
    internal const string HankelOperation = "hankel-transform";
    internal const string HankelInverseOperation = "hankel-inverse";
    internal const string ShiftOperation = "mellin-shift";
    internal const string ScaleOperation = "mellin-scale";
    internal const string DerivativeOperation = "mellin-derivative";
    internal const string ConvolutionOperation = "mellin-convolution";
    internal const string ResidueOperation = "mellin-inverse-residues";

    private const string RealVariable = "mhre";
    private const string ImaginaryVariable = "mhim";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (MellinOperation, "Mellin transform M[f](s) = integral of x^(s-1) f(x) from 0 to infinity at a point s inside its fundamental strip, by a table of closed forms or by quadrature, with the strip in the notes", (e, _) => Run(e, "mellin", MellinOperation, 3, 5, Mellin)),
        (MellinInverseOperation, "Inverse Mellin transform along Re s = c by quadrature, with the truncation and discretization errors reported apart", (e, _) => Run(e, "mellininv", MellinInverseOperation, 4, 4, MellinInv)),
        (HankelOperation, "Hankel transform of order nu with kernel J_nu(k r) r dr (self-inverse, no 2 pi) by the Ogata double-exponential rule", (e, _) => Run(e, "hankel", HankelOperation, 4, 4, args => Hankel(args, HankelOperation, false))),
        (HankelInverseOperation, "Inverse Hankel transform of order nu, the same kernel, with the integrability hypotheses of Hankel's inversion theorem checked first", (e, _) => Run(e, "hankelinv", HankelInverseOperation, 4, 4, args => Hankel(args, HankelInverseOperation, true))),
        (ShiftOperation, "Mellin transform of x^a f(x) by the shift rule M[x^a f](s) = F(s + a), with the strip moved by -a and a direct quadrature as a cross-check", (e, _) => Run(e, "mellinshift", ShiftOperation, 4, 4, Shift)),
        (ScaleOperation, "Mellin transform of f(lambda x) for lambda > 0 by the rule lambda^(-s) F(s), on the unchanged strip, with a direct quadrature as a cross-check", (e, _) => Run(e, "mellinscale", ScaleOperation, 4, 4, Scale)),
        (DerivativeOperation, "Mellin transform of f' by the rule -(s - 1) F(s - 1), with the boundary term x^(s-1) f(x) checked at 0 and infinity and the call refused as an unverified hypothesis if it does not clearly vanish", (e, _) => Run(e, "mellinderiv", DerivativeOperation, 3, 3, Derivative)),
        (ConvolutionOperation, "Mellin transform of the convolution of f and g, the integral of f(t) g(x/t) dt/t, as F(s) G(s) on the intersection of the two strips; an empty intersection is refused", (e, _) => Run(e, "mellinconv", ConvolutionOperation, 4, 4, Convolution)),
        (ResidueOperation, "Inverse Mellin transform of a table transform as the sum of residues of x^(-s) F(s), closed left or right with the arc decay checked, falling back to the line integral where that cannot be shown", (e, _) => Run(e, "mellininvres", ResidueOperation, 4, 4, InverseByResidues)),
    ];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int minimum, int maximum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || call.Name != name || call.Arguments.Length < minimum || call.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return body(call.Arguments); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException or IndexOutOfRangeException or DivideByZeroException)
        {
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, exception.Message, operation);
        }
    }

    private static bool TryRealFunction(ExpressionNode body, ExpressionNode variable, out Func<double, double> f)
    {
        f = static _ => double.NaN;
        return variable is SymbolExpression { Name: var name } && DoubleFunction.TryCompile(body, name, out f, out _);
    }

    /// <summary>F(s) as a complex function: s is replaced by re + i im and the result compiled over the two parts.</summary>
    private static bool TryComplexFunction(ExpressionNode body, ExpressionNode variable, out Func<Complex, Complex> function)
    {
        function = static _ => double.NaN;
        if (variable is not SymbolExpression { Name: var name }) return false;
        ExpressionNode s = Ex.Add(Ex.Sym(RealVariable), Ex.Mul(Ex.Sym("i"), Ex.Sym(ImaginaryVariable)));
        var substituted = SymbolicEngine.Substitute(body, new Dictionary<string, ExpressionNode> { [name] = s });
        var compiled = Graph3DFastEvaluator.CompileComplex(substituted, RealVariable, ImaginaryVariable);
        if (compiled is null) return false;
        function = z =>
        {
            try { return compiled([z.Real, z.Imaginary]); }
            catch (Exception e) when (e is ArithmeticException or InvalidOperationException) { return new Complex(double.NaN, double.NaN); }
        };
        return true;
    }

    private static bool TryEnd(ExpressionNode node, out double value)
    {
        if (node is SymbolExpression { Name: var n } && n.ToLowerInvariant() is "inf" or "infinity" or "oo") { value = double.PositiveInfinity; return true; }
        if (node is UnaryExpression { Operator: "-", Operand: SymbolExpression { Name: var m } } && m.ToLowerInvariant() is "inf" or "infinity" or "oo") { value = double.NegativeInfinity; return true; }
        return NumericalOperations.TryConstant(node, out value);
    }

    private static SymbolicResult Report(string operation, MhResult result, double scale)
    {
        if (result.Refused) return ContinuationOperations.Refused(result.Refusal!, result.Detail, operation, result.Notes);
        return ApproximationOperations.Report(operation, ContinuationOperations.ComplexNode(result.Value, scale), result.Status, result.Notes);
    }

    private static SymbolicResult Mellin(ImmutableArray<ExpressionNode> args)
    {
        if (!TryRealFunction(args[0], args[1], out var f))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "f must be a real function of the variable named second.", MellinOperation);
        if (!ContinuationOperations.TryComplex(args[2], out var s))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "s must be a number, or vector(re, im) for a complex one.", MellinOperation);
        Strip? stated = null;
        if (args.Length == 5)
        {
            if (!TryEnd(args[3], out var a) || !TryEnd(args[4], out var b) || double.IsNaN(a) || double.IsNaN(b))
                return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "The strip ends must be numbers or infinity.", MellinOperation);
            stated = new Strip(a, b);
        }
        var result = MellinTransform.Forward(f, s, stated);
        return Report(MellinOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult MellinInv(ImmutableArray<ExpressionNode> args)
    {
        if (!TryComplexFunction(args[0], args[1], out var F))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "F must be an expression in the variable named second, built from functions that take a complex argument (gamma, exp, sin, cos, sqrt, ln, powers).", MellinInverseOperation);
        if (!NumericalOperations.TryConstant(args[2], out var x) || !NumericalOperations.TryConstant(args[3], out var c) || !double.IsFinite(c))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "x and the inversion line c must be real numbers.", MellinInverseOperation);
        var (result, detail) = MellinInverse.Invert(F, x, c);
        if (!result.Refused && detail is { Jump: true }) result.Notes.Add("Flag: midpoint at jump.");
        if (!result.Refused && MellinResidues.MeijerNote(F, x, c, result.Value) is { } meijer) result.Notes.Add(meijer);
        return Report(MellinInverseOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult Hankel(ImmutableArray<ExpressionNode> args, string operation, bool inverse)
    {
        // hankel(f, r, k, nu) and hankelinv(F, k, r, nu): the second argument is the variable, the third the point.
        if (!TryRealFunction(args[0], args[1], out var f))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "The function must be a real function of the variable named second.", operation);
        if (ContinuationOperations.TryComplex(args[2], out var complexPoint) && complexPoint.Imaginary != 0)
            return ContinuationOperations.Refused(MellinHankelCodes.ProviderMissingComplexBessel, "The transform at a complex point needs J_nu of a complex argument, which no provider registered here supplies; k must be real.", operation);
        if (!NumericalOperations.TryConstant(args[2], out var k) || !NumericalOperations.TryConstant(args[3], out var nu))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "The point and the order must be real numbers.", operation);
        var result = HankelTransform.Forward(f, k, nu, inverse);
        return Report(operation, result, Math.Abs(result.Value.Real));
    }

    private static SymbolicResult Shift(ImmutableArray<ExpressionNode> args)
    {
        // mellinshift(f, x, a, s)
        if (!TryRealFunction(args[0], args[1], out var f))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "f must be a real function of the variable named second.", ShiftOperation);
        if (!NumericalOperations.TryConstant(args[2], out var a) || !ContinuationOperations.TryComplex(args[3], out var s))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "a must be a real number and s a number, or vector(re, im).", ShiftOperation);
        var result = MellinProperties.Shift(f, a, s);
        return Report(ShiftOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult Scale(ImmutableArray<ExpressionNode> args)
    {
        // mellinscale(f, x, lambda, s)
        if (!TryRealFunction(args[0], args[1], out var f))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "f must be a real function of the variable named second.", ScaleOperation);
        if (!NumericalOperations.TryConstant(args[2], out var lambda) || !ContinuationOperations.TryComplex(args[3], out var s))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "lambda must be a real number and s a number, or vector(re, im).", ScaleOperation);
        var result = MellinProperties.Scale(f, lambda, s);
        return Report(ScaleOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult Derivative(ImmutableArray<ExpressionNode> args)
    {
        // mellinderiv(f, x, s): f' is found symbolically.
        if (!TryRealFunction(args[0], args[1], out var f))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "f must be a real function of the variable named second.", DerivativeOperation);
        if (!ContinuationOperations.TryComplex(args[2], out var s))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "s must be a number, or vector(re, im) for a complex one.", DerivativeOperation);
        var name = ((SymbolExpression)args[1]).Name;
        var derivative = new CalculusDifferentiator().Differentiate(args[0], name).Expression;
        if (derivative is null || !DoubleFunction.TryCompile(derivative, name, out var fPrime, out _))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "The derivative of f could not be found symbolically.", DerivativeOperation);
        var result = MellinProperties.Derivative(f, fPrime, s);
        return Report(DerivativeOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult Convolution(ImmutableArray<ExpressionNode> args)
    {
        // mellinconv(f, g, x, s)
        if (!TryRealFunction(args[0], args[2], out var f) || !TryRealFunction(args[1], args[2], out var g))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "f and g must be real functions of the variable named third.", ConvolutionOperation);
        if (!ContinuationOperations.TryComplex(args[3], out var s))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "s must be a number, or vector(re, im) for a complex one.", ConvolutionOperation);
        var result = MellinProperties.Convolution(f, g, s);
        return Report(ConvolutionOperation, result, Complex.Abs(result.Value));
    }

    private static SymbolicResult InverseByResidues(ImmutableArray<ExpressionNode> args)
    {
        if (!TryComplexFunction(args[0], args[1], out var F))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "F must be an expression in the variable named second, built from functions that take a complex argument (gamma, exp, sin, cos, sqrt, ln, powers).", ResidueOperation);
        if (!NumericalOperations.TryConstant(args[2], out var x) || !NumericalOperations.TryConstant(args[3], out var c) || !double.IsFinite(c))
            return ContinuationOperations.Refused(MellinHankelCodes.Invalid, "x and the inversion line c must be real numbers.", ResidueOperation);
        var result = MellinResidues.Invert(F, x, c);
        return Report(ResidueOperation, result, Complex.Abs(result.Value));
    }
}
