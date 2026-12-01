using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>
/// Calculator calls for real definite integrals by residues. Every result names the method, the contour, the lemmas whose hypotheses were checked, the poles
/// used with their residues, and the label. A principal value is reported as one, never as an ordinary integral.
/// </summary>
public static class ResidueIntegralOperations
{
    public const string Trigonometric = "residue-trigonometric-integral";

    public const string RealLine = "residue-real-line-integral";
    public const string Fourier = "residue-fourier-integral";
    public const string KeyholePower = "residue-keyhole-power-integral";
    public const string KeyholeLogarithm = "residue-keyhole-logarithm-integral";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Trigonometric, "Integral of a rational function of cos and sin over [0, 2π] by the substitution z = e^(iθ) and the residues inside the unit circle, after an exact check that no pole lies on the circle", (e, _) => RunTrigonometric(e)),
        (RealLine, "Integral of a real rational function over the real line by closing in the upper half-plane, with principal values at simple real poles", (e, _) => RunRealLine(e)),
        (Fourier, "Fourier-type integral of a real rational function times e^(iax) over the real line, closed in the half-plane chosen by Jordan's lemma, with principal values at simple real poles", (e, _) => RunFourier(e)),
        (KeyholePower, "Integral over (0, ∞) of x^(α−1) R(x) for a real rational R by a keyhole contour around the positive real axis, for 0 < α < the degree excess and α not an integer", (e, _) => RunKeyholePower(e)),
        (KeyholeLogarithm, "Integral over (0, ∞) of R(x) log x for a real rational R by a keyhole contour around the positive real axis, with the integral of R(x) as a by-product", (e, _) => RunKeyholeLogarithm(e))
    ];

    internal static readonly string[] CallNames = ["cxtrigint", "cxrint", "cxfint", "cxkeyhole", "cxlogint"];

    private static SymbolicResult RunKeyholePower(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxkeyhole", KeyholePower, 3, 3, "the rational factor, the variable and the exponent α", out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return Refuse(KeyholePower, "invalid:variable (the second argument must be the variable name)");
        if (!NumericalOperations.TryConstant(call.Arguments[2], out var alpha)) return Refuse(KeyholePower, "invalid:alpha-range (the exponent α must be a real number)");
        return Present(KeyholePower, ResidueIntegrals.KeyholePower(call.Arguments[0], variable.Name, alpha));
    }

    private static SymbolicResult RunKeyholeLogarithm(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxlogint", KeyholeLogarithm, 2, 2, "the rational factor and the variable", out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return Refuse(KeyholeLogarithm, "invalid:variable (the second argument must be the variable name)");
        return Present(KeyholeLogarithm, ResidueIntegrals.KeyholeLogarithm(call.Arguments[0], variable.Name));
    }

    private static SymbolicResult RunFourier(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxfint", Fourier, 3, 4, "the rational factor, the variable, the frequency and an optional closure (upper or lower)", out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return Refuse(Fourier, "invalid:variable (the second argument must be the variable name)");
        if (!NumericalOperations.TryConstant(call.Arguments[2], out var frequency)) return Refuse(Fourier, "invalid:frequency (the frequency must be a real number)");
        string? closure = null;
        if (call.Arguments.Length == 4)
        {
            if (call.Arguments[3] is not SymbolExpression side) return Refuse(Fourier, "invalid:closure (the closure must be the word upper or lower)");
            closure = side.Name;
        }
        return Present(Fourier, ResidueIntegrals.FourierType(call.Arguments[0], variable.Name, frequency, closure), vector: true);
    }

    private static SymbolicResult RunRealLine(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxrint", RealLine, 2, 2, "the integrand and the variable", out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return Refuse(RealLine, "invalid:variable (the second argument must be the variable name)");
        return Present(RealLine, ResidueIntegrals.RealLineRational(call.Arguments[0], variable.Name));
    }

    private static SymbolicResult RunTrigonometric(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxtrigint", Trigonometric, 2, 2, "the integrand and the variable", out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression variable) return Refuse(Trigonometric, "invalid:variable (the second argument must be the variable name)");
        return Present(Trigonometric, ResidueIntegrals.TrigonometricRational(call.Arguments[0], variable.Name));
    }

    private static SymbolicResult Refuse(string operation, string text) => SymbolicResult.Failed(text, operation);

    internal static SymbolicResult Present(string operation, ResidueIntegralResult result, bool vector = false)
    {
        if (result.IsRefused) return Refuse(operation, result.Refusal! + (result.Notes.Count > 0 ? " " + string.Join(" ", result.Notes) : ""));
        var notes = new List<string>
        {
            $"Method: {MethodName(result.Method)}. Contour: {result.Closure}. Kind: {result.Kind}.",
            "Lemmas checked: " + string.Join("; ", result.Lemmas) + "."
        };
        foreach (var pole in result.Poles)
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Pole {LaurentArguments.Format(pole.Location)} of order {pole.Order} ({pole.Role}), residue {LaurentArguments.Format(pole.Residue)}."));
        notes.AddRange(result.Notes);
        var value = result.Value;
        ExpressionNode answer;
        if (vector) answer = Ex.Fn("vector", Number(value.Real), Number(value.Imaginary));
        else if (result.ExactPiMultiple is { } q) answer = ExactPi(q);
        else if (result.ExactForm is { } form) answer = form;
        else if (Math.Abs(value.Imaginary) <= 1e-12 * (1 + Math.Abs(value.Real))) answer = Number(value.Real);
        else
        {
            answer = Ex.Fn("vector", Number(value.Real), Number(value.Imaginary));
            notes.Add("The value is complex and is listed as the real and imaginary parts.");
        }
        return ApproximationOperations.Report(operation, answer, result.Status, notes);
    }

    private static ExpressionNode Number(double v) => NumericalOperations.Number(v);

    private static ExpressionNode ExactPi(VoltaMathEngine.Numerics.Rational q)
    {
        if (q == VoltaMathEngine.Numerics.Rational.Zero) return Ex.Int(0);
        if (q == VoltaMathEngine.Numerics.Rational.One) return Ex.Pi;
        return new BinaryExpression("*", Ex.Rat(q), Ex.Pi);
    }

    internal static string MethodName(ResidueIntegralMethod method) => method switch
    {
        ResidueIntegralMethod.TrigonometricRational => "trigonometric rational integral over [0, 2π] by z = e^(iθ)",
        ResidueIntegralMethod.RealLineRational => "rational integral over the real line by the upper half-plane",
        ResidueIntegralMethod.FourierType => "Fourier-type integral by Jordan's lemma",
        ResidueIntegralMethod.KeyholePower => "keyhole contour for x^(α−1) R(x)",
        _ => "keyhole contour for R(x) log x"
    };
}
