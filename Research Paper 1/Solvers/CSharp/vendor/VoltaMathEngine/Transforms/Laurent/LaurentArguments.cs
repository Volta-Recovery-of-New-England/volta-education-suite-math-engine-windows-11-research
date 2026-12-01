using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>Argument reading shared by the Laurent and residue-integral calls.</summary>
internal static class LaurentArguments
{
    internal static bool TryGaussian(ExpressionNode node, out ComplexRational value)
    {
        value = ComplexRational.Zero;
        if (Ex.TryRational(node, out var real)) { value = ComplexRational.Real(real); return true; }
        switch (node)
        {
            case SymbolExpression { Name: "i" }: value = new(Rational.Zero, Rational.One); return true;
            case UnaryExpression { Operator: "-" } u when TryGaussian(u.Operand, out var a): value = new(-a.Re, -a.Im); return true;
            case UnaryExpression { Operator: "+" } u when TryGaussian(u.Operand, out var a): value = a; return true;
            case BinaryExpression { Operator: "+" } b when TryGaussian(b.Left, out var l) && TryGaussian(b.Right, out var r): value = l + r; return true;
            case BinaryExpression { Operator: "-" } b when TryGaussian(b.Left, out var l) && TryGaussian(b.Right, out var r): value = l - r; return true;
            case BinaryExpression { Operator: "*" } b when TryGaussian(b.Left, out var l) && TryGaussian(b.Right, out var r): value = l * r; return true;
            case BinaryExpression { Operator: "/" } b when TryGaussian(b.Left, out var l) && TryGaussian(b.Right, out var r) && r != ComplexRational.Zero: value = l / r; return true;
            default: return false;
        }
    }

    internal static bool IsInfinity(ExpressionNode node) => node is SymbolExpression { Name: var n } && n.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞";

    internal static bool TryInteger(ExpressionNode node, out int value)
    {
        value = 0;
        if (!Ex.TryRational(node, out var r) || !r.Denominator.IsOne || BigInteger.Abs(r.Numerator) > 1_000_000) return false;
        value = (int)r.Numerator;
        return true;
    }

    internal static bool TryCall(ExpressionNode e, string name, string operation, int min, int max, string shape, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (e is FunctionExpression f && f.Name == name && f.Arguments.Length >= min && f.Arguments.Length <= max) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed($"invalid:arguments (The {operation} operation expects {name} with {shape}.)", operation);
        return false;
    }

    internal static string Format(Complex c) => string.Create(CultureInfo.InvariantCulture, $"{c.Real:G10} + {c.Imaginary:G10} i");

    internal static string Format(ComplexRational c) => c.Im == Rational.Zero ? c.Re.ToString() : $"{c.Re} + {c.Im} i";

    /// <summary>The expression as a function of a complex number for sampling, or null where the value is not finite. Forms the evaluator does not cover raise <see cref="NotSupportedException"/>.</summary>
    internal static Func<Complex, Complex?> Sampler(ExpressionNode body, string variable)
        => z => ComplexAnalysisOperations.EvalAt(body, new Dictionary<string, Complex> { [variable] = z });
}
