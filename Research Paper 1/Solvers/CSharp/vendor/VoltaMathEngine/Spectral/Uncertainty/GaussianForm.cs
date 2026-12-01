using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// A function of the form C·exp(E(x)) with E a quadratic polynomial whose second derivative is a constant. When that constant is real and negative
/// the function is C e^(2πibx) e^(−γ(x−a)²) with γ = −E″/2 &gt; 0: a shifted, modulated Gaussian. A complex C and any E′(0) are allowed, since neither
/// changes a spread. The recognition is symbolic: the factors are sorted into constants and exponentials, and E″ must simplify to a constant free of
/// the variable and of the imaginary unit.
/// </summary>
internal sealed record GaussianForm(ExpressionNode Exponent, ExpressionNode Constant, ExpressionNode SecondDerivative, double SecondDerivativeValue, bool ConstantIsZero)
{
    /// <summary>γ = −E″/2, an exact expression.</summary>
    public ExpressionNode Gamma => Ex.SimplifyKeeping(Ex.Div(Ex.Neg(SecondDerivative), Ex.Int(2)), []);

    /// <summary>True when γ &gt; 0, so that the function decays and lies in L².</summary>
    public bool Decays => SecondDerivativeValue < 0;

    /// <summary>The form of f, or null when f is not a constant times the exponential of a quadratic with a real second derivative.</summary>
    internal static GaussianForm? TryRecognize(ExpressionNode f, string x)
    {
        var constants = new List<ExpressionNode>();
        var exponents = new List<ExpressionNode>();
        if (!Flatten(f, x, constants, exponents) || exponents.Count == 0) return null;
        var exponent = exponents.Aggregate(Ex.Add);
        var differentiator = new CalculusDifferentiator();
        var first = differentiator.Differentiate(exponent, x);
        if (!first.IsExact || first.Expression is null) return null;
        var second = differentiator.Differentiate(Ex.SimplifyKeeping(first.Expression, []), x);
        if (!second.IsExact || second.Expression is null) return null;
        var curvature = Ex.SimplifyKeeping(second.Expression, []);
        if (Ex.Mentions(curvature, x) || Ex.Mentions(curvature, "i") || !NumericalOperations.TryConstant(curvature, out var value)) return null;
        var constant = constants.Count == 0 ? Ex.Int(1) : constants.Aggregate(Ex.Mul);
        return new GaussianForm(exponent, constant, curvature, value, ConstantVanishes(constant, x));
    }

    /// <summary>The constant C as a complex number, or null when it cannot be evaluated.</summary>
    internal Complex? ConstantValue(string x)
    {
        var compiled = LaplaceInversion.Compile(Constant, x);
        if (compiled is null) return null;
        var value = compiled(Complex.Zero);
        return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) ? value : null;
    }

    private static bool ConstantVanishes(ExpressionNode constant, string x)
    {
        var compiled = LaplaceInversion.Compile(constant, x);
        return compiled is not null && compiled(Complex.Zero) == Complex.Zero;
    }

    /// <summary>Sorts the factors of a product or quotient into constants (free of x) and exponents of exponentials; false for any other factor.</summary>
    private static bool Flatten(ExpressionNode node, string x, List<ExpressionNode> constants, List<ExpressionNode> exponents)
    {
        if (!Ex.Mentions(node, x))
        {
            constants.Add(node);
            return true;
        }
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Flatten(product.Left, x, constants, exponents) && Flatten(product.Right, x, constants, exponents);
            case BinaryExpression { Operator: "/" } quotient:
                if (!Flatten(quotient.Left, x, constants, exponents)) return false;
                if (!Ex.Mentions(quotient.Right, x))
                {
                    constants.Add(Ex.Div(Ex.Int(1), quotient.Right));
                    return true;
                }
                var denominator = new List<ExpressionNode>();
                var inverse = new List<ExpressionNode>();
                if (!Flatten(quotient.Right, x, denominator, inverse)) return false;
                foreach (var d in denominator) constants.Add(Ex.Div(Ex.Int(1), d));
                foreach (var u in inverse) exponents.Add(Ex.Neg(u));
                return true;
            case UnaryExpression { Operator: "-" } negated:
                constants.Add(Ex.Int(-1));
                return Flatten(negated.Operand, x, constants, exponents);
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exp:
                exponents.Add(exp.Arguments[0]);
                return true;
            case BinaryExpression { Operator: "^" } power when Ex.IsEulerConstant(power.Left, x):
                exponents.Add(power.Right);
                return true;
            default:
                return false;
        }
    }
}
