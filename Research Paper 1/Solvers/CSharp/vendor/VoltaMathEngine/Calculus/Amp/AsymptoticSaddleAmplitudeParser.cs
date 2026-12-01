using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Transforms.Laurent;
using CEx = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// A saddle-point amplitude read as g = s·P/D·∏(z − b_k)^{α_k}: P and D polynomials with rational coefficients and no common factor, D not vanishing at any
/// b_k, distinct Gaussian-rational points b_k, exponents α_k that are not integers (rational or Gaussian rational), the principal cut of each factor as
/// written, and the constant s that collects a^α from each (a·z + c)^α and any constant written in g.
/// </summary>
internal sealed record SaddleAmplitudeForm(RPoly Numerator, RPoly Denominator, IReadOnlyList<BranchFactor> Factors, Complex Scale);

/// <summary>
/// Reads the amplitude of saddlepoint(g, …). Products, quotients and integer powers are followed; a non-integer power, or sqrt, is recognized only of a
/// linear base a·z + c with Gaussian-rational a ≠ 0 and c, and is taken on its principal branch: (a·z + c)^α = a^α·(z − b)^α with b = −c/a, the cut of
/// (z − b)^α along the ray from b at angle θ = π − Arg a (so arg(z − b) ∈ (θ − 2π, θ] and Arg(a·(z − b)) stays in (−π, π]), and a^α principal. Anything
/// else is refused with a code; nothing is approximated or dropped.
/// </summary>
internal static class SaddleAmplitudeParser
{
    private const int MaxPower = 24;

    /// <summary>A factor (z − b)^α written as a power of a·(z − b); a fixes the principal cut, and factors whose a differ by a positive real share it.</summary>
    private readonly record struct Factor(ComplexRational Point, ComplexRational Lead, ComplexRational Exponent);

    private sealed class Product
    {
        internal RPoly Numerator = RPoly.One;
        internal RPoly Denominator = RPoly.One;
        internal Complex Scale = Complex.One;
        internal List<Factor> Factors = [];

        internal Product Times(Product other)
        {
            var result = new Product
            {
                Numerator = Numerator.Mul(other.Numerator),
                Denominator = Denominator.Mul(other.Denominator),
                Scale = Scale * other.Scale,
            };
            result.Factors.AddRange(Factors);
            result.Factors.AddRange(other.Factors);
            return result;
        }

        internal Product Power(int k)
        {
            var result = new Product
            {
                Numerator = k >= 0 ? Numerator.Pow(k) : Denominator.Pow(-k),
                Denominator = k >= 0 ? Denominator.Pow(k) : Numerator.Pow(-k),
                Scale = Complex.Pow(Scale, k),
            };
            // (w^α)^k = w^{kα} on the same branch for an integer k, since e^{k·α·log w} = (e^{α·log w})^k.
            foreach (var f in Factors) result.Factors.Add(f with { Exponent = f.Exponent * ComplexRational.Real(new Rational(k, 1)) });
            return result;
        }
    }

    /// <summary>Reads g, or returns a refusal code with its reason.</summary>
    internal static string? TryParse(ExpressionNode node, string variable, out SaddleAmplitudeForm form)
    {
        form = null!;
        if (Walk(node, variable, out var product) is { } refusal) return refusal;
        if (product.Numerator.IsZero) { form = new(RPoly.Zero, RPoly.One, [], Complex.One); return null; }
        if (product.Scale == Complex.Zero || !double.IsFinite(product.Scale.Real) || !double.IsFinite(product.Scale.Imaginary))
            return $"{SaddleBranchCodes.AmplitudeFactor} (a constant factor of g is not a finite nonzero number)";

        // Factors at one point on one branch combine: w^α·w^β = w^{α+β} for the same arg w. Different principal cuts at one point are different branches.
        var merged = new List<Factor>();
        foreach (var factor in product.Factors)
        {
            var i = merged.FindIndex(m => m.Point == factor.Point);
            if (i < 0) { merged.Add(factor); continue; }
            var ratio = factor.Lead / merged[i].Lead;
            if (ratio.Im != Rational.Zero || ratio.Re <= Rational.Zero)
                return $"{SaddleBranchCodes.ConflictingCuts} (two factors at z = {LaurentArguments.Format(factor.Point)} are written with different principal cuts; write them as one power of a single linear factor)";
            merged[i] = merged[i] with { Exponent = merged[i].Exponent + factor.Exponent };
        }

        var numerator = product.Numerator;
        var denominator = product.Denominator;
        var factors = new List<BranchFactor>();
        foreach (var factor in merged)
        {
            var exponent = factor.Exponent;
            if (factor.Point.Im == Rational.Zero)
            {
                // Powers of z − b in the rational part join the exponent, so the rational part has neither a root nor a pole at a real b.
                var linear = new RPoly([-factor.Point.Re, Rational.One]);
                while (Vanishes(numerator, factor.Point)) { numerator = numerator.DivRem(linear).Quotient; exponent += ComplexRational.Real(Rational.One); }
                while (Vanishes(denominator, factor.Point)) { denominator = denominator.DivRem(linear).Quotient; exponent -= ComplexRational.Real(Rational.One); }
                if (IsInteger(exponent))
                {
                    // An integer power of z − b is single-valued, whatever branch it was written on.
                    var k = (int)exponent.Re.Numerator;
                    if (k > 0) numerator = numerator.Mul(linear.Pow(k));
                    else if (k < 0) denominator = denominator.Mul(linear.Pow(-k));
                    continue;
                }
            }
            else
            {
                if (IsInteger(exponent))
                    return $"{SaddleBranchCodes.AmplitudeFactor} (the powers of z − ({LaurentArguments.Format(factor.Point)}) combine to an integer power, whose coefficients are not rational; write g with rational coefficients)";
                if (Vanishes(denominator, factor.Point))
                    return $"{SaddleBranchCodes.PoleAtBranchPoint} (the denominator vanishes at the branch point {LaurentArguments.Format(factor.Point)})";
            }
            var lead = factor.Lead;
            var cut = Math.PI - Math.Atan2(PhaseGeometry.ToDouble(lead.Im), PhaseGeometry.ToDouble(lead.Re));
            factors.Add(new BranchFactor(factor.Point, exponent) { PrincipalCut = cut });
        }

        var gcd = RPoly.Gcd(numerator, denominator);
        numerator = numerator.DivRem(gcd).Quotient;
        denominator = denominator.DivRem(gcd).Quotient;
        if (denominator.Degree == 0)
        {
            numerator = numerator.Scale(Rational.One / denominator[0]);
            denominator = RPoly.One;
        }
        if (numerator.Degree > RPoly.MaxParsedDegree || denominator.Degree > RPoly.MaxParsedDegree)
            return $"{SaddleBranchCodes.AmplitudeFactor} (the rational part of g has degree above {RPoly.MaxParsedDegree})";
        form = new(numerator, denominator, factors, product.Scale);
        return null;
    }

    private static bool IsInteger(ComplexRational value) => value.Im == Rational.Zero && value.Re.Denominator.IsOne;

    private static bool Vanishes(RPoly polynomial, ComplexRational point)
    {
        if (polynomial.Degree < 1) return false;
        var value = ComplexRational.Evaluate(polynomial, point);
        return value.Re == Rational.Zero && value.Im == Rational.Zero;
    }

    private static bool DependsOn(ExpressionNode node, string variable)
        => node.TraversePreOrder().Any(n => n is SymbolExpression s && s.Name == variable);

    private static string? Walk(ExpressionNode node, string variable, out Product product)
    {
        product = new Product();
        if (RationalFunctionParser.TryParse(node, variable, out var n, out var d) && !d.IsZero)
        {
            product.Numerator = n;
            product.Denominator = d;
            return null;
        }
        if (!DependsOn(node, variable))
        {
            if (LaurentArguments.TryGaussian(node, out var gaussian))
            {
                product.Scale = ToComplex(gaussian);
                return null;
            }
            if (NumericalOperations.TryConstant(node, out var real))
            {
                product.Scale = real;
                return null;
            }
            return $"{SaddleBranchCodes.AmplitudeFactor} (the constant {node} is not a finite real or Gaussian-rational number)";
        }

        switch (node)
        {
            case UnaryExpression { Operator: "+" } plus:
                return Walk(plus.Operand, variable, out product);
            case UnaryExpression { Operator: "-" } minus:
            {
                if (Walk(minus.Operand, variable, out var inner) is { } refusal) return refusal;
                inner.Scale = -inner.Scale;
                product = inner;
                return null;
            }
            case BinaryExpression { Operator: "*" } times:
            {
                if (Walk(times.Left, variable, out var left) is { } refusal) return refusal;
                if (Walk(times.Right, variable, out var right) is { } refusal2) return refusal2;
                product = left.Times(right);
                return null;
            }
            case BinaryExpression { Operator: "/" } quotient:
            {
                if (Walk(quotient.Left, variable, out var left) is { } refusal) return refusal;
                if (Walk(quotient.Right, variable, out var right) is { } refusal2) return refusal2;
                if (right.Numerator.IsZero || right.Scale == Complex.Zero) return $"{SaddleBranchCodes.AmplitudeFactor} (g divides by zero)";
                product = left.Times(right.Power(-1));
                return null;
            }
            case BinaryExpression { Operator: "^" } power:
                if (CEx.TryRational(power.Right, out var integer) && integer.Denominator.IsOne)
                {
                    if (BigInteger.Abs(integer.Numerator) > MaxPower) return $"{SaddleBranchCodes.AmplitudeFactor} (the power {integer} is above {MaxPower} in size)";
                    if (Walk(power.Left, variable, out var inner) is { } refusal) return refusal;
                    if (integer.Numerator.Sign < 0 && (inner.Numerator.IsZero || inner.Scale == Complex.Zero)) return $"{SaddleBranchCodes.AmplitudeFactor} (g divides by zero)";
                    product = inner.Power((int)integer.Numerator);
                    return null;
                }
                if (DependsOn(power.Right, variable))
                    return $"{SaddleBranchCodes.AmplitudeFactor} (the power {power} has an exponent that depends on {variable})";
                if (!LaurentArguments.TryGaussian(power.Right, out var exponent))
                    return $"{SaddleBranchCodes.AmplitudeFactor} (the exponent in {power} is not a rational or Gaussian-rational number)";
                return Branch(power.Left, exponent, variable, node, out product);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                return Branch(root.Arguments[0], ComplexRational.Real(new Rational(1, 2)), variable, node, out product);
            case FunctionExpression { Name: "ln" or "log" or "log10" or "log2" or "lg" or "logb" } logarithm:
                return $"{SaddleBranchCodes.LogAmplitude} ({logarithm} has a logarithmic branch point; only algebraic powers of linear factors are supported)";
            default:
                return $"{SaddleBranchCodes.AmplitudeFactor} ({node} is not a polynomial, a power of a linear factor a·{variable} + c, or a product or quotient of these)";
        }
    }

    /// <summary>The principal value of base^α for a linear base a·z + c: a^α·(z − b)^α with b = −c/a.</summary>
    private static string? Branch(ExpressionNode baseNode, ComplexRational exponent, string variable, ExpressionNode whole, out Product product)
    {
        product = new Product();
        if (!TryLinear(baseNode, variable, out var a, out var c) || a == ComplexRational.Zero)
            return $"{SaddleBranchCodes.AmplitudeFactor} ({whole} is a non-integer power of something other than a linear factor a·{variable} + c; write it as a product of powers of linear factors)";
        var point = ComplexRational.Zero - c / a;
        // a^α = e^{α·Log a} with the principal Log a = ln|a| + i·Arg a.
        var lead = ToComplex(a);
        product.Scale = Complex.Exp(ToComplex(exponent) * new Complex(Math.Log(lead.Magnitude), Math.Atan2(lead.Imaginary, lead.Real)));
        product.Factors.Add(new Factor(point, a, exponent));
        return null;
    }

    /// <summary>The node as a·z + c with Gaussian-rational a and c.</summary>
    private static bool TryLinear(ExpressionNode node, string variable, out ComplexRational a, out ComplexRational c)
    {
        a = ComplexRational.Zero;
        c = ComplexRational.Zero;
        if (!DependsOn(node, variable)) return LaurentArguments.TryGaussian(node, out c);
        switch (node)
        {
            case SymbolExpression s when s.Name == variable:
                a = ComplexRational.Real(Rational.One);
                return true;
            case UnaryExpression { Operator: "+" } plus:
                return TryLinear(plus.Operand, variable, out a, out c);
            case UnaryExpression { Operator: "-" } minus when TryLinear(minus.Operand, variable, out var ma, out var mc):
                a = ComplexRational.Zero - ma;
                c = ComplexRational.Zero - mc;
                return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryLinear(sum.Left, variable, out var la, out var lc) && TryLinear(sum.Right, variable, out var ra, out var rc):
                a = sum.Operator == "+" ? la + ra : la - ra;
                c = sum.Operator == "+" ? lc + rc : lc - rc;
                return true;
            case BinaryExpression { Operator: "*" } times when TryLinear(times.Left, variable, out var la, out var lc) && TryLinear(times.Right, variable, out var ra, out var rc):
                if (la != ComplexRational.Zero && ra != ComplexRational.Zero) return false;
                a = la * rc + ra * lc;
                c = lc * rc;
                return true;
            case BinaryExpression { Operator: "/" } quotient when TryLinear(quotient.Left, variable, out var la, out var lc) && !DependsOn(quotient.Right, variable)
                && LaurentArguments.TryGaussian(quotient.Right, out var divisor) && divisor != ComplexRational.Zero:
                a = la / divisor;
                c = lc / divisor;
                return true;
            default:
                return false;
        }
    }

    private static Complex ToComplex(ComplexRational z) => new(PhaseGeometry.ToDouble(z.Re), PhaseGeometry.ToDouble(z.Im));
}
