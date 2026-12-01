using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms;

/// <summary>
/// The simple poles of an irreducible factor of degree three or more in X(z)/z. Such a factor has no closed-form roots, so the poles are found numerically
/// (Durand-Kerner, polished by Newton) and the sequence is the residue sum c rho^n with c = N(rho) / F'(rho); conjugate pairs combine into 2|c| |rho|^n cos(n theta + phi).
/// </summary>
internal sealed class HighDegreeZPoles
{
    internal readonly record struct Pole(Complex Residue, Complex Root);

    internal List<Pole> Poles { get; } = [];

    internal static bool TryBuild(PartialFractionTerm term, out HighDegreeZPoles result, out string reason)
    {
        result = new HighDegreeZPoles();
        reason = "";
        if (term.Power > 1)
        {
            reason = "X(z) has a repeated pole that is a root of an irreducible factor of degree three or more, which has no closed form here.";
            return false;
        }
        var factor = term.Factor;
        var coefficients = factor.Coefficients.Select(c => Approx(c)).ToArray();
        if (coefficients.Any(c => !double.IsFinite(c)))
        {
            reason = "The coefficients of the denominator are too large to find its roots.";
            return false;
        }
        var roots = Roots(coefficients);
        if (roots is null)
        {
            reason = "The roots of the irreducible denominator factor did not converge.";
            return false;
        }
        var derivative = new double[coefficients.Length - 1];
        for (var i = 1; i < coefficients.Length; i++) derivative[i - 1] = coefficients[i] * i;
        var numerator = term.Numerator.Coefficients.Select(c => Approx(c)).ToArray();
        foreach (var root in roots)
        {
            var slope = Horner(derivative, root);
            if (slope.Magnitude < 1e-300)
            {
                reason = "The denominator factor has a repeated root.";
                return false;
            }
            result.Poles.Add(new Pole(Horner(numerator, root) / slope, root));
        }
        return true;
    }

    private static double Approx(Rational value) => (double)new System.Numerics.BigInteger(1) * value.ToDouble();

    private static Complex Horner(double[] coefficients, Complex x)
    {
        Complex total = Complex.Zero;
        for (var i = coefficients.Length - 1; i >= 0; i--) total = total * x + coefficients[i];
        return total;
    }

    private static Complex[]? Roots(double[] coefficients)
    {
        var degree = coefficients.Length - 1;
        var lead = coefficients[degree];
        var monic = coefficients.Select(c => c / lead).ToArray();
        var bound = 1 + monic.Take(degree).Max(Math.Abs);
        var roots = new Complex[degree];
        for (var k = 0; k < degree; k++) roots[k] = Complex.FromPolarCoordinates(bound * 0.5, 2 * Math.PI * k / degree + 0.4);
        for (var iteration = 0; iteration < 2000; iteration++)
        {
            var move = 0.0;
            for (var i = 0; i < degree; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < degree; j++) if (j != i) denominator *= roots[i] - roots[j];
                if (denominator.Magnitude == 0) return null;
                var step = Horner(monic, roots[i]) / denominator;
                roots[i] -= step;
                move = Math.Max(move, step.Magnitude);
            }
            if (move < 1e-15 * bound) break;
            if (iteration == 1999 && move > 1e-9 * bound) return null;
        }
        var derivative = new double[degree];
        for (var i = 1; i <= degree; i++) derivative[i - 1] = monic[i] * i;
        for (var i = 0; i < degree; i++)
            for (var polish = 0; polish < 4; polish++)
            {
                var slope = Horner(derivative, roots[i]);
                if (slope.Magnitude < 1e-300) break;
                roots[i] -= Horner(monic, roots[i]) / slope;
            }
        return roots;
    }

    /// <summary>The value of the (real) sequence at one integer index, summing the given poles.</summary>
    internal static double ValueAt(IEnumerable<Pole> poles, int index, bool negate)
    {
        var total = Complex.Zero;
        foreach (var pole in poles) total += pole.Residue * Complex.Pow(pole.Root, index);
        return (negate ? -1 : 1) * total.Real;
    }

    /// <summary>The closed form of the sequence for the given poles, one cosine per conjugate pair.</summary>
    internal static ExpressionNode? Form(IEnumerable<Pole> poles, ExpressionNode n, bool negate)
    {
        ExpressionNode? total = null;
        var sign = negate ? -1.0 : 1.0;
        foreach (var pole in poles)
        {
            var root = pole.Root;
            ExpressionNode piece;
            if (Math.Abs(root.Imaginary) <= 1e-9 * Math.Max(1, root.Magnitude))
            {
                piece = Ex.Mul(Ex.Literal(sign * pole.Residue.Real), Ex.Pow(Ex.Literal(root.Real), n));
            }
            else if (root.Imaginary > 0)
            {
                var amplitude = 2 * sign * pole.Residue.Magnitude;
                var angle = Ex.Add(Ex.Mul(Ex.Literal(root.Phase), n), Ex.Literal(pole.Residue.Phase));
                piece = Ex.Mul(Ex.Mul(Ex.Literal(amplitude), Ex.Pow(Ex.Literal(root.Magnitude), n)), Ex.Fn("cos", angle));
            }
            else continue;
            total = total is null ? piece : Ex.Add(total, piece);
        }
        return total;
    }
}
