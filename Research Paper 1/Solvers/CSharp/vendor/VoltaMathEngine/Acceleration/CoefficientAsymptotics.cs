using VoltaMathEngine.SpecialFunctions;
using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Acceleration;

/// <summary>The contribution of one dominant singularity ζ to [zⁿ]f: C·ζ⁻ⁿ·n^(−β−1)/Γ(−β).</summary>
/// <param name="Zeta">The singularity.</param>
/// <param name="Constant">C in f ~ C(1 − z/ζ)^β near ζ.</param>
/// <param name="Beta">The exponent β of the local behaviour; a nonnegative integer would be analytic and never appears.</param>
/// <param name="SimplePoleOnly">True when the contribution is a simple pole (β = −1) of a rational function.</param>
/// <param name="StandardScale">True when f is exactly C(1 − z/ζ)^β near ζ with nothing else, so Theorem VI.1's 1/n correction applies.</param>
public sealed record SingularContribution(Complex Zeta, Complex Constant, double Beta, bool SimplePoleOnly, bool StandardScale);

/// <summary>The result of singularity analysis of a generating function.</summary>
/// <param name="Contributions">The dominant singularities with their constants, on one circle.</param>
/// <param name="Radius">The radius of convergence, |ζ|.</param>
/// <param name="Theorem">The theorems the expansion rests on.</param>
/// <param name="ErrorOrder">The relative error of the leading term.</param>
/// <param name="Check">The largest relative difference between the leading term and coefficients computed by a Cauchy integral, or NaN when it could not run.</param>
/// <param name="Status">"O-proven", "conditional" or "unverified".</param>
public sealed record CoefficientAnalysis(
    ImmutableArray<SingularContribution> Contributions,
    double Radius,
    string Theorem,
    string ErrorOrder,
    double Check,
    string Status,
    ImmutableArray<string> Notes,
    string? Refusal,
    string Message)
{
    /// <summary>The leading term at n as log|·| and a phase-carrying value scaled by |ζ|ⁿ, so that large n does not overflow: value = Scaled·|ζ|⁻ⁿ.</summary>
    public Complex ScaledLeading(double n)
        => Contributions.Aggregate(Complex.Zero, (sum, c) => sum + c.Constant * Complex.Pow(c.Zeta / Radius, -n) * Math.Pow(n, -c.Beta - 1) / RealSpecialFunctions.Gamma(-c.Beta));
}

/// <summary>
/// Singularity analysis of a generating function f(z) built from sums and products of constants, powers of polynomials with rational coefficients
/// (any rational exponent, so poles and algebraic branch points), and entire factors (polynomials and exp, sin, cos, sinh, cosh of polynomials). Every
/// such f is Δ-analytic at its singularities, so the transfer theorems give [zⁿ]f ~ Σ C ζ⁻ⁿ n^(−β−1)/Γ(−β) with relative error O(1/n): this class is
/// marked O-proven. A function that is entire is not analyzed; exp of a function with a finite singularity is an essential singularity that needs a
/// saddle point method; a logarithm and any other function are outside the scan. The constants are computed in floating point, and the leading term
/// is checked against coefficients from a Cauchy integral on a circle inside the disc of convergence.
/// </summary>
public static class CoefficientAsymptotics
{
    private sealed record PolyFactor(RPoly U, Rational Beta);

    /// <summary>A product c·Π uᵢ^βᵢ·Π Eⱼ with the entire factors kept as expressions.</summary>
    private sealed record Product(double C, ImmutableArray<PolyFactor> Factors, ImmutableArray<ExpressionNode> Entire)
    {
        public static Product Constant(double c) => new(c, [], []);
        public Product Times(Product other) => new(C * other.C, [.. Factors, .. other.Factors], [.. Entire, .. other.Entire]);
        public bool IsPlain => Factors.IsEmpty && Entire.IsEmpty;
    }

    private sealed class ScanStop(string code, string message) : Exception(message)
    {
        public string Code { get; } = code;
    }

    private const int MaximumTerms = 64;

    public static CoefficientAnalysis Analyze(ExpressionNode f, string variable)
    {
        List<Product> terms;
        try { terms = Sum(f, variable); }
        catch (ScanStop stop) { return Refused(stop.Code, stop.Message); }
        if (!DoubleFunction.TryCompile(f, variable, out var real, out var diagnostic))
            return Refused(AccelerationCodes.UnsupportedForm, diagnostic);

        // f must be analytic at 0 to be a generating function; a pole of single terms at 0 that cancels (as in the Catalan function) is removable.
        var near = real(1e-7);
        var nearOther = real(-1e-7);
        if (!double.IsFinite(near) || !double.IsFinite(nearOther) || Math.Abs(near - nearOther) > 1e-3 * Math.Max(1, Math.Abs(near)))
            return Refused(AccelerationCodes.InvalidArgument, "f is not analytic at z = 0, so it has no power series there to take coefficients of.");

        // Candidate singularities: roots of the polynomials raised to a power that is not a nonnegative integer.
        var candidates = new List<Complex>();
        foreach (var term in terms)
            foreach (var factor in term.Factors)
            {
                if (factor.Beta.Denominator.IsOne && factor.Beta.Numerator.Sign >= 0) continue;
                if (factor.U.Degree < 1) continue;
                var (roots, _, _) = RationalApproximation.PolynomialRoots(factor.U.Coefficients.Select(c => c.ToDouble()).ToArray());
                foreach (var root in roots)
                {
                    if (Complex.Abs(root) <= 1e-9) continue;
                    if (!candidates.Any(c => Complex.Abs(c - root) <= 1e-8 * Math.Max(1, Complex.Abs(root)))) candidates.Add(root);
                }
            }

        // Each term's local exponent at each candidate; a term analytic there (exponent a nonnegative integer) contributes nothing.
        var local = new List<(Complex Zeta, double Beta, Complex Constant, bool Standard, bool Rational)>();
        var isRational = terms.All(t => t.Entire.All(e => RPoly.TryParse(e, variable, out _)) && t.Factors.All(p => p.Beta.Denominator.IsOne));
        foreach (var zeta in candidates)
        {
            var parts = new List<(double Beta, Complex Constant, bool Standard)>();
            foreach (var term in terms)
            {
                var (beta, constant, standard) = Local(term, zeta, variable);
                if (beta == Math.Floor(beta) && beta >= 0) continue;
                parts.Add((beta, constant, standard));
            }
            if (parts.Count == 0) continue;
            var most = parts.Min(p => p.Beta);
            var leading = parts.Where(p => Math.Abs(p.Beta - most) <= 1e-12).ToList();
            var total = leading.Aggregate(Complex.Zero, (s, p) => s + p.Constant);
            if (Complex.Abs(total) <= 1e-12 * leading.Max(p => Complex.Abs(p.Constant)))
                return Refused(AccelerationCodes.UnsupportedForm,
                    $"The leading singular terms at z = {Show(zeta)} cancel, so the behaviour there is set by a lower-order term this scan does not expand.");
            local.Add((zeta, most, total, leading.Count == 1 && leading[0].Standard && parts.Count == 1, isRational));
        }
        if (local.Count == 0)
            return Refused(AccelerationCodes.Entire, "f is entire: it has no finite singularity, so singularity analysis does not apply; its coefficients decrease faster than any geometric rate.");

        var radius = local.Min(l => Complex.Abs(l.Zeta));
        var dominant = local.Where(l => Complex.Abs(l.Zeta) <= radius * (1 + 1e-10)).ToList();
        var nearlyTied = local.Any(l => Complex.Abs(l.Zeta) > radius * (1 + 1e-10) && Complex.Abs(l.Zeta) <= radius * (1 + 1e-6));
        // Only the largest power of n survives among singularities on the circle.
        var largestPower = dominant.Max(d => -d.Beta - 1);
        var kept = dominant.Where(d => Math.Abs(-d.Beta - 1 - largestPower) <= 1e-12).ToList();
        var contributions = kept.Select(k => new SingularContribution(k.Zeta, k.Constant, k.Beta, k.Rational && Math.Abs(k.Beta + 1) <= 1e-12, k.Standard)).ToImmutableArray();

        var notes = new List<string>();
        var theorem = contributions.Length == 1
            ? "Theorems VI.1, VI.3 and VI.4 of Flajolet and Sedgewick (the standard scale, the O-transfer and the transfer of the singular expansion)"
            : "Theorems VI.1, VI.3 and VI.4, with VI.5 for the finitely many dominant singularities on one circle";
        if (terms.Any(t => t.Entire.Any(e => !RPoly.TryParse(e, variable, out _))))
            notes.Add("The entire factor is expanded at the singularity, as in Darboux's method (Theorem VI.14); singularity analysis gives the same leading term.");
        var errorOrder = contributions.All(c => c.SimplePoleOnly) && isRational
            ? $"exponentially smaller: the next singularity is farther than {G(radius)}"
            : "O(1/n) relative to the leading term";
        if (contributions.Length == 1 && contributions[0].StandardScale)
        {
            var b = contributions[0].Beta;
            notes.Add($"Theorem VI.1 gives the next term: [zⁿ] = leading·(1 + {G(b * (b + 1) / 2)}/n + O(1/n²)), as [zⁿ](1 − z)^(−α) = n^(α−1)/Γ(α)·(1 + α(α−1)/(2n) + …) with α = {G(-b)}.");
        }

        var status = "O-proven";
        if (nearlyTied)
        {
            status = "conditional";
            notes.Add("Another singularity has modulus within a relative 10⁻⁶ of the radius; it was taken to lie farther out, which floating-point roots cannot prove.");
        }
        var check = CauchyCheck(f, variable, radius, contributions);
        if (double.IsNaN(check))
        {
            if (status == "O-proven") status = "conditional";
            notes.Add("The leading term could not be checked against coefficients from a Cauchy integral, as f has no complex evaluation here.");
        }
        else if (check > 0.25)
        {
            status = "unverified";
            notes.Add($"The leading term differs from coefficients computed by a Cauchy integral by a relative {G(check)} near n = 64, so the analysis is not confirmed.");
        }
        else notes.Add($"Checked against coefficients from a Cauchy integral on |z| = {G(0.8 * radius)}: the leading term agrees to a relative {G(check)} at n = 48 … 64.");
        return new(contributions, radius, theorem, errorOrder, check, status, [.. notes], null, "");
    }

    /// <summary>The exponent and constant of one term at ζ: c·Π(other factors at ζ)·Π (Kᵢ)^βᵢ with Kᵢ from uᵢ ≈ Kᵢ(1 − z/ζ)^mᵢ.</summary>
    private static (double Beta, Complex Constant, bool Standard) Local(Product term, Complex zeta, string variable)
    {
        Complex constant = term.C;
        var beta = 0.0;
        var singularFactors = 0;
        var standard = term.Entire.IsEmpty;
        foreach (var factor in term.Factors)
        {
            var coefficients = factor.U.Coefficients.Select(c => c.ToDouble()).ToArray();
            var (multiplicity, leading) = Multiplicity(coefficients, zeta);
            var exponent = factor.Beta.ToDouble();
            if (multiplicity == 0)
            {
                constant *= Complex.Pow(Horner(coefficients, zeta), exponent);
                if (factor.U.Degree >= 1) standard = false;
                continue;
            }
            singularFactors++;
            // uᵢ ≈ (uᵢ^(m)(ζ)/m!)(z − ζ)^m = (uᵢ^(m)(ζ)/m!)(−ζ)^m (1 − z/ζ)^m; the principal power matches the expression's branch on the approach.
            var k = leading * Complex.Pow(-zeta, multiplicity);
            constant *= Complex.Pow(k, exponent);
            beta += multiplicity * exponent;
            if (factor.U.Degree != 1) standard = false;
        }
        foreach (var entire in term.Entire)
        {
            var value = ComplexValue(entire, variable, zeta);
            constant *= value;
        }
        return (beta, constant, standard && singularFactors == 1);
    }

    private static (int Multiplicity, Complex Leading) Multiplicity(double[] coefficients, Complex zeta)
    {
        var current = coefficients.ToArray();
        var scale = coefficients.Select(Math.Abs).DefaultIfEmpty(1).Max() * Math.Pow(Math.Max(1, Complex.Abs(zeta)), coefficients.Length);
        double factorial = 1;
        for (var m = 0; m < coefficients.Length; m++)
        {
            if (m > 0) factorial *= m;
            var value = Horner(current, zeta);
            if (Complex.Abs(value) > 1e-9 * scale) return (m, value / factorial);
            current = Derivative(current);
        }
        return (0, Complex.One);
    }

    private static double[] Derivative(double[] c) => c.Length <= 1 ? [0] : [.. Enumerable.Range(1, c.Length - 1).Select(i => i * c[i])];

    private static Complex Horner(double[] ascending, Complex z)
    {
        Complex result = 0;
        for (var i = ascending.Length - 1; i >= 0; i--) result = result * z + ascending[i];
        return result;
    }

    private static Complex ComplexValue(ExpressionNode node, string variable, Complex z)
    {
        var compiled = Spectral.LaplaceInversion.Compile(node, variable);
        return compiled is null ? new Complex(double.NaN, double.NaN) : compiled(z);
    }

    /// <summary>
    /// The largest |aₙ − Lₙ|/|Lₙ| over n = 48 … 64, with aₙ from the trapezoid rule on |z| = 0.8R (1024 points) and Lₙ the leading term. Oscillating
    /// contributions are compared through the largest |Lₙ| over the range, so a zero of the leading term does not inflate the figure.
    /// </summary>
    private static double CauchyCheck(ExpressionNode f, string variable, double radius, ImmutableArray<SingularContribution> contributions)
    {
        var compiled = Spectral.LaplaceInversion.Compile(f, variable);
        if (compiled is null) return double.NaN;
        const int points = 1024;
        var r = 0.8 * radius;
        var values = new Complex[points];
        for (var j = 0; j < points; j++)
        {
            values[j] = compiled(Complex.FromPolarCoordinates(r, 2 * Math.PI * j / points));
            if (!double.IsFinite(values[j].Real) || !double.IsFinite(values[j].Imaginary)) return double.NaN;
        }
        var worst = 0.0;
        var largest = 0.0;
        var differences = new List<double>();
        for (var n = 48; n <= 64; n++)
        {
            Complex sum = 0;
            for (var j = 0; j < points; j++) sum += values[j] * Complex.FromPolarCoordinates(1, -2 * Math.PI * j * n / points);
            // aₙ·Rⁿ, scaled so neither side overflows.
            var scaledCoefficient = sum / points * Math.Pow(radius / r, n);
            var scaledLeading = contributions.Aggregate(Complex.Zero, (s, c) => s + c.Constant * Complex.Pow(c.Zeta / radius, -n) * Math.Pow(n, -c.Beta - 1) / RealSpecialFunctions.Gamma(-c.Beta));
            largest = Math.Max(largest, Complex.Abs(scaledLeading));
            differences.Add(Complex.Abs(scaledCoefficient - scaledLeading));
        }
        if (largest == 0) return double.NaN;
        foreach (var d in differences) worst = Math.Max(worst, d / largest);
        return worst;
    }

    // ---- the scan ------------------------------------------------------------------------------------------------------------------------------

    private static List<Product> Sum(ExpressionNode node, string z)
    {
        if (!Ex.Mentions(node, z)) return [Product.Constant(Constant(node))];
        if (RPoly.TryParse(node, z, out var polynomial)) return [new(1, [new(polynomial, Rational.One)], [])];
        switch (node)
        {
            case BinaryExpression { Operator: "+" } add: return [.. Sum(add.Left, z), .. Sum(add.Right, z)];
            case BinaryExpression { Operator: "-" } sub: return [.. Sum(sub.Left, z), .. Sum(sub.Right, z).Select(Negate)];
            case UnaryExpression { Operator: "-", Operand: var operand }: return [.. Sum(operand, z).Select(Negate)];
            case BinaryExpression { Operator: "*" } mul:
            {
                var left = Sum(mul.Left, z);
                var right = Sum(mul.Right, z);
                if (left.Count * right.Count > MaximumTerms) throw new ScanStop(AccelerationCodes.ResourceLimited, "Expanding the products gives too many terms for the singularity scan.");
                return [.. left.SelectMany(l => right.Select(l.Times))];
            }
            case BinaryExpression { Operator: "/" } div:
            {
                var numerator = Sum(div.Left, z);
                var denominator = Single(div.Right, z, "a denominator");
                var inverse = Power(denominator, -Rational.One);
                return [.. numerator.Select(n => n.Times(inverse))];
            }
            case BinaryExpression { Operator: "^" } pow when Ex.TryRational(pow.Right, out var exponent):
            {
                var parts = Sum(pow.Left, z);
                if (exponent.Denominator.IsOne && exponent.Numerator.Sign > 0 && exponent.Numerator <= 8 && parts.Count > 1)
                {
                    var result = parts;
                    for (var i = 1; i < (int)exponent.Numerator; i++)
                    {
                        if (result.Count * parts.Count > MaximumTerms) throw new ScanStop(AccelerationCodes.ResourceLimited, "Expanding the power gives too many terms for the singularity scan.");
                        result = [.. result.SelectMany(l => parts.Select(l.Times))];
                    }
                    return result;
                }
                return [Power(Single(pow.Left, z, "the base of a power"), exponent)];
            }
            case BinaryExpression { Operator: "^" }:
                throw new ScanStop(AccelerationCodes.UnsupportedForm, "A power with an exponent that is not a fixed fraction is outside the singularity scan.");
            case FunctionExpression { Name: "sqrt", Arguments: [var inside] }:
                return [Power(Single(inside, z, "a square root"), new Rational(1, 2))];
            case FunctionExpression { Name: "exp" or "sin" or "cos" or "sinh" or "cosh", Arguments: [var argument] } entire:
                if (RPoly.TryParse(argument, z, out _)) return [new(1, [], [entire])];
                if (entire.Name == "exp")
                    throw new ScanStop(AccelerationCodes.Essential,
                        "exp of a function with a finite singularity has an essential singularity there; singularity analysis does not apply, and a saddle point method is needed.");
                throw new ScanStop(AccelerationCodes.UnsupportedForm, $"{entire.Name} of a function that is not a polynomial is outside the singularity scan.");
            case FunctionExpression { Name: "ln" or "log" }:
                throw new ScanStop(AccelerationCodes.UnsupportedForm, "A logarithmic singularity needs Theorem VI.2, which this release does not cover.");
            default:
                throw new ScanStop(AccelerationCodes.UnsupportedForm,
                    $"{Ui.ReadableMathFormatter.Format(node)} is outside the singularity scan, which takes constants, powers of polynomials, and exp, sin, cos, sinh and cosh of polynomials.");
        }
    }

    /// <summary>A part that must be a single product, as a denominator or the base of a fractional power must be.</summary>
    private static Product Single(ExpressionNode node, string z, string what)
    {
        var parts = Sum(node, z);
        if (parts.Count == 1) return parts[0];
        throw new ScanStop(AccelerationCodes.UnsupportedForm,
            $"{char.ToUpperInvariant(what[0])}{what[1..]} that is a sum of non-polynomial parts is outside the singularity scan; write it as a polynomial or a product.");
    }

    private static Product Power(Product p, Rational exponent)
    {
        var integer = exponent.Denominator.IsOne;
        if (!integer && (p.Factors.Length + p.Entire.Length > 1 || p.C < 0))
            throw new ScanStop(AccelerationCodes.UnsupportedForm,
                "A fractional power of a product is not the product of the powers on every branch; write the base as one polynomial.");
        if (!p.Entire.IsEmpty && !integer)
            throw new ScanStop(AccelerationCodes.UnsupportedForm, "A fractional power of an entire function is outside the singularity scan.");
        if (!p.Entire.IsEmpty && exponent.Numerator.Sign < 0)
            throw new ScanStop(AccelerationCodes.UnsupportedForm, "Dividing by an entire function gives singularities at its zeros, which this scan does not locate.");
        var c = Math.Pow(p.C, exponent.ToDouble());
        var factors = p.Factors.Select(f => f with { Beta = f.Beta * exponent }).ToImmutableArray();
        var entire = p.Entire;
        if (!entire.IsEmpty && exponent != Rational.One)
        {
            var n = (int)exponent.Numerator;
            entire = [.. Enumerable.Range(0, n).SelectMany(_ => p.Entire)];
        }
        return new(c, factors, entire);
    }

    private static Product Negate(Product p) => p with { C = -p.C };

    private static double Constant(ExpressionNode node)
        => NumericalOperations.TryConstant(node, out var value)
            ? value
            : throw new ScanStop(AccelerationCodes.UnsupportedForm, $"{Ui.ReadableMathFormatter.Format(node)} is not a finite constant.");

    private static CoefficientAnalysis Refused(string code, string message) => new([], double.NaN, "", "", double.NaN, "", [], code, message);

    private static string Show(Complex z) => Math.Abs(z.Imaginary) <= 1e-12 * Math.Max(1, Math.Abs(z.Real)) ? G(z.Real) : $"{G(z.Real)} {(z.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(z.Imaginary))}i";

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
