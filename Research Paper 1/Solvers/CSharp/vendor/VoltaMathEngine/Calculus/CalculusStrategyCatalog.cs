using System.Collections.Immutable;
using static VoltaMathEngine.Calculus.CalculusStrategyKind;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// The machine-readable catalog of supported limit, derivative, antiderivative, definite-integral, theorem, curve-analysis and approximation strategies,
/// with the preconditions each one needs. A strategy not listed here is not supported: it returns unevaluated or unsupported, never a guess.
/// </summary>
public static class CalculusStrategyCatalog
{
    public const string QuadratureProvider = "numerical-quadrature";
    public const string SeriesProvider = "sequence-series-engine";
    public const string UnitProvider = "unit-dimension-system";


    public static ImmutableArray<CalculusStrategy> All { get; } =
    [
        // Differentiation
        new("constant", Derivative, "The expression does not mention the differentiation variable."),
        new("identity", Derivative, "The expression is the differentiation variable."),
        new("constant-multiple", Derivative, "One factor, or the divisor, does not mention the variable."),
        new("sum-rule", Derivative, "A sum or difference of differentiable terms."),
        new("product-rule", Derivative, "Both factors mention the variable."),
        new("quotient-rule", Derivative, "The denominator mentions the variable and is nonzero."),
        new("power-rule", Derivative, "A constant integer exponent; a nonzero base when the exponent is not positive."),
        new("power-rule-rational", Derivative, "A constant rational exponent that is not an integer; a positive base."),
        new("power-rule-symbolic", Derivative, "A constant symbolic exponent; a positive base."),
        new("power-rule-general", Derivative, "A variable base with a variable exponent; a positive base."),
        new("exponential-natural", Derivative, "The constant e raised to a function of the variable."),
        new("exponential-base", Derivative, "A positive constant base raised to a function of the variable."),
        new("exponential-base-zero", Derivative, "Zero raised to a function of the variable: constantly zero where the exponent is positive."),
        new("exponential-base-complex", Derivative, "A constant base that is not a positive real, using the principal logarithm of the base."),
        new("trigonometric-derivative", Derivative, "sin, cos, tan, cot, sec or csc; tan, cot, sec and csc need the matching cosine or sine nonzero."),
        new("inverse-trigonometric-derivative", Derivative, "asin, acos or atan; asin and acos need |u| < 1."),
        new("hyperbolic-derivative", Derivative, "sinh, cosh or tanh."),
        new("inverse-hyperbolic-derivative", Derivative, "asinh, acosh or atanh; acosh needs u > 1 and atanh needs |u| < 1."),
        new("logarithm-derivative", Derivative, "ln, log or a logarithm to a constant base; the argument is positive."),
        new("root-derivative", Derivative, "sqrt or a root with a constant integer index of at least two; a positive radicand for an even index."),
        new("absolute-value-derivative", Derivative, "The argument is nonzero."),
        new("mittag-leffler-derivative", Derivative, "spml(alpha, beta, u) with constant alpha > 0 and beta, differentiated in u."),
        new("chain-rule", Derivative, "An outer function with a registered derivative applied to a non-trivial inner function."),
        new("change-of-base", Derivative, "A logarithm whose base mentions the variable."),
        new("piecewise-derivative", Derivative, "Each branch is differentiable on its own interior; boundaries are not claimed."),
        new("fundamental-theorem-leibniz", Derivative, "An integral whose limits mention the variable and whose integrand does not mention it beyond the integration variable."),
        new("nested-derivative", Derivative, "An inner derivative that evaluates exactly."),
        new("logarithmic-differentiation", Derivative, "A product, quotient or power of positive factors."),
        new("logarithm-of-power", Derivative, "Positive base."),
        new("logarithm-of-factor", Derivative, "A positive factor."),
        new("higher-derivative", Derivative, "A non-negative integer order no greater than the supported maximum; every intermediate derivative is exact."),
        new("generalized-leibniz", Derivative, "Both factors have exact derivatives through the requested order."),
        new("unevaluated", Derivative, "No registered rule applies; the exact diff object is preserved."),

        // Antiderivatives
        new("constant-integral", Antiderivative, "The integrand does not mention the integration variable."),
        new("constant-multiple-integral", Antiderivative, "A factor that does not mention the integration variable."),
        new("linearity", Antiderivative, "A finite sum or difference of terms that each have an antiderivative."),
        new("linearity-partial", Antiderivative, "A sum in which only some terms have an antiderivative; the rest stay as an exact integral."),
        new("power-rule-integral", Antiderivative, "A polynomial, or a power of the variable other than -1."),
        new("power-rule-integral-linear-argument", Antiderivative, "A power of a linear argument other than -1; a nonzero or positive base as the exponent requires."),
        new("reciprocal-integral", Antiderivative, "The reciprocal of a linear argument; the argument is nonzero and the constant may differ on each side of the pole."),
        new("exponential-integral", Antiderivative, "e raised to a linear argument."),
        new("exponential-base-integral", Antiderivative, "A positive constant base other than 1 raised to a linear argument."),
        new("sin-integral", Antiderivative, "sin of a linear argument."),
        new("cos-integral", Antiderivative, "cos of a linear argument."),
        new("tan-integral", Antiderivative, "tan of a linear argument; the cosine is nonzero."),
        new("cot-integral", Antiderivative, "cot of a linear argument; the sine is nonzero."),
        new("sec-integral", Antiderivative, "sec of a linear argument; the cosine is nonzero."),
        new("csc-integral", Antiderivative, "csc of a linear argument; the sine is nonzero."),
        new("sinh-integral", Antiderivative, "sinh of a linear argument."),
        new("cosh-integral", Antiderivative, "cosh of a linear argument."),
        new("tanh-integral", Antiderivative, "tanh of a linear argument."),
        new("coth-integral", Antiderivative, "coth of a linear argument; the hyperbolic sine is nonzero."),
        new("ln-integral", Antiderivative, "ln of a linear argument; the argument is positive."),
        new("atan-integral", Antiderivative, "atan of a linear argument."),
        new("asin-integral", Antiderivative, "asin of a linear argument; |u| < 1."),
        new("acos-integral", Antiderivative, "acos of a linear argument; |u| < 1."),
        new("asinh-integral", Antiderivative, "asinh of a linear argument."),
        new("acosh-integral", Antiderivative, "acosh of a linear argument; u > 1."),
        new("atanh-integral", Antiderivative, "atanh of a linear argument; |u| < 1."),
        new("partial-fractions", Antiderivative, "A quotient of polynomials with rational coefficients whose denominator factors over the rationals into linear and quadratic parts."),
        new("logarithmic-term", Antiderivative, "A partial-fraction term A/(x-r) or the part of a quadratic term proportional to its derivative."),
        new("power-term", Antiderivative, "A partial-fraction term A/(x-r)^k with k above one."),
        new("arctangent-term", Antiderivative, "A quadratic factor with no real roots."),
        new("partial-fraction-log-term", Antiderivative, "A quadratic factor with two real roots that did not factor over the rationals."),
        new("quadratic-radical", Antiderivative, "P(x)/sqrt(Q(x)) or P(x) sqrt(Q(x)) with Q a quadratic that is positive on the domain."),
        new("trig-product-to-sum", Antiderivative, "Products of sines and cosines with rational frequencies, or even powers of one argument."),
        new("trig-odd-power-substitution", Antiderivative, "An odd power of the sine or cosine of a linear argument."),
        new("trig-tangent-substitution", Antiderivative, "Even powers of sine and cosine of one argument with a negative total power; the cosine is nonzero."),
        new("exponential-polynomial", Antiderivative, "A polynomial times e to a linear argument times powers of sine and cosine of one linear argument."),
        new("hyperbolic-exponential-rewrite", Antiderivative, "A power of sinh or cosh of a linear argument."),
        new("by-parts-logarithm-inverse", Antiderivative, "A polynomial times one logarithm or inverse function."),
        new("logarithm-power-by-parts", Antiderivative, "A polynomial times a power of the logarithm of a linear argument; the argument is positive."),
        new("u-substitution", Antiderivative, "The integrand divided by the derivative of an inner function is a function of that inner function alone."),
        new("integration-by-parts", Antiderivative, "A product whose second factor has an antiderivative and whose derivative-times-antiderivative integral is simpler or returns to a multiple of the original."),
        new("integration-by-parts-cycle", Antiderivative, "Parts returns a rational multiple k of the original integral with k not equal to -1."),
        new("antiderivative-unevaluated", Antiderivative, "No registered rule applies; the exact integral object is preserved and nothing is said about an elementary antiderivative existing."),

        // Definite integrals
        new("definite-integral-ftc", DefiniteIntegral, "A verified antiderivative that differentiates to the integrand, an integrand continuous inside every piece of the range, and finite limits of the antiderivative at the ends."),
        new("definite-integral-reversed-bounds", DefiniteIntegral, "Numeric bounds with the lower above the upper; the value is the negative of the ordered integral."),
        new("definite-integral-degenerate", DefiniteIntegral, "Equal bounds; the integral over an empty range is zero by definition."),
        new("definite-integral-segmentation", DefiniteIntegral, "The range is split at each point where the integrand stops being continuous and every piece is evaluated from one-sided limits."),

        // Accumulation and the fundamental theorem
        new("accumulation-function", DefiniteIntegral, "A constant lower limit and a verified antiderivative that is defined at that limit; the closed form is F(x) - F(a)."),
        new("fundamental-theorem-part-1", Theorem, "The integrand is continuous on the closed range from the lower limit across the whole domain; named only when every hypothesis is verified."),
        new("variable-limit-differentiation", Derivative, "Limits differentiable on a bounded domain and an integrand continuous over every value either limit takes; the result is f(h) h' - f(g) g'."),
        new("average-value", DefiniteIntegral, "Finite bounds with the lower below the upper; the integral divided by the length of the range."),
        new("mean-value-theorem-for-integrals", Theorem, "The integrand is continuous on the closed range; points where it equals its average are located numerically and are not claimed to be unique."),
        new("rolle-theorem", Theorem, "Continuous on the closed range, differentiable on the open range, and equal values at the ends; the theorem name is withheld unless all three are verified."),
        new("mean-value-theorem", Theorem, "Continuous on the closed range and differentiable on the open range; a failed or unknown hypothesis withholds the name and the guarantee."),
        new("cauchy-mean-value-theorem", Theorem, "Both functions continuous on the closed range and differentiable on the open range; points solve f prime times the change in g equal to g prime times the change in f."),
        new("net-change", DefiniteIntegral, "A rate with a definite integral over finite bounds."),
        new("net-change-total", DefiniteIntegral, "A verified antiderivative of the rate; sign changes of the rate are located numerically and split the range."),
        new("principal-value", DefiniteIntegral, "A single interior pole or the whole line; the antiderivative is checked on both sides and the symmetric limit must be finite. Reported apart from the integral."),

        // Taylor and Maclaurin
        new("taylor-polynomial", Approximation, "Every derivative up to the order exists at the center and evaluates exactly there."),
        new("taylor-remainder", Theorem, "A bounded domain and an interval enclosure of the next derivative over the hull of the center and the domain; without an enclosure only the Lagrange form is given."),
        new("taylor-series-general-term", Approximation, "Recognising the general term and the radius of convergence needs the sequences and series provider.", StrategyAvailability.ProviderGated, SeriesProvider),

        // Curve analysis
        new("critical-points", CurveAnalysis, "Exact first and second derivatives; roots come from the real-equation solver and a numerical scan runs alongside as a cross-check."),
        new("monotonicity", CurveAnalysis, "The first derivative has one sign on each piece between critical points and singularities."),
        new("concavity", CurveAnalysis, "The second derivative has one sign on each piece between its roots and singularities."),
        new("first-derivative-test", Theorem, "The function is continuous at the critical point and the first derivative has a known sign on each side."),
        new("second-derivative-test", Theorem, "The first derivative is zero at the point and the second derivative is nonzero there."),
        new("extreme-value-theorem", Theorem, "A closed, bounded interval on which the function is verified continuous."),
        new("global-extrema", CurveAnalysis, "A closed bounded interval with a verified continuous function; the candidates are the critical points and the ends, and the result is marked unproven when the critical points rest on the scan alone."),
        new("quadrature-adaptive", DefiniteIntegral, "A registered numerical quadrature provider with an adaptive method; segments are chosen here, the arithmetic is the provider's.", StrategyAvailability.ProviderGated, QuadratureProvider),
        new("quadrature-fixed-partition", DefiniteIntegral, "An explicit trapezoid or Simpson plan with its subinterval count; Simpson needs an even count. A registered provider evaluates the plan.", StrategyAvailability.ProviderGated, QuadratureProvider),
        new("quadrature-high-precision", DefiniteIntegral, "A provider with a high-precision mode; the working precision is raised until the requested digits are achieved or the cap is reached.", StrategyAvailability.ProviderGated, QuadratureProvider),
        new("quadrature-verification", DefiniteIntegral, "A second evaluation by an independent route: a finer segmentation at a tighter tolerance, or an adaptive run against a fixed partition.", StrategyAvailability.ProviderGated, QuadratureProvider),

        // Function behaviour: monotonicity, sign and injectivity
        new("behavior-exact-partition", CurveAnalysis, "A polynomial or rational function with rational coefficients, or a piecewise function of them with rational joints; the zeros of f′ are isolated exactly by square-free factorization and Sturm sequences."),
        new("behavior-exponential-substitution", CurveAnalysis, "f is a rational function of t = e^x with rational coefficients and every finite end of the interval is 0; break points are ln of the algebraic break points in t."),
        new("behavior-certified-partition", CurveAnalysis, "A general function whose derivative, singularities and the zeros of f′ come from the calculus providers; each piece is certified only when a strict sign of f′ is proven on it, otherwise the result is conditional or numerical."),
        new("behavior-monotone-merge", CurveAnalysis, "Adjacent pieces where f′ has the same strict sign are joined across a break point only where f is continuous there."),
        new("behavior-higher-order-test", Theorem, "f′(c) = 0 and the first nonzero derivative at c is exact; an even order gives an extremum whose kind is the sign of that derivative, an odd order gives none."),
        new("behavior-one-sided-slopes", CurveAnalysis, "f is continuous from the side and the one-sided limit of f′ exists or is a signed infinity; the mean value theorem makes it the one-sided derivative."),
        new("behavior-exact-sign", CurveAnalysis, "A real algebraic point given exactly; an interval enclosure that excludes 0, or for a rational function the gcd of its numerator with the defining polynomial of the point."),
        new("behavior-interval-sign", CurveAnalysis, "An expression with an outward-rounded interval extension on the closed interval; an enclosure that contains 0 leaves the sign undecided, never zero."),
        new("behavior-descartes-bound", Theorem, "A nonzero polynomial with rational coefficients; the sign variations bound the positive and negative roots with the same parity."),
        new("behavior-parameter-regions", CurveAnalysis, "f′ is rational in x with coefficients polynomial in one parameter; no candidate boundary polynomial is identically zero."),
        new("behavior-injectivity-images", CurveAnalysis, "A certified partition; f is injective exactly when it is strictly monotone on each piece and the images of the pieces are pairwise disjoint."),
        new("behavior-inverse-domain", CurveAnalysis, "An injective function on the interval; the domain of the inverse is the image, with ends from exact values or one-sided limits."),

        // Limits
        new("limit-direct-substitution", Limit, "The algebra of limits yields a determinate finite value or a signed infinity."),
        new("limit-one-sided", Limit, "Two-sided limits compare the left and right limits."),
        new("limit-piecewise-branch", Limit, "The approach point can be placed against rational branch boundaries."),
        new("limit-simplification", Limit, "A rewrite that is valid on a neighbourhood of the point, excluding the point itself."),
        new("limit-rational-reduction", Limit, "A rational function with a common factor of (x - a) at a rational point."),
        new("limit-dominant-term", Limit, "A rational function at infinity compared by leading terms."),
        new("limit-rationalization", Limit, "A square-root sum or difference whose conjugate is nonzero near the point."),
        new("limit-infinite-divergence", Limit, "A nonzero numerator over a vanishing denominator of known sign, or a logarithm or pole of known side."),
        new("limit-squeeze", Limit, "A bounded factor times a factor tending to zero."),
        new("limit-lhopital", Limit, "A 0/0 or infinity/infinity quotient; both functions differentiable near the point, the denominator derivative nonzero near it, and the derivative quotient has a limit."),
        new("limit-log-transform", Limit, "A 1^infinity, 0^0 or infinity^0 power with a positive base near the point."),
        new("limit-product-to-quotient", Limit, "A product of a vanishing factor and a divergent factor.")
    ];

    public static CalculusStrategy? Find(string id) => All.FirstOrDefault(s => s.Id == id);
}
