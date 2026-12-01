using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>
/// Laurent series of a function about a point or at infinity, the residue at a point, and the classification of the singularity there. A rational function
/// with rational coefficients about a Gaussian-rational centre is expanded exactly in the annulus that holds a given circle, as long as each denominator factor
/// lies on one side of that circle. Everything else is expanded by sampling on a circle, which is an estimate. The convention is stated in each result: the
/// expansion is Σ aₙ (z − z₀)ⁿ in the annulus named in the notes, the residue is a₋₁, and an expansion at infinity is the expansion of f(1/w) at w = 0.
/// </summary>
public static class LaurentOperations
{
    public const string Expansion = "laurent-expansion";
    public const string Classification = "laurent-class";
    public const string Residue = "laurent-residue";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Expansion, "Laurent series of f about a point or at infinity, in a stated annulus: exact for a rational function about a Gaussian-rational centre, sampled on a circle otherwise", (e, _) => Expand(e)),
        (Classification, "Classification of the singularity of f at a point as regular, removable, pole of an order, essential or not isolated, with the basis", (e, _) => Classify(e)),
        (Residue, "Residue of f at a point, or at infinity, from the coefficient of 1/(z − z0) in the Laurent series of the punctured neighbourhood", (e, _) => ResidueAt(e))
    ];

    internal static readonly string[] CallNames = ["cxlaurent", "cxclass", "cxres"];

    private const int ClassificationOrder = 24;
    private const string ConventionNote = "Convention: f(z) = sum of a_n (z − z0)^n over the annulus stated below; the residue is a_-1. At infinity the series is that of f(1/w) at w = 0, so its index n is the power w^n = z^(-n).";

    // ---- calls -----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Expand(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxlaurent", Expansion, 4, 5, "the function, the variable, the centre (or inf), the order and an optional radius", out var call, out var failure)) return failure!;
        if (!ReadCommon(Expansion, call.Arguments[1], call.Arguments[2], call.Arguments[3], out var variable, out var centre, out var infinity, out var order, out var refusal)) return refusal!;
        var outcome = Compute(call.Arguments[0], variable, centre, infinity, order, call.Arguments.Length == 5 ? call.Arguments[4] : null, innermost: false);
        return outcome.Series is null ? Refuse(Expansion, outcome.Refusal!) : Present(Expansion, outcome.Series, order);
    }

    private static SymbolicResult ResidueAt(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxres", Residue, 3, 4, "the function, the variable, the centre (or inf) and an optional radius", out var call, out var failure)) return failure!;
        var order = 4;
        if (!ReadCommon(Residue, call.Arguments[1], call.Arguments[2], null, out var variable, out var centre, out var infinity, out _, out var refusal)) return refusal!;
        var radius = call.Arguments.Length == 4 ? call.Arguments[3] : null;
        var outcome = Compute(call.Arguments[0], variable, centre, infinity, order, radius, innermost: radius is null);
        if (outcome.Series is null) return Refuse(Residue, outcome.Refusal!);
        var series = outcome.Series;
        var notes = new List<string> { ConventionNote };
        notes.AddRange(series.Notes);
        notes.Add(AnnulusLine(series));
        ExpressionNode answer;
        if (infinity)
        {
            // f(z) = sum b_k z^k, g(w) = f(1/w) has a_n = b_(-n), and the residue at infinity is -b_(-1) = -a_1.
            notes.Add("The residue at infinity is minus the coefficient of 1/z in the expansion of f at infinity, which is minus a_1 of the series of f(1/w).");
            answer = ComplexNode(series, 1, negate: true);
        }
        else answer = ComplexNode(series, -1, negate: false);
        return Present(Residue, series, answer, notes);
    }

    private static SymbolicResult Classify(ExpressionNode expression)
    {
        if (!LaurentArguments.TryCall(expression, "cxclass", Classification, 3, 3, "the function, the variable and the point", out var call, out var failure)) return failure!;
        if (!ReadCommon(Classification, call.Arguments[1], call.Arguments[2], null, out var variable, out var centre, out var infinity, out _, out var refusal)) return refusal!;
        var body = call.Arguments[0];
        if (ComplexAnalysisOperations.BranchPointReason(body, variable) is { } branch)
            return Refuse(Classification, "unsupported:not-isolated (" + branch + ")");
        var outcome = Compute(body, variable, centre, infinity, ClassificationOrder, null, innermost: true);
        if (outcome.Series is null) return Refuse(Classification, outcome.Refusal!);
        var series = outcome.Series;
        var cls = series.Class ?? new SingularityClass(SingularityKind.Undetermined, 0, ApproximationStatus.Unverified, "The expansion did not reach the centre.");
        if (cls.Kind == SingularityKind.Regular && !infinity && centre is { } c0 && LaurentArguments.Sampler(body, variable)(LaurentOperations.ToComplex(c0)) is null)
            cls = new(SingularityKind.Removable, 0, ApproximationStatus.Estimate, "The expression is not finite at the centre, but its reduced form is regular there, so the singularity is removable. The first part was read from a floating-point evaluation.");
        var status = ApproximationStatuses.Weakest(series.Status, cls.Status);
        var name = cls.Kind switch
        {
            SingularityKind.Regular => "regular", SingularityKind.Removable => "removable", SingularityKind.Pole => "pole",
            SingularityKind.Essential => "essential", SingularityKind.NotIsolated => "notisolated", _ => "undetermined"
        };
        var residue = series.Has(-1) ? series.Coefficient(-1) : Complex.Zero;
        ExpressionNode order = cls.Kind is SingularityKind.Essential or SingularityKind.Undetermined ? Ex.Sym("none") : Ex.Int(cls.Order);
        ExpressionNode re = cls.Kind is SingularityKind.Undetermined ? Ex.Sym("none") : Part(series, residue, -1, real: true);
        ExpressionNode im = cls.Kind is SingularityKind.Undetermined ? Ex.Sym("none") : Part(series, residue, -1, real: false);
        var notes = new List<string>
        {
            ConventionNote,
            "Result is a vector: kind, order, real part and imaginary part of the residue.",
            $"Kind: {name}. {cls.Basis}",
        };
        notes.AddRange(series.Notes);
        return ApproximationOperations.Report(Classification, Ex.Fn("vector", Ex.Sym(name), order, re, im), status, notes);
    }

    // ---- shared computation ----------------------------------------------------------------------------------------------------------

    internal static Complex ToComplex(ComplexRational c) => ComplexPoly.ToComplex(c);

    private static bool ReadCommon(string operation, ExpressionNode variableArgument, ExpressionNode centreArgument, ExpressionNode? orderArgument, out string variable, out ComplexRational? centre, out bool infinity, out int order, out SymbolicResult? refusal)
    {
        variable = ""; centre = null; infinity = false; order = 0; refusal = null;
        if (variableArgument is not SymbolExpression z) { refusal = Refuse(operation, "invalid:variable (the second argument must be the variable name)"); return false; }
        variable = z.Name;
        if (LaurentArguments.IsInfinity(centreArgument)) infinity = true;
        else if (LaurentArguments.TryGaussian(centreArgument, out var c)) centre = c;
        else { refusal = Refuse(operation, "invalid:centre (the centre must be a Gaussian rational such as 1/2 + 3i, or inf)"); return false; }
        if (orderArgument is not null)
        {
            if (!LaurentArguments.TryInteger(orderArgument, out order) || order < 0) { refusal = Refuse(operation, "invalid:order (the order must be a nonnegative integer)"); return false; }
            if (order > LaurentRational.MaxOrder) { refusal = Refuse(operation, $"resource-limited:order-above-{LaurentRational.MaxOrder}"); return false; }
        }
        return true;
    }

    /// <summary>The expansion of an expression, by the exact route for a rational function and by sampling otherwise.</summary>
    internal static LaurentOutcome Compute(ExpressionNode body, string variable, ComplexRational? centre, bool infinity, int order, ExpressionNode? radiusNode, bool innermost)
    {
        if (ComplexAnalysisOperations.BranchPointReason(body, variable) is { } branch && !innermost)
            return LaurentOutcome.Refused("unsupported:branch-point (" + branch + " A Laurent series is single valued, so an annulus must avoid every branch point and cut, which the sampled route cannot check.)");
        Rational? exactRadius = null;
        double? sampledRadius = null;
        if (radiusNode is not null)
        {
            if (Ex.TryRational(radiusNode, out var r)) { exactRadius = r; sampledRadius = ComplexPoly.Approx(r); }
            else
            {
                try { sampledRadius = ComplexAnalysisOperations.EvalAt(radiusNode, new Dictionary<string, Complex>())?.Real; }
                catch (NotSupportedException) { sampledRadius = null; }
                if (sampledRadius is null) return LaurentOutcome.Refused("invalid:radius (the radius must be a positive number)");
            }
            if (sampledRadius <= 0) return LaurentOutcome.Refused("invalid:annulus-radius-not-positive");
        }

        var atCentre = infinity ? ComplexRational.Zero : centre!.Value;
        var automatic = innermost && radiusNode is null;
        LaurentOutcome result;
        string? exactNote = null;
        try
        {
            if (RationalFunction.TryParse(body, variable, out var rf))
            {
                var (numerator, denominator, _) = infinity ? AtInfinity(rf) : (rf.Numerator, rf.Denominator, atCentre);
                var exact = LaurentRational.Expand(numerator, denominator, atCentre, exactRadius, order, automatic);
                if (exact.Series is not null || !exact.UseSampling) result = exact;
                else
                {
                    exactNote = "The exact route did not apply: " + exact.Refusal;
                    result = SampleRoute(Sampler(rf, infinity), atCentre, order, sampledRadius, automatic);
                }
            }
            else
            {
                var sampler = LaurentArguments.Sampler(body, variable);
                result = SampleRoute(infinity ? w => w == Complex.Zero ? null : sampler(1 / w) : sampler, atCentre, order, sampledRadius, automatic);
            }
        }
        catch (NotSupportedException ex) { return LaurentOutcome.Refused("unsupported:expression-form (" + ex.Message + ")"); }
        if (result.Series is { } series)
        {
            if (exactNote is not null) series.Notes.Insert(0, exactNote);
            if (infinity)
            {
                series.AtInfinity = true;
                series.Notes.Add("Expansion at infinity: the series is in w = 1/z, and any radius or annulus is in |w|.");
            }
        }
        return result;
    }

    private static Func<Complex, Complex?> Sampler(RationalFunction rf, bool infinity)
    {
        var n = rf.Numerator.Coefficients.Select(ComplexPoly.Approx).ToArray();
        var d = rf.Denominator.Coefficients.Select(ComplexPoly.Approx).ToArray();
        Complex? Value(Complex z)
        {
            var bottom = PolynomialRootFinder.Horner(d, z);
            return bottom == Complex.Zero ? null : PolynomialRootFinder.Horner(n, z) / bottom;
        }
        return infinity ? w => w == Complex.Zero ? null : Value(1 / w) : Value;
    }

    private static (RPoly Numerator, RPoly Denominator, ComplexRational Centre) AtInfinity(RationalFunction rf)
    {
        // f(1/w) = w^(q-p) Nr(w) / Dr(w), with Nr and Dr the coefficient reversals of the numerator and denominator.
        var p = rf.Numerator.Degree;
        var q = rf.Denominator.Degree;
        var nr = new RPoly(rf.Numerator.Coefficients.Reverse());
        var dr = new RPoly(rf.Denominator.Coefficients.Reverse());
        var shift = q - p;
        RPoly Times(RPoly poly, int k) => new RPoly(Enumerable.Repeat(Rational.Zero, k).Concat(poly.Coefficients));
        return shift >= 0 ? (Times(nr, shift), dr, ComplexRational.Zero) : (nr, Times(dr, -shift), ComplexRational.Zero);
    }

    private static LaurentOutcome SampleRoute(Func<Complex, Complex?> f, ComplexRational centre, int order, double? radius, bool innermost)
    {
        var at = ToComplex(centre);
        if (radius is { } given) return LaurentSampling.Expand(f, at, given, order);
        // Largest radius from a halving ladder at which the coefficients agree with those on half that radius: both circles then lie in one annulus.
        var start = innermost ? 0.25 : 1.0;
        LaurentOutcome? lastRefusal = null;
        for (var k = 0; k < 12; k++)
        {
            var rho = start / Math.Pow(2, k);
            var wide = LaurentSampling.Expand(f, at, rho, order);
            var narrow = LaurentSampling.Expand(f, at, rho / 2, order);
            if (wide.Series is null || narrow.Series is null) { lastRefusal = wide.Series is null ? wide : narrow; continue; }
            if (!LaurentSampling.Consistent(wide.Series, narrow.Series, rho, rho / 2, innermost)) continue;
            var series = wide.Series;
            series.Notes.Add($"The coefficients on |z − z0| = {rho:G6} and {rho / 2:G6} agree, so both circles lie in one annulus. That is a consistency check, not a proof that the annulus has no other singularity between them.");
            series.Class = LaurentSampling.Classify(wide.Series, narrow.Series, rho);
            return wide;
        }
        return lastRefusal ?? LaurentOutcome.Refused("unverified:annulus-not-found (no circle with a consistent expansion was found; the function may have singularities accumulating at the centre)");
    }

    // ---- results ---------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Refuse(string operation, string text) => SymbolicResult.Failed(text, operation);

    private static string AnnulusLine(LaurentSeries series)
    {
        var centre = series.ExactCentre is { } c ? LaurentArguments.Format(c) : LaurentArguments.Format(series.Centre);
        var variable = series.AtInfinity ? "w" : "z";
        return series.Route == "trapezoid-fft"
            ? $"Annulus: not reported for the sampled route (centre {centre})."
            : $"Annulus: {series.Inner} < |{variable} − ({centre})| < {series.Outer}.";
    }

    private static ExpressionNode Part(LaurentSeries series, Complex value, int index, bool real)
    {
        if (series.ExactCoefficient(index) is { } exact) return Ex.Rat(real ? exact.Re : exact.Im);
        return NumericalOperations.Number(real ? value.Real : value.Imaginary);
    }

    private static ExpressionNode ComplexNode(LaurentSeries series, int index, bool negate)
    {
        var value = series.Has(index) ? series.Coefficient(index) : Complex.Zero;
        var exact = series.ExactCoefficient(index) ?? (series.ExactValues is not null ? ComplexRational.Zero : null);
        if (exact is { } e)
        {
            if (negate) e = new(-e.Re, -e.Im);
            return Ex.Fn("vector", Ex.Rat(e.Re), Ex.Rat(e.Im));
        }
        if (negate) value = -value;
        return Ex.Fn("vector", NumericalOperations.Number(value.Real), NumericalOperations.Number(value.Imaginary));
    }

    private static SymbolicResult Present(string operation, LaurentSeries series, int order)
    {
        var low = Math.Max(series.Low, -order);
        var high = Math.Min(series.High, order);
        var entries = new List<ExpressionNode>();
        for (var n = low; n <= high; n++)
        {
            var value = series.Coefficient(n);
            ExpressionNode re, im;
            if (series.ExactCoefficient(n) is { } exact) { re = Ex.Rat(exact.Re); im = Ex.Rat(exact.Im); }
            else { re = NumericalOperations.Number(value.Real); im = NumericalOperations.Number(value.Imaginary); }
            entries.Add(Ex.Fn("vector", Ex.Int(n), re, im));
        }
        var notes = new List<string>
        {
            ConventionNote,
            "Each entry is a vector of the index n, the real part and the imaginary part of a_n.",
            AnnulusLine(series),
            $"Route: {series.Route}.",
        };
        notes.AddRange(series.Notes);
        if (series.ObservedChange is { } change)
        {
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Largest change in a coefficient when the nodes were doubled: {change.Max():G3}. Largest two-tail Cauchy figure: {series.CauchyEstimate!.Max():G3}. Both are estimates."));
        }
        if (series.Has(-1)) notes.Add("Residue (a_-1): " + (series.ExactCoefficient(-1) is { } r ? LaurentArguments.Format(r) : LaurentArguments.Format(series.Residue)) + ".");
        return ApproximationOperations.Report(operation, Ex.Fn("vector", [.. entries]), series.Status, notes);
    }

    private static SymbolicResult Present(string operation, LaurentSeries series, ExpressionNode answer, List<string> notes)
        => ApproximationOperations.Report(operation, answer, series.Status, notes);
}
