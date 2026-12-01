using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// Orthogonal wavelet filters and the periodic discrete wavelet transform: wavefilter (the check of a scaling filter with its wavelet filter and
/// vanishing moments), dwt and idwt (the multi-level periodic transform and its inverse). The Haar and Daubechies D4 filters are proved in exact
/// arithmetic; a filter given as numbers is checked against a tolerance and refused, never rescaled, when a condition fails. A transform is computed in
/// floating point and is never certified, because no interval enclosure provider is registered.
/// </summary>
public static class WaveletOperations
{
    internal const string FilterName = "wavelet-filter";

    internal const string ForwardName = "discrete-wavelet-transform";

    internal const string InverseName = "inverse-discrete-wavelet-transform";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (FilterName, "Checks an orthogonal scaling filter, given by name (haar, db2) or as vector(h0, h1, …), against the sum, norm and shift conditions, and gives its wavelet filter and vanishing moments: wavefilter(haar) or wavefilter(vector(h0, h1, …))", (e, _) => Guard(e, FilterName, "wavefilter", 1, 1, FilterCall)),
        (ForwardName, "The periodic discrete wavelet transform of a signal of even length, with an orthogonal filter and an optional number of levels: dwt(vector(x0, x1, …), filter) or dwt(vector(x0, x1, …), filter, levels)", (e, _) => Guard(e, ForwardName, "dwt", 2, 3, ForwardCall)),
        (InverseName, "The inverse periodic discrete wavelet transform of coefficients laid out as [a_J, d_J, …, d_1]: idwt(vector(c0, c1, …), filter) or idwt(vector(c0, c1, …), filter, levels)", (e, _) => Guard(e, InverseName, "idwt", 2, 3, InverseCall)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (SpectralException spectral) { return SymbolicResult.Failed($"{spectral.Code}: {spectral.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string G(double value) => SpectralFormat.G6(value);

    private static string G3(double value) => SpectralFormat.G3(value);

    private static string I(int value) => value.ToString(CultureInfo.InvariantCulture);

    private static SpectralException Malformed(string message) => new(SpectralCodes.InvalidArgument, message);

    private static double[] Numbers(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (node is not FunctionExpression { Name: "vector" } vector) throw Malformed($"the {what} must be written as vector(…) with numbers as entries.");
        if (vector.Arguments.Length < minimum) throw Malformed($"the {what} needs at least {I(minimum)} entries.");
        if (vector.Arguments.Length > maximum) throw new SpectralException(SpectralCodes.ResourceLimited, $"the {what} may have at most {I(maximum)} entries.");
        var values = new double[vector.Arguments.Length];
        for (var k = 0; k < values.Length; k++)
        {
            if (!NumericalOperations.TryConstant(vector.Arguments[k], out values[k])) throw Malformed($"entry {I(k)} of the {what} must be a finite real number.");
        }
        return values;
    }

    private static int Levels(FunctionExpression call)
    {
        if (call.Arguments.Length < 3) return 1;
        if (!NumericalOperations.TryConstant(call.Arguments[2], out var value) || value != Math.Floor(value))
            throw Malformed($"the number of levels must be a whole number from 1 to {I(DiscreteWaveletTransform.MaximumLevels)}.");
        if (value < 1) throw Malformed("the number of levels must be at least 1.");
        if (value > DiscreteWaveletTransform.MaximumLevels) throw new SpectralException(SpectralCodes.ResourceLimited, $"the number of levels may be at most {I(DiscreteWaveletTransform.MaximumLevels)}.");
        return (int)value;
    }

    /// <summary>The filter named or listed in the argument, checked. A name is looked up; a list of numbers is checked against the tolerance and is never rescaled.</summary>
    private static (string Description, FilterReport Report) ReadFilter(ExpressionNode node)
    {
        if (node is SymbolExpression { Name: var written })
        {
            var name = written.ToLowerInvariant();
            if (WaveletFilters.IsNonOrthogonalName(name))
                throw new SpectralException(SpectralCodes.NonOrthogonal, $"{written} names a biorthogonal or other non-orthogonal family. Only orthogonal filters are supported, because synthesis is the transpose of analysis only when the filter is orthogonal.");
            if (!WaveletFilters.TryNamed(name, out var named))
                throw Malformed($"{written} is not a filter this engine holds. The named filters are haar (also db1) and db2 (also d4); any other orthogonal filter can be given as vector(h0, h1, …) and is checked.");
            return (name, named);
        }
        var h = Numbers(node, "filter", 2, WaveletFilters.MaximumLength);
        var report = WaveletFilters.Check(h);
        RequireValid(report);
        return ($"the given filter", report);
    }

    private static void RequireValid(FilterReport report)
    {
        var failed = report.Conditions.Where(static c => !c.Holds).ToList();
        if (failed.Count == 0) return;
        var parts = failed.Select(c => $"the condition {c.Label} fails: its deviation is {G3(c.Deviation)} against a tolerance of {G3(c.Tolerance)}");
        throw new SpectralException(SpectralCodes.NonOrthogonal, $"{string.Join("; ", parts)}. The filter is not an orthogonal scaling filter and was not rescaled.");
    }

    private static ExpressionNode Vector(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(NumericalOperations.Number)]);

    private static string List(IEnumerable<double> values) => string.Join(", ", values.Select(G));

    private static string RigorousNote(string what)
        => $"{SpectralCodes.RigorousIntervalsMissing}: {what}; a certified result needs an interval enclosure, and no interval provider is registered.";

    private static string FilterNote(string description, FilterReport report)
        => $"Filter: {description}, length {I(report.H.Length)}, {I(report.VanishingMoments)} vanishing moment{(report.VanishingMoments == 1 ? "" : "s")}.";

    // ---- wavefilter ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult FilterCall(FunctionExpression call)
    {
        var (description, report) = ReadFilter(call.Arguments[0]);
        var notes = new List<string> { FilterNote(description, report), $"Scaling filter h = ({List(report.H)}), indexed from 0; wavelet filter gₖ = (−1)^k h(L−1−k) = ({List(report.G)})." };
        foreach (var c in report.Conditions)
        {
            notes.Add(c.Exact
                ? $"Condition {c.Label}: holds exactly, proved in exact arithmetic over ℤ[√3] with no tolerance."
                : $"Condition {c.Label}: holds (deviation {G3(c.Deviation)}, tolerance {G3(c.Tolerance)}).");
        }
        var p = report.VanishingMoments;
        var moments = $"Σ(−1)^k k^j hₖ = 0 for j = 0 to {I(p - 1)}";
        notes.Add(report.FirstNonzeroMoment is { } j
            ? $"Vanishing moments: p = {I(p)} ({(p == 0 ? "the sum for j = 0 is not zero" : moments)}); the sum for j = {I(j)} is {G(report.FirstNonzeroValue)}{(report.Exact ? ", exactly" : "")}."
            : $"Vanishing moments: p = {I(p)}; every moment tested vanishes.");
        notes.Add($"{SpectralCodes.SourceLimited}: only the number of vanishing moments is stated; no smoothness, regularity or support result for the scaling function is claimed.");
        notes.Add("A filter given as numbers is checked and refused when a condition fails; it is never rescaled.");
        if (report.Exact)
        {
            notes.Add("The conditions and the moments were decided by integer arithmetic over ℤ[√3] on the exact entries, so the wavelet filter is listed in closed form.");
            var exact = WaveletFilters.ExactEntries(report, true).Select(static text => new Parsing.MathExpressionParser().Parse(text).Expression!);
            return ApproximationOperations.Report(FilterName, Ex.Fn("vector", [.. exact]), ApproximationStatus.Exact, notes);
        }
        notes.Add(RigorousNote("the conditions are checked against a tolerance in floating point"));
        return ApproximationOperations.Report(FilterName, Vector(report.G), ApproximationStatus.Numerical, notes);
    }

    // ---- dwt and idwt --------------------------------------------------------------------------------------------------------------------------------

    private static string Layout(int n, int levels)
    {
        var size = n >> levels;
        var parts = new List<string> { $"a_{I(levels)} ({I(size)})" };
        for (var level = levels; level >= 1; level--) parts.Add($"d_{I(level)} ({I(n >> level)})");
        return $"[{string.Join(", ", parts)}]";
    }

    private static SymbolicResult ForwardCall(FunctionExpression call)
    {
        var x = Numbers(call.Arguments[0], "signal", 2, DiscreteWaveletTransform.MaximumLength);
        var (description, filter) = ReadFilter(call.Arguments[1]);
        var levels = Levels(call);
        var (coefficients, firstDetail) = DiscreteWaveletTransform.Forward(x, filter.H, filter.G, levels);
        var n = x.Length;
        var back = DiscreteWaveletTransform.Inverse(coefficients, filter.H, filter.G, levels);
        var roundTrip = 0.0;
        for (var i = 0; i < n; i++) roundTrip = Math.Max(roundTrip, Math.Abs(back[i] - x[i]));
        var inputEnergy = DiscreteWaveletTransform.Energy(x);
        var outputEnergy = DiscreteWaveletTransform.Energy(coefficients);
        var notes = new List<string>
        {
            FilterNote(description, filter),
            $"Coefficient layout, {I(levels)} level{(levels == 1 ? "" : "s")}: {Layout(n, levels)}, {I(n)} values in all; entry i of a detail band is Σⱼ gⱼ x((2i+j) mod n) on that level's input, with the input wrapped around its ends.",
            $"Energy: Σx² = {G(inputEnergy)} and Σa² + Σd² = {G(outputEnergy)}, a relative difference of {G3(Math.Abs(inputEnergy - outputEnergy) / Math.Max(inputEnergy, double.Epsilon))}.",
            $"Reconstruction: the inverse transform of these coefficients differs from the signal by at most {G3(roundTrip)}.",
            InteriorNote(n, filter, firstDetail),
            RigorousNote("the transform is computed in floating point and the energy and reconstruction figures are measured, not bounds"),
        };
        return ApproximationOperations.Report(ForwardName, Vector(coefficients), ApproximationStatus.Numerical, notes);
    }

    /// <summary>
    /// A polynomial signal of degree below p has zero detail coefficients wherever the filter window stays inside the signal. The windows that wrap around the
    /// ends see the periodic extension, which jumps, so they are left out of the check and reported separately.
    /// </summary>
    private static string InteriorNote(int n, FilterReport filter, double[] firstDetail)
    {
        var last = (n - filter.H.Length) / 2;
        double interior = 0, wrapped = 0;
        for (var i = 0; i < firstDetail.Length; i++)
        {
            if (i <= last) interior = Math.Max(interior, Math.Abs(firstDetail[i]));
            else wrapped = Math.Max(wrapped, Math.Abs(firstDetail[i]));
        }
        var excluded = firstDetail.Length - 1 - last;
        var p = filter.VanishingMoments;
        return $"First-level detail check: the largest magnitude among the {I(last + 1)} interior coefficients (windows that do not wrap around the end) is {G3(interior)}; a polynomial signal of degree below {I(p)} gives zero there. The {I(excluded)} wrap-around coefficient{(excluded == 1 ? "" : "s")} (largest {G3(wrapped)}) {(excluded == 1 ? "is" : "are")} excluded, because the periodic extension of a polynomial is discontinuous and does not make them vanish.";
    }

    private static SymbolicResult InverseCall(FunctionExpression call)
    {
        var c = Numbers(call.Arguments[0], "coefficient list", 2, DiscreteWaveletTransform.MaximumLength);
        var (description, filter) = ReadFilter(call.Arguments[1]);
        var levels = Levels(call);
        var x = DiscreteWaveletTransform.Inverse(c, filter.H, filter.G, levels);
        var (again, _) = DiscreteWaveletTransform.Forward(x, filter.H, filter.G, levels);
        var roundTrip = 0.0;
        for (var i = 0; i < c.Length; i++) roundTrip = Math.Max(roundTrip, Math.Abs(again[i] - c[i]));
        var inputEnergy = DiscreteWaveletTransform.Energy(c);
        var outputEnergy = DiscreteWaveletTransform.Energy(x);
        var notes = new List<string>
        {
            FilterNote(description, filter),
            $"Coefficient layout read, {I(levels)} level{(levels == 1 ? "" : "s")}: {Layout(c.Length, levels)}; the signal has {I(x.Length)} values.",
            $"Energy: Σa² + Σd² = {G(inputEnergy)} and Σx² = {G(outputEnergy)}, a relative difference of {G3(Math.Abs(inputEnergy - outputEnergy) / Math.Max(inputEnergy, double.Epsilon))}.",
            $"Round trip: the forward transform of this signal differs from the given coefficients by at most {G3(roundTrip)}.",
            RigorousNote("the transform is computed in floating point and the energy and round-trip figures are measured, not bounds"),
        };
        return ApproximationOperations.Report(InverseName, Vector(x), ApproximationStatus.Numerical, notes);
    }
}
