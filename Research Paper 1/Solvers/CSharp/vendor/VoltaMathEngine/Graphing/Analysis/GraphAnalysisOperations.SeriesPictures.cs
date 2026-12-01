using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

/// <summary>A drawn polyline, solid or dashed.</summary>
internal sealed record PictureCurve(IReadOnlyList<(double X, double Y)> Points, bool Dashed, string What);

/// <summary>A series view: curves, marked points with their kind, and the notes of the calculation it comes from, led by its status.</summary>
internal sealed record SeriesPicture(IReadOnlyList<PictureCurve> Curves, IReadOnlyList<PicturePoint> Points, ApproximationStatus Status, IReadOnlyList<string> Notes);

internal static partial class GraphAnalysisOperations
{
    /// <summary>
    /// seriesdiag(f, x, a, n) drawn: f and its Taylor polynomial T solid, the error |f − T| dashed, the centre circled and the upper bound for the
    /// radius of convergence (the nearest real singularity) crossed on the axis. The error curve is the non-uniform view: it is small near a and
    /// grows towards the radius, so the convergence of T_n to f is uniform only on intervals strictly inside it.
    /// </summary>
    internal static SeriesPicture SeriesPictureOf(FunctionExpression call, int samples)
    {
        var owner = Series(call);
        if (!owner.IsSuccess || owner.Expression is not FunctionExpression { Name: "vector", Arguments.Length: 4 } answer)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, owner.Diagnostic ?? "the series diagnostics gave no answer");
        var x = Name(call.Arguments[1], "variable");
        var centre = Number(call.Arguments[2], "centre");
        var f = Compile(call.Arguments[0], x);
        var taylor = Compile(answer.Arguments[0], x);
        var bound = NumericalOperationsBridge.TryConstant(answer.Arguments[3], out var r) && double.IsFinite(r) && r > 0 ? r : (double?)null;
        var half = 1.5 * Math.Min(bound ?? 2, 2);
        var xs = Enumerable.Range(0, samples + 1).Select(i => centre - half + 2 * half * i / samples).ToList();
        var points = new List<PicturePoint> { new(centre, f(centre), "centre", ApproximationStatus.Exact) };
        if (bound is { } b)
        {
            points.Add(new(centre - b, 0, "radius-bound", ApproximationStatus.Exact));
            points.Add(new(centre + b, 0, "radius-bound", ApproximationStatus.Exact));
        }
        var notes = new List<string>
        {
            $"f and its Taylor polynomial solid, the error |f − T| dashed, on [{Show(centre - half)}, {Show(centre + half)}] with {samples + 1} samples (numerical). The centre is circled{(bound is null ? "" : $" and the nearest real singularity, at distance {Show(bound.Value)}, is crossed on the axis: the radius of convergence is at most that")}. The error is smallest at the centre and grows away from it, so T converges to f uniformly only on intervals inside the radius.",
        };
        notes.AddRange((owner.Notes ?? []).Where(static n => !string.IsNullOrEmpty(n)));
        return new(
            [
                new(xs.Select(v => (v, f(v))).ToList(), false, "f"),
                new(xs.Select(v => (v, taylor(v))).ToList(), false, "Taylor polynomial"),
                new(xs.Select(v => (v, Math.Abs(f(v) - taylor(v)))).ToList(), true, "error"),
            ],
            points, (CrossDimensional.CrossDimensionalOperations.ReportedStatus(owner) ?? ApproximationStatus.Unverified), notes);
    }

    /// <summary>
    /// padepoles(f, x, m, n) drawn in the complex plane (real part across, imaginary part up): a pole of f is crossed, a stable pole circled, a pole
    /// tracing a branch cut drawn as a diamond and an artificial pole as a square. The kinds are those of the padepoles calculation.
    /// </summary>
    internal static SeriesPicture PadePicturesOf(FunctionExpression call)
    {
        var owner = PadePoles(call);
        if (!owner.IsSuccess || owner.Expression is null) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, owner.Diagnostic ?? "the Padé poles were not found");
        var points = new List<PicturePoint>();
        var status = (CrossDimensional.CrossDimensionalOperations.ReportedStatus(owner) ?? ApproximationStatus.Unverified);
        if (owner.Expression is FunctionExpression { Name: "vector" } list)
            foreach (var item in list.Arguments.OfType<FunctionExpression>().Where(static a => a.Name == "vector" && a.Arguments.Length == 2))
            {
                var pole = item.Arguments[0];
                var re = Simplify(Ex.Substitute(pole, "i", Ex.Int(0)));
                var im = Simplify(D(pole, "i"));
                if (NumericalOperationsBridge.TryConstant(re, out var vr) && NumericalOperationsBridge.TryConstant(im, out var vi))
                    points.Add(new(vr, vi, item.Arguments[1] is SymbolExpression { Name: var kind } ? kind : "unknown", status));
            }
        var notes = new List<string> { "Poles of the Padé approximant in the complex plane: crossed where f has a pole, circled where stable, a diamond on a branch cut, a square where artificial." };
        notes.AddRange((owner.Notes ?? []).Where(static n => !string.IsNullOrEmpty(n)));
        return new([], points, status, notes);
    }

    /// <summary>The Bernoulli numbers B_0 … B_count exactly, by the Akiyama–Tanigawa algorithm (B_1 = +1/2 in that convention; only even indices are used).</summary>
    internal static Rational[] Bernoulli(int count)
    {
        var result = new Rational[count + 1];
        var row = new Rational[count + 1];
        for (var m = 0; m <= count; m++)
        {
            row[m] = new Rational(1, m + 1);
            for (var j = m; j >= 1; j--) row[j - 1] = new Rational(j, 1) * (row[j - 1] - row[j]);
            result[m] = row[0];
        }
        return result;
    }

    /// <summary>The most terms of the Stirling series compared, enough to pass the smallest term for n up to the largest n accepted.</summary>
    internal const int StirlingTerms = 60;

    /// <summary>
    /// The Stirling series ln n! ~ ln(√(2πn)(n/e)ⁿ) + Σ B_{2k}/(2k(2k−1)n^{2k−1}) diverges for every n; its terms first shrink and then grow. The view
    /// draws log10 of the size of each term against k, exactly (the terms are rational), circles the smallest term, where optimal truncation stops,
    /// and draws the Robbins band 1/(12n+1) &lt; ln n! − ln(√(2πn)(n/e)ⁿ) &lt; 1/(12n) as two dashed lines. The first term is 1/(12n), the top of the band.
    /// </summary>
    internal static SeriesPicture StirlingTruncation(int n)
    {
        if (n < 1 || n > 12) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "n must be a whole number from 1 to 12, so that the smallest term is passed within the terms compared");
        var bernoulli = Bernoulli(2 * StirlingTerms);
        var terms = new Rational[StirlingTerms + 1];
        for (var k = 1; k <= StirlingTerms; k++)
            terms[k] = bernoulli[2 * k] / new Rational(new BigInteger(2 * k) * (2 * k - 1) * BigInteger.Pow(n, 2 * k - 1), 1);
        static Rational Abs(Rational q) => q < Rational.Zero ? -q : q;
        static double Log10(Rational q) => BigInteger.Log10(BigInteger.Abs(q.Numerator)) - BigInteger.Log10(q.Denominator);
        var best = 1;
        for (var k = 2; k <= StirlingTerms; k++) if (Abs(terms[k]) < Abs(terms[best])) best = k;
        if (best == StirlingTerms) throw new GraphAnalysisRefusal(GraphAnalysisCodes.ResourceLimited, "the terms were still shrinking at the last term compared");
        var curve = Enumerable.Range(1, StirlingTerms).Select(k => ((double)k, Log10(terms[k]))).ToList();
        var lower = Math.Log10(1.0 / (12 * n + 1)); var upper = Math.Log10(1.0 / (12 * n));
        // The remainder r = ln n! − ln(√(2πn)(n/e)ⁿ), in double precision, checked against the band.
        var lnFactorial = Enumerable.Range(1, n).Sum(static j => Math.Log(j));
        var remainder = lnFactorial - (0.5 * Math.Log(2 * Math.PI * n) + n * Math.Log(n) - n);
        var truncated = Enumerable.Range(1, best).Aggregate(Rational.Zero, (s, k) => s + terms[k]);
        var points = new List<PicturePoint> { new(best, Log10(terms[best]), "optimal-truncation", ApproximationStatus.Exact) };
        var notes = new List<string>
        {
            $"Stirling series for ln {n}!: log10 of the size of term k drawn against k for k = 1 to {StirlingTerms}; the terms are exact rationals B_2k/(2k(2k−1)·{n}^(2k−1)). They shrink to the smallest at k = {best} (circled, exact: {Show(Ex.Rat(terms[best]))}) and then grow without bound, so the series diverges and is truncated optimally at k = {best}.",
            $"Robbins band (dashed): 1/{12 * n + 1} < ln {n}! − ln(√(2π·{n})({n}/e)^{n}) < 1/{12 * n}, a proven bound; the first term 1/{12 * n} is the top of the band.",
            $"Numerical check: the remainder is {Show(remainder)}, inside the band; the series truncated after k = {best} gives {Show(truncated.ToDouble())}, which differs from it by {Show(Math.Abs(remainder - truncated.ToDouble()))}, about the size of the smallest term or below.",
        };
        return new(
            [
                new(curve, false, "log10 |term k|"),
                new([(1, lower), (StirlingTerms, lower)], true, "Robbins lower bound"),
                new([(1, upper), (StirlingTerms, upper)], true, "Robbins upper bound"),
            ],
            points, ApproximationStatus.Exact, notes);
    }

}
