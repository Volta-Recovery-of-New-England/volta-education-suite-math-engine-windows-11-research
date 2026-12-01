using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// A best uniform approximation found by the Remez exchange, with its de la Vallée Poussin bracket. <see cref="LowerBound"/> is the smallest |e| on the final
/// reference, where the error e = w·(f − r) was checked to alternate in sign (0 when it does not), and <see cref="UpperBound"/> is the largest |e| found by the
/// extremum search, so LowerBound ≤ E* ≤ UpperBound holds whenever the search found the true maximum. The upper figure is a measured norm, not an enclosure.
/// For a rational result <see cref="Denominator"/> is set, <see cref="Defect"/> is the shortfall of the alternation count below m + n + 2, and
/// <see cref="ReducedM"/>, <see cref="ReducedN"/> give the type actually returned.
/// </summary>
public sealed record MinimaxApproximation(
    ChebyshevSeries? Numerator,
    ChebyshevSeries? Denominator,
    int M,
    int N,
    int ReducedM,
    int ReducedN,
    double LowerBound,
    double UpperBound,
    ImmutableArray<double> Reference,
    int AlternationCount,
    int RequiredAlternation,
    int Defect,
    int Iterations,
    ImmutableArray<(double Lower, double Upper)> History,
    ApproximationStatus Status,
    string? Refusal,
    string Message)
{
    public bool IsRefused => Refusal is not null;

    /// <summary>The approximation at x, or NaN outside the interval.</summary>
    public double Evaluate(double x) => Numerator is null ? double.NaN : Denominator is null ? Numerator.Evaluate(x) : Numerator.Evaluate(x) / Denominator.Evaluate(x);
}

/// <summary>
/// Minimax (best uniform) approximation on [a, b] by the Remez exchange. Each step solves for the approximation that levels the error with alternating sign on
/// the current reference, then replaces the reference by alternating extrema of the new error. The extrema are the end points, the break points of a
/// Chebyshev construction of f with splitting (where a kink can put an extremum without a zero derivative), the old reference, and the roots of the error's
/// derivative on each piece found by colleague matrices. A positive weight w turns the problem into minimizing ‖w(f − r)‖∞; a weight that vanishes at an end
/// starts from interior Chebyshev points. The rational case solves for the levelled error as a generalized eigenvalue of the pencil
/// [w·Tₖ | −w·f·Tₖ] c = E·[0 | −σ·Tₖ] c by QZ and keeps the solution with the smallest |E| whose denominator has no zero on [a, b]; it starts from Chebyshev
/// extrema, and a degenerate problem is retried at lower type.
/// </summary>
public static class Minimax
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>The largest polynomial degree accepted.</summary>
    public const int MaximumDegree = 200;

    /// <summary>The largest m + n accepted for a rational type.</summary>
    public const int MaximumRationalOrder = 40;

    /// <summary>Best polynomial approximation of degree n.</summary>
    public static MinimaxApproximation Polynomial(Func<double, double> f, double a, double b, int n, Func<double, double>? weight = null,
        double tolerance = 1e-10, int maximumIterations = 60)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (n < 0 || n > MaximumDegree)
            return Refused(n, 0, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"The degree must be between 0 and {MaximumDegree}."));
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            return Refused(n, 0, ApproximationCodes.InvalidArgument, "The interval must be finite with a < b.");
        // An even f (about the midpoint) at even degree, or an odd f at odd degree: the best polynomial of degree n is also the best of degree n + 1, and the
        // levelled error on any symmetric reference of n + 2 points is exactly zero. Solving at degree n + 1 on n + 3 points avoids that trap; the top
        // coefficient comes out at rounding level and is dropped, with its size added to the upper figure.
        var parity = Parity(f, weight, a, b);
        if (parity != 0 && n % 2 == (parity > 0 ? 0 : 1) && n + 1 <= MaximumDegree)
        {
            var lifted = Run(f, a, b, n + 1, 0, weight, tolerance, maximumIterations);
            if (lifted.IsRefused || lifted.Numerator is null || lifted.Numerator.Degree <= n) return lifted with { M = n, ReducedM = Math.Min(n, lifted.ReducedM) };
            var c = lifted.Numerator.Coefficients;
            var dropped = Math.Abs(c[n + 1]);
            var truncated = new ChebyshevSeries([.. c.Take(n + 1)], a, b);
            var upper = lifted.UpperBound + dropped;
            var lower = Math.Max(0, lifted.LowerBound - dropped);
            var defect = Math.Max(0, n + 2 - lifted.AlternationCount);
            return lifted with
            {
                Numerator = truncated,
                M = n,
                ReducedM = n,
                LowerBound = lower,
                UpperBound = upper,
                RequiredAlternation = n + 2,
                Defect = defect,
                Message = string.Create(CultureInfo.InvariantCulture,
                    $"f is {(parity > 0 ? "even" : "odd")} about the midpoint, so the degree-{n} problem was solved at degree {n + 1} on {n + 3} points; the dropped coefficient {dropped:G3} is added to the bracket. ") + lifted.Message,
            };
        }
        return Run(f, a, b, n, 0, weight, tolerance, maximumIterations);
    }

    /// <summary>+1 when f and the weight are even about the midpoint to rounding level at 64 sample pairs, −1 when f is odd and the weight even, else 0.</summary>
    private static int Parity(Func<double, double> f, Func<double, double>? weight, double a, double b)
    {
        var mid = (a + b) / 2;
        var half = (b - a) / 2;
        bool even = true, odd = true;
        var scale = 0.0;
        var samples = new List<(double L, double R)>();
        for (var k = 1; k <= 64; k++)
        {
            var t = half * (0.5 + 0.5 * Math.Sin(k * 1.618033988749895));
            double l, r;
            try { (l, r) = (f(mid - t), f(mid + t)); }
            catch (ArithmeticException) { return 0; }
            if (!double.IsFinite(l) || !double.IsFinite(r)) return 0;
            samples.Add((l, r));
            scale = Math.Max(scale, Math.Max(Math.Abs(l), Math.Abs(r)));
            if (weight is not null && Math.Abs(weight(mid - t) - weight(mid + t)) > 1e-13 * Math.Max(1e-300, Math.Abs(weight(mid + t)))) return 0;
        }
        var tol = 1e-13 * Math.Max(scale, double.Epsilon);
        foreach (var (l, r) in samples)
        {
            if (Math.Abs(l - r) > tol) even = false;
            if (Math.Abs(l + r) > tol) odd = false;
        }
        if (even && odd) return 0;
        return even ? 1 : odd ? -1 : 0;
    }

    /// <summary>Best rational approximation of type (m, n).</summary>
    public static MinimaxApproximation Rational(Func<double, double> f, double a, double b, int m, int n, Func<double, double>? weight = null,
        double tolerance = 1e-10, int maximumIterations = 80)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (m < 0 || n < 0 || m + n > MaximumRationalOrder)
            return Refused(m, n, ApproximationCodes.SizeLimit, string.Create(CultureInfo.InvariantCulture, $"The type needs m, n ≥ 0 with m + n at most {MaximumRationalOrder}."));
        if (n == 0) return Polynomial(f, a, b, m, weight, tolerance, maximumIterations);
        var first = Run(f, a, b, m, n, weight, tolerance, maximumIterations, rational: true);
        if (n == 0 || first.IsRefused && first.Refusal != null && first.Refusal != ApproximationCodes.SingularPencil && first.Refusal != DegenerateCode
            || !first.IsRefused && first.Defect == 0)
            return first.Refusal == DegenerateCode ? first with { Refusal = null } : first;

        // Degenerate: lower the type one step at a time until an admissible equioscillating solution exists, then measure its defect against (m, n).
        for (var k = 1; k <= Math.Min(m, n); k++)
        {
            var lower = n - k == 0 ? Polynomial(f, a, b, m - k, weight, tolerance, maximumIterations)
                : Run(f, a, b, m - k, n - k, weight, tolerance, maximumIterations, rational: true);
            if (lower.IsRefused || lower.Defect > 0) continue;
            var defect = Math.Max(0, m + n + 2 - lower.AlternationCount);
            return lower with
            {
                M = m,
                N = n,
                RequiredAlternation = m + n + 2,
                Defect = defect,
                Status = ApproximationStatuses.Weakest(lower.Status, defect > 0 ? ApproximationStatus.Conditional : ApproximationStatus.Numerical),
                Message = string.Create(CultureInfo.InvariantCulture,
                    $"The type ({m}, {n}) problem is degenerate: the best approximation has type ({m - k}, {n - k}) and its error alternates at {lower.AlternationCount} points, a defect of {defect} below the {m + n + 2} required for a nondegenerate solution. ") + lower.Message,
            };
        }
        return first.Refusal == DegenerateCode ? first with { Refusal = null, Status = ApproximationStatus.Unverified } : first;
    }

    private const string DegenerateCode = "degenerate";

    private static MinimaxApproximation Run(Func<double, double> f, double a, double b, int m, int n, Func<double, double>? weight, double tolerance,
        int maximumIterations, bool rational = false)
    {
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            return Refused(m, n, ApproximationCodes.InvalidArgument, "The interval must be finite with a < b.");
        if (!(tolerance > 0) || maximumIterations < 1)
            return Refused(m, n, ApproximationCodes.InvalidArgument, "The tolerance must be positive and the iteration limit at least 1.");

        // Resolve f with splitting: the pieces locate kinks and expose jumps.
        ChebyshevConstruction built;
        try
        {
            built = ChebyshevSeries.Construct(f, a, b, split: true);
        }
        catch (ArgumentException ex)
        {
            return Refused(m, n, ApproximationCodes.InvalidArgument, ex.Message);
        }
        if (built.Refusal is not null) return Refused(m, n, built.Refusal, built.Message);
        var pieces = built.Piecewise is not null ? built.Piecewise.Pieces : [built.Series!];
        var breaks = pieces.Select(static p => p.Lower).Append(pieces[^1].Upper).ToArray();
        var vscale = Math.Max(pieces.Max(static p => p.MaxAbs()), double.Epsilon);
        for (var i = 1; i < pieces.Length; i++)
        {
            var jump = Math.Abs(pieces[i - 1].Evaluate(pieces[i - 1].Upper) - pieces[i].Evaluate(pieces[i].Lower));
            if (jump > 1e-8 * vscale)
                return Refused(m, n, ApproximationCodes.Discontinuous, string.Create(CultureInfo.InvariantCulture,
                    $"f jumps by about {jump:G3} at x = {breaks[i]:G10}; a continuous approximation has no best uniform error against a discontinuous function."));
        }
        // A jump between break points shows as a piece that splitting shrank to its depth limit without resolving, across which f still changes by a
        // visible amount.
        foreach (var piece in pieces)
        {
            if (piece.Status == ApproximationStatus.Numerical || piece.Upper - piece.Lower > 1e-9 * (b - a)) continue;
            var jump = Math.Abs(f(piece.Upper) - f(piece.Lower));
            if (jump > 1e-8 * vscale)
                return Refused(m, n, ApproximationCodes.Discontinuous, string.Create(CultureInfo.InvariantCulture,
                    $"f jumps by about {jump:G3} near x = {piece.Lower:G10}; a continuous approximation has no best uniform error against a discontinuous function."));
        }

        Func<double, double> w = weight ?? (static _ => 1.0);
        var vanishingEnd = false;
        if (weight is not null)
        {
            var wa = weight(a);
            var wb = weight(b);
            if (!double.IsFinite(wa) || !double.IsFinite(wb) || wa < 0 || wb < 0)
                return Refused(m, n, ApproximationCodes.WeightNonpositive, "The weight must be finite and positive on the interval.");
            vanishingEnd = wa == 0 || wb == 0;
        }

        var size = m + n + 2;
        var notes = new List<string>();
        if (!built.IsConverged)
            notes.Add("The Chebyshev construction of f did not converge, so the extremum search may miss part of the error.");

        // f already a polynomial of degree ≤ m (with n = 0): the error is zero.
        if (!rational || n == 0)
        {
            if (pieces.Length == 1 && pieces[0].Degree <= m && built.IsConverged)
            {
                var exactSeries = new ChebyshevSeries(pieces[0].Coefficients, a, b);
                var residual = Enumerable.Range(0, 201).Select(i => a + (b - a) * i / 200.0).Max(x => Math.Abs(w(x) * (f(x) - exactSeries.Evaluate(x))));
                return new(exactSeries, null, m, n, pieces[0].Degree, 0, 0, residual, [], 0, size, 0, 0, [(0, residual)], ApproximationStatus.Numerical, null,
                    string.Create(CultureInfo.InvariantCulture,
                        $"f is a polynomial of degree {pieces[0].Degree} ≤ {m}, so it is its own best approximation and E* = 0; the largest sampled residual is {residual:G3}."));
            }
        }

        var mid = (a + b) / 2;
        var half = (b - a) / 2;
        var reference = Enumerable.Range(0, size)
            .Select(k => vanishingEnd ? mid - half * Math.Cos((2 * k + 1) * Math.PI / (2 * size)) : mid - half * Math.Cos(k * Math.PI / (size - 1)))
            .ToArray();
        if (size == 1) reference = [mid];

        var history = new List<(double, double)>();
        ChebyshevSeries? num = null;
        ChebyshevSeries? den = null;
        double lower = 0, upper = double.PositiveInfinity;
        var converged = false;
        var iteration = 0;
        string? weightProblem = null;
        for (iteration = 1; iteration <= maximumIterations; iteration++)
        {
            var fr = reference.Select(f).ToArray();
            var wr = reference.Select(w).ToArray();
            if (fr.Any(static v => !double.IsFinite(v)))
                return Refused(m, n, ApproximationCodes.NonFiniteValue, "f is not finite at a reference point.");
            if (wr.Any(static v => !(v > 0) || !double.IsFinite(v)))
                return Refused(m, n, ApproximationCodes.WeightNonpositive, "The weight must be finite and positive at every reference point.");

            var solved = rational ? SolveRational(reference, fr, wr, a, b, m, n) : SolvePolynomial(reference, fr, wr, a, b, m);
            if (solved.Problem is not null)
            {
                if (history.Count == 0 || num is null)
                    return Refused(m, n, solved.Code ?? DegenerateCode, solved.Problem);
                notes.Add(solved.Problem);
                break;
            }
            num = solved.Numerator;
            den = solved.Denominator;
            var (localNum, localDen) = (num!, den);
            double Error(double x)
            {
                var r = localDen is null ? localNum.Evaluate(x) : localNum.Evaluate(x) / localDen.Evaluate(x);
                return w(x) * (f(x) - r);
            }

            var onReference = reference.Select(Error).ToArray();
            var alternates = true;
            for (var i = 1; i < size; i++)
                if (Math.Sign(onReference[i]) == Math.Sign(onReference[i - 1]) || onReference[i] == 0) alternates = false;
            lower = alternates ? onReference.Min(Math.Abs) : 0;

            var candidates = Candidates(Error, breaks, reference, w, ref weightProblem);
            if (weightProblem is not null) return Refused(m, n, ApproximationCodes.WeightNonpositive, weightProblem);
            upper = candidates.Max(static c => Math.Abs(c.E));
            history.Add((lower, upper));
            if (upper <= 64 * Eps * vscale)
            {
                converged = true;
                notes.Add("The error is at rounding level, so the bracket closes trivially.");
                break;
            }
            if (lower > 0 && upper - lower <= tolerance * upper)
            {
                converged = true;
                break;
            }
            var next = Exchange(candidates, size);
            if (next.Length < size)
            {
                notes.Add(string.Create(CultureInfo.InvariantCulture, $"The error alternates at only {next.Length} of the {size} points needed for a new reference."));
                break;
            }
            reference = next;
        }
        if (iteration > maximumIterations) iteration = maximumIterations;

        // Alternation of the final error among points within the bracket of its maximum.
        var (finalNum, finalDen) = (num!, den);
        double FinalError(double x) => w(x) * (f(x) - (finalDen is null ? finalNum.Evaluate(x) : finalNum.Evaluate(x) / finalDen.Evaluate(x)));
        var finalCandidates = Candidates(FinalError, breaks, reference, w, ref weightProblem);
        var threshold = Math.Min(lower, upper) * (1 - 1e-6);
        var alternation = AlternationCount(finalCandidates.Where(c => Math.Abs(c.E) >= threshold && threshold > 0).ToList());
        var defect = Math.Max(0, size - alternation);

        var status = ApproximationStatus.Numerical;
        if (!built.IsConverged) status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
        if (!converged)
        {
            status = ApproximationStatuses.Weakest(status, iteration >= maximumIterations ? ApproximationStatus.ResourceLimited : ApproximationStatus.Unverified);
            notes.Add(string.Create(CultureInfo.InvariantCulture,
                $"The bracket {lower:G10} ≤ E* ≤ {upper:G10} did not close to the relative tolerance {tolerance:G3}{(iteration >= maximumIterations ? " within the iteration limit" : "")}."));
        }
        if (converged && upper > 64 * Eps * vscale && defect > 0)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"The error equioscillates at {alternation} points, short of the {size} the alternation theorem requires, so optimality is not confirmed."));
        }
        if (rational && converged && defect > 0 && upper > 64 * Eps * vscale)
            return new(num, den, m, n, m, n, lower, upper, [.. reference], alternation, size, defect, iteration, [.. history], status, DegenerateCode, string.Join(" ", notes));

        notes.Insert(0, string.Create(CultureInfo.InvariantCulture,
            $"Remez exchange, {iteration} iterations: {lower:G12} ≤ E* ≤ {upper:G12} (levelled error on the reference against the largest error found), alternation at {alternation} of {size} required points."));
        notes.Add("The upper figure is a measured maximum over the extremum search, not an enclosure.");
        return new(num, den, m, n, m, n, lower, upper, [.. reference], alternation, size, defect, iteration, [.. history], status, null, string.Join(" ", notes));
    }

    private sealed record Solved(ChebyshevSeries? Numerator, ChebyshevSeries? Denominator, string? Problem, string? Code = null);

    private static double[] ChebyshevRow(double t, int degree)
    {
        var row = new double[degree + 1];
        row[0] = 1;
        if (degree >= 1) row[1] = t;
        for (var k = 2; k <= degree; k++) row[k] = 2 * t * row[k - 1] - row[k - 2];
        return row;
    }

    private static double Unit(double x, double a, double b) => Math.Clamp((2 * x - a - b) / (b - a), -1, 1);

    /// <summary>w(xᵢ)·p(xᵢ) + (−1)ⁱE = w(xᵢ)·f(xᵢ) for the coefficients of p in Chebyshev form and the levelled error E.</summary>
    private static Solved SolvePolynomial(double[] x, double[] fx, double[] wx, double a, double b, int degree)
    {
        var size = degree + 2;
        var matrix = new double[size, size];
        var rhs = new double[size];
        for (var i = 0; i < size; i++)
        {
            var row = ChebyshevRow(Unit(x[i], a, b), degree);
            for (var k = 0; k <= degree; k++) matrix[i, k] = wx[i] * row[k];
            matrix[i, size - 1] = i % 2 == 0 ? 1 : -1;
            rhs[i] = wx[i] * fx[i];
        }
        var solution = Gauss(matrix, rhs, size);
        if (solution is null) return new(null, null, "The levelled system on the reference is singular.");
        return new(new ChebyshevSeries(solution.Take(degree + 1).ToArray(), a, b), null, null);
    }

    /// <summary>
    /// The levelled rational system w(xᵢ)P(xᵢ) − (w(xᵢ)f(xᵢ) − σᵢE)Q(xᵢ) = 0 is linear in the coefficients for fixed E, and has a nonzero solution exactly when
    /// E is a generalized eigenvalue of ([w·Tₖ | −w·f·Tₖ], [0 | −σ·Tₖ]). The finite real eigenvalues are tried in order of |E| and the first whose denominator
    /// keeps one sign on [a, b] is kept; its coefficients are recomputed as the null vector of the system at that E.
    /// </summary>
    private static Solved SolveRational(double[] x, double[] fx, double[] wx, double a, double b, int m, int n)
    {
        var size = m + n + 2;
        var aData = new double[size * size];
        var bData = new double[size * size];
        var rowsP = new double[size][];
        var rowsQ = new double[size][];
        for (var i = 0; i < size; i++)
        {
            var t = Unit(x[i], a, b);
            rowsP[i] = ChebyshevRow(t, m);
            rowsQ[i] = ChebyshevRow(t, n);
            var sigma = i % 2 == 0 ? 1.0 : -1.0;
            for (var k = 0; k <= m; k++) aData[i * size + k] = wx[i] * rowsP[i][k];
            for (var k = 0; k <= n; k++)
            {
                aData[i * size + m + 1 + k] = -wx[i] * fx[i] * rowsQ[i][k];
                bData[i * size + m + 1 + k] = -sigma * rowsQ[i][k];
            }
        }
        var qz = GeneralizedEigen.Qz(new DenseMatrix(size, size, aData), new DenseMatrix(size, size, bData));
        if (qz.IsRefused && qz.Refusal != ApproximationCodes.SingularPencil)
            return new(null, null, "The generalized eigenproblem for the levelled error failed: " + qz.Message, ApproximationCodes.InvalidArgument);
        if (qz.Refusal == ApproximationCodes.SingularPencil)
            return new(null, null, "The levelled-error pencil is singular, which signals a degenerate problem at this type.", DegenerateCode);
        var scale = Math.Max(1, fx.Max(Math.Abs));
        var energies = qz.Pairs.Where(static p => !p.Infinite).Select(static p => p.Eigenvalue!.Value)
            .Where(e => Math.Abs(e.Imaginary) <= 1e-8 * Math.Max(1, Math.Abs(e.Real)) && Math.Abs(e.Real) < 10 * scale)
            .Select(static e => e.Real).OrderBy(Math.Abs).ToArray();
        foreach (var energy in energies)
        {
            var system = new double[size, size];
            for (var i = 0; i < size; i++)
                for (var k = 0; k < size; k++) system[i, k] = aData[i * size + k] - energy * bData[i * size + k];
            var (vector, _) = RationalApproximation.MinimumRightSingularVector(system, size, size);
            var p = vector.Take(m + 1).ToArray();
            var q = vector.Skip(m + 1).ToArray();
            if (q.All(static v => v == 0)) continue;
            var qSeries = new ChebyshevSeries(q, a, b);
            var roots = qSeries.Roots();
            if (roots.Roots.Length > 0) continue;
            var qa = qSeries.Evaluate(a);
            if (qa == 0) continue;
            // normalize so that Q is positive with max |Q| about 1
            var norm = Math.Sign(qa) * Math.Max(q.Sum(Math.Abs), Eps);
            return new(new ChebyshevSeries(p.Select(v => v / norm).ToArray(), a, b), new ChebyshevSeries(q.Select(v => v / norm).ToArray(), a, b), null);
        }
        return new(null, null, "No real levelled error on this reference has a denominator free of zeros on the interval.", DegenerateCode);
    }

    // The error on one piece is smooth; a cap on its length keeps an unresolved piece from producing a huge colleague matrix.
    private static readonly ChebyshevOptions SearchOptions = ChebyshevOptions.Default with { MaxLength = 4097 };

    private static List<(double X, double E)> Candidates(Func<double, double> error, double[] breaks, double[] reference, Func<double, double> w, ref string? weightProblem)
    {
        var xs = new List<double>(breaks);
        xs.AddRange(reference);
        for (var i = 0; i + 1 < breaks.Length; i++)
        {
            var (l, r) = (breaks[i], breaks[i + 1]);
            if (r - l <= 4 * Eps * Math.Max(Math.Abs(l), Math.Abs(r))) continue;
            ChebyshevConstruction piece;
            try { piece = ChebyshevSeries.Construct(error, l, r, SearchOptions); }
            catch (ArgumentException) { continue; }
            if (piece.Series is not null && piece.IsConverged) xs.AddRange(piece.Series.Extrema().Roots);
            else xs.AddRange(Enumerable.Range(1, 63).Select(k => l + (r - l) * k / 64.0));
        }
        var sorted = xs.Where(double.IsFinite).Order().ToList();
        var result = new List<(double, double)>();
        var span = breaks[^1] - breaks[0];
        foreach (var x in sorted)
        {
            if (result.Count > 0 && x - result[^1].Item1 <= 1e-14 * span) continue;
            var wx = w(x);
            if (!double.IsFinite(wx) || wx < 0) { weightProblem = string.Create(CultureInfo.InvariantCulture, $"The weight is {wx:G3} at x = {x:G10}; it must be finite and positive."); break; }
            result.Add((x, error(x)));
        }
        return result;
    }

    /// <summary>Alternating extrema: runs of one sign keep their largest |e|, then the smaller end is dropped until the set has the reference size.</summary>
    private static double[] Exchange(List<(double X, double E)> candidates, int size)
    {
        var groups = new List<(double X, double E)>();
        foreach (var c in candidates)
        {
            if (c.E == 0) continue;
            if (groups.Count > 0 && Math.Sign(groups[^1].E) == Math.Sign(c.E))
            {
                if (Math.Abs(c.E) > Math.Abs(groups[^1].E)) groups[^1] = c;
            }
            else groups.Add(c);
        }
        while (groups.Count > size)
        {
            if (Math.Abs(groups[0].E) < Math.Abs(groups[^1].E)) groups.RemoveAt(0);
            else groups.RemoveAt(groups.Count - 1);
        }
        return groups.Select(static g => g.X).ToArray();
    }

    private static int AlternationCount(List<(double X, double E)> points)
    {
        if (points.Count == 0) return 0;
        var count = 1;
        for (var i = 1; i < points.Count; i++)
            if (Math.Sign(points[i].E) != Math.Sign(points[i - 1].E)) count++;
        return count;
    }

    private static double[]? Gauss(double[,] a, double[] b, int n)
    {
        var m = (double[,])a.Clone();
        var r = (double[])b.Clone();
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var i = col + 1; i < n; i++) if (Math.Abs(m[i, col]) > Math.Abs(m[pivot, col])) pivot = i;
            if (m[pivot, col] == 0) return null;
            if (pivot != col)
            {
                for (var j = 0; j < n; j++) (m[col, j], m[pivot, j]) = (m[pivot, j], m[col, j]);
                (r[col], r[pivot]) = (r[pivot], r[col]);
            }
            for (var i = col + 1; i < n; i++)
            {
                var factor = m[i, col] / m[col, col];
                if (factor == 0) continue;
                for (var j = col; j < n; j++) m[i, j] -= factor * m[col, j];
                r[i] -= factor * r[col];
            }
        }
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var sum = r[i];
            for (var j = i + 1; j < n; j++) sum -= m[i, j] * x[j];
            x[i] = sum / m[i, i];
        }
        return x.All(double.IsFinite) ? x : null;
    }

    private static MinimaxApproximation Refused(int m, int n, string code, string message) =>
        new(null, null, m, n, m, n, 0, double.NaN, [], 0, m + n + 2, 0, 0, [], ApproximationStatus.Unverified, code, message);
}
