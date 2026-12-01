using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms.Conformal;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// What a domain-coloured or modulus graph of a complex function shows, stated as data: its zeros and poles with their orders, the winding number
/// of its image around a circle checked two independent ways, and analytic continuation around a loop, where a branched function such as √z or
/// log z comes back on another branch. For a rational function the orders are exact; everything sampled is numerical and says so.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string ZeroPoleName = "complex-zeros-and-poles";
    internal const string WindingName = "complex-winding-number";
    internal const string ContinuationName = "complex-analytic-continuation";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> ComplexCalls =>
    [
        (ZeroPoleName, "The zeros and poles of f(z) in a rectangle with their orders: exact orders for a rational function, cell winding numbers checked on two grids otherwise, with an essential singularity or a phase that wraps too fast flagged: cxzeropole(f, z, vector(xlo, xhi), vector(ylo, yhi))", (e, _) => Guard(e, ZeroPoleName, "cxzeropole", 4, 4, ZeroPoleCall)),
        (WindingName, "The number of zeros minus poles of f(z) inside the circle |z − c| = r, from the phase of f around the circle and independently from the zeros and poles themselves (or the integral of f′/f); disagreement is reported, not resolved: cxwinding(f, z, c, r)", (e, _) => Guard(e, WindingName, "cxwinding", 4, 4, WindingCall)),
        (ContinuationName, "Analytic continuation of f(z) once around the circle |z − c| = r, starting from the principal value at c + r: the value it returns with, so √z comes back negated and log z gains 2πi; the principal branch cut is crossed smoothly and not reported as a singularity: cxcontinue(f, z, c, r)", (e, _) => Guard(e, ContinuationName, "cxcontinue", 4, 4, ContinuationCall)),
    ];

    /// <summary>One zero or pole: its location, the signed order (positive for a zero, negative for a pole) and how the order was found.</summary>
    public sealed record ComplexPoint(Complex Location, int Order, string Status);

    /// <summary>The zeros and poles found in a window, with any flags that make the picture untrustworthy.</summary>
    public sealed record ZeroPoleMap(IReadOnlyList<ComplexPoint> Points, bool Exact, IReadOnlyList<string> Flags, IReadOnlyList<string> Notes);

    /// <summary>Analytic continuation around a loop: the value at the start, the value after one turn, and the sampled path of values.</summary>
    public sealed record Continuation(Complex Start, Complex End, IReadOnlyList<Complex> Path, IReadOnlyList<double> CutCrossings, string Monodromy, IReadOnlyList<string> Notes);

    private static ExpressionNode ComplexNode(Complex z)
    {
        double re = Round12(z.Real), im = Round12(z.Imaginary);
        if (Math.Abs(im) < 1e-12) return Num(re);
        var imaginary = Ex.Mul(Num(im), Ex.Sym("i"));
        return Math.Abs(re) < 1e-12 ? imaginary : Ex.Add(Num(re), imaginary);
    }

    private static Complex ComplexNumber(ExpressionNode node, string what)
        => QExpression.TryComplex(node, out var c) ? c : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The {what} must be a complex number such as 1 or 2 + i; {Show(node)} is not one.");

    private static string ComplexText(Complex z) => Show(ComplexNode(z));

    private static Func<Complex, Complex> CompileComplex(ExpressionNode f, string z)
        => QExpression.TryCompileComplex(f, z, out var function) ? function
            : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"{Show(f)} cannot be evaluated as a function of the complex variable {z}.");

    /// <summary>Reads f as N/D with rational-coefficient polynomials N and D, or fails.</summary>
    private static bool TryRationalFunction(ExpressionNode node, string z, out RPoly numerator, out RPoly denominator)
    {
        numerator = RPoly.Zero; denominator = RPoly.One;
        if (RPoly.TryParse(node, z, out var p)) { numerator = p; return true; }
        switch (node)
        {
            case UnaryExpression { Operator: "-" } u when TryRationalFunction(u.Operand, z, out var n, out var d):
                numerator = n.Neg(); denominator = d; return true;
            case BinaryExpression { Operator: "+" or "-" } b when TryRationalFunction(b.Left, z, out var ln, out var ld) && TryRationalFunction(b.Right, z, out var rn, out var rd):
                numerator = b.Operator == "+" ? ln.Mul(rd).Add(rn.Mul(ld)) : ln.Mul(rd).Sub(rn.Mul(ld)); denominator = ld.Mul(rd); return true;
            case BinaryExpression { Operator: "*" or "·" or "×" } b when TryRationalFunction(b.Left, z, out var ln, out var ld) && TryRationalFunction(b.Right, z, out var rn, out var rd):
                numerator = ln.Mul(rn); denominator = ld.Mul(rd); return true;
            case BinaryExpression { Operator: "/" } b when TryRationalFunction(b.Left, z, out var ln, out var ld) && TryRationalFunction(b.Right, z, out var rn, out var rd) && !rn.IsZero:
                numerator = ln.Mul(rd); denominator = ld.Mul(rn); return true;
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var e) && e.Denominator.IsOne && System.Numerics.BigInteger.Abs(e.Numerator) <= 32
                                                          && TryRationalFunction(b.Left, z, out var bn, out var bd):
                var k = (int)System.Numerics.BigInteger.Abs(e.Numerator);
                if (e.Numerator.Sign >= 0) { numerator = bn.Pow(k); denominator = bd.Pow(k); }
                else { if (bn.IsZero) return false; numerator = bd.Pow(k); denominator = bn.Pow(k); }
                return true;
        }
        return false;
    }

    private static Complex[] ComplexRoots(RPoly p)
        => ZeroLocalization.PolynomialRoots([.. Enumerable.Range(0, p.Degree + 1).Reverse().Select(i => new Complex(p[i].ToDouble(), 0))]);

    // ---- zeros and poles ------------------------------------------------------------------------------------------------------------------------------

    internal static ZeroPoleMap ZeroPoleMapOf(ExpressionNode expression, string z, (double Lo, double Hi) xs, (double Lo, double Hi) ys)
    {
        bool Inside(Complex c) => c.Real >= xs.Lo && c.Real <= xs.Hi && c.Imaginary >= ys.Lo && c.Imaginary <= ys.Hi;
        if (TryRationalFunction(expression, z, out var numerator, out var denominator))
        {
            if (numerator.IsZero) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "f is identically zero, so every point is a zero.");
            var common = RPoly.Gcd(numerator, denominator);
            if (common.Degree > 0) { numerator = numerator.DivRem(common).Quotient; denominator = denominator.DivRem(common).Quotient; }
            var points = new List<ComplexPoint>();
            foreach (var (poly, sign) in new[] { (numerator, 1), (denominator, -1) })
            {
                if (poly.Degree < 1) continue;
                foreach (var (part, multiplicity) in PolynomialFactoring.SquareFree(poly.Monic()))
                    foreach (var root in ComplexRoots(part).Where(Inside))
                        points.Add(new(root, sign * multiplicity, "exact"));
            }
            var notes = new List<string>
            {
                $"f is the rational function ({Show(numerator.ToExpression(z))}) ÷ ({Show(denominator.ToExpression(z))}) in lowest terms" + (common.Degree > 0 ? $", after cancelling the common factor {Show(common.ToExpression(z))} (removable singularities, not poles)." : "."),
                "The orders are exact, from the square-free decomposition; the locations are roots of the exact square-free parts found numerically.",
            };
            return new([.. points.OrderBy(static p => p.Location.Real).ThenBy(static p => p.Location.Imaginary)], true, [], notes);
        }
        var raw = CompileComplex(expression, z);
        return SampledZeroPoles(w => SafeEvaluate(raw, w), xs, ys);
    }

    /// <summary>f(w), or NaN where the formula divides by zero or overflows, so that a sampling method can skip the point instead of failing.</summary>
    private static Complex SafeEvaluate(Func<Complex, Complex> f, Complex w)
    {
        try { return f(w); }
        catch (ArithmeticException) { return new(double.NaN, double.NaN); }
    }

    /// <summary>
    /// Sampled zeros and poles: the winding number of f around each cell of an n × n grid (phase steps between corners, each below π in size) is
    /// the zeros minus poles inside it. The grid is refined once; every coarse cell must contain the same total on the fine grid, otherwise the count
    /// is not trusted (an essential singularity or a zero at the grid scale). A phase step above a quarter turn anywhere is flagged as aliasing.
    /// </summary>
    private static ZeroPoleMap SampledZeroPoles(Func<Complex, Complex> f, (double Lo, double Hi) xs, (double Lo, double Hi) ys)
    {
        const int n = 64;
        const int fineN = 2 * n;
        var flags = new List<string>();
        var notes = new List<string>();
        // One fine lattice; the coarse grid is every other point of it, so a coarse cell is exactly the union of its four fine cells. The lattice is
        // offset by an irrational fraction of a cell, so that zeros and poles at simple points (such as the centre of the window) miss the grid points.
        const double shift = 0.000317;
        double T(int k) => (k + shift) / (fineN + 2.618 * shift);
        var values = new Complex[fineN + 1, fineN + 1];
        var bad = 0;
        for (var i = 0; i <= fineN; i++)
            for (var j = 0; j <= fineN; j++)
            {
                var v = f(new(xs.Lo + (xs.Hi - xs.Lo) * T(i), ys.Lo + (ys.Hi - ys.Lo) * T(j)));
                if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary) || v == Complex.Zero) bad++;
                values[i, j] = v;
            }
        static double Step(Complex a, Complex b) { var d = b.Phase - a.Phase; while (d > Math.PI) d -= 2 * Math.PI; while (d < -Math.PI) d += 2 * Math.PI; return d; }
        // Winding of f around each cell with the given stride on the lattice, and the largest phase step on each cell's boundary (NaN when undefined).
        (int[,] Winding, double[,] Largest) Windings(int stride)
        {
            var m = fineN / stride;
            var w = new int[m, m];
            var largest = new double[m, m];
            for (var i = 0; i < m; i++)
                for (var j = 0; j < m; j++)
                {
                    int i0 = i * stride, j0 = j * stride, i1 = i0 + stride, j1 = j0 + stride;
                    var corners = new[] { values[i0, j0], values[i1, j0], values[i1, j1], values[i0, j1] };
                    var steps = Enumerable.Range(0, 4).Select(k => Step(corners[k], corners[(k + 1) % 4])).ToArray();
                    if (corners.Any(static c => !double.IsFinite(c.Real) || !double.IsFinite(c.Imaginary)) || steps.Any(static s => !double.IsFinite(s)))
                    { w[i, j] = 0; largest[i, j] = double.NaN; continue; }
                    largest[i, j] = steps.Max(Math.Abs);
                    w[i, j] = (int)Math.Round(steps.Sum() / (2 * Math.PI));
                }
            return (w, largest);
        }
        var (coarse, _) = Windings(2);
        var (fine, fineLargest) = Windings(1);
        var mismatched = 0;
        var points = new List<ComplexPoint>();
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var sum = fine[2 * i, 2 * j] + fine[2 * i + 1, 2 * j] + fine[2 * i, 2 * j + 1] + fine[2 * i + 1, 2 * j + 1];
                if (sum != coarse[i, j]) mismatched++;
                if (coarse[i, j] == 0) continue;
                var centre = new Complex(xs.Lo + (xs.Hi - xs.Lo) * (T(2 * i) + T(2 * i + 2)) / 2, ys.Lo + (ys.Hi - ys.Lo) * (T(2 * j) + T(2 * j + 2)) / 2);
                points.Add(new(Polish(f, centre, coarse[i, j]), coarse[i, j], "numerical"));
            }
        // Aliasing: a phase step above a quarter turn on a fine cell away from every counted zero and pole (next to one, large steps are expected).
        bool NearCounted(int fi, int fj)
        {
            for (var di = -1; di <= 1; di++)
                for (var dj = -1; dj <= 1; dj++)
                {
                    int ci = fi / 2 + di, cj = fj / 2 + dj;
                    if (ci >= 0 && cj >= 0 && ci < n && cj < n && coarse[ci, cj] != 0) return true;
                }
            return false;
        }
        var aliased = 0;
        for (var i = 0; i < fineN; i++)
            for (var j = 0; j < fineN; j++)
                if (fineLargest[i, j] > Math.PI / 2 && !NearCounted(i, j)) aliased++;
        if (aliased > 0) flags.Add($"{CrossDimensionalCodes.PhaseAliasing}: the phase of f turns by more than a quarter turn between neighbouring points of the {fineN} × {fineN} grid in {aliased} cells away from every counted zero and pole, so it changes faster than the grid can follow there.");
        if (mismatched > 0)
            flags.Add($"{CrossDimensionalCodes.UnreliableSampling}: {mismatched} grid cells count different numbers of zeros minus poles on the {n} × {n} and {fineN} × {fineN} grids, as happens near an essential singularity or a cluster of zeros finer than the grid; the counts here are not trusted.");
        if (bad > 0) notes.Add($"{bad} grid points gave a zero or non-finite value; their cells are not counted.");
        notes.Add($"Zeros and poles are counted by the winding of f around each cell of a {n} × {n} grid and checked against a {fineN} × {fineN} grid; locations are polished by Newton's method. This is a sampling method, so everything here is numerical.");
        return new(points, false, flags, notes);
    }

    /// <summary>Newton on f (for a zero) or on 1/f (for a pole) with step (order)·g/g′, using a central-difference derivative; returns the start if it diverges.</summary>
    private static Complex Polish(Func<Complex, Complex> f, Complex start, int order)
    {
        Func<Complex, Complex> g = order > 0 ? z => SafeEvaluate(f, z) : z => SafeEvaluate(w => 1 / f(w), z);
        var m = Math.Abs(order);
        var z = start;
        for (var k = 0; k < 40; k++)
        {
            var h = 1e-6 * Math.Max(1, Complex.Abs(z));
            var v = g(z);
            if (v == Complex.Zero || !double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) break;
            var d = (g(z + h) - g(z - h)) / (2 * h);
            if (d == Complex.Zero || !double.IsFinite(d.Real)) break;
            var step = m * v / d;
            z -= step;
            if (Complex.Abs(step) < 1e-14 * Math.Max(1, Complex.Abs(z))) break;
            if (Complex.Abs(z - start) > 1) return start;
        }
        return z;
    }

    private static SymbolicResult ZeroPoleCall(FunctionExpression call)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var xs = ExactRange(call.Arguments[2], "real range"); var ys = ExactRange(call.Arguments[3], "imaginary range");
        var map = ZeroPoleMapOf(call.Arguments[0], z, (xs.Lo.ToDouble(), xs.Hi.ToDouble()), (ys.Lo.ToDouble(), ys.Hi.ToDouble()));
        var notes = new List<string?>(map.Flags);
        notes.AddRange(map.Notes);
        notes.AddRange(map.Points.Select(p => $"{ComplexText(p.Location)}: {(p.Order > 0 ? "zero" : "pole")} of order {Math.Abs(p.Order)}."));
        var answer = map.Points.Count == 0 ? None : Vector(map.Points.Select(p => Vector([ComplexNode(p.Location), Ex.Sym(p.Order > 0 ? "zero" : "pole"), Ex.Rat(new Rational(Math.Abs(p.Order), 1))])));
        var status = map.Flags.Any(static f => f.StartsWith(CrossDimensionalCodes.UnreliableSampling, StringComparison.Ordinal)) ? ApproximationStatus.Unverified
            : map.Exact ? ApproximationStatus.Numerical : ApproximationStatus.Numerical;
        return Report(ZeroPoleName, answer, status, notes);
    }

    // ---- winding number -------------------------------------------------------------------------------------------------------------------------------

    internal static (int? Count, string Agreement, IReadOnlyList<string> Notes) WindingOf(ExpressionNode expression, string z, Complex centre, double radius)
    {
        var f = CompileComplex(expression, z);
        var notes = new List<string>();
        var phase = ArgumentPrinciple.ZerosMinusPoles(f, Contour.Circle(centre, radius));
        if (phase.IsRefused) return (null, "refused", [$"{phase.Refusal}: {phase.Message}"]);
        notes.Add($"Phase method: the phase of f turns {phase.ZerosMinusPoles} times around the circle ({phase.Message})");
        int? second;
        string how;
        if (TryRationalFunction(expression, z, out var numerator, out var denominator) && !numerator.IsZero)
        {
            var common = RPoly.Gcd(numerator, denominator);
            if (common.Degree > 0) { numerator = numerator.DivRem(common).Quotient; denominator = denominator.DivRem(common).Quotient; }
            var zeros = numerator.Degree < 1 ? [] : ComplexRoots(numerator);
            var poles = denominator.Degree < 1 ? [] : ComplexRoots(denominator);
            var nearest = zeros.Concat(poles).Select(r => Math.Abs(Complex.Abs(r - centre) - radius)).DefaultIfEmpty(double.PositiveInfinity).Min();
            if (nearest < 1e-9 * Math.Max(1, radius)) return (null, "refused", [$"{CrossDimensionalCodes.InvalidArgument}: a zero or pole of f lies on the circle, so the winding number is not defined.", .. notes]);
            second = zeros.Count(r => Complex.Abs(r - centre) < radius) - poles.Count(r => Complex.Abs(r - centre) < radius);
            how = $"Root method: of the exact numerator's {zeros.Length} roots and the denominator's {poles.Length}, the ones inside the circle give {second}";
        }
        else
        {
            var integral = ArgumentPrinciple.CountByIntegral(f, w => ArgumentPrinciple.CauchyDerivative(f, w), Contour.Circle(centre, radius));
            second = Math.Abs(integral.Value.Real - Math.Round(integral.Value.Real)) < 1e-4 && Math.Abs(integral.Value.Imaginary) < 1e-4 ? (int)Math.Round(integral.Value.Real) : null;
            how = $"Integral method: (1/2πi)∮ f′/f dz = {G(integral.Value.Real)}{(Math.Abs(integral.Value.Imaginary) > 1e-12 ? $" + {G(integral.Value.Imaginary)}i" : "")} by quadrature with a Cauchy-integral derivative";
        }
        notes.Add(how + ".");
        if (second is null || second != phase.ZerosMinusPoles)
            return (null, "inconsistent", [$"{CrossDimensionalCodes.Inconsistent}: the phase method gives {phase.ZerosMinusPoles} but the second method gives {(second is null ? "no integer" : second.ToString())}; neither is claimed.", .. notes]);
        return (second, "agree", notes);
    }

    private static SymbolicResult WindingCall(FunctionExpression call)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var centre = ComplexNumber(call.Arguments[2], "centre");
        var radius = RealNumber(call.Arguments[3], "radius");
        if (radius <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The radius must be positive.");
        var (count, agreement, notes) = WindingOf(call.Arguments[0], z, centre, radius);
        if (agreement == "refused") return SymbolicResult.Failed(notes[0], WindingName);
        if (count is null) return Report(WindingName, Ex.Sym("inconsistent"), ApproximationStatus.Unverified, notes);
        return Report(WindingName, Ex.Rat(new Rational(count.Value, 1)), ApproximationStatus.Numerical, [.. notes, "Two independent methods agree; both sample f in floating point, so the count is numerical, not certified."]);
    }

    // ---- analytic continuation ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Continues f along z(θ) = c + r·e^{iθ}, θ from 0 to 2π, by evaluating it with every square root and logarithm kept on the branch nearest its
    /// previous value (±√ for a root, Log + 2πik for a logarithm, powers through exp(b·log a)). Steps are halved until no tracked value jumps by more
    /// than a fraction of its size. The principal values jump where they cross a cut; the continued values do not, and that is reported as a cut
    /// crossing, not a singularity.
    /// </summary>
    internal static Continuation ContinuationOf(ExpressionNode expression, string z, Complex centre, double radius)
    {
        var state = new Dictionary<ExpressionNode, Complex>(ReferenceEqualityComparer.Instance);
        var principal = CompileComplex(expression, z);
        Complex Point(double t) => centre + Complex.FromPolarCoordinates(radius, t);
        var start = Tracked(expression, z, Point(0), state, true);
        var p0 = principal(Point(0));
        if (Complex.Abs(start - p0) > 1e-9 * Math.Max(1, Complex.Abs(p0))) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The starting value could not be matched to the principal value.");
        var path = new List<Complex> { start };
        var cuts = new List<double>();
        var notes = new List<string>();
        double t = 0, h = 2 * Math.PI / 512;
        var previous = start;
        var previousPrincipal = p0;
        var steps = 0;
        while (t < 2 * Math.PI - 1e-15)
        {
            if (++steps > 200_000) throw new CrossDimensionalRefusal(CrossDimensionalCodes.UnreliableSampling, "The continuation needed too many steps; the circle may pass through or very near a singularity.");
            var next = Math.Min(t + h, 2 * Math.PI);
            var trial = new Dictionary<ExpressionNode, Complex>(state, ReferenceEqualityComparer.Instance);
            Complex value;
            try { value = Tracked(expression, z, Point(next), trial, false); }
            catch (DivideByZeroException) { throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The circle passes through a point where f is not defined."); }
            var jump = trial.Any(kv => state.TryGetValue(kv.Key, out var old) && Complex.Abs(kv.Value - old) > 0.05 * Math.Max(1e-3, Complex.Abs(old)));
            if (jump || !double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary))
            {
                h /= 2;
                if (h < 1e-12) throw new CrossDimensionalRefusal(CrossDimensionalCodes.UnreliableSampling, $"The continuation stalls near θ = {G(next)}: the circle passes through or very near a branch point or singularity of f.");
                continue;
            }
            var pv = principal(Point(next));
            if (Complex.Abs(pv - previousPrincipal) > 0.25 * Math.Max(1e-3, Complex.Abs(previousPrincipal)) + 4 * Complex.Abs(value - previous)) cuts.Add(next);
            state = trial; t = next; previous = value; previousPrincipal = pv; path.Add(value);
            h = Math.Min(h * 1.5, 2 * Math.PI / 128);
        }
        var end = previous;
        string monodromy;
        var difference = end - start;
        if (Complex.Abs(difference) <= 1e-8 * Math.Max(1, Complex.Abs(start))) monodromy = "single-valued: f returns to its starting value";
        else
        {
            var ratio = Complex.Abs(start) > 1e-12 ? end / start : Complex.Zero;
            var kTwoPi = difference / (2 * Math.PI * Complex.ImaginaryOne);
            if (Math.Abs(kTwoPi.Imaginary) < 1e-8 && Math.Abs(kTwoPi.Real - Math.Round(kTwoPi.Real)) < 1e-8)
                monodromy = $"f gains {Math.Round(kTwoPi.Real)}·2πi after one turn";
            else if (Complex.Abs(start) > 1e-12 && Complex.Abs(ratio - new Complex(Math.Round(ratio.Real), Math.Round(ratio.Imaginary))) < 1e-8)
                monodromy = $"f is multiplied by {ComplexText(new Complex(Math.Round(ratio.Real), Math.Round(ratio.Imaginary)))} after one turn";
            else if (Complex.Abs(start) > 1e-12 && Math.Abs(Complex.Abs(ratio) - 1) < 1e-8 && RootOfUnity(ratio) is { } turn)
                monodromy = $"f is multiplied by e^(2πi·{turn.P}/{turn.Q}) = {G(Math.Round(ratio.Real, 12))} {(ratio.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(Math.Round(ratio.Imaginary, 12)))}i after one turn";
            else monodromy = $"f returns as {ComplexText(end)} instead of {ComplexText(start)} (ratio {ComplexText(ratio)})";
        }
        notes.Add($"Continued with {path.Count} steps; every square root and logarithm kept on the branch nearest its previous value.");
        if (cuts.Count > 0) notes.Add($"The principal value jumps {cuts.Count} time(s) along the circle (first near θ = {G(cuts[0])}): that is a branch cut of the principal formula, not a singularity of f, and the continued values pass it smoothly.");
        return new(start, end, path, cuts, monodromy, notes);
    }

    /// <summary>The fraction p/q in [0, 1) with q ≤ 24 for which ratio = e^(2πi·p/q) within 1e-8, or null.</summary>
    private static (int P, int Q)? RootOfUnity(Complex ratio)
    {
        var turns = ratio.Phase / (2 * Math.PI);
        if (turns < 0) turns += 1;
        for (var q = 1; q <= 24; q++)
        {
            var p = (int)Math.Round(turns * q);
            if (Math.Abs(turns - (double)p / q) < 1e-8) return (p % q, q);
        }
        return null;
    }

    private static Complex Tracked(ExpressionNode node, string z, Complex at, Dictionary<ExpressionNode, Complex> state, bool initial)
    {
        if (QExpression.TryComplex(node, out var constant)) return constant;
        switch (node)
        {
            case SymbolExpression s when s.Name == z: return at;
            case UnaryExpression { Operator: "-" } u: return -Tracked(u.Operand, z, at, state, initial);
            case UnaryExpression { Operator: "+" } u: return Tracked(u.Operand, z, at, state, initial);
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Denominator.IsOne:
                return Complex.Pow(Tracked(p.Left, z, at, state, initial), (double)e.Numerator);
            case BinaryExpression { Operator: "^" } p:
                return Complex.Exp(Tracked(p.Right, z, at, state, initial) * TrackedLog(p, Tracked(p.Left, z, at, state, initial), state, initial));
            case BinaryExpression b:
                var l = Tracked(b.Left, z, at, state, initial); var r = Tracked(b.Right, z, at, state, initial);
                return b.Operator switch
                {
                    "+" => l + r,
                    "-" => l - r,
                    "*" or "·" or "×" => l * r,
                    "/" => r == Complex.Zero ? throw new DivideByZeroException() : l / r,
                    _ => throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"The operator {b.Operator} cannot be continued."),
                };
            case FunctionExpression { Arguments.Length: 1 } f:
                var a = Tracked(f.Arguments[0], z, at, state, initial);
                switch (f.Name)
                {
                    case "sqrt":
                        var root = Complex.Sqrt(a);
                        if (!initial && state.TryGetValue(node, out var previous) && Complex.Abs(-root - previous) < Complex.Abs(root - previous)) root = -root;
                        state[node] = root;
                        return root;
                    case "ln" or "log": return TrackedLog(node, a, state, initial);
                    case "exp": return Complex.Exp(a);
                    case "sin": return Complex.Sin(a);
                    case "cos": return Complex.Cos(a);
                    case "tan": return Complex.Tan(a);
                    case "sinh": return Complex.Sinh(a);
                    case "cosh": return Complex.Cosh(a);
                    case "tanh": return Complex.Tanh(a);
                }
                break;
        }
        throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"{Show(node)} cannot be continued here: only + − × ÷, powers, √, log, exp and the trigonometric and hyperbolic functions are tracked.");
    }

    private static Complex TrackedLog(ExpressionNode key, Complex a, Dictionary<ExpressionNode, Complex> state, bool initial)
    {
        if (a == Complex.Zero) throw new DivideByZeroException();
        var log = Complex.Log(a);
        if (!initial && state.TryGetValue(key, out var previous))
        {
            var k = Math.Round((previous.Imaginary - log.Imaginary) / (2 * Math.PI));
            log += new Complex(0, 2 * Math.PI * k);
        }
        state[key] = log;
        return log;
    }

    private static SymbolicResult ContinuationCall(FunctionExpression call)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var centre = ComplexNumber(call.Arguments[2], "centre");
        var radius = RealNumber(call.Arguments[3], "radius");
        if (radius <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The radius must be positive.");
        var result = ContinuationOf(call.Arguments[0], z, centre, radius);
        return Report(ContinuationName, Vector([ComplexNode(result.Start), ComplexNode(result.End)]), ApproximationStatus.Numerical, [$"Monodromy: {result.Monodromy}.", .. result.Notes]);
    }
}
