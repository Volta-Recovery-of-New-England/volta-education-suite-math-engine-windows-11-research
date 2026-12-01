using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms.Conformal;

namespace VoltaMathEngine.CrossDimensional;

internal static partial class CrossDimensionalOperations
{
    /// <summary>A branch point of a principal-branch function: where the argument of a √, log or non-integer power is 0 or ∞ to an order the branch does not undo.</summary>
    internal sealed record BranchPoint(Complex Location, string Function, ApproximationStatus Status);

    /// <summary>
    /// The z-plane overlay of a complex-function call: line pieces (the contour solid, principal branch cuts dashed), marked points with their kind
    /// (zero, pole, branch point, cut crossing, start), and the notes of the owning calculation led by its status.
    /// </summary>
    internal sealed record ComplexOverlay(IReadOnlyList<ZeroSegment> Contour, IReadOnlyList<ZeroSegment> Cuts, IReadOnlyList<(Complex Location, string Kind)> Points, ApproximationStatus Status, IReadOnlyList<string> Notes);

    /// <summary>
    /// The principal branch cuts of f in a window. Every √g, log g and g^b with b not an integer is taken on its principal branch, arg in (−π, π], so
    /// its cut is where g(z) is real and ≤ 0: traced as the zero set of Im g on the grid, kept where Re g &lt; 0. The branch points are the zeros and
    /// poles of g when g is rational, of an order that the branch does not undo (odd for √, any for log, m·b not an integer for a power).
    /// </summary>
    internal static (List<ZeroSegment> Cuts, List<BranchPoint> Points, List<string> Notes) PrincipalCuts(ExpressionNode f, string z, (double Lo, double Hi) xs, (double Lo, double Hi) ys, int grid)
    {
        var cuts = new List<ZeroSegment>();
        var points = new List<BranchPoint>();
        var notes = new List<string>();
        foreach (var (argument, function, exponent) in Branched(f))
        {
            if (!QExpression.TryCompileComplex(argument, z, out var g)) continue;
            var pieces = ZeroSetOf((x, y) => g(new Complex(x, y)).Imaginary, xs, ys, grid)
                .Where(s => OnCut(g, s.X0, s.Y0) && OnCut(g, s.X1, s.Y1) && g(new Complex((s.X0 + s.X1) / 2, (s.Y0 + s.Y1) / 2)).Real < 0).ToList();
            cuts.AddRange(pieces);
            if (TryRationalFunction(argument, z, out var numerator, out var denominator))
            {
                foreach (var (root, order) in Multiplicities(ComplexRoots(numerator)).Select(r => (r.Root, r.Order)).Concat(Multiplicities(ComplexRoots(denominator)).Select(r => (r.Root, -r.Order))))
                {
                    var branches = function switch { "log" => true, "sqrt" => order % 2 != 0, _ => !IsInteger(order * exponent) };
                    if (branches && root.Real >= xs.Lo && root.Real <= xs.Hi && root.Imaginary >= ys.Lo && root.Imaginary <= ys.Hi)
                        points.Add(new(root, function, ApproximationStatus.Numerical));
                }
            }
            else notes.Add($"The branch points of the {function} of {Show(argument)} are not listed, since that argument is not a rational function.");
            notes.Add($"Principal cut of the {function} of {Show(argument)} (arg in (−π, π]): where it is real and ≤ 0, {(pieces.Count == 0 ? "not met in the window" : "drawn dashed")}.");
        }
        return (cuts, points, notes);

        static bool IsInteger(double v) => Math.Abs(v - Math.Round(v)) < 1e-12;
        // A traced piece is kept only when both its ends lie where g is real and ≤ 0. The grid cell holding a branch point can join the cut to a
        // piece of Im g = 0 on which Re g > 0; dropping that cell leaves the cut stopping at most one cell short of the branch point.
        static bool OnCut(Func<Complex, Complex> g, double x, double y) => g(new Complex(x, y)).Real <= 0;
    }

    private static List<ZeroSegment> ZeroSetOf(Func<double, double, double> value, (double Lo, double Hi) xs, (double Lo, double Hi) ys, int grid)
        => GraphAnalysisOperations.ZeroSet(value, xs.Lo, xs.Hi, ys.Lo, ys.Hi, grid);

    /// <summary>The roots of a polynomial grouped into distinct roots with multiplicities (roots within a relative 1e-6 are one root).</summary>
    private static List<(Complex Root, int Order)> Multiplicities(Complex[] roots)
    {
        var groups = new List<(Complex Root, int Order)>();
        foreach (var r in roots)
        {
            var i = groups.FindIndex(g => Complex.Abs(g.Root - r) <= 1e-6 * Math.Max(1, Complex.Abs(r)));
            if (i < 0) groups.Add((r, 1));
            else groups[i] = ((groups[i].Root * groups[i].Order + r) / (groups[i].Order + 1), groups[i].Order + 1);
        }
        return groups;
    }

    /// <summary>The √, log and non-integer-power subterms of f: their argument, which function, and the exponent (1/2 for √, 0 for log).</summary>
    private static IEnumerable<(ExpressionNode Argument, string Function, double Exponent)> Branched(ExpressionNode node)
    {
        switch (node)
        {
            case FunctionExpression { Name: "sqrt" or "√", Arguments.Length: 1 } s:
                yield return (s.Arguments[0], "sqrt", 0.5);
                break;
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } l:
                yield return (l.Arguments[0], "log", 0);
                break;
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && !e.Denominator.IsOne:
                yield return (p.Left, e.Denominator == 2 && e.Numerator == 1 ? "sqrt" : "power", e.ToDouble());
                break;
        }
        var children = node switch
        {
            FunctionExpression f => f.Arguments.ToArray(),
            BinaryExpression b => [b.Left, b.Right],
            UnaryExpression u => [u.Operand],
            _ => Array.Empty<ExpressionNode>(),
        };
        foreach (var child in children)
            foreach (var item in Branched(child))
                yield return item;
    }

    private static List<ZeroSegment> CircleSegments(Complex centre, double radius, int count)
        => [.. Enumerable.Range(0, count).Select(k =>
        {
            var a = centre + Complex.FromPolarCoordinates(radius, 2 * Math.PI * k / count);
            var b = centre + Complex.FromPolarCoordinates(radius, 2 * Math.PI * (k + 1) / count);
            return new ZeroSegment(a.Real, a.Imaginary, b.Real, b.Imaginary);
        })];

    /// <summary>cxzeropole drawn: zeros and poles from the owner (zero circled, pole crossed, each order in the notes), branch points and principal cuts.</summary>
    internal static ComplexOverlay ZeroPoleOverlay(FunctionExpression call, int grid)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var xr = ExactRange(call.Arguments[2], "real range"); var yr = ExactRange(call.Arguments[3], "imaginary range");
        var xs = (xr.Lo.ToDouble(), xr.Hi.ToDouble()); var ys = (yr.Lo.ToDouble(), yr.Hi.ToDouble());
        var owner = ZeroPoleCall(call);
        var map = ZeroPoleMapOf(call.Arguments[0], z, xs, ys);
        var (cuts, branch, cutNotes) = PrincipalCuts(call.Arguments[0], z, xs, ys, grid);
        var points = map.Points.Select(p => (p.Location, p.Order > 0 ? "zero" : "pole")).Concat(branch.Select(b => (b.Location, "branch"))).ToList();
        var notes = new List<string> { "Zeros circled and poles crossed, from the zero-pole calculation; branch points as diamonds; principal branch cuts dashed." };
        notes.AddRange((owner.Notes ?? []).Where(static n => !string.IsNullOrEmpty(n)));
        notes.AddRange(cutNotes);
        notes.AddRange(branch.Select(b => $"Branch point of the {b.Function} at {ComplexText(b.Location)} (numerical)."));
        return new([], cuts, points, ReportedStatus(owner) ?? ApproximationStatus.Unverified, notes);
    }

    /// <summary>cxwinding drawn: the circle, the zeros and poles inside it (from the zero-pole calculation on its bounding square) and the count.</summary>
    internal static ComplexOverlay WindingOverlay(FunctionExpression call, int grid, int circleSegments)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var centre = ComplexNumber(call.Arguments[2], "centre");
        var radius = RealNumber(call.Arguments[3], "radius");
        var owner = WindingCall(call);
        if (!owner.IsSuccess) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, owner.Diagnostic ?? "The winding number was refused.");
        var xs = (centre.Real - 1.5 * radius, centre.Real + 1.5 * radius); var ys = (centre.Imaginary - 1.5 * radius, centre.Imaginary + 1.5 * radius);
        var map = ZeroPoleMapOf(call.Arguments[0], z, xs, ys);
        var (cuts, branch, cutNotes) = PrincipalCuts(call.Arguments[0], z, xs, ys, grid);
        var points = map.Points.Select(p => (p.Location, p.Order > 0 ? "zero" : "pole")).Concat(branch.Select(b => (b.Location, "branch"))).ToList();
        var inside = map.Points.Where(p => Complex.Abs(p.Location - centre) < radius).Sum(p => p.Order);
        var notes = new List<string>
        {
            $"The circle |{z} − {ComplexText(centre)}| = {G(radius)} solid; zeros circled and poles crossed; branch points as diamonds and principal cuts dashed. Zeros minus poles inside, counted with order from the marked points: {inside}; the winding number is {Show(owner.Expression!)}.",
        };
        notes.AddRange((owner.Notes ?? []).Where(static n => !string.IsNullOrEmpty(n)));
        notes.AddRange(cutNotes);
        return new(CircleSegments(centre, radius, circleSegments), cuts, points, ReportedStatus(owner) ?? ApproximationStatus.Unverified, notes);
    }

    /// <summary>
    /// cxcontinue drawn: the loop solid with its start circled, the places where it crosses a principal cut crossed, the principal cuts dashed and the
    /// branch points as diamonds. The monodromy comes from the continuation. Riemann-surface sheets are not drawn.
    /// </summary>
    internal static ComplexOverlay ContinuationOverlay(FunctionExpression call, int grid, int circleSegments)
    {
        var z = Variables(call.Arguments[1], 1, "variable")[0];
        var centre = ComplexNumber(call.Arguments[2], "centre");
        var radius = RealNumber(call.Arguments[3], "radius");
        if (radius <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The radius must be positive.");
        var result = ContinuationOf(call.Arguments[0], z, centre, radius);
        var xs = (centre.Real - 1.5 * radius, centre.Real + 1.5 * radius); var ys = (centre.Imaginary - 1.5 * radius, centre.Imaginary + 1.5 * radius);
        var (cuts, branch, cutNotes) = PrincipalCuts(call.Arguments[0], z, xs, ys, grid);
        var points = new List<(Complex, string)> { (centre + radius, "start") };
        points.AddRange(result.CutCrossings.Select(t => (centre + Complex.FromPolarCoordinates(radius, t), "crossing")));
        points.AddRange(branch.Select(b => (b.Location, "branch")));
        var notes = new List<string>
        {
            $"The loop |{z} − {ComplexText(centre)}| = {G(radius)} solid, starting at {ComplexText(centre + radius)} (circled) with the principal value {ComplexText(result.Start)} and returning with {ComplexText(result.End)}. Monodromy: {result.Monodromy}. Principal cut crossings on the loop are crossed: the continued value passes them smoothly. Status numerical. The sheets of the Riemann surface are not drawn.",
        };
        notes.AddRange(result.Notes);
        notes.AddRange(cutNotes);
        return new(CircleSegments(centre, radius, circleSegments), cuts, points, ApproximationStatus.Numerical, notes);
    }
}
