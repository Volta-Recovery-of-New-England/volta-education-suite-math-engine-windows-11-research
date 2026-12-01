using System.Numerics;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>A refusal with its machine code (for example <c>invalid:contour</c>). The code comes first in the message.</summary>
internal sealed class ConformalRefusal(string code, string message) : Exception($"{code}: {message}")
{
    internal string Code { get; } = code;
    internal string Detail { get; } = message;
}

/// <summary>One smooth piece of a contour: a point and its tangent as functions of s in [0, 1].</summary>
internal sealed record ContourArc(Func<double, Complex> Point, Func<double, Complex> Tangent);

/// <summary>
/// A simple closed contour traversed in the positive sense, made of smooth arcs. The orientation is fixed when the contour is built, so a polygon
/// given clockwise is reversed. A circle, a rectangle or a simple polygon can be built; a self-crossing polygon is refused.
/// </summary>
internal sealed class Contour
{
    private Contour(string description, IReadOnlyList<ContourArc> arcs, double diameter, IReadOnlyList<Complex>? vertices, Func<Complex, bool>? inside)
    {
        Description = description;
        Arcs = arcs;
        Diameter = diameter;
        Vertices = vertices;
        Contains = inside;
    }

    internal string Description { get; }
    internal IReadOnlyList<ContourArc> Arcs { get; }

    /// <summary>The largest distance between two points of the contour, used to scale tolerances.</summary>
    internal double Diameter { get; }

    /// <summary>The corners of a polygonal contour, counterclockwise; null for a circle.</summary>
    internal IReadOnlyList<Complex>? Vertices { get; }

    /// <summary>Tests whether a point is strictly inside; null where it is not available.</summary>
    internal Func<Complex, bool>? Contains { get; }

    internal static Contour Circle(Complex centre, double radius)
    {
        if (!(radius > 0) || !double.IsFinite(radius) || !double.IsFinite(centre.Real) || !double.IsFinite(centre.Imaginary))
            throw new ConformalRefusal("invalid:contour", "A circle needs a finite centre and a positive radius.");
        var arcs = new List<ContourArc>();
        for (var q = 0; q < 4; q++)
        {
            var start = q * Math.PI / 2;
            arcs.Add(new(s => centre + Complex.FromPolarCoordinates(radius, start + s * Math.PI / 2),
                s => Complex.FromPolarCoordinates(radius * Math.PI / 2, start + s * Math.PI / 2 + Math.PI / 2)));
        }
        return new($"circle with centre {centre.Real:G6}{(centre.Imaginary < 0 ? "-" : "+")}{Math.Abs(centre.Imaginary):G6}i and radius {radius:G6}", arcs, 2 * radius, null,
            p => Complex.Abs(p - centre) < radius);
    }

    internal static Contour Rectangle(double x0, double y0, double x1, double y1)
    {
        if (!(x1 > x0) || !(y1 > y0) || !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
            throw new ConformalRefusal("invalid:contour", "A rectangle needs x0 < x1 and y0 < y1.");
        var contour = Polygon([new(x0, y0), new(x1, y0), new(x1, y1), new(x0, y1)]);
        return new($"rectangle [{x0:G6}, {x1:G6}] x [{y0:G6}, {y1:G6}]", contour.Arcs, contour.Diameter, contour.Vertices, p => p.Real > x0 && p.Real < x1 && p.Imaginary > y0 && p.Imaginary < y1);
    }

    internal static Contour Polygon(IReadOnlyList<Complex> corners)
    {
        var n = corners.Count;
        if (n < 3) throw new ConformalRefusal("invalid:contour", "A polygon needs at least three corners.");
        if (corners.Any(c => !double.IsFinite(c.Real) || !double.IsFinite(c.Imaginary))) throw new ConformalRefusal("invalid:contour", "Every corner must be finite.");
        var area = 0.0;
        for (var i = 0; i < n; i++) area += corners[i].Real * corners[(i + 1) % n].Imaginary - corners[(i + 1) % n].Real * corners[i].Imaginary;
        if (area == 0) throw new ConformalRefusal("invalid:contour", "The corners enclose no area.");
        var ordered = area > 0 ? corners.ToArray() : corners.Reverse().ToArray();
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                if (ordered[i] == ordered[j]) throw new ConformalRefusal("invalid:contour", "Two corners coincide, so the polygon is not simple.");
                var adjacent = j == i + 1 || (i == 0 && j == n - 1);
                if (adjacent) { if (Overlap(ordered[i], ordered[(i + 1) % n], ordered[j], ordered[(j + 1) % n], i, j, n)) throw new ConformalRefusal("invalid:contour", "Two sides overlap, so the polygon is not simple."); continue; }
                if (Cross(ordered[i], ordered[(i + 1) % n], ordered[j], ordered[(j + 1) % n])) throw new ConformalRefusal("invalid:contour", "Two sides cross, so the polygon is not simple.");
            }
        var arcs = new List<ContourArc>();
        var diameter = 0.0;
        for (var i = 0; i < n; i++)
        {
            var a = ordered[i];
            var b = ordered[(i + 1) % n];
            arcs.Add(new(s => a + s * (b - a), _ => b - a));
            for (var j = i + 1; j < n; j++) diameter = Math.Max(diameter, Complex.Abs(ordered[i] - ordered[j]));
        }
        var vertices = ordered;
        return new($"polygon with {n} corners", arcs, diameter, vertices, p => WindingAbout(vertices, p) != 0);
    }

    private static double Orient(Complex a, Complex b, Complex c) => (b.Real - a.Real) * (c.Imaginary - a.Imaginary) - (b.Imaginary - a.Imaginary) * (c.Real - a.Real);

    private static bool Cross(Complex a, Complex b, Complex c, Complex d)
    {
        var o1 = Orient(a, b, c);
        var o2 = Orient(a, b, d);
        var o3 = Orient(c, d, a);
        var o4 = Orient(c, d, b);
        if (((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))) return true;
        return (o1 == 0 && OnSegment(a, b, c)) || (o2 == 0 && OnSegment(a, b, d)) || (o3 == 0 && OnSegment(c, d, a)) || (o4 == 0 && OnSegment(c, d, b));
    }

    private static bool OnSegment(Complex a, Complex b, Complex p)
        => p.Real >= Math.Min(a.Real, b.Real) && p.Real <= Math.Max(a.Real, b.Real) && p.Imaginary >= Math.Min(a.Imaginary, b.Imaginary) && p.Imaginary <= Math.Max(a.Imaginary, b.Imaginary);

    /// <summary>Two sides that share a corner overlap only when they are collinear and fold back on each other.</summary>
    private static bool Overlap(Complex a, Complex b, Complex c, Complex d, int i, int j, int n)
    {
        var shared = j == i + 1 ? b : a;
        var p = j == i + 1 ? a : b;
        var q = j == i + 1 ? d : c;
        if (Orient(shared, p, q) != 0) return false;
        var u = p - shared;
        var v = q - shared;
        return u.Real * v.Real + u.Imaginary * v.Imaginary > 0;
    }

    /// <summary>The winding number of a closed polygon about a point not on it (crossing count of the horizontal ray).</summary>
    internal static int WindingAbout(IReadOnlyList<Complex> polygon, Complex point)
    {
        var winding = 0;
        for (var i = 0; i < polygon.Count; i++)
        {
            var a = polygon[i];
            var b = polygon[(i + 1) % polygon.Count];
            if (a.Imaginary <= point.Imaginary)
            {
                if (b.Imaginary > point.Imaginary && Orient(a, b, point) > 0) winding++;
            }
            else if (b.Imaginary <= point.Imaginary && Orient(a, b, point) < 0) winding--;
        }
        return winding;
    }
}
