using System.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Continuation;

/// <summary>One piece of a continuation path: a straight segment or a circular arc, parametrized by t in [0, 1].</summary>
internal sealed class PathSegment
{
    private readonly Complex _from;
    private readonly Complex _to;
    private readonly Complex _centre;
    private readonly double _radius;
    private readonly double _startAngle;
    private readonly double _sweep;

    private PathSegment(Complex from, Complex to, Complex centre, double radius, double startAngle, double sweep, bool arc)
    {
        _from = from; _to = to; _centre = centre; _radius = radius; _startAngle = startAngle; _sweep = sweep; IsArc = arc;
    }

    internal bool IsArc { get; }

    internal Complex Start => At(0);

    internal Complex End => At(1);

    /// <summary>The length of the piece.</summary>
    internal double Length => IsArc ? _radius * Math.Abs(_sweep) : Complex.Abs(_to - _from);

    internal static PathSegment Line(Complex from, Complex to) => new(from, to, Complex.Zero, 0, 0, 0, false);

    /// <summary>An arc of the circle about <paramref name="centre"/>, starting at the given angle and turning by <paramref name="sweep"/> radians (positive is counterclockwise).</summary>
    internal static PathSegment Arc(Complex centre, double radius, double startAngle, double sweep) => new(Complex.Zero, Complex.Zero, centre, radius, startAngle, sweep, true);

    internal Complex At(double t) => IsArc
        ? _centre + Complex.FromPolarCoordinates(_radius, _startAngle + t * _sweep)
        : t >= 1 ? _to : _from + t * (_to - _from);

    /// <summary>The parameter increment that moves along the piece by at most <paramref name="distance"/>, with arcs also limited to half a radian.</summary>
    internal double Increment(double distance)
    {
        var length = Length;
        if (length == 0) return 1;
        var step = distance / length;
        if (IsArc) step = Math.Min(step, 0.5 / Math.Abs(_sweep));
        return step;
    }
}

/// <summary>A piecewise path in the plane: straight pieces and circular arcs joined end to end. Loops are paths whose end is their start.</summary>
internal sealed class ContinuationPath
{
    internal ContinuationPath(IEnumerable<PathSegment> segments)
    {
        Segments = [.. segments.Where(static s => s.Length > 0)];
        if (Segments.Length == 0) throw new ArgumentException("A path needs at least one piece with a length.");
    }

    internal PathSegment[] Segments { get; }

    internal Complex Start => Segments[0].Start;

    internal Complex End => Segments[^1].End;

    /// <summary>The path through the given points by straight pieces.</summary>
    internal static ContinuationPath Polyline(params Complex[] points)
    {
        if (points.Length < 2) throw new ArgumentException("A polyline needs at least two points.");
        var list = new List<PathSegment>();
        for (var i = 0; i + 1 < points.Length; i++) list.Add(PathSegment.Line(points[i], points[i + 1]));
        return new ContinuationPath(list);
    }

    /// <summary>The whole circle about <paramref name="centre"/> starting at <paramref name="start"/> (a point on it), counterclockwise unless stated.</summary>
    internal static ContinuationPath Circle(Complex centre, Complex start, bool counterclockwise = true)
    {
        var radius = Complex.Abs(start - centre);
        var angle = Math.Atan2((start - centre).Imaginary, (start - centre).Real);
        return new ContinuationPath([PathSegment.Arc(centre, radius, angle, counterclockwise ? 2 * Math.PI : -2 * Math.PI)]);
    }

    /// <summary>
    /// A loop based at <paramref name="basePoint"/> around <paramref name="point"/>: the straight piece to a point at distance <paramref name="radius"/> from it,
    /// one positive turn of the small circle, and the same piece back.
    /// </summary>
    internal static ContinuationPath LoopAround(Complex basePoint, Complex point, double radius, bool counterclockwise = true)
    {
        var direction = (point - basePoint) / Complex.Abs(point - basePoint);
        var entry = point - radius * direction;
        var angle = Math.Atan2((entry - point).Imaginary, (entry - point).Real);
        return new ContinuationPath(
        [
            PathSegment.Line(basePoint, entry),
            PathSegment.Arc(point, radius, angle, counterclockwise ? 2 * Math.PI : -2 * Math.PI),
            PathSegment.Line(entry, basePoint),
        ]);
    }

    /// <summary>The path followed by this one and then <paramref name="other"/>; the end of this one must be the start of the other.</summary>
    internal ContinuationPath Then(ContinuationPath other) => new([.. Segments, .. other.Segments]);
}

/// <summary>Walks a path in steps of a requested size. A step is proposed with <see cref="Propose"/> and made with <see cref="Commit"/>.</summary>
internal sealed class PathCursor(ContinuationPath path)
{
    private int _segment;
    private double _t;
    private int _nextSegment;
    private double _nextT;

    internal bool Done => _segment >= path.Segments.Length;

    internal Complex Position => Done ? path.End : path.Segments[_segment].At(_t);

    internal double Remaining
    {
        get
        {
            if (Done) return 0;
            var total = (1 - _t) * path.Segments[_segment].Length;
            for (var s = _segment + 1; s < path.Segments.Length; s++) total += path.Segments[s].Length;
            return total;
        }
    }

    /// <summary>The point reached by moving at most <paramref name="distance"/> along the path from here, without leaving the current piece.</summary>
    internal Complex Propose(double distance)
    {
        var piece = path.Segments[_segment];
        var next = _t + piece.Increment(distance);
        if (next >= 1 - 1e-15)
        {
            _nextSegment = _segment + 1;
            _nextT = 0;
            return piece.End;
        }
        _nextSegment = _segment;
        _nextT = next;
        return piece.At(next);
    }

    internal void Commit()
    {
        _segment = _nextSegment;
        _t = _nextT;
    }
}
