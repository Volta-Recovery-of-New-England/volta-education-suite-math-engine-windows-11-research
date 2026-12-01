using System.Collections.Immutable;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>An interval of the real line with exact ends; a null end is infinite and never closed.</summary>
internal sealed record Span(ExactPoint? Lower, bool LowerClosed, ExactPoint? Upper, bool UpperClosed)
{
    internal static Span Real { get; } = new(null, false, null, false);

    internal bool IsReal => Lower is null && Upper is null;

    /// <summary>True when the point lies strictly between the ends.</summary>
    internal bool Inside(ExactPoint point) => (Lower is null || point.CompareTo(Lower) > 0) && (Upper is null || point.CompareTo(Upper) < 0);

    internal bool Contains(ExactPoint point)
        => Inside(point) || LowerClosed && Lower!.Same(point) || UpperClosed && Upper!.Same(point);

    internal string Text => Describe(Lower, LowerClosed, Upper, UpperClosed);

    internal static string Describe(ExactPoint? lower, bool lowerClosed, ExactPoint? upper, bool upperClosed)
        => (lowerClosed ? "[" : "(") + (lower?.Text ?? "-∞") + ", " + (upper?.Text ?? "∞") + (upperClosed ? "]" : ")");
}

/// <summary>Why a point splits the domain.</summary>
internal enum BreakKind
{
    /// <summary>The derivative is zero there.</summary>
    Stationary,
    /// <summary>The function is defined there but has no derivative.</summary>
    NonDifferentiable,
    /// <summary>The function tends to an infinity there.</summary>
    Pole,
    /// <summary>The function is undefined there although it has a finite limit (a removable point excluded from the domain).</summary>
    Hole,
    /// <summary>The function is undefined there for another reason (a domain boundary of a root or logarithm, a jump the formula leaves undefined).</summary>
    Undefined,
    /// <summary>Two branches of a piecewise definition meet there.</summary>
    Joint,
    /// <summary>An end of the requested interval.</summary>
    Endpoint,
}

/// <summary>
/// A point where the analysis can change. <see cref="JumpLeft"/> is the sign of f(c) − f(c−) and <see cref="JumpRight"/> the sign of f(c+) − f(c)
/// when both are finite and decided: 0 means f is continuous from that side. Null means undefined, infinite or not decided.
/// </summary>
internal sealed class Break(ExactPoint at)
{
    internal ExactPoint At { get; } = at;
    internal SortedSet<BreakKind> Kinds { get; } = [];
    /// <summary>The multiplicity of the point as a zero of the derivative's numerator, for a stationary point.</summary>
    internal int Multiplicity { get; set; }
    internal bool Defined { get; set; }
    internal int? JumpLeft { get; set; }
    internal int? JumpRight { get; set; }
    /// <summary>f at the point, when defined and known exactly.</summary>
    internal ExactPoint? Value { get; set; }
    /// <summary>f at the point as an expression when it is not algebraic, such as ln of a point.</summary>
    internal ExpressionNode? ValueExpression { get; set; }
    /// <summary>Notes from the classification of this point: one-sided slopes, the derivative test used.</summary>
    internal List<string> Notes { get; } = [];
    /// <summary>The classification: maximum, minimum, none, corner, cusp, vertical tangent, ...</summary>
    internal string? Classification { get; set; }

    internal string KindText => string.Join("+", Kinds.Select(Name));

    internal static string Name(BreakKind kind) => kind switch
    {
        BreakKind.Stationary => "stationary",
        BreakKind.NonDifferentiable => "non-differentiable",
        BreakKind.Pole => "pole",
        BreakKind.Hole => "hole",
        BreakKind.Undefined => "undefined",
        BreakKind.Joint => "joint",
        _ => "endpoint",
    };
}

/// <summary>An open piece between consecutive break points, with the sign of the derivative on it (null when not decided) and the point it was tested at.</summary>
/// <summary>An open piece between consecutive breaks, with the sign of f' there; <paramref name="Outside"/> marks a piece outside the domain of f.</summary>
internal sealed record Piece(ExactPoint? Lower, ExactPoint? Upper, Rational TestPoint, int? Sign, bool Outside = false)
{
    internal string Text => Span.Describe(Lower, false, Upper, false);
    internal string SignText => Outside ? "outside the domain" : Sign switch { 1 => "+", -1 => "-", 0 => "0", _ => "?" };
}

internal enum Direction { Increasing, Decreasing, Constant }

/// <summary>A maximal interval on which the function is strictly increasing, strictly decreasing or constant.</summary>
internal sealed record MonotoneInterval(Direction Direction, ExactPoint? Lower, bool LowerClosed, ExactPoint? Upper, bool UpperClosed)
{
    internal string Word => Direction switch { Direction.Increasing => "increasing", Direction.Decreasing => "decreasing", _ => "constant" };
    internal string Text => Word + " on " + Span.Describe(Lower, LowerClosed, Upper, UpperClosed);
}

/// <summary>The partition of a domain into pieces, with the status of the decision and its notes.</summary>
internal sealed class Partition
{
    internal required Span Domain { get; init; }
    internal required List<Break> Breaks { get; init; }
    internal required List<Piece> Pieces { get; init; }
    internal required string Status { get; set; }
    internal List<string> Notes { get; } = [];
    /// <summary>When the analysis was made in a substituted variable (t = e^x), how a point of that variable is shown in the original one.</summary>
    internal Func<ExactPoint, ExpressionNode>? ShowPoint { get; init; }

    internal ExpressionNode Show(ExactPoint point) => ShowPoint is { } show ? show(point) : point.ToExpression();

    internal string ShowText(ExactPoint? point, bool lower)
        => point is null ? (lower ? "-∞" : "∞") : ShowPoint is null ? point.Text : ExactPoint.Display(Show(point));

    internal string ShowSpan(ExactPoint? lower, bool lowerClosed, ExactPoint? upper, bool upperClosed)
        => (lowerClosed ? "[" : "(") + ShowText(lower, true) + ", " + ShowText(upper, false) + (upperClosed ? "]" : ")");

    /// <summary>The interior break points, in order.</summary>
    internal IEnumerable<Break> Interior => Breaks.Where(b => Domain.Inside(b.At));

    internal Break? EndBreak(ExactPoint? end) => end is null ? null : Breaks.FirstOrDefault(b => b.At.Same(end));

    /// <summary>
    /// The maximal monotone intervals. A piece with a decided strict sign is strictly monotone, and a zero piece is constant. Adjacent pieces of one
    /// direction join across a break where f is defined and a jump, if any, goes the same way (so x for x &lt; 0 and x + 1 for x ≥ 0 is increasing
    /// on the whole line); a break end is included when f is defined there and attached to the piece from that side in the same sense. Pieces
    /// whose sign is undecided give no interval.
    /// </summary>
    internal ImmutableArray<MonotoneInterval> MonotoneIntervals()
    {
        var result = new List<MonotoneInterval>();
        MonotoneInterval? current = null;
        for (var i = 0; i < Pieces.Count; i++)
        {
            var piece = Pieces[i];
            if (piece.Outside || piece.Sign is not { } sign) { Flush(); continue; }
            var direction = sign > 0 ? Direction.Increasing : sign < 0 ? Direction.Decreasing : Direction.Constant;
            var left = piece.Lower is null ? null : Breaks.First(b => b.At.Same(piece.Lower));
            var right = piece.Upper is null ? null : Breaks.First(b => b.At.Same(piece.Upper));
            var leftAttached = left is not null && left.Defined && Attached(left.JumpRight, sign) && (Domain.Inside(left.At) || Domain.LowerClosed);
            var rightAttached = right is not null && right.Defined && Attached(right.JumpLeft, sign) && (Domain.Inside(right.At) || Domain.UpperClosed);
            if (current is not null && current.Direction == direction && current.UpperClosed && leftAttached && current.Upper!.Same(piece.Lower!))
                current = current with { Upper = piece.Upper, UpperClosed = rightAttached };
            else
            {
                Flush();
                current = new MonotoneInterval(direction, piece.Lower, leftAttached, piece.Upper, rightAttached);
            }
        }
        Flush();
        return [.. result];

        void Flush()
        {
            if (current is not null) result.Add(current);
            current = null;
        }
    }

    /// <summary>True when a jump of the given sign keeps a piece of the given derivative sign monotone up to and including the break.</summary>
    private static bool Attached(int? jump, int sign) => jump is { } j && (j == 0 || sign != 0 && j == sign);

    internal string Describe()
    {
        var text = new StringBuilder();
        foreach (var b in Breaks) text.Append(ShowText(b.At, true)).Append(' ').Append(b.KindText).Append("; ");
        return text.ToString();
    }
}
