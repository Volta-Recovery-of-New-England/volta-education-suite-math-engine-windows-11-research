using System.Globalization;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>How far a number shown on the graph page can be trusted.</summary>
public enum GraphValueStatus
{
    /// <summary>Computed in exact arithmetic; the display is the exact value.</summary>
    Exact,
    /// <summary>Computed in floating point by a provider that reported a numerical result.</summary>
    Numerical,
    /// <summary>A value was produced, but the provider could not check it (unverified, conditional or probabilistic).</summary>
    Unreliable,
    /// <summary>No value: undefined at this point, refused by a provider, or no provider is registered for it.</summary>
    Unresolved,
}

/// <summary>A number paired with its status. <see cref="Display"/> never omits the status, so no view can show a bare number.</summary>
public sealed record GraphStatusValue(double? Value, string Text, GraphValueStatus Status, string? Note = null)
{
    public bool IsDefined => Value is { } value && double.IsFinite(value) && Status != GraphValueStatus.Unresolved;
    public string StatusWord => Status switch
    {
        GraphValueStatus.Exact => "exact",
        GraphValueStatus.Numerical => "numerical",
        GraphValueStatus.Unreliable => "unreliable",
        _ => "unresolved",
    };
    public string Display => $"{Text} ({StatusWord})";

    public static GraphStatusValue Exact(double value, string text) => new(value, text, GraphValueStatus.Exact);
    public static GraphStatusValue Numerical(double value, string? note = null) => new(value, Format(value), GraphValueStatus.Numerical, note);
    public static GraphStatusValue Undefined(string reason) => new(null, "undefined", GraphValueStatus.Unresolved, reason);
    public static GraphStatusValue Unresolved(string reason) => new(null, "unresolved", GraphValueStatus.Unresolved, reason);
    internal static string Format(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}

/// <summary>A provider's refusal carried as data, with the provider's own code and message.</summary>
public sealed record GraphViewRefusal(string Code, string Message)
{
    /// <summary>The code used when the operation needs a provider that is not registered in the engine.</summary>
    public const string ProviderMissing = "provider-missing";
    internal static GraphViewRefusal FromDiagnostic(string? diagnostic)
    {
        var text = diagnostic ?? "The provider gave no answer.";
        var colon = text.IndexOf(':');
        return colon > 0 && colon < 32 && !text[..colon].Contains(' ') ? new(text[..colon], text[(colon + 1)..].Trim()) : new("unresolved", text);
    }
}

/// <summary>One stop of a point moved along a curve.</summary>
public sealed record GraphTracePathStop(int Index, double Parameter, GraphCoordinate? Coordinate, GraphStatusValue Value);

/// <summary>
/// A point moved along a plot from <see cref="Start"/> in steps of <see cref="Step"/>. <see cref="Stops"/> are the positions the point visited;
/// <see cref="Trail"/> is the curve between the first and the latest stop, sampled finely so a large step still follows the graph, with breaks
/// where the function is undefined.
/// </summary>
public sealed record GraphTracePath(string PlotId, string Source, double Start, double Step, IReadOnlyList<GraphTracePathStop> Stops, IReadOnlyList<IReadOnlyList<GraphCoordinate>> Trail);

/// <summary>A point the user deliberately traced, kept in the trace history.</summary>
public sealed record GraphTraceHistoryEntry(int Sequence, GraphTraceResult Trace, GraphStatusValue X, GraphStatusValue Y);

/// <summary>One row of a function table: the input is start + index·step, exactly.</summary>
public sealed record GraphTableRow(int Index, double X, string XText, GraphStatusValue Value);

public sealed record GraphFunctionTable(string PlotId, string Source, string Start, string Step, IReadOnlyList<GraphTableRow> Rows, GraphViewRefusal? Refusal = null)
{
    /// <summary>The row whose input is exactly <paramref name="x"/>, or null.</summary>
    public GraphTableRow? RowAt(double x) => Rows.FirstOrDefault(row => row.X == x);
}

/// <summary>The tangent and normal lines at x = a as the graph tangent provider returned them, or its refusal.</summary>
public sealed record GraphTangentNormalSketch(
    string PlotId,
    double At,
    GraphCoordinate? Point,
    GraphStatusValue Slope,
    bool IsVertical,
    string? TangentText,
    string? NormalText,
    GraphSegment? Tangent,
    GraphSegment? Normal,
    GraphValueStatus Status,
    GraphViewRefusal? Refusal = null)
{
    public bool IsDefined => Refusal is null && Tangent is not null && Normal is not null;
}

public enum GraphShadingKind { AreaBetween, Revolution, Inequality }
public enum GraphRevolutionAxis { XAxis, YAxis }

/// <summary>
/// A shaded setup on the graph. For an area between curves, <see cref="Crossings"/> are the provider's exact crossing points, the pieces are split
/// there, and <see cref="Signed"/> (the integral of the first curve minus the second) is reported apart from <see cref="Total"/> (the sum of the
/// pieces' absolute values). A volume of revolution shades the region and its mirror image; its value is refused when no provider computes it.
/// </summary>
public sealed record GraphShadedRegion(
    string Id,
    GraphShadingKind Kind,
    string Description,
    IReadOnlyList<IReadOnlyList<GraphCoordinate>> Polygons,
    IReadOnlyList<GraphStatusValue> Crossings,
    GraphStatusValue Signed,
    GraphStatusValue Total,
    GraphViewRefusal? Refusal = null,
    GraphRevolutionAxis? Axis = null);

/// <summary>Maps provider results to the four statuses shown on the graph page.</summary>
public static class GraphValueStatuses
{
    /// <summary>
    /// The status a provider reported. Providers built on the approximation report carry the status as a fixed status line among the notes,
    /// produced by <see cref="ApproximationStatuses.StatusLine"/>; this compares against those exact lines. A failed result is unresolved.
    /// </summary>
    public static GraphValueStatus FromProvider(SymbolicResult result)
    {
        if (!result.IsSuccess) return GraphValueStatus.Unresolved;
        var notes = result.Notes ?? [];
        foreach (var status in Enum.GetValues<ApproximationStatus>())
            if (notes.Contains(ApproximationStatuses.StatusLine(status), StringComparer.Ordinal)) return FromApproximation(status);
        // A success with no status line has made no claim about its arithmetic.
        return GraphValueStatus.Unreliable;
    }

    public static GraphValueStatus FromApproximation(ApproximationStatus status) => status switch
    {
        ApproximationStatus.Exact => GraphValueStatus.Exact,
        ApproximationStatus.Certified or ApproximationStatus.Numerical or ApproximationStatus.Estimate => GraphValueStatus.Numerical,
        ApproximationStatus.Probabilistic or ApproximationStatus.Conditional or ApproximationStatus.Unverified => GraphValueStatus.Unreliable,
        _ => GraphValueStatus.Unresolved,
    };
}

/// <summary>
/// Two graph views side by side. When linked, a change to either view's x-range is copied to the other; each view keeps its own y-range.
/// </summary>
public sealed class GraphLinkedViews
{
    private bool _synchronizing;
    public GraphLinkedViews(GraphPage primary, GraphPage secondary)
    {
        Primary = primary ?? throw new ArgumentNullException(nameof(primary));
        Secondary = secondary ?? throw new ArgumentNullException(nameof(secondary));
    }
    public GraphPage Primary { get; }
    public GraphPage Secondary { get; }
    public bool IsLinked { get; set; } = true;

    /// <summary>The target viewport with the source's x-range and the target's own y-range and settings.</summary>
    public static GraphViewport ShareXRange(GraphViewport source, GraphViewport target) => (target with { MinimumX = source.MinimumX, MaximumX = source.MaximumX }).Validate();

    /// <summary>Sets <paramref name="changed"/>'s viewport and, when linked, copies its x-range to the other view. Returns the other view's viewport.</summary>
    public GraphViewport SetViewport(GraphPage changed, GraphViewport viewport)
    {
        if (!ReferenceEquals(changed, Primary) && !ReferenceEquals(changed, Secondary)) throw new ArgumentException("The page is not one of the linked views.", nameof(changed));
        changed.SetViewport(viewport);
        var other = ReferenceEquals(changed, Primary) ? Secondary : Primary;
        if (IsLinked && !_synchronizing)
        {
            _synchronizing = true;
            try { other.SetViewport(ShareXRange(changed.State.Viewport, other.State.Viewport)); }
            finally { _synchronizing = false; }
        }
        return other.State.Viewport;
    }
}
