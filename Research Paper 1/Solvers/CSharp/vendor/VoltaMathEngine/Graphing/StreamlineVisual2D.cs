using VoltaMathEngine.Multivariable.Streamlines;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// <c>streamplot(vector(f1, f2), xmin, xmax, ymin, ymax, d)</c> draws evenly spaced streamlines of a steady planar field in the window, placed with
/// separation distance d and cut where they come within d/2 of another line. Every line is numerical; the note gives the line count, the smallest
/// measured spacing, the stop reasons and the status, and a line cut short by a resource limit is reported, never hidden. Lines are drawn to a chord tolerance, and the note says how many points were drawn and how far the drawn chords are from the curve.
/// </summary>
public static class StreamlineVisual2D
{
    public const int MaximumLines = 120;
    public const string Shape = "Write it as streamplot(vector(f1, f2), xmin, xmax, ymin, ymax, d) with the field in x and y and d the distance between lines, for example streamplot(vector(-y, x), -2, 2, -2, 2, 0.4).";

    public static bool IsStreamplot(string? text) => text?.TrimStart().StartsWith("streamplot(", StringComparison.OrdinalIgnoreCase) == true;

    public static OdeCurveResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not Expressions.FunctionExpression call || call.Arguments.Length != 6) return new(null, Shape, null);
        var created = StreamField.Parse(call.Arguments[0]);
        if (created.Field is not { } field) return new(null, created.Diagnostic + " " + Shape, null);
        if (field.Dimension != 2) return new(null, "streamplot draws planar fields; a field with three components belongs on the 3D graph.", null);
        var evaluator = new NumericalEvaluator();
        var numbers = new double[5];
        for (var i = 0; i < 5; i++)
        {
            var result = evaluator.Evaluate(call.Arguments[i + 1]);
            numbers[i] = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(numbers[i])) return new(null, "The window and the distance must be real numbers. " + Shape, null);
        }
        var box = FieldBox.Of(numbers[0], numbers[1], numbers[2], numbers[3]);
        if (!box.IsValid) return new(null, "The window needs xmin below xmax and ymin below ymax.", null);
        var placed = EvenStreamlinePlacement.Place(field, box, numbers[4], maximumLines: MaximumLines);
        if (StreamlineStatus.IsRefusal(placed.Status) || placed.Lines.IsEmpty) return new(null, placed.Diagnostic ?? "No streamline could be drawn in this window.", null);

        // Each line is drawn to a chord tolerance of a thousandth of the window's diagonal: thinned where straight, refined where the steps are too far apart.
        var tolerance = StreamlineVisual3D.RelativeThinningTolerance * box.Diagonal;
        var samples = new List<GraphPathSample>();
        var tally = new StreamlineVisual3D.DrawTally();
        foreach (var line in placed.Lines)
        {
            var shown = StreamlineVisual3D.Draw(line, tolerance, tally);
            for (var i = 0; i < shown.Points.Count; i++)
                samples.Add(new(samples.Count, new GraphCoordinate(shown.Points[i][0], shown.Points[i][1]), IsSegmentBreak: i == 0));
        }
        var spacing = double.IsPositiveInfinity(placed.MinimumSpacing) ? "no two lines come within d" : $"smallest measured spacing {StreamlineOperations.G(placed.MinimumSpacing)}";
        var note = $"{placed.Lines.Length} streamlines, separation {StreamlineOperations.G(placed.SeparationDistance)}, {spacing}; status {placed.Status}.";
        if (placed.Diagnostic is not null) note += " " + placed.Diagnostic;
        note += " " + tally.Note(tolerance);
        return new(samples, null, note);
    }
}
