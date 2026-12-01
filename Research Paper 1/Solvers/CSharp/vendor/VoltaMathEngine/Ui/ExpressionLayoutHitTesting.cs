using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ui;

public sealed record ExpressionLayoutHit(string Path, ExpressionNode Expression, double DistanceSquared, VoltaMathEngine.Parsing.SourceSpan? SourceSpan);

/// <summary>Maps pointer coordinates to the nearest canonical expression layout node.</summary>
public static class ExpressionLayoutHitTesting
{
    public static ExpressionLayoutHit HitTest(ExpressionLayoutResult layout, double x, double y)
    {
        ArgumentNullException.ThrowIfNull(layout);
        if (layout.Boxes is null || layout.Boxes.Count == 0 || !double.IsFinite(x) || !double.IsFinite(y))
            throw new ArgumentException("A finite point and non-empty expression layout are required.");
        return layout.Boxes.Select(box => new ExpressionLayoutHit(box.Path, box.Expression,
                DistanceSquared(box, x, y), box.SourceSpan))
            .OrderBy(hit => hit.DistanceSquared).ThenByDescending(hit => Depth(hit.Path)).ThenBy(hit => hit.Path, StringComparer.Ordinal).First();
    }

    private static double DistanceSquared(ExpressionLayoutBox box, double x, double y)
    {
        var dx = x < box.X ? box.X - x : x > box.X + box.Width ? x - box.X - box.Width : 0;
        var dy = y < box.Y ? box.Y - y : y > box.Y + box.Height ? y - box.Y - box.Height : 0;
        return dx * dx + dy * dy;
    }

    private static int Depth(string path) => path.Count(character => character == '.');
}
