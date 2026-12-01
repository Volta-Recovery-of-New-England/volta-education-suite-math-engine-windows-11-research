namespace VoltaMathEngine.Ui;

public enum MathVisualState { Expression, Result, Derivation, Error }
public sealed record MathRenderItem(string Id, string Content, MathVisualState State);
public sealed record MathRenderBox(string Id, MathVisualState State, double X, double Y, double Width, double Height);
public sealed record MathRenderLayoutResult(IReadOnlyList<MathRenderBox> Boxes, IReadOnlyList<string> Diagnostics, double Width, double Height,
    IReadOnlyList<ExpressionLayoutBox>? ExpressionBoxes = null, IReadOnlyList<ExpressionLayoutDecoration>? ExpressionDecorations = null)
{
    public bool IsValid => Diagnostics is { Count: 0 } && Boxes is not null && double.IsFinite(Width) && Width > 0 && double.IsFinite(Height) && Height >= 0 && HasValidBoxes(Boxes, Width, Height) &&
        (ExpressionBoxes is null || ExpressionBoxes.All(box => box is not null && !string.IsNullOrWhiteSpace(box.Path) && box.Expression is not null &&
            double.IsFinite(box.X) && double.IsFinite(box.Y) && double.IsFinite(box.Width) && double.IsFinite(box.Height) && double.IsFinite(box.Baseline) && box.X >= 0 && box.Y >= 0 && box.Width > 0 && box.Height > 0 &&
            (box.Runs is null || box.Runs.All(run => run is not null && !string.IsNullOrEmpty(run.Text) && double.IsFinite(run.X) && double.IsFinite(run.Y) &&
                double.IsFinite(run.Height) && run.Height > 0 && double.IsFinite(run.StretchY) && run.StretchY >= 1)))) &&
        (ExpressionDecorations is null || ExpressionDecorations.All(decoration => decoration is not null && Enum.IsDefined(decoration.Kind) &&
            !string.IsNullOrWhiteSpace(decoration.Path) && double.IsFinite(decoration.StartX) && double.IsFinite(decoration.StartY) &&
            double.IsFinite(decoration.EndX) && double.IsFinite(decoration.EndY)));

    private static bool HasValidBoxes(IReadOnlyList<MathRenderBox> boxes, double width, double height)
    {
        var ids = new HashSet<string>(StringComparer.Ordinal);
        foreach (var box in boxes)
        {
            if (box is null || string.IsNullOrWhiteSpace(box.Id) || !Enum.IsDefined(box.State) || !ids.Add(box.Id) ||
                !double.IsFinite(box.X) || !double.IsFinite(box.Y) || !double.IsFinite(box.Width) || !double.IsFinite(box.Height) ||
                box.X < 0 || box.Y < 0 || box.Width <= 0 || box.Height <= 0 || box.X > width - box.Width || box.Y > height - box.Height)
                return false;
        }

        return true;
    }
}

public sealed class MathRenderLayoutEngine
{
    public MathRenderLayoutResult Layout(IEnumerable<MathRenderItem> items, double availableWidth, double scale = 1, bool wrapLongItems = false)
    {
        if (items is null) throw new ArgumentNullException(nameof(items));
        if (!double.IsFinite(availableWidth) || !double.IsFinite(scale) || availableWidth <= 0 || scale <= 0 || scale >= double.MaxValue / 24d) throw new ArgumentOutOfRangeException(nameof(availableWidth));
        var boxes = new List<MathRenderBox>();
        var diagnostics = new List<string>();
        var itemIds = new HashSet<string>(StringComparer.Ordinal);
        var x = 0d; var y = 0d; var lineHeight = 0d;
        foreach (var item in items)
        {
            if (item is null || string.IsNullOrWhiteSpace(item.Id) || string.IsNullOrWhiteSpace(item.Content) || !Enum.IsDefined(item.State)) { diagnostics.Add("invalid-item"); continue; }
            if (!itemIds.Add(item.Id)) { diagnostics.Add($"duplicate-item:{item.Id}"); continue; }
            var runeCount = item.Content.EnumerateRunes().Count();
            var characterWidth = 8 * scale;
            var width = runeCount > availableWidth / characterWidth ? double.PositiveInfinity : Math.Max(1, runeCount * characterWidth);
            var height = 24 * scale;
            if (width > availableWidth && wrapLongItems)
            {
                if (availableWidth < 8 * scale)
                {
                    diagnostics.Add($"clipped:{item.Id}");
                    AddBox(item.Id, item.State, availableWidth, height, availableWidth, boxes, diagnostics, ref x, ref y, ref lineHeight);
                    continue;
                }
                var runesPerLine = Math.Max(1, (int)Math.Floor(availableWidth / (8 * scale)));
                var chunks = item.Content.EnumerateRunes().Select(rune => rune.ToString()).Chunk(runesPerLine).ToArray();
                for (var chunkIndex = 0; chunkIndex < chunks.Length; chunkIndex++)
                {
                    var chunkWidth = Math.Max(1, chunks[chunkIndex].Length * 8 * scale);
                    AddBox($"{item.Id}:{chunkIndex}", item.State, chunkWidth, height, availableWidth, boxes, diagnostics, ref x, ref y, ref lineHeight);
                }
                continue;
            }
            if (width > availableWidth) { diagnostics.Add($"clipped:{item.Id}"); width = availableWidth; }
            AddBox(item.Id, item.State, width, height, availableWidth, boxes, diagnostics, ref x, ref y, ref lineHeight);
        }
        return new(boxes, diagnostics, availableWidth, y + lineHeight);
    }

    private static void AddBox(string id, MathVisualState state, double width, double height, double availableWidth, List<MathRenderBox> boxes, ICollection<string> diagnostics, ref double x, ref double y, ref double lineHeight)
    {
        if (x > 0 && x + width > availableWidth) { x = 0; y += lineHeight; lineHeight = 0; }
        var box = new MathRenderBox(id, state, x, y, width, height);
        if (boxes.Count > 0 && Overlaps(boxes[^1], box)) diagnostics.Add($"overlap:{id}");
        boxes.Add(box); x += width; lineHeight = Math.Max(lineHeight, height);
    }

    private static bool Overlaps(MathRenderBox left, MathRenderBox right) => left.X < right.X + right.Width && right.X < left.X + left.Width && left.Y < right.Y + right.Height && right.Y < left.Y + left.Height;
}
