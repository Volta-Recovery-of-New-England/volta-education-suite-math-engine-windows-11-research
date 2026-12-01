using System.Globalization;

namespace VoltaMathEngine.Graphing;

/// <summary>Sequential runs from low to high through one ordered ramp; diverging puts zero at a neutral centre, so a sign change is a change of hue.</summary>
public enum Graph3DColorMapKind { Sequential, Diverging }

/// <summary>How an entry is coloured: one colour, a colour per value with a legend, or a colour per connected region (or curve branch).</summary>
public enum Graph3DColorMode { Single, ByValue, PerRegion }

/// <summary>The value a by-value colouring reads at each vertex: the height z, or the value the vertex carries (a curvature, a parameter).</summary>
public enum Graph3DColorQuantity { Height, VertexValue }

/// <summary>An entry's colouring. A missing range is taken from the finite values; a missing map is diverging when those values take both signs.</summary>
public sealed record Graph3DEntryColoring(Graph3DColorMode Mode, Graph3DColorQuantity Quantity = Graph3DColorQuantity.Height, Graph3DColorMapKind? Map = null, double? Minimum = null, double? Maximum = null, IReadOnlyList<string>? RegionColors = null)
{
    public Graph3DEntryColoring Validate()
    {
        if (!Enum.IsDefined(Mode) || !Enum.IsDefined(Quantity) || Map is { } map && !Enum.IsDefined(map)) throw new ArgumentException("The entry colouring is invalid.");
        if (Minimum is { } low && !double.IsFinite(low) || Maximum is { } high && !double.IsFinite(high) || Minimum is { } a && Maximum is { } b && a > b) throw new ArgumentException("A colour range must be finite with its minimum not above its maximum.");
        if (RegionColors?.Any(color => !Graph3DColorMap.IsHex(color)) == true) throw new ArgumentException("Region colours must be written #RRGGBB.");
        return this;
    }
}

public readonly record struct Graph3DRgb(byte R, byte G, byte B)
{
    public string Hex => string.Create(CultureInfo.InvariantCulture, $"#{R:X2}{G:X2}{B:X2}");
}

public sealed record Graph3DLegendTick(double Value, string Label, string ColorHex);

/// <summary>
/// A colour for every vertex of one drawable, with the map, the range and the legend that read it back. A vertex whose value is missing or not finite
/// gets <see cref="UndefinedColorHex"/>, a colour neither map contains, and is counted; a finite value outside an explicit range takes the end colour and
/// is counted as clamped, so neither case passes for an ordinary value.
/// </summary>
public sealed record Graph3DColorField(string Quantity, IReadOnlyList<double?> Values, IReadOnlyList<Graph3DRgb> VertexColors, Graph3DColorMapKind Map, double Minimum, double Maximum, IReadOnlyList<Graph3DLegendTick> Ticks, int UndefinedCount, int ClampedCount)
{
    public const string UndefinedColorHex = "#FF00FF";
    public string Summary => string.Create(CultureInfo.InvariantCulture,
        $"{Quantity} coloured {(Map == Graph3DColorMapKind.Diverging ? "on a diverging map centred at 0" : "on a sequential map")} over [{Graph3DColorMap.Format(Minimum)}, {Graph3DColorMap.Format(Maximum)}]{(UndefinedCount > 0 ? $"; {UndefinedCount} undefined vertices in magenta" : "")}{(ClampedCount > 0 ? $"; {ClampedCount} values outside the range shown at its end colours" : "")}");
}

public static class Graph3DColorMap
{
    public static readonly Graph3DRgb Undefined = new(0xFF, 0x00, 0xFF);

    // Viridis at five evenly spaced stops: perceptually ordered and readable without hue discrimination.
    private static readonly Graph3DRgb[] SequentialStops = [new(0x44, 0x01, 0x54), new(0x3B, 0x52, 0x8B), new(0x21, 0x91, 0x8C), new(0x5E, 0xC9, 0x62), new(0xFD, 0xE7, 0x25)];
    // Blue through a near-white centre to red: the centre stop is the colour of zero.
    private static readonly Graph3DRgb[] DivergingStops = [new(0x21, 0x66, 0xAC), new(0x67, 0xA9, 0xCF), new(0xF7, 0xF7, 0xF7), new(0xEF, 0x8A, 0x62), new(0xB2, 0x18, 0x2B)];

    public static bool IsHex(string? text) => text is { Length: 7 } && text[0] == '#' && text.Skip(1).All(Uri.IsHexDigit);

    public static Graph3DRgb Parse(string hex)
    {
        if (!IsHex(hex)) throw new ArgumentException("A colour must be written #RRGGBB.", nameof(hex));
        return new(byte.Parse(hex.AsSpan(1, 2), NumberStyles.HexNumber, CultureInfo.InvariantCulture), byte.Parse(hex.AsSpan(3, 2), NumberStyles.HexNumber, CultureInfo.InvariantCulture), byte.Parse(hex.AsSpan(5, 2), NumberStyles.HexNumber, CultureInfo.InvariantCulture));
    }

    /// <summary>The colour at position <paramref name="t"/> in [0, 1] along the map; 0.5 is the centre (zero on a diverging map).</summary>
    public static Graph3DRgb At(Graph3DColorMapKind map, double t)
    {
        var stops = map == Graph3DColorMapKind.Diverging ? DivergingStops : SequentialStops;
        var x = Math.Clamp(t, 0, 1) * (stops.Length - 1);
        var i = Math.Min((int)Math.Floor(x), stops.Length - 2);
        var f = x - i;
        static byte Mix(byte a, byte b, double f) => (byte)Math.Round(a + (b - a) * f);
        return new(Mix(stops[i].R, stops[i + 1].R, f), Mix(stops[i].G, stops[i + 1].G, f), Mix(stops[i].B, stops[i + 1].B, f));
    }

    /// <summary>Colours the values. Without a map, signed data (both signs present) takes the diverging map; without a range, the range is the finite
    /// values' extent, made symmetric about zero on a diverging map so that zero sits at the centre colour. A constant field takes one colour.</summary>
    public static Graph3DColorField Build(string quantity, IReadOnlyList<double?> values, Graph3DColorMapKind? map = null, double? minimum = null, double? maximum = null)
    {
        ArgumentNullException.ThrowIfNull(values);
        var finite = values.Where(static v => v is { } x && double.IsFinite(x)).Select(static v => v!.Value).ToArray();
        var kind = map ?? (finite.Length > 0 && finite.Min() < 0 && finite.Max() > 0 ? Graph3DColorMapKind.Diverging : Graph3DColorMapKind.Sequential);
        double low, high;
        if (minimum is { } explicitLow && maximum is { } explicitHigh) (low, high) = (explicitLow, explicitHigh);
        else if (finite.Length == 0) (low, high) = (0, 0);
        else if (kind == Graph3DColorMapKind.Diverging) { var m = finite.Max(Math.Abs); (low, high) = (minimum ?? -m, maximum ?? m); }
        else (low, high) = (minimum ?? finite.Min(), maximum ?? finite.Max());
        if (low > high) throw new ArgumentException("A colour range must have its minimum not above its maximum.");
        // A computed range narrower than rounding (a sphere's K = 1/4 sampled with last-digit noise) is a constant field: one colour, not noise stretched over the map.
        if (minimum is null && maximum is null && high > low && high - low <= 1e-12 * Math.Max(Math.Abs(low), Math.Abs(high)))
        {
            var mid = (low + high) / 2;
            (low, high) = (mid, mid);
        }

        var colors = new Graph3DRgb[values.Count];
        int undefined = 0, clamped = 0;
        for (var index = 0; index < values.Count; index++)
        {
            if (values[index] is not { } value || !double.IsFinite(value)) { colors[index] = Undefined; undefined++; continue; }
            if (value < low || value > high) clamped++;
            colors[index] = At(kind, Position(kind, value, low, high));
        }
        return new(quantity, values, colors, kind, low, high, Ticks(kind, low, high), undefined, clamped);
    }

    /// <summary>Where a value sits along the map. On a diverging map zero is always the centre, each sign scaled by its own end of the range.</summary>
    public static double Position(Graph3DColorMapKind kind, double value, double low, double high)
    {
        if (kind == Graph3DColorMapKind.Diverging && low < 0 && high > 0)
            return value >= 0 ? 0.5 + 0.5 * Math.Min(value / high, 1) : 0.5 - 0.5 * Math.Min(value / low, 1);
        return high > low ? Math.Clamp((value - low) / (high - low), 0, 1) : 0.5;
    }

    /// <summary>Legend ticks at round values inside the range, with both ends and, on a diverging map, zero.</summary>
    public static IReadOnlyList<Graph3DLegendTick> Ticks(Graph3DColorMapKind kind, double low, double high)
    {
        var values = new SortedSet<double> { low, high };
        if (high > low)
        {
            var raw = (high - low) / 4;
            var magnitude = Math.Pow(10, Math.Floor(Math.Log10(raw)));
            var step = new[] { 1.0, 2, 2.5, 5, 10 }.Select(m => m * magnitude).First(s => s >= raw);
            // Stepping by index, not by adding step, so a step below the spacing of doubles near the range cannot stall the loop.
            var first = Math.Ceiling(low / step);
            for (var k = 0; k <= 8; k++)
            {
                var v = (first + k) * step;
                if (v >= high - step * 1e-9) break;
                if (v > low + step * 1e-9) values.Add(Math.Abs(v) < step * 1e-9 ? 0 : v);
            }
            if (kind == Graph3DColorMapKind.Diverging && low < 0 && high > 0) values.Add(0);
        }
        return [.. values.Select(v => new Graph3DLegendTick(v, Format(v), At(kind, Position(kind, v, low, high)).Hex))];
    }

    public static string Format(double value) => value.ToString("G4", CultureInfo.InvariantCulture);

    /// <summary>A colour for each connected piece of the mesh, cycling through <paramref name="palette"/>: two triangles are in one piece when they share a vertex.</summary>
    public static IReadOnlyList<Graph3DRgb> ByRegion(Graph3DMesh mesh, IReadOnlyList<string> palette, out int regions)
    {
        ArgumentNullException.ThrowIfNull(mesh);
        if (palette.Count == 0) throw new ArgumentException("A region colouring needs at least one colour.", nameof(palette));
        var parent = Enumerable.Range(0, mesh.Vertices.Count).ToArray();
        int Find(int i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; }
        void Union(int a, int b) { a = Find(a); b = Find(b); if (a != b) parent[Math.Max(a, b)] = Math.Min(a, b); }
        foreach (var (a, b, c) in mesh.Triangles) { Union(a, b); Union(b, c); }
        var used = mesh.Triangles.SelectMany(static t => new[] { t.A, t.B, t.C }).Select(Find).Distinct().OrderBy(static r => r).Select((root, index) => (root, index)).ToDictionary(static p => p.root, static p => p.index);
        regions = used.Count;
        var parsed = palette.Select(Parse).ToArray();
        return [.. Enumerable.Range(0, mesh.Vertices.Count).Select(i => used.TryGetValue(Find(i), out var region) ? parsed[region % parsed.Length] : parsed[0])];
    }
}
