namespace VoltaMathEngine.Graphing;

/// <summary>
/// How much work the 2D page spends on what it draws and on the numerical parts of its analyses, from Draft to Research. Every count a drawer
/// or a sampled analysis uses comes from here, so the detail level the user picks reaches all of them. An explicit count typed into a call
/// still wins over the profile. The Balanced level holds the counts the engine used before the profile existed, so engine defaults (and the
/// fixtures built on them) do not move.
/// </summary>
/// <param name="CurveSamples">Points along a drawn curve (an orbit, a derivative graph, a characteristic, an overlay).</param>
/// <param name="GridResolution">Cells per side of a sampled grid (a domain colouring, a shaded region, a basin map).</param>
/// <param name="AnalysisSamples">Samples a numerical analysis takes along an interval (a search for crossings, a family scan).</param>
/// <param name="SubdivisionDepth">Deepest level of a certified subdivision. A deeper level can only certify more boxes, never change what a box claims.</param>
/// <param name="MaximumLeaves">Most boxes a certified subdivision may keep before it reports the rest as undecided.</param>
public sealed record Graph2DDetailProfile(int CurveSamples, int GridResolution, int AnalysisSamples, int SubdivisionDepth, int MaximumLeaves)
{
    public static readonly Graph2DDetailProfile Draft = new(300, 32, 1_000, 8, 5_000);
    public static readonly Graph2DDetailProfile Balanced = new(1_200, 64, 4_000, 12, 20_000);
    public static readonly Graph2DDetailProfile High = new(4_000, 128, 16_000, 14, 80_000);
    public static readonly Graph2DDetailProfile Extreme = new(12_000, 256, 64_000, 16, 320_000);
    public static readonly Graph2DDetailProfile Ultra = new(40_000, 512, 256_000, 18, 1_280_000);
    public static readonly Graph2DDetailProfile Research = new(150_000, 1_024, 1_000_000, 22, 5_000_000);

    /// <summary>The named levels in order, the same names the 3D page uses.</summary>
    public static IReadOnlyList<(string Name, Graph2DDetailProfile Profile)> Levels { get; } =
    [
        ("Draft", Draft), ("Balanced", Balanced), ("High", High), ("Extreme", Extreme), ("Ultra", Ultra), ("Research", Research),
    ];

    /// <summary>The level for a name (case does not matter), or Balanced for an unknown name.</summary>
    public static Graph2DDetailProfile For(string? name) =>
        Levels.FirstOrDefault(level => string.Equals(level.Name, name, StringComparison.OrdinalIgnoreCase)).Profile ?? Balanced;

    /// <summary>The level's name, or null for a profile built by hand.</summary>
    public string? Name => Levels.FirstOrDefault(level => level.Profile == this).Name;

    /// <summary>
    /// A count the engine used before the profile existed, scaled by how many curve samples this level spends against Balanced. Balanced returns the
    /// count unchanged, so a drawer that reads its old constant through here keeps its old output at the default level.
    /// </summary>
    public int ScaleCurve(int balancedCount) => Math.Max(2, (int)Math.Round(balancedCount * (double)CurveSamples / Balanced.CurveSamples));

    /// <summary>A grid side the engine used before the profile existed, scaled by this level's grid resolution against Balanced.</summary>
    public int ScaleGrid(int balancedCount) => Math.Max(2, (int)Math.Round(balancedCount * (double)GridResolution / Balanced.GridResolution));

    /// <summary>A recursion depth scaled by the binary logarithm of the curve-sample ratio, so each fourfold step in samples adds about two levels.</summary>
    public int ScaleDepth(int balancedDepth) => Math.Clamp(balancedDepth + (int)Math.Round(Math.Log2((double)CurveSamples / Balanced.CurveSamples)), 1, 30);

    /// <summary>
    /// An error tolerance an adaptive sampler refines to, tightened by the square root of the curve-sample ratio. An adaptive sampler stops when the
    /// tolerance is met, so more starting samples alone would not draw a finer curve; Balanced returns the tolerance unchanged.
    /// </summary>
    public double ScaleTolerance(double balancedTolerance) => CurveSamples == Balanced.CurveSamples ? balancedTolerance : balancedTolerance * Math.Sqrt((double)Balanced.CurveSamples / CurveSamples);

    /// <summary>The adaptive sampling of a graph y = f(x) at this level. Balanced gives the sampler's own defaults.</summary>
    public GraphSamplingProfile CartesianSampling()
    {
        var defaults = new GraphSamplingProfile();
        var initial = ScaleCurve(defaults.InitialSamples);
        return defaults with { InitialSamples = initial, MaximumSamples = Math.Max(initial, ScaleCurve(defaults.MaximumSamples)), MaximumDepth = ScaleDepth(defaults.MaximumDepth), CurvatureTolerance = ScaleTolerance(defaults.CurvatureTolerance) };
    }

    /// <summary>The adaptive sampling of a parametric or polar curve at this level. Balanced gives the sampler's own defaults.</summary>
    public GraphPathSamplingProfile PathSampling()
    {
        var defaults = new GraphPathSamplingProfile();
        var initial = ScaleCurve(defaults.InitialSamples);
        return defaults with { InitialSamples = initial, MaximumSamples = Math.Max(initial, ScaleCurve(defaults.MaximumSamples)), MaximumDepth = ScaleDepth(defaults.MaximumDepth), ScreenError = ScaleTolerance(defaults.ScreenError) };
    }

    /// <summary>The adaptive contouring of an implicit relation at this level. Balanced gives the sampler's own defaults.</summary>
    public ImplicitContourSamplingProfile ImplicitSampling()
    {
        var defaults = new ImplicitContourSamplingProfile();
        var initial = ScaleGrid(defaults.InitialResolution);
        return defaults with { InitialResolution = initial, MaximumResolution = Math.Max(initial, ScaleGrid(defaults.MaximumResolution)) };
    }

    public Graph2DDetailProfile Validate()
    {
        if (CurveSamples < 16 || GridResolution < 8 || AnalysisSamples < 16 || SubdivisionDepth < 1 || SubdivisionDepth > 40 || MaximumLeaves < 16)
            throw new ArgumentException("2D detail profile is invalid.");
        return this;
    }
}
