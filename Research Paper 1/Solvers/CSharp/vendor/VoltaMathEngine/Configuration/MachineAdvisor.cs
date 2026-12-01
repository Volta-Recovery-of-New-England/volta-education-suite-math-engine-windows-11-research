using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Configuration;

/// <summary>What was detected about this machine. RenderTier follows WPF's convention: 0 software, 1 partial, 2 full hardware rendering.</summary>
public sealed record MachineProfile(long TotalMemoryBytes, long AvailableMemoryBytes, int LogicalProcessors, int RenderTier)
{
    public Graph3DHardwareSnapshot ToHardwareSnapshot() => new Graph3DHardwareSnapshot(TotalMemoryBytes, Math.Min(AvailableMemoryBytes, TotalMemoryBytes), LogicalProcessors).Validate();
}

public sealed record ModeRecommendation(ConfigurationMode Mode, IReadOnlyList<string> Reasons);

public sealed record SettingWarning(string Setting, string Detail);

public static class MachineAdvisor
{
    private const long GiB = 1024L * 1024L * 1024L;

    // Largest cell ceilings the three 3D detail levels ask for before any hardware limit.
    public const int DraftCells = 128;
    public const int StandardCells = 2_048;
    public const int HighestCells = 5_000_000;

    /// <summary>
    /// Recommends a mode from the machine alone. Software rendering, little memory or few cores
    /// recommend UltraPerform; a machine with ample memory, cores and hardware rendering may use
    /// ResearchPerform; everything else gets the default.
    /// </summary>
    public static ModeRecommendation Recommend(MachineProfile machine)
    {
        ArgumentNullException.ThrowIfNull(machine);
        var reasons = new List<string>();
        if (machine.RenderTier <= 0) reasons.Add("Graphics are rendered in software.");
        if (machine.TotalMemoryBytes < 8 * GiB) reasons.Add("Installed memory is below 8 GB.");
        if (machine.LogicalProcessors <= 2) reasons.Add("Two or fewer processor threads are available.");
        if (reasons.Count > 0) return new(ConfigurationMode.UltraPerform, reasons);

        if (machine.RenderTier >= 2 && machine.TotalMemoryBytes >= 16 * GiB && machine.LogicalProcessors >= 8)
            return new(ConfigurationMode.ResearchPerform, ["Hardware rendering, at least 16 GB of memory and at least 8 processor threads were detected."]);
        return new(ConfigurationMode.Balanced, ["The machine meets the default requirements without much headroom for the highest settings."]);
    }

    /// <summary>The highest 3D surface-cell ceiling this machine can take without the estimated peak exceeding its memory target.</summary>
    public static int HardwareCellCeiling(MachineProfile machine)
    {
        ArgumentNullException.ThrowIfNull(machine);
        var cells = Graph3DWorkloadEstimator.MaximumCellsWithinMemory(machine.AvailableMemoryBytes);
        return (int)Math.Clamp(cells, DraftCells, HighestCells);
    }

    /// <summary>The cell ceiling a 3D detail level resolves to on this machine; the highest level never exceeds the hardware ceiling.</summary>
    public static int EffectiveCells(Detail3D detail, MachineProfile machine) => detail switch
    {
        Detail3D.Draft => DraftCells,
        Detail3D.Standard => StandardCells,
        Detail3D.Highest => Math.Min(HighestCells, HardwareCellCeiling(machine)),
        _ => throw new ArgumentOutOfRangeException(nameof(detail))
    };

    /// <summary>Warnings for settings that exceed what this machine is recommended to run. An empty list means nothing exceeds the recommendation.</summary>
    public static IReadOnlyList<SettingWarning> Warn(ConfigurationSettings settings, MachineProfile machine)
    {
        ArgumentNullException.ThrowIfNull(settings);
        ArgumentNullException.ThrowIfNull(machine);
        var warnings = new List<SettingWarning>();
        var ceiling = HardwareCellCeiling(machine);
        // The maximum value means "no manual limit; the hardware decides", so it is not a deliberate over-reach.
        if (settings.CellCeiling3D > ceiling && settings.CellCeiling3D < HighestCells)
            warnings.Add(new("3D cell ceiling", $"The ceiling of {settings.CellCeiling3D:N0} cells is above the {ceiling:N0} cells recommended for the memory available on this machine."));
        if (settings.Detail3D == Detail3D.Highest && HighestCells > ceiling)
            warnings.Add(new("3D default detail", $"Highest detail is limited to {ceiling:N0} cells on this machine."));
        if (machine.RenderTier <= 0 && (settings.Lighting3D == Lighting3D.Full || settings.AntiAliasing == AntiAliasingLevel.Max))
            warnings.Add(new("Rendering", "Full lighting and maximum anti-aliasing are not recommended while graphics are rendered in software."));
        if (machine.LogicalProcessors <= 4 && settings.FrameCapFps == 0)
            warnings.Add(new("Frame cap while orbiting", "An uncapped frame rate is not recommended with four or fewer processor threads."));
        return warnings;
    }
}

/// <summary>Maps the 2D sample resolution setting onto the sampling profile the graph engine uses for parametric and polar paths.</summary>
public static class GraphSamplingSettings
{
    public static GraphPathSamplingProfile PathProfile(SampleResolution2D resolution) => resolution switch
    {
        SampleResolution2D.Low => new GraphPathSamplingProfile(InitialSamples: 32, MaximumSamples: 512, MaximumDepth: 6),
        SampleResolution2D.Medium => new GraphPathSamplingProfile(),
        SampleResolution2D.High => new GraphPathSamplingProfile(InitialSamples: 128, MaximumSamples: 8192, MaximumDepth: 11, ScreenError: .01),
        _ => throw new ArgumentOutOfRangeException(nameof(resolution))
    };
}
