namespace VoltaMathEngine.Configuration;

public enum ConfigurationMode { UltraPerform, Balanced, ResearchPerform, Custom }

public enum AnimationLevel { Off, Reduced, Full }
public enum Detail3D { Draft, Standard, Highest }
public enum Lighting3D { Flat, Shaded, Full }
public enum SampleResolution2D { Low, Medium, High }
public enum AntiAliasingLevel { Off, On, Max }
public enum FrameCap { Fps30, Fps60, DisplayRate }
public enum GridDensity { Sparse, Normal, Dense }
public enum Projection3D { Perspective, Orthographic }

/// <summary>What a bare <c>log(x)</c> means: the natural logarithm, or base 10 as most school courses write it.</summary>
public enum LogBase { Natural, Common }

/// <summary>What a percent sign between two numbers means: it is always a percent after a number on its own.</summary>
public enum PercentSign { Percent, Remainder }

/// <summary>Which forms a result is shown in: the decimal value, the exact form, or both.</summary>
public enum ResultForms { Both, Exact, Decimal }

public enum ConfigurationSection { Performance, Modules, Graphing2D, Graphing3D, Notes, Math, Appearance, DataAndStorage }

/// <summary>
/// Every user-adjustable setting. The performance fields (the first block) are the values a
/// <see cref="ConfigurationMode"/> sets; the mode label is derived from them, so it can never
/// disagree with the values and any single edit away from a preset reads as Custom.
/// </summary>
public sealed record ConfigurationSettings
{
    public const int CurrentVersion = 1;

    // Mode-governed values.
    public bool Glow { get; init; } = true;
    public bool Shadows { get; init; } = true;
    public bool Transparency { get; init; } = true;

    /// <summary>Shows words in place of the symbols on buttons that carry a text alternative.</summary>
    public bool TextButtons { get; init; }
    public AnimationLevel Animations { get; init; } = AnimationLevel.Reduced;
    public Detail3D Detail3D { get; init; } = Detail3D.Standard;
    public Lighting3D Lighting3D { get; init; } = Lighting3D.Shaded;
    public SampleResolution2D SampleResolution2D { get; init; } = SampleResolution2D.Medium;
    public AntiAliasingLevel AntiAliasing { get; init; } = AntiAliasingLevel.On;
    /// <summary>Frames per second while orbiting a 3D graph. Zero follows the display rate.</summary>
    public int FrameCapFps { get; init; } = 60;

    // Modules.
    public IReadOnlySet<string> DisabledModules { get; init; } = new HashSet<string>(StringComparer.Ordinal);

    // 2D graphing.
    public bool GridVisible { get; init; } = true;
    public GridDensity GridDensity { get; init; } = GridDensity.Normal;
    public bool AxisLabelsVisible { get; init; } = true;
    /// <summary>The 2D page's detail level, one of the names in <see cref="VoltaMathEngine.Graphing.Graph2DDetailProfile.Levels"/>.</summary>
    public string Detail2D { get; init; } = "Balanced";

    // 3D graphing (detail, lighting and frame cap live in the mode-governed block).
    public string DefaultObject3D { get; init; } = "Surface";
    public string DefaultView3D { get; init; } = "Isometric";
    public int CellCeiling3D { get; init; } = 5_000_000;
    /// <summary>How far a surface and the axes reach from the origin before anything is drawn: x and y run from −range to range.</summary>
    public double DefaultRange3D { get; init; } = 10;
    public Projection3D DefaultProjection3D { get; init; } = Projection3D.Perspective;

    // Notes.
    public string NotesFontFamily { get; init; } = "Times New Roman";
    public double NotesFontSize { get; init; } = 12;
    public int AutosaveSeconds { get; init; } = 30;
    public int RecoverySnapshotRetention { get; init; } = 10;

    // Math.
    public LogBase LogBase { get; init; } = LogBase.Natural;
    public PercentSign PercentSign { get; init; } = PercentSign.Percent;
    public ResultForms ResultForms { get; init; } = ResultForms.Both;

    // Appearance.
    public double UiScale { get; init; } = 1.0;

    // Data and storage.
    public string? SaveLocation { get; init; }
    public int HistoryLength { get; init; } = 100;

    // Set once the first-launch machine recommendation has been shown.
    public bool FirstLaunchHandled { get; init; }

    public ConfigurationMode Mode => ConfigurationModes.Identify(this);

    public IReadOnlyList<string> Validate()
    {
        var problems = new List<string>();
        if (!Enum.IsDefined(Animations) || !Enum.IsDefined(Detail3D) || !Enum.IsDefined(Lighting3D) || !Enum.IsDefined(SampleResolution2D) || !Enum.IsDefined(AntiAliasing) || !Enum.IsDefined(GridDensity) || !Enum.IsDefined(DefaultProjection3D) || !Enum.IsDefined(LogBase) || !Enum.IsDefined(PercentSign) || !Enum.IsDefined(ResultForms))
            problems.Add("A setting holds a value that this version does not recognise.");
        if (!VoltaMathEngine.Graphing.Graph2DDetailProfile.Levels.Any(level => string.Equals(level.Name, Detail2D, StringComparison.Ordinal))) problems.Add("The 2D detail level is not one this version recognises.");
        if (FrameCapFps is < 0 or > 1000) problems.Add("The frame cap is outside the supported range.");
        if (CellCeiling3D is < 4 or > 250_000_000) problems.Add("The 3D cell ceiling is outside the supported range.");
        if (!double.IsFinite(DefaultRange3D) || DefaultRange3D is <= 0 or > 1_000_000) problems.Add("The default 3D range must be a number above 0 and no more than 1,000,000.");
        if (!double.IsFinite(NotesFontSize) || NotesFontSize is < 6 or > 96) problems.Add("The notes font size is outside the supported range.");
        if (string.IsNullOrWhiteSpace(NotesFontFamily)) problems.Add("The notes font is missing.");
        if (AutosaveSeconds is < 5 or > 3600) problems.Add("The autosave interval is outside the supported range.");
        if (RecoverySnapshotRetention is < 1 or > 1000) problems.Add("The recovery snapshot retention is outside the supported range.");
        if (!double.IsFinite(UiScale) || UiScale is < 0.75 or > 2.0) problems.Add("The interface scale is outside the supported range.");
        if (HistoryLength is < 0 or > 100_000) problems.Add("The history length is outside the supported range.");
        if (string.IsNullOrWhiteSpace(DefaultObject3D) || string.IsNullOrWhiteSpace(DefaultView3D)) problems.Add("A 3D default is missing.");
        if (SaveLocation is { } location && (string.IsNullOrWhiteSpace(location) || location.IndexOfAny(Path.GetInvalidPathChars()) >= 0)) problems.Add("The save location is not a valid path.");
        problems.AddRange(ModuleRegistry.ValidateDisabledSet(DisabledModules));
        return problems;
    }

    public static ConfigurationSettings Default => ConfigurationModes.Preset(ConfigurationMode.Balanced);
}

public static class ConfigurationModes
{
    /// <summary>The values a mode sets, applied over <paramref name="current"/> so no other setting is touched.</summary>
    public static ConfigurationSettings Apply(ConfigurationSettings current, ConfigurationMode mode)
    {
        ArgumentNullException.ThrowIfNull(current);
        return mode switch
        {
            ConfigurationMode.UltraPerform => current with
            {
                Glow = false, Shadows = false, Transparency = false,
                Animations = AnimationLevel.Off, Detail3D = Detail3D.Draft, Lighting3D = Lighting3D.Flat,
                SampleResolution2D = SampleResolution2D.Low, AntiAliasing = AntiAliasingLevel.Off, FrameCapFps = UltraPerformFrameCapFps
            },
            ConfigurationMode.Balanced => current with
            {
                Glow = true, Shadows = true, Transparency = true,
                Animations = AnimationLevel.Reduced, Detail3D = Detail3D.Standard, Lighting3D = Lighting3D.Shaded,
                SampleResolution2D = SampleResolution2D.Medium, AntiAliasing = AntiAliasingLevel.On, FrameCapFps = 60
            },
            ConfigurationMode.ResearchPerform => current with
            {
                Glow = true, Shadows = true, Transparency = true,
                Animations = AnimationLevel.Full, Detail3D = Detail3D.Highest, Lighting3D = Lighting3D.Full,
                SampleResolution2D = SampleResolution2D.High, AntiAliasing = AntiAliasingLevel.Max, FrameCapFps = 0
            },
            ConfigurationMode.Custom => throw new ArgumentException("Custom is a label for edited settings and cannot be applied directly.", nameof(mode)),
            _ => throw new ArgumentOutOfRangeException(nameof(mode))
        };
    }

    public static ConfigurationSettings Preset(ConfigurationMode mode) => Apply(new ConfigurationSettings(), mode);

    /// <summary>UltraPerform keeps the graphs at 60 frames a second; it lowers what each frame costs, not how many frames there are.</summary>
    public const int UltraPerformFrameCapFps = 60;

    /// <summary>The frame cap UltraPerform set before it moved to <see cref="UltraPerformFrameCapFps"/>.</summary>
    internal const int EarlierUltraPerformFrameCapFps = 30;

    /// <summary>
    /// Settings saved while UltraPerform capped frames at <see cref="EarlierUltraPerformFrameCapFps"/> read as that mode
    /// again, at its current cap. Every other value has to match the mode, so a cap someone set by hand alongside other
    /// edits is kept.
    /// </summary>
    internal static ConfigurationSettings UpgradeEarlierUltraPerform(ConfigurationSettings settings) =>
        settings.FrameCapFps == EarlierUltraPerformFrameCapFps && Identify(settings with { FrameCapFps = UltraPerformFrameCapFps }) == ConfigurationMode.UltraPerform
            ? settings with { FrameCapFps = UltraPerformFrameCapFps }
            : settings;

    public static ConfigurationMode Identify(ConfigurationSettings settings)
    {
        ArgumentNullException.ThrowIfNull(settings);
        foreach (var mode in new[] { ConfigurationMode.Balanced, ConfigurationMode.UltraPerform, ConfigurationMode.ResearchPerform })
            if (SameModeValues(settings, Preset(mode))) return mode;
        return ConfigurationMode.Custom;
    }

    private static bool SameModeValues(ConfigurationSettings a, ConfigurationSettings b) =>
        a.Glow == b.Glow && a.Shadows == b.Shadows && a.Transparency == b.Transparency && a.Animations == b.Animations
        && a.Detail3D == b.Detail3D && a.Lighting3D == b.Lighting3D && a.SampleResolution2D == b.SampleResolution2D
        && a.AntiAliasing == b.AntiAliasing && a.FrameCapFps == b.FrameCapFps;

    /// <summary>Restores one section to its defaults, leaving every other section as it was.</summary>
    public static ConfigurationSettings ResetSection(ConfigurationSettings current, ConfigurationSection section)
    {
        ArgumentNullException.ThrowIfNull(current);
        var defaults = ConfigurationSettings.Default;
        return section switch
        {
            ConfigurationSection.Performance => Apply(current, ConfigurationMode.Balanced),
            ConfigurationSection.Modules => current with { DisabledModules = defaults.DisabledModules },
            ConfigurationSection.Graphing2D => current with { GridVisible = defaults.GridVisible, GridDensity = defaults.GridDensity, AxisLabelsVisible = defaults.AxisLabelsVisible },
            ConfigurationSection.Graphing3D => current with { DefaultObject3D = defaults.DefaultObject3D, DefaultView3D = defaults.DefaultView3D, CellCeiling3D = defaults.CellCeiling3D, DefaultRange3D = defaults.DefaultRange3D, DefaultProjection3D = defaults.DefaultProjection3D, Detail3D = defaults.Detail3D, Lighting3D = defaults.Lighting3D, FrameCapFps = defaults.FrameCapFps },
            ConfigurationSection.Notes => current with { NotesFontFamily = defaults.NotesFontFamily, NotesFontSize = defaults.NotesFontSize, AutosaveSeconds = defaults.AutosaveSeconds, RecoverySnapshotRetention = defaults.RecoverySnapshotRetention },
            ConfigurationSection.Math => current with { LogBase = defaults.LogBase, PercentSign = defaults.PercentSign, ResultForms = defaults.ResultForms },
            ConfigurationSection.Appearance => current with { UiScale = defaults.UiScale, Glow = defaults.Glow, Shadows = defaults.Shadows, Transparency = defaults.Transparency, Animations = defaults.Animations, TextButtons = defaults.TextButtons },
            ConfigurationSection.DataAndStorage => current with { SaveLocation = defaults.SaveLocation, HistoryLength = defaults.HistoryLength },
            _ => throw new ArgumentOutOfRangeException(nameof(section))
        };
    }

    public static ConfigurationSettings ResetAll(ConfigurationSettings current) =>
        ConfigurationSettings.Default with { FirstLaunchHandled = current.FirstLaunchHandled };
}
