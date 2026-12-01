using System.Text.Json;
using System.Text.Json.Serialization;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Configuration;

public sealed record ConfigurationLoadResult(ConfigurationSettings Settings, bool WasStored, string? Problem);

public sealed record ConfigurationImportResult(bool Accepted, ConfigurationSettings? Settings, IReadOnlyList<string> Problems);

/// <summary>
/// Reads and writes the configuration as versioned JSON. The same format is used for the
/// stored file and for export and import, so a configuration copied to another machine is
/// exactly what that machine would have saved itself.
/// </summary>
public sealed class ConfigurationStore
{
    public const string FileName = "configuration.json";
    public const string Format = "ves-me-configuration";

    private static readonly JsonSerializerOptions Options = new()
    {
        WriteIndented = true,
        Converters = { new JsonStringEnumConverter(allowIntegerValues: false) },
        UnmappedMemberHandling = JsonUnmappedMemberHandling.Skip
    };

    private sealed class Envelope
    {
        public string? Format { get; set; }
        public int Version { get; set; }
        public ConfigurationDto? Settings { get; set; }
    }

    private sealed class ConfigurationDto
    {
        public bool? Glow { get; set; }
        public bool? Shadows { get; set; }
        public bool? Transparency { get; set; }
        public bool? TextButtons { get; set; }
        public AnimationLevel? Animations { get; set; }
        public Detail3D? Detail3D { get; set; }
        public Lighting3D? Lighting3D { get; set; }
        public SampleResolution2D? SampleResolution2D { get; set; }
        public AntiAliasingLevel? AntiAliasing { get; set; }
        public FrameCap? FrameCap { get; set; }
        public int? FrameCapFps { get; set; }
        public List<string>? DisabledModules { get; set; }
        public bool? GridVisible { get; set; }
        public GridDensity? GridDensity { get; set; }
        public bool? AxisLabelsVisible { get; set; }
        public string? Detail2D { get; set; }
        public string? DefaultObject3D { get; set; }
        public string? DefaultView3D { get; set; }
        public int? CellCeiling3D { get; set; }
        public double? DefaultRange3D { get; set; }
        public Projection3D? DefaultProjection3D { get; set; }
        public string? NotesFontFamily { get; set; }
        public double? NotesFontSize { get; set; }
        public int? AutosaveSeconds { get; set; }
        public int? RecoverySnapshotRetention { get; set; }
        public LogBase? LogBase { get; set; }
        public PercentSign? PercentSign { get; set; }
        public ResultForms? ResultForms { get; set; }
        public double? UiScale { get; set; }
        public string? SaveLocation { get; set; }
        public int? HistoryLength { get; set; }
        public bool? FirstLaunchHandled { get; set; }
    }

    private readonly string _path;
    private readonly AtomicFileStore _files = new();

    public ConfigurationStore(string directory)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(directory);
        _path = Path.Combine(directory, FileName);
    }

    public static string DefaultDirectory(string localAppDataRoot)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(localAppDataRoot);
        return Path.Combine(localAppDataRoot, "Volta", "MathEngine");
    }

    public string FilePath => _path;

    /// <summary>Loads the stored configuration. A missing file is a first launch; an unreadable or invalid one falls back to defaults and says why.</summary>
    public ConfigurationLoadResult Load()
    {
        if (!File.Exists(_path)) return new(ConfigurationSettings.Default, false, null);
        string text;
        try { text = File.ReadAllText(_path); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException)
        {
            return new(ConfigurationSettings.Default, true, $"The stored configuration could not be read ({exception.GetType().Name}); defaults are in use.");
        }
        var parsed = Parse(text);
        return parsed.Accepted
            ? new(parsed.Settings!, true, null)
            : new(ConfigurationSettings.Default, true, "The stored configuration was not valid and was ignored: " + string.Join(" ", parsed.Problems));
    }

    public void Save(ConfigurationSettings settings) => _files.Save(_path, Serialize(settings));

    /// <summary>Writes the configuration to any path for transfer to another machine. First-launch state is not exported.</summary>
    public void Export(ConfigurationSettings settings, string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _files.Save(path, Serialize(settings with { FirstLaunchHandled = false }));
    }

    /// <summary>Reads a configuration file. Nothing is changed; the caller decides whether to adopt and save the result.</summary>
    public ConfigurationImportResult Import(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        string text;
        try { text = File.ReadAllText(path); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException)
        {
            return new(false, null, [$"The file could not be read ({exception.GetType().Name})."]);
        }
        return Parse(text);
    }

    public static string Serialize(ConfigurationSettings settings)
    {
        ArgumentNullException.ThrowIfNull(settings);
        var problems = settings.Validate();
        if (problems.Count > 0) throw new ArgumentException("The configuration is not valid: " + string.Join(" ", problems), nameof(settings));
        var envelope = new Envelope
        {
            Format = Format,
            Version = ConfigurationSettings.CurrentVersion,
            Settings = new ConfigurationDto
            {
                Glow = settings.Glow, Shadows = settings.Shadows, Transparency = settings.Transparency, TextButtons = settings.TextButtons, Animations = settings.Animations,
                Detail3D = settings.Detail3D, Lighting3D = settings.Lighting3D, SampleResolution2D = settings.SampleResolution2D,
                AntiAliasing = settings.AntiAliasing, FrameCapFps = settings.FrameCapFps,
                DisabledModules = settings.DisabledModules.OrderBy(id => id, StringComparer.Ordinal).ToList(),
                GridVisible = settings.GridVisible, GridDensity = settings.GridDensity, AxisLabelsVisible = settings.AxisLabelsVisible, Detail2D = settings.Detail2D,
                DefaultObject3D = settings.DefaultObject3D, DefaultView3D = settings.DefaultView3D, CellCeiling3D = settings.CellCeiling3D, DefaultRange3D = settings.DefaultRange3D, DefaultProjection3D = settings.DefaultProjection3D,
                NotesFontFamily = settings.NotesFontFamily, NotesFontSize = settings.NotesFontSize, AutosaveSeconds = settings.AutosaveSeconds, RecoverySnapshotRetention = settings.RecoverySnapshotRetention,
                LogBase = settings.LogBase, PercentSign = settings.PercentSign, ResultForms = settings.ResultForms,
                UiScale = settings.UiScale, SaveLocation = settings.SaveLocation, HistoryLength = settings.HistoryLength, FirstLaunchHandled = settings.FirstLaunchHandled
            }
        };
        return JsonSerializer.Serialize(envelope, Options);
    }

    public static ConfigurationImportResult Parse(string text)
    {
        if (string.IsNullOrWhiteSpace(text)) return Rejected("The file is empty.");
        Envelope? envelope;
        try { envelope = JsonSerializer.Deserialize<Envelope>(text, Options); }
        catch (JsonException) { return Rejected("The file is not a valid configuration file."); }
        if (envelope is null || envelope.Format != Format || envelope.Settings is null) return Rejected("The file is not a configuration file for this application.");
        if (envelope.Version != ConfigurationSettings.CurrentVersion) return Rejected($"The configuration file version {envelope.Version} is not supported.");

        var dto = envelope.Settings;
        var disabled = new HashSet<string>(dto.DisabledModules ?? [], StringComparer.Ordinal);
        var d = ConfigurationSettings.Default;
        var settings = new ConfigurationSettings
        {
            Glow = dto.Glow ?? d.Glow, Shadows = dto.Shadows ?? d.Shadows, Transparency = dto.Transparency ?? d.Transparency, TextButtons = dto.TextButtons ?? d.TextButtons,
            Animations = dto.Animations ?? d.Animations, Detail3D = dto.Detail3D ?? d.Detail3D, Lighting3D = dto.Lighting3D ?? d.Lighting3D,
            SampleResolution2D = dto.SampleResolution2D ?? d.SampleResolution2D, AntiAliasing = dto.AntiAliasing ?? d.AntiAliasing, FrameCapFps = dto.FrameCapFps ?? dto.FrameCap switch { FrameCap.Fps30 => 30, FrameCap.Fps60 => 60, FrameCap.DisplayRate => 0, _ => d.FrameCapFps },
            DisabledModules = disabled,
            GridVisible = dto.GridVisible ?? d.GridVisible, GridDensity = dto.GridDensity ?? d.GridDensity, AxisLabelsVisible = dto.AxisLabelsVisible ?? d.AxisLabelsVisible,
            Detail2D = dto.Detail2D is { } detail2D && VoltaMathEngine.Graphing.Graph2DDetailProfile.Levels.Any(level => level.Name == detail2D) ? detail2D : dto.SampleResolution2D switch { SampleResolution2D.Low => "Draft", SampleResolution2D.High => "High", _ => d.Detail2D },
            DefaultObject3D = dto.DefaultObject3D ?? d.DefaultObject3D, DefaultView3D = dto.DefaultView3D ?? d.DefaultView3D, CellCeiling3D = dto.CellCeiling3D ?? d.CellCeiling3D, DefaultRange3D = dto.DefaultRange3D ?? d.DefaultRange3D,
            DefaultProjection3D = dto.DefaultProjection3D ?? d.DefaultProjection3D,
            NotesFontFamily = dto.NotesFontFamily ?? d.NotesFontFamily, NotesFontSize = dto.NotesFontSize ?? d.NotesFontSize,
            AutosaveSeconds = dto.AutosaveSeconds ?? d.AutosaveSeconds, RecoverySnapshotRetention = dto.RecoverySnapshotRetention ?? d.RecoverySnapshotRetention,
            LogBase = dto.LogBase ?? d.LogBase, PercentSign = dto.PercentSign ?? d.PercentSign, ResultForms = dto.ResultForms ?? d.ResultForms,
            UiScale = dto.UiScale ?? d.UiScale, SaveLocation = dto.SaveLocation, HistoryLength = dto.HistoryLength ?? d.HistoryLength,
            FirstLaunchHandled = dto.FirstLaunchHandled ?? d.FirstLaunchHandled
        };
        var problems = settings.Validate();
        if (problems.Count > 0) return new(false, null, problems);
        return new(true, ConfigurationModes.UpgradeEarlierUltraPerform(settings with { DisabledModules = ModuleRegistry.Normalize(disabled) }), []);
    }

    private static ConfigurationImportResult Rejected(string problem) => new(false, null, [problem]);
}
