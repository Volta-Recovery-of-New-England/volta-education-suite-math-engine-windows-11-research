using System.Text.Json;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

public enum LabRegion { Input, Result, Trace, Context, Assistant }

public enum LabDestination { Lab, Homepage, SavedWorkspaces }

/// <summary>Where one region sits and how large it is. Size is a fraction of the window, kept inside a safe range.</summary>
public sealed record LabRegionLayout(bool Visible, double Size);

/// <summary>
/// Region visibility and sizes for the lab. The input region can be resized but never hidden,
/// so the user can always type. State round-trips through JSON and falls back to defaults on bad data.
/// </summary>
public sealed class LabWorkspaceShell
{
    public const double MinimumSize = 0.1;
    public const double MaximumSize = 0.9;
    private readonly Dictionary<LabRegion, LabRegionLayout> _regions = Defaults();

    public LabDestination Destination { get; private set; } = LabDestination.Lab;
    public IReadOnlyDictionary<LabRegion, LabRegionLayout> Regions => _regions;

    private static Dictionary<LabRegion, LabRegionLayout> Defaults() => new()
    {
        [LabRegion.Input] = new(true, 0.3),
        [LabRegion.Result] = new(true, 0.4),
        [LabRegion.Trace] = new(false, 0.3),
        [LabRegion.Context] = new(false, 0.25),
        [LabRegion.Assistant] = new(false, 0.3)
    };

    public bool SetVisible(LabRegion region, bool visible)
    {
        if (!Enum.IsDefined(region)) throw new ArgumentOutOfRangeException(nameof(region));
        if (region == LabRegion.Input && !visible) return false;
        _regions[region] = _regions[region] with { Visible = visible };
        return true;
    }

    public void SetSize(LabRegion region, double size)
    {
        if (!Enum.IsDefined(region)) throw new ArgumentOutOfRangeException(nameof(region));
        if (double.IsNaN(size) || double.IsInfinity(size)) throw new ArgumentOutOfRangeException(nameof(size));
        _regions[region] = _regions[region] with { Size = Math.Clamp(size, MinimumSize, MaximumSize) };
    }

    public void Navigate(LabDestination destination)
    {
        if (!Enum.IsDefined(destination)) throw new ArgumentOutOfRangeException(nameof(destination));
        Destination = destination;
    }

    public string Serialize() => JsonSerializer.Serialize(new Snapshot(Destination, _regions.ToDictionary(pair => pair.Key.ToString(), pair => pair.Value)));

    public static LabWorkspaceShell Restore(string? json)
    {
        var shell = new LabWorkspaceShell();
        if (string.IsNullOrWhiteSpace(json)) return shell;
        try
        {
            var snapshot = JsonSerializer.Deserialize<Snapshot>(json);
            if (snapshot?.Regions is null) return shell;
            foreach (var (name, layout) in snapshot.Regions)
            {
                if (!Enum.TryParse<LabRegion>(name, out var region) || !Enum.IsDefined(region) || layout is null) continue;
                shell.SetVisible(region, layout.Visible);
                if (!double.IsNaN(layout.Size) && !double.IsInfinity(layout.Size)) shell.SetSize(region, layout.Size);
            }

            if (Enum.IsDefined(snapshot.Destination)) shell.Navigate(snapshot.Destination);
        }
        catch (JsonException)
        {
            return new LabWorkspaceShell();
        }

        return shell;
    }

    private sealed record Snapshot(LabDestination Destination, Dictionary<string, LabRegionLayout> Regions);
}

/// <summary>A keyboard chord. Windows keeps some for itself, and the lab refuses to bind them.</summary>
public sealed record LabShortcut(string Command, string Chord);

public sealed class LabShortcutMap
{
    private static readonly HashSet<string> WindowsReserved = new(StringComparer.OrdinalIgnoreCase)
    {
        "Alt+F4", "Alt+Tab", "Ctrl+Alt+Delete", "Ctrl+Shift+Escape", "Win+L", "Win+D", "Win+Tab", "Win+R", "Win+E"
    };

    private readonly Dictionary<string, string> _byCommand = new(StringComparer.Ordinal);

    public LabShortcutMap()
    {
        _byCommand["evaluate"] = "Ctrl+Enter";
        _byCommand["undo"] = "Ctrl+Z";
        _byCommand["redo"] = "Ctrl+Y";
        _byCommand["toggle-trace"] = "Ctrl+T";
        _byCommand["focus-input"] = "Ctrl+L";
    }

    public IReadOnlyList<LabShortcut> All => _byCommand.Select(pair => new LabShortcut(pair.Key, pair.Value)).OrderBy(shortcut => shortcut.Command, StringComparer.Ordinal).ToArray();

    public static bool IsReserved(string chord) => WindowsReserved.Contains(Normalize(chord));

    public static string Normalize(string chord) => string.Join('+', (chord ?? string.Empty).Split('+', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries));

    /// <summary>Returns null on success, or the reason the binding was refused.</summary>
    public LabMessage? TryBind(string command, string chord)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(command);
        var normalized = Normalize(chord);
        if (normalized.Length == 0) throw new ArgumentException("A chord is required.", nameof(chord));
        if (IsReserved(normalized)) return LabMessages.ShortcutReserved;
        if (_byCommand.Any(pair => pair.Value.Equals(normalized, StringComparison.OrdinalIgnoreCase) && pair.Key != command)) return LabMessages.ShortcutInUse;
        _byCommand[command] = normalized;
        return null;
    }

    public string? ChordFor(string command) => _byCommand.GetValueOrDefault(command);
}

/// <summary>Lab preferences. Unknown or invalid stored values are ignored in favour of defaults.</summary>
public sealed record LabPreferences(bool ShowTraceByDefault, bool ConfirmRedirects, bool AiEnabled, double FontScale, bool ShowGraphGrid = true, bool ShowGraphAxisLabels = true)
{
    public const double MinimumFontScale = 0.75;
    public const double MaximumFontScale = 2.0;
    public static LabPreferences Default { get; } = new(false, true, true, 1.0);

    public LabPreferences Normalized() => this with { FontScale = double.IsNaN(FontScale) || double.IsInfinity(FontScale) ? 1.0 : Math.Clamp(FontScale, MinimumFontScale, MaximumFontScale) };
}

public sealed class LabPreferenceStore
{
    private readonly string _path;
    private readonly AtomicFileStore _files = new();

    public LabPreferenceStore(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
    }

    public LabPreferences Load()
    {
        try
        {
            if (!File.Exists(_path)) return LabPreferences.Default;
            return JsonSerializer.Deserialize<LabPreferences>(File.ReadAllText(_path))?.Normalized() ?? LabPreferences.Default;
        }
        catch (Exception exception) when (exception is JsonException or IOException or UnauthorizedAccessException)
        {
            return LabPreferences.Default;
        }
    }

    public void Save(LabPreferences preferences)
    {
        ArgumentNullException.ThrowIfNull(preferences);
        _files.Save(_path, JsonSerializer.Serialize(preferences.Normalized()));
    }

    public LabPreferences Reset()
    {
        Save(LabPreferences.Default);
        return LabPreferences.Default;
    }
}

public sealed record LabWindowPlacement(double Left, double Top, double Width, double Height, bool Maximized);

public sealed record LabScreen(double Left, double Top, double Width, double Height);

/// <summary>Brings a stored window position back onto a screen that still exists, so the lab is never opened off screen.</summary>
public static class LabWindowPlacementRecovery
{
    public const double MinimumWidth = 480;
    public const double MinimumHeight = 360;

    public static LabWindowPlacement Recover(LabWindowPlacement? saved, IReadOnlyList<LabScreen> screens)
    {
        ArgumentNullException.ThrowIfNull(screens);
        var primary = screens.Count > 0 ? screens[0] : new LabScreen(0, 0, 1280, 800);
        if (saved is null || !IsFinite(saved)) return Centered(primary);
        var visible = screens.Any(screen => OverlapWidth(saved, screen) >= 100 && OverlapHeight(saved, screen) >= 50);
        if (!visible) return Centered(primary) with { Maximized = saved.Maximized };
        return saved with { Width = Math.Max(saved.Width, MinimumWidth), Height = Math.Max(saved.Height, MinimumHeight) };
    }

    private static bool IsFinite(LabWindowPlacement p) => new[] { p.Left, p.Top, p.Width, p.Height }.All(double.IsFinite) && p.Width > 0 && p.Height > 0;

    private static double OverlapWidth(LabWindowPlacement p, LabScreen s) => Math.Min(p.Left + p.Width, s.Left + s.Width) - Math.Max(p.Left, s.Left);

    private static double OverlapHeight(LabWindowPlacement p, LabScreen s) => Math.Min(p.Top + p.Height, s.Top + s.Height) - Math.Max(p.Top, s.Top);

    private static LabWindowPlacement Centered(LabScreen screen)
    {
        var width = Math.Min(Math.Max(MinimumWidth, screen.Width * 0.8), screen.Width);
        var height = Math.Min(Math.Max(MinimumHeight, screen.Height * 0.8), screen.Height);
        return new(screen.Left + (screen.Width - width) / 2, screen.Top + (screen.Height - height) / 2, width, height, false);
    }
}

/// <summary>Undo and redo of lab input text, built on the shared history manager.</summary>
public sealed class LabInputHistory
{
    private readonly HistoryManager _history = new();
    private string _text = string.Empty;

    public string Text => _text;
    public bool CanUndo => _history.CanUndo;
    public bool CanRedo => _history.CanRedo;

    public void Set(string? text)
    {
        var before = _text;
        var after = text ?? string.Empty;
        if (before == after) return;
        _history.Execute(new("edit-input", () => _text = after, () => _text = before));
    }

    public void Undo() { if (_history.CanUndo) _history.Undo(); }

    public void Redo() { if (_history.CanRedo) _history.Redo(); }
}
