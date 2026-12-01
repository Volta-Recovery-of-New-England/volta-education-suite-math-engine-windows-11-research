namespace VoltaMathEngine.Benchmark;

/// <summary>An application the user is running, as the benchmark sees it.</summary>
public sealed record RunningApp(int ProcessId, string ProcessName, string WindowTitle, long WorkingSetBytes);

/// <summary>
/// Picks the applications a person can be offered to close before a benchmark. Only programs with a visible window
/// qualify, so nothing that works in the background is touched. System components, the shell, security software,
/// terminals, coding tools and this program (and every program that started it) are never offered, because closing
/// them could lose work or end the session that launched the benchmark.
/// </summary>
public static class BenchmarkResourcePolicy
{
    private static readonly HashSet<string> Protected = new(StringComparer.OrdinalIgnoreCase)
    {
        "system", "idle", "registry", "smss", "csrss", "wininit", "winlogon", "services", "lsass", "svchost", "dwm", "fontdrvhost",
        "explorer", "sihost", "taskhostw", "ctfmon", "runtimebroker", "searchhost", "searchapp", "startmenuexperiencehost",
        "shellexperiencehost", "textinputhost", "applicationframehost", "systemsettings", "lockapp", "audiodg", "spoolsv", "conhost",
        "msmpeng", "nissrv", "securityhealthsystray", "securityhealthservice", "windowsterminal", "wt", "cmd", "powershell", "pwsh",
        "bash", "wsl", "wslhost", "mintty", "claude", "code", "devenv", "rider64", "idea64", "git", "dotnet", "msbuild",
        "voltamathengine.demo", "taskmgr", "mmc", "msedgewebview2", "widgets", "phoneexperiencehost", "gamebar"
    };

    public static bool IsProtected(string processName) => string.IsNullOrWhiteSpace(processName) || Protected.Contains(processName.Trim());

    /// <summary>Visible-window applications that may be offered, largest memory use first.</summary>
    public static IReadOnlyList<RunningApp> Candidates(IEnumerable<RunningApp> running, IReadOnlySet<int> ancestorsAndSelf)
    {
        ArgumentNullException.ThrowIfNull(running);
        ArgumentNullException.ThrowIfNull(ancestorsAndSelf);
        return [.. running
            .Where(app => !string.IsNullOrWhiteSpace(app.WindowTitle))
            .Where(app => !ancestorsAndSelf.Contains(app.ProcessId) && !IsProtected(app.ProcessName))
            .OrderByDescending(app => app.WorkingSetBytes)
            .ThenBy(app => app.ProcessName, StringComparer.OrdinalIgnoreCase)];
    }
}
