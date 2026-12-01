namespace VoltaMathEngine.Installation;

public sealed record InstallationLayout(string ApplicationRoot, string WorkspaceRoot, string ModelsRoot, string CacheRoot, string ConfigurationRoot)
{
    public static InstallationLayout ForUser(string applicationName = "VoltaMathEngine")
    {
        if (string.IsNullOrWhiteSpace(applicationName) || applicationName.IndexOfAny(Path.GetInvalidFileNameChars()) >= 0) throw new ArgumentException("Application name is invalid.", nameof(applicationName));
        var local = Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData);
        var documents = Environment.GetFolderPath(Environment.SpecialFolder.MyDocuments);
        var app = Path.Combine(local, applicationName);
        return new(app, Path.Combine(documents, applicationName, "Workspaces"), Path.Combine(local, applicationName, "Models"), Path.Combine(local, applicationName, "Cache"), Path.Combine(local, applicationName, "Configuration"));
    }
    public IReadOnlyList<string> AllDirectories => [ApplicationRoot, WorkspaceRoot, ModelsRoot, CacheRoot, ConfigurationRoot];
    public void EnsureUserDirectories() { foreach (var directory in AllDirectories) Directory.CreateDirectory(directory); }
}

public sealed record UninstallPlan(bool RemoveApplicationFiles, bool PreserveWorkspaces, bool PreserveModels, bool PreserveConfiguration);
