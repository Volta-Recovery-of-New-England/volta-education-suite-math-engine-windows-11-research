namespace VoltaMathEngine.Installation;

public enum FirstRunState { Initialized, AlreadyInitialized, Failed }
public sealed record FirstRunResult(FirstRunState State, bool AiEnabled, string? Diagnostic);

public sealed class FirstRunInitializer
{
    public FirstRunResult Initialize(InstallationLayout layout, bool enableAiByDefault = false)
    {
        string? aiConfigurationTemporaryFile = null;
        string? markerTemporaryFile = null;
        try
        {
            layout.EnsureUserDirectories();
            var marker = Path.Combine(layout.ConfigurationRoot, "initialized.marker");
            if (File.Exists(marker)) return new(FirstRunState.AlreadyInitialized, File.Exists(Path.Combine(layout.ConfigurationRoot, "ai-enabled")), null);
            if (enableAiByDefault)
            {
                var aiConfiguration = Path.Combine(layout.ConfigurationRoot, "ai-enabled");
                aiConfigurationTemporaryFile = aiConfiguration + "." + Guid.NewGuid().ToString("N") + ".tmp";
                File.WriteAllText(aiConfigurationTemporaryFile, "optional");
                File.Move(aiConfigurationTemporaryFile, aiConfiguration, overwrite: true);
                aiConfigurationTemporaryFile = null;
            }
            markerTemporaryFile = marker + "." + Guid.NewGuid().ToString("N") + ".tmp";
            File.WriteAllText(markerTemporaryFile, "initialized");
            File.Move(markerTemporaryFile, marker);
            markerTemporaryFile = null;
            return new(FirstRunState.Initialized, enableAiByDefault, null);
        }
        catch (Exception error) { return new(FirstRunState.Failed, false, error.GetType().Name); }
        finally
        {
            DeleteTemporaryFile(aiConfigurationTemporaryFile);
            DeleteTemporaryFile(markerTemporaryFile);
        }
    }

    private static void DeleteTemporaryFile(string? path)
    {
        if (path is null) return;
        try { File.Delete(path); }
        catch (IOException) { }
        catch (UnauthorizedAccessException) { }
    }
}
