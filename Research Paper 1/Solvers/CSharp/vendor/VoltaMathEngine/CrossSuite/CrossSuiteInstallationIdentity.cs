// VENDORED SHARED SOURCE - see CrossSuiteEndpoint.cs header.

namespace Volta.CrossSuite.Client;

/// <summary>Persists a non-secret installation identity used for VCS device binding.</summary>
public static class CrossSuiteInstallationIdentity
{
    public static string LoadOrCreate(string path, string prefix)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        ArgumentException.ThrowIfNullOrWhiteSpace(prefix);
        var existing = File.Exists(path) ? File.ReadAllText(path).Trim() : string.Empty;
        if (IsValid(existing, prefix))
            return existing;

        var directory = Path.GetDirectoryName(Path.GetFullPath(path));
        if (!string.IsNullOrWhiteSpace(directory))
            Directory.CreateDirectory(directory);
        var identity = $"{prefix}-{Guid.NewGuid():N}";
        var temporary = path + ".tmp";
        File.WriteAllText(temporary, identity);
        File.Move(temporary, path, true);
        return identity;
    }

    private static bool IsValid(string value, string prefix) =>
        value.StartsWith(prefix + "-", StringComparison.Ordinal)
        && Guid.TryParseExact(value[(prefix.Length + 1)..], "N", out _);
}