namespace VoltaMathEngine.Reliability;

public enum RecoveryDetectionState { NoRecovery, Available, Ambiguous, Invalid }
public sealed record RecoveryDetectionResult(RecoveryDetectionState State, string? RecoveryReference, string? Diagnostic);

public sealed class StartupRecoveryDetector
{
    public RecoveryDetectionResult Inspect(string markerPath, string snapshotPath, string? cleanShutdownMarkerPath = null)
    {
        if (string.IsNullOrWhiteSpace(markerPath) || string.IsNullOrWhiteSpace(snapshotPath)) throw new ArgumentException("Recovery paths are required.");
        if (cleanShutdownMarkerPath is not null && File.Exists(cleanShutdownMarkerPath) && !File.Exists(markerPath)) return new(RecoveryDetectionState.NoRecovery, null, null);
        if (!File.Exists(markerPath) && !File.Exists(snapshotPath)) return new(RecoveryDetectionState.NoRecovery, null, null);
        if (File.Exists(markerPath) && !File.Exists(snapshotPath)) return new(RecoveryDetectionState.Ambiguous, null, "crash-marker-without-snapshot");
        if (!File.Exists(markerPath) && File.Exists(snapshotPath)) return new(RecoveryDetectionState.Ambiguous, null, "snapshot-without-crash-marker");
        var marker = ReadBoundedText(markerPath, 128)?.Trim();
        var snapshot = ReadBoundedText(snapshotPath, 4096)?.Trim();
        if (marker is null || snapshot is null || marker.Length == 0 || snapshot.Length == 0) return new(RecoveryDetectionState.Invalid, null, "recovery-artifact-bounds-invalid");
        return new(RecoveryDetectionState.Available, new string(marker.Where(char.IsLetterOrDigit).Take(128).ToArray()), null);
    }

    private static string? ReadBoundedText(string path, int maximumLength)
    {
        using var stream = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read);
        using var reader = new StreamReader(stream, detectEncodingFromByteOrderMarks: true);
        var buffer = new char[maximumLength + 1];
        var read = 0;
        while (read < buffer.Length)
        {
            var count = reader.Read(buffer, read, buffer.Length - read);
            if (count == 0) break;
            read += count;
        }

        return read > maximumLength ? null : new string(buffer, 0, read);
    }
}
