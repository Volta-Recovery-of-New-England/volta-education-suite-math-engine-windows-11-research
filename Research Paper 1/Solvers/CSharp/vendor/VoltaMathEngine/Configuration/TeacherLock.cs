using System.Security.Cryptography;
using System.Text.Json;

namespace VoltaMathEngine.Configuration;

/// <summary>A stored teacher PIN: a salted PBKDF2 hash, never the PIN itself.</summary>
public sealed record TeacherPinRecord(int Iterations, string Salt, string Hash);

public enum TeacherPinFailure { None, TooShort, TooLong, NotDigits }

/// <summary>Creates and verifies teacher PINs. Verification is constant time and a wrong PIN reveals nothing about the right one.</summary>
public static class TeacherPin
{
    public const int MinimumLength = 4;
    public const int MaximumLength = 12;
    public const int DefaultIterations = 210_000;
    private const int SaltBytes = 16;
    private const int HashBytes = 32;

    public static TeacherPinFailure Check(string? pin)
    {
        if (string.IsNullOrEmpty(pin) || pin.Length < MinimumLength) return TeacherPinFailure.TooShort;
        if (pin.Length > MaximumLength) return TeacherPinFailure.TooLong;
        return pin.All(char.IsAsciiDigit) ? TeacherPinFailure.None : TeacherPinFailure.NotDigits;
    }

    public static TeacherPinRecord Create(string pin, int iterations = DefaultIterations)
    {
        if (Check(pin) != TeacherPinFailure.None) throw new ArgumentException("The PIN must be 4 to 12 digits.", nameof(pin));
        if (iterations < 1) throw new ArgumentOutOfRangeException(nameof(iterations));
        var salt = RandomNumberGenerator.GetBytes(SaltBytes);
        return new(iterations, Convert.ToBase64String(salt), Convert.ToBase64String(Derive(pin, salt, iterations)));
    }

    public static bool Verify(string? pin, TeacherPinRecord? record)
    {
        if (record is null || string.IsNullOrEmpty(pin) || record.Iterations < 1) return false;
        try
        {
            var expected = Convert.FromBase64String(record.Hash);
            return CryptographicOperations.FixedTimeEquals(Derive(pin, Convert.FromBase64String(record.Salt), record.Iterations), expected);
        }
        catch (FormatException) { return false; }
    }

    private static byte[] Derive(string pin, byte[] salt, int iterations)
        => Rfc2898DeriveBytes.Pbkdf2(pin, salt, iterations, HashAlgorithmName.SHA256, HashBytes);
}

/// <summary>
/// Holds the lock outside <see cref="ConfigurationSettings"/> so that resetting or importing settings cannot clear it.
/// While locked, settings can be viewed but not changed.
/// </summary>
public sealed class TeacherLockStore
{
    public const string FileName = "teacher-lock.json";
    private readonly string _path;
    private TeacherPinRecord? _record;

    public TeacherLockStore(string directory)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(directory);
        _path = Path.Combine(directory, FileName);
        Load();
    }

    public bool HasPin => _record is not null;

    /// <summary>True from the moment a PIN exists until it is verified for this session.</summary>
    public bool IsLocked { get; private set; }

    private void Load()
    {
        try
        {
            if (!File.Exists(_path)) return;
            _record = JsonSerializer.Deserialize<TeacherPinRecord>(File.ReadAllText(_path));
            if (_record is { Iterations: >= 1, Salt.Length: > 0, Hash.Length: > 0 }) IsLocked = true;
            else { _record = new(1, "", ""); IsLocked = true; }
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException)
        {
            // An unreadable lock file must not silently unlock a classroom machine.
            _record = new(1, "", "");
            IsLocked = true;
        }
    }

    public TeacherPinFailure SetPin(string pin, string? currentPin = null)
    {
        var failure = TeacherPin.Check(pin);
        if (failure != TeacherPinFailure.None) return failure;
        if (HasPin && !TeacherPin.Verify(currentPin, _record)) throw new UnauthorizedAccessException("The current PIN is required to change it.");
        _record = TeacherPin.Create(pin);
        Save();
        IsLocked = true;
        return TeacherPinFailure.None;
    }

    public bool Unlock(string? pin)
    {
        if (!HasPin) return true;
        if (!TeacherPin.Verify(pin, _record)) return false;
        IsLocked = false;
        return true;
    }

    public void Lock() { if (HasPin) IsLocked = true; }

    public bool RemovePin(string? pin)
    {
        if (!HasPin) return true;
        if (!TeacherPin.Verify(pin, _record)) return false;
        _record = null;
        IsLocked = false;
        try { File.Delete(_path); } catch (IOException) { }
        return true;
    }

    private void Save()
    {
        Directory.CreateDirectory(Path.GetDirectoryName(_path)!);
        var temporary = _path + ".tmp";
        File.WriteAllText(temporary, JsonSerializer.Serialize(_record));
        File.Move(temporary, _path, true);
    }
}
