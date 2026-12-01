using System.Text.Json;

namespace VoltaMathEngine.Reliability;

public sealed record CrashState(
    string CorrelationId,
    string Component,
    string FailureCategory,
    string ApplicationVersion,
    string LifecycleState,
    bool ActiveOperation,
    bool WorkspaceDirty,
    string? RecoveryReference,
    string TechnicalDiagnostic)
{
    public string Serialize(int maxLength = 4096)
    {
        if (maxLength <= 0) throw new ArgumentOutOfRangeException(nameof(maxLength));
        var bounded = this with
        {
            CorrelationId = LimitField(CorrelationId, maxLength),
            Component = LimitField(Component, maxLength),
            FailureCategory = LimitField(FailureCategory, maxLength),
            ApplicationVersion = LimitField(ApplicationVersion, maxLength),
            LifecycleState = LimitField(LifecycleState, maxLength),
            RecoveryReference = LimitOptionalField(RecoveryReference, maxLength),
            TechnicalDiagnostic = LimitField(TechnicalDiagnostic, maxLength)
        };
        var json = JsonSerializer.Serialize(bounded);
        while (json.Length > maxLength)
        {
            var fieldIndex = LongestField(bounded);
            if (fieldIndex < 0) throw new ArgumentOutOfRangeException(nameof(maxLength), "Maximum length is too small for a valid crash-state document.");
            var current = GetField(bounded, fieldIndex)!;
            bounded = SetField(bounded, fieldIndex, ShortenField(current, Math.Max(1, json.Length - maxLength)));
            json = JsonSerializer.Serialize(bounded);
        }

        return json;
    }

    private static string LimitField(string value, int maximumLength)
        => value.Length <= maximumLength ? value : ShortenField(value, value.Length - maximumLength);

    private static string? LimitOptionalField(string? value, int maximumLength)
        => value is null || value.Length <= maximumLength ? value : ShortenField(value, value.Length - maximumLength);

    private static string ShortenField(string value, int charactersToRemove)
    {
        var length = Math.Max(0, value.Length - charactersToRemove);
        if (length > 0 && char.IsHighSurrogate(value[length - 1])) length--;
        return value[..length];
    }

    private static int LongestField(CrashState state)
    {
        var fields = new[] { state.CorrelationId, state.Component, state.FailureCategory, state.ApplicationVersion, state.LifecycleState, state.RecoveryReference, state.TechnicalDiagnostic };
        var longest = -1;
        for (var index = 0; index < fields.Length; index++)
            if (fields[index] is { Length: > 0 } value && (longest < 0 || value.Length > fields[longest]!.Length)) longest = index;
        return longest;
    }

    private static string? GetField(CrashState state, int index) => index switch
    {
        0 => state.CorrelationId,
        1 => state.Component,
        2 => state.FailureCategory,
        3 => state.ApplicationVersion,
        4 => state.LifecycleState,
        5 => state.RecoveryReference,
        6 => state.TechnicalDiagnostic,
        _ => throw new ArgumentOutOfRangeException(nameof(index))
    };

    private static CrashState SetField(CrashState state, int index, string value) => index switch
    {
        0 => state with { CorrelationId = value },
        1 => state with { Component = value },
        2 => state with { FailureCategory = value },
        3 => state with { ApplicationVersion = value },
        4 => state with { LifecycleState = value },
        5 => state with { RecoveryReference = value },
        6 => state with { TechnicalDiagnostic = value },
        _ => throw new ArgumentOutOfRangeException(nameof(index))
    };
}

public sealed class CrashStateCapture
{
    public CrashState Capture(string correlationId, string component, string category, string version, string lifecycleState, bool activeOperation, bool workspaceDirty, string? recoveryReference, Exception? error = null)
    {
        var diagnostic = error is null ? "none" : $"exception-type={error.GetType().Name}";
        return new(
            new string((correlationId ?? "unknown").Where(char.IsLetterOrDigit).Take(64).ToArray()),
            new string((component ?? "unknown").Where(char.IsLetterOrDigit).Take(64).ToArray()),
            new string((category ?? "unknown").Where(char.IsLetterOrDigit).Take(64).ToArray()),
            new string((version ?? "unknown").Where(char.IsLetterOrDigit).Take(32).ToArray()),
            new string((lifecycleState ?? "unknown").Where(char.IsLetterOrDigit).Take(32).ToArray()),
            activeOperation,
            workspaceDirty,
            recoveryReference is null ? null : new string(recoveryReference.Where(char.IsLetterOrDigit).Take(128).ToArray()),
            diagnostic);
    }
}
