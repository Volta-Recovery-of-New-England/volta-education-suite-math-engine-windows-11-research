namespace VoltaMathEngine.Ui;

public static class MotionPreferences
{
    private static readonly AsyncLocal<bool> ReducedMotionState = new();

    public static bool ReducedMotion
    {
        get => ReducedMotionState.Value;
        set => ReducedMotionState.Value = value;
    }
}

public enum UiMotionEasing { Linear, EaseOut, EaseInOut }

public sealed record MotionTransitionSpec(TimeSpan Duration, UiMotionEasing Easing = UiMotionEasing.EaseOut, bool ReducedMotion = false)
{
    public MotionTransitionSpec Validate()
    {
        if (Duration < TimeSpan.Zero || Duration > TimeSpan.FromSeconds(2)) throw new ArgumentOutOfRangeException(nameof(Duration));
        return this;
    }
}

public sealed class MotionTransitionController
{
    private MotionTransitionSpec? _spec;
    public bool IsActive { get; private set; }
    public double Progress { get; private set; }

    public void Start(MotionTransitionSpec spec)
    {
        _spec = spec.Validate();
        IsActive = true;
        Progress = 0;
        if (_spec.ReducedMotion || _spec.Duration == TimeSpan.Zero) Complete();
    }

    public double Advance(TimeSpan elapsed)
    {
        if (!IsActive || _spec is null) return Progress;
        var raw = Math.Clamp(elapsed.TotalMilliseconds / _spec.Duration.TotalMilliseconds, 0, 1);
        Progress = _spec.Easing switch
        {
            UiMotionEasing.Linear => raw,
            UiMotionEasing.EaseInOut => raw < 0.5 ? 4 * raw * raw * raw : 1 - (Math.Pow(-2 * raw + 2, 3) / 2),
            _ => 1 - Math.Pow(1 - raw, 3)
        };
        if (raw >= 1) Complete();
        return Progress;
    }

    public void Cancel() => Complete();

    private void Complete()
    {
        Progress = 1;
        IsActive = false;
    }
}
