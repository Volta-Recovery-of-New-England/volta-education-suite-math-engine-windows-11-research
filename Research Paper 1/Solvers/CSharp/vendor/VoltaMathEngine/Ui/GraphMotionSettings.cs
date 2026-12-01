namespace VoltaMathEngine.Ui;

public enum GraphPlaybackDirection
{
    Forward,
    Reverse
}

public enum GraphParameterPlaybackScope
{
    Selected,
    All
}

public sealed record GraphMotionSettings(
    bool Enabled = true,
    double TransitionSpeed = 1,
    double RedrawSpeed = 1,
    double ViewportSpeed = 1,
    double MarkerSpeed = 1,
    bool TrailsEnabled = false,
    double TrailDecay = .82,
    double PlaybackSpeed = 1,
    GraphPlaybackDirection PlaybackDirection = GraphPlaybackDirection.Forward,
    bool PlaybackLoops = false,
    GraphParameterPlaybackScope PlaybackScope = GraphParameterPlaybackScope.Selected)
{
    public GraphMotionSettings Validate()
    {
        ValidateSpeed(TransitionSpeed, nameof(TransitionSpeed));
        ValidateSpeed(RedrawSpeed, nameof(RedrawSpeed));
        ValidateSpeed(ViewportSpeed, nameof(ViewportSpeed));
        ValidateSpeed(MarkerSpeed, nameof(MarkerSpeed));
        ValidateSpeed(PlaybackSpeed, nameof(PlaybackSpeed));
        if (!double.IsFinite(TrailDecay) || TrailDecay is <= 0 or > 1)
            throw new ArgumentOutOfRangeException(nameof(TrailDecay));
        return this;
    }

    public TimeSpan Duration(TimeSpan baseline, GraphMotionCategory category)
    {
        Validate();
        if (!Enabled || MotionPreferences.ReducedMotion) return TimeSpan.Zero;
        var speed = category switch
        {
            GraphMotionCategory.Viewport => ViewportSpeed,
            GraphMotionCategory.Redraw => RedrawSpeed,
            GraphMotionCategory.Marker => MarkerSpeed,
            _ => TransitionSpeed
        };
        return TimeSpan.FromMilliseconds(Math.Clamp(baseline.TotalMilliseconds / speed, 1, 2000));
    }

    public TimeSpan PlaybackInterval(TimeSpan baseline)
    {
        Validate();
        return TimeSpan.FromMilliseconds(Math.Clamp(baseline.TotalMilliseconds / PlaybackSpeed, 1, 2000));
    }

    private static void ValidateSpeed(double value, string name)
    {
        if (!double.IsFinite(value) || value is < .1 or > 4) throw new ArgumentOutOfRangeException(name);
    }
}

public enum GraphMotionCategory
{
    Transition,
    Redraw,
    Viewport,
    Marker
}
