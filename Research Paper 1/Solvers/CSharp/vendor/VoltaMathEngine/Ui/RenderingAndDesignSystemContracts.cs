using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ui;

public enum ResultPresentationKind { Exact, Approximate, Symbolic, DomainError, UndefinedError, Failure }
public sealed record ResultPresentation(ResultPresentationKind Kind, string Content, Exactness? Exactness, VerificationStatus Verification, string? Diagnostic, bool HasProvenance);

public static class ResultPresentationMapper
{
    public static ResultPresentation Map(EvaluationResult result, VerificationStatus verification = VerificationStatus.Indeterminate, bool hasProvenance = false)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.IsSuccess) return new(result.Value!.Exactness == Exactness.Exact ? ResultPresentationKind.Exact : ResultPresentationKind.Approximate, result.Value.ToString(), result.Value.Exactness, verification, null, hasProvenance);
        var kind = result.FailureKind switch
        {
            NumericFailureKind.Domain => ResultPresentationKind.DomainError,
            NumericFailureKind.Undefined => ResultPresentationKind.UndefinedError,
            _ => ResultPresentationKind.Failure
        };
        return new(kind, "", null, verification, result.Diagnostic, hasProvenance);
    }
}

public sealed record DerivationPresentationStep(int Number, string Before, string After, string? Rule, IReadOnlyDictionary<string, string> Assumptions, VerificationStatus Verification, bool IsExpanded);
public static class DerivationPresentationMapper
{
    public static IReadOnlyList<DerivationPresentationStep> Map(Derivation derivation, ISet<int>? expandedSteps = null)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        return derivation.Steps.OrderBy(step => step.Number).Select(step => new DerivationPresentationStep(step.Number, step.Transformation.Before.CanonicalForm, step.Transformation.After.CanonicalForm, step.Transformation.RuleId, step.Transformation.Assumptions, step.Verification, expandedSteps?.Contains(step.Number) == true)).ToArray();
    }
}

public sealed record RenderingScaleContext(double DpiScale, double UiScale)
{
    public double EffectiveScale => DpiScale * UiScale;
    public RenderingScaleContext Validate() => DpiScale is > 0 and <= 4 && UiScale is > 0 and <= 4 ? this : throw new ArgumentOutOfRangeException(nameof(DpiScale));
}

public interface IVisualizationSurface : IDisposable
{
    double Width { get; }
    double Height { get; }
    bool IsReady { get; }
    void Resize(double width, double height);
    bool Render(object? content);
}

public sealed class TestVisualizationSurface : IVisualizationSurface
{
    public double Width { get; private set; }
    public double Height { get; private set; }
    public bool IsReady { get; private set; } = true;
    public void Resize(double width, double height) { if (width <= 0 || height <= 0) throw new ArgumentOutOfRangeException(nameof(width)); Width = width; Height = height; }
    public bool Render(object? content) => IsReady && content is not null;
    public void Dispose() => IsReady = false;
}

public sealed record DesignTokens(double CornerRadius, double SurfaceOpacity, double BlurRadius, double Spacing, double MotionDuration, bool ReducedEffects)
{
    public static DesignTokens Default => new(12, .82, 18, 8, .16, false);
    public DesignTokens Validate() => CornerRadius is >= 0 and <= 64 && SurfaceOpacity is >= 0 and <= 1 && BlurRadius is >= 0 and <= 64 && Spacing is >= 0 and <= 128 && MotionDuration is >= 0 and <= 2 ? this : throw new ArgumentOutOfRangeException(nameof(CornerRadius));
    public DesignTokens WithReducedEffects(bool reduced) => reduced ? this with { SurfaceOpacity = 1, BlurRadius = 0, MotionDuration = 0, ReducedEffects = true } : this with { ReducedEffects = false };
}

public enum GlassMaterialRole { PrimarySurface, SecondarySurface, Overlay, ElevatedControl }
public sealed record GlassMaterial(GlassMaterialRole Role, DesignTokens Tokens, bool HasContrastBorder, bool UsesBackdrop)
{
    public GlassMaterial Resolve(bool reducedEffects) => this with { Tokens = Tokens.WithReducedEffects(reducedEffects), UsesBackdrop = UsesBackdrop && !reducedEffects };
}

public enum SurfaceLayerRole { Background, Content, Overlay, Modal }
public sealed record SurfaceLayer(SurfaceLayerRole Role, int ZIndex, bool ClipsContent, GlassMaterialRole Material)
{
    public SurfaceLayer Validate() => ZIndex < 0 ? throw new ArgumentOutOfRangeException(nameof(ZIndex)) : this;
}

public enum ElevationRole { Base, Panel, Control, Overlay, Modal }
public sealed record ElevationToken(ElevationRole Role, int ZIndex, double ShadowOpacity, double HighlightOpacity)
{
    public ElevationToken WithoutEffects() => this with { ShadowOpacity = 0, HighlightOpacity = 1 };
}

public enum LiquidGlassInteractionState { Default, Hover, Pressed, Selected, Focused, Disabled, Unavailable, Restricted, Loading, Warning, Error }

public enum LiquidGlassStateCue { None, Highlight, DepthChange, SelectionMark, FocusRing, DisabledTreatment, UnavailableTreatment, RestrictedTreatment, ProgressIndicator, WarningIndicator, ErrorIndicator }

public sealed record LiquidGlassStateTreatment(
    LiquidGlassInteractionState State,
    LiquidGlassStateCue Cue,
    bool IsInteractive,
    bool IsFocusable)
{
    public LiquidGlassStateTreatment Validate()
    {
        if (State is LiquidGlassInteractionState.Error or LiquidGlassInteractionState.Warning or LiquidGlassInteractionState.Restricted && Cue == LiquidGlassStateCue.None)
            throw new ArgumentException("Error, warning, and restricted states require a non-color cue.");
        if (State is LiquidGlassInteractionState.Disabled or LiquidGlassInteractionState.Unavailable && IsInteractive)
            throw new ArgumentException("Disabled and unavailable states cannot remain interactive.");
        return this;
    }
}

public static class LiquidGlassStateTreatments
{
    public static LiquidGlassStateTreatment Resolve(LiquidGlassInteractionState state) => (state switch
    {
        LiquidGlassInteractionState.Default => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.None, true, true),
        LiquidGlassInteractionState.Hover => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.Highlight, true, true),
        LiquidGlassInteractionState.Pressed => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.DepthChange, true, true),
        LiquidGlassInteractionState.Selected => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.SelectionMark, true, true),
        LiquidGlassInteractionState.Focused => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.FocusRing, true, true),
        LiquidGlassInteractionState.Disabled => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.DisabledTreatment, false, false),
        LiquidGlassInteractionState.Unavailable => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.UnavailableTreatment, false, false),
        LiquidGlassInteractionState.Restricted => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.RestrictedTreatment, false, true),
        LiquidGlassInteractionState.Loading => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.ProgressIndicator, false, true),
        LiquidGlassInteractionState.Warning => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.WarningIndicator, true, true),
        LiquidGlassInteractionState.Error => new LiquidGlassStateTreatment(state, LiquidGlassStateCue.ErrorIndicator, true, true),
        _ => throw new ArgumentOutOfRangeException(nameof(state))
    }).Validate();
}

public sealed record LiquidGlassPrimitiveContract(
    string AutomationId,
    string AccessibleName,
    bool IsFocusable,
    LiquidGlassInteractionState State,
    GlassMaterial Material)
{
    public LiquidGlassPrimitiveContract Validate()
    {
        if (string.IsNullOrWhiteSpace(AutomationId)) throw new ArgumentException("Automation identifier is required.", nameof(AutomationId));
        if (string.IsNullOrWhiteSpace(AccessibleName)) throw new ArgumentException("Accessible name is required.", nameof(AccessibleName));
        Material.Tokens.Validate();
        return this;
    }

    public LiquidGlassPrimitiveContract Resolve(bool reducedEffects) => Validate() with { Material = Material.Resolve(reducedEffects) };
}
