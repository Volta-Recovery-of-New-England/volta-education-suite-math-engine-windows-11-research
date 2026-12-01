using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Verification;

public sealed record RenderedExplanationStep(
    bool IsSuccess,
    StepExplanation Explanation,
    MathRendererResult? Before,
    MathRendererResult? After,
    string? Diagnostic);

/// <summary>Renders both sides through the shared math renderer while retaining operation and assumption metadata.</summary>
public sealed class StepExplanationRenderer
{
    public RenderedExplanationStep Render(StepExplanation explanation, IMathRenderer renderer, double availableWidth, double scale = 1)
    {
        ArgumentNullException.ThrowIfNull(explanation);
        ArgumentNullException.ThrowIfNull(renderer);
        if (!double.IsFinite(availableWidth) || availableWidth <= 0 || !double.IsFinite(scale) || scale <= 0)
            throw new ArgumentOutOfRangeException(nameof(availableWidth));
        var before = renderer.Render(new(explanation.Before, null, null, availableWidth, scale, "derivation-before"));
        if (before is null || !before.IsSuccess || before.Layout is null || !before.Layout.IsValid || before.Accessibility is null)
            return new(false, explanation, before, null, before?.Diagnostic ?? "before-expression-render-failed");
        var after = renderer.Render(new(explanation.After, null, null, availableWidth, scale, "derivation-after"));
        if (after is null || !after.IsSuccess || after.Layout is null || !after.Layout.IsValid || after.Accessibility is null)
            return new(false, explanation, before, after, after?.Diagnostic ?? "after-expression-render-failed");
        return new(true, explanation, before, after, null);
    }
}
