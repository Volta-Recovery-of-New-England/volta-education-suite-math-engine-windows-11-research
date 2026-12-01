using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed record MathRenderRequest(
    ExpressionNode Expression,
    EvaluationResult? Evaluation,
    string? Derivation,
    double AvailableWidth,
    double Scale = 1,
    string AutomationId = "math-renderer");

public sealed record MathRenderAccessibilityMetadata(string AutomationId, string AccessibleName, string Role, bool IsFocusable, double Scale);
public sealed record MathRendererResult(bool IsSuccess, MathRenderLayoutResult? Layout, MathRenderAccessibilityMetadata? Accessibility, string? Diagnostic);

public interface IMathRenderer
{
    MathRendererResult Render(MathRenderRequest request);
}

public sealed class CanonicalMathRenderer : IMathRenderer
{
    private readonly MathRenderLayoutEngine _layout = new();

    public MathRendererResult Render(MathRenderRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        try
        {
            var items = new List<MathRenderItem> { new("expression", ExpressionSourceSerializer.Serialize(request.Expression), MathVisualState.Expression) };
            if (request.Evaluation is not null) items.Add(new("result", request.Evaluation.IsSuccess ? request.Evaluation.Value!.ToString() : request.Evaluation.Diagnostic ?? "evaluation-failed", request.Evaluation.IsSuccess ? MathVisualState.Result : MathVisualState.Error));
            if (!string.IsNullOrWhiteSpace(request.Derivation)) items.Add(new("derivation", request.Derivation, MathVisualState.Derivation));
            var presentation = _layout.Layout(items, request.AvailableWidth, request.Scale, wrapLongItems: true);
            var expressionSource = ExpressionSourceSerializer.Serialize(request.Expression);
            var expressionLayout = new CanonicalExpressionLayoutEngine().Layout(request.Expression, new ExpressionLayoutOptions(request.Scale), expressionSource);
            var layout = presentation with { ExpressionBoxes = expressionLayout.Boxes, ExpressionDecorations = expressionLayout.Decorations };
            if (!layout.IsValid) return new(false, layout, null, "render-layout-invalid");
            var accessibility = new MathRenderAccessibilityMetadata(request.AutomationId, "Mathematical expression", "math", false, request.Scale);
            return new(true, layout, accessibility, null);
        }
        catch (Exception error) { return new(false, null, null, error.Message); }
    }
}
