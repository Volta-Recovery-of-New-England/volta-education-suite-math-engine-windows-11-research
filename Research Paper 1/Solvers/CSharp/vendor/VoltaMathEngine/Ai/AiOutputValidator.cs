using System.Text.Json;

namespace VoltaMathEngine.Ai;

public sealed record AiOutputValidation(bool IsValid, string? Diagnostic)
{
    public static AiOutputValidation Valid() => new(true, null);
    public static AiOutputValidation Invalid(string diagnostic) => new(false, diagnostic);
}
public static class AiOutputValidator
{
    public static AiOutputValidation ValidateJson(string json, int maxBytes = 16_384)
    {
        if (string.IsNullOrWhiteSpace(json) || System.Text.Encoding.UTF8.GetByteCount(json) > maxBytes) return AiOutputValidation.Invalid("invalid-or-oversized-output");
        try
        {
            using var document = JsonDocument.Parse(json);
            if (document.RootElement.ValueKind != JsonValueKind.Object) return AiOutputValidation.Invalid("output-envelope-required");
            var allowed = new HashSet<string>(["kind", "content", "evidence"], StringComparer.Ordinal);
            if (document.RootElement.EnumerateObject().Any(property => !allowed.Contains(property.Name))) return AiOutputValidation.Invalid("unexpected-output-field");
            if (!document.RootElement.TryGetProperty("kind", out var kind) || kind.ValueKind != JsonValueKind.String || string.IsNullOrWhiteSpace(kind.GetString())) return AiOutputValidation.Invalid("missing-output-kind");
            if (!document.RootElement.TryGetProperty("content", out var content) || content.ValueKind != JsonValueKind.String || string.IsNullOrWhiteSpace(content.GetString())) return AiOutputValidation.Invalid("missing-output-content");
            return AiOutputValidation.Valid();
        }
        catch (JsonException) { return AiOutputValidation.Invalid("malformed-output"); }
    }
    public static AiOutputValidation ValidateReferences(AiResponseDocument document, IReadOnlySet<string> knownReferences)
    {
        document.Validate();
        return document.Segments.SelectMany(segment => segment.EvidenceReferences).All(knownReferences.Contains) ? AiOutputValidation.Valid() : AiOutputValidation.Invalid("invalid-evidence-reference");
    }
}
