using System.Text.Json;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ai;

public enum MathToolOutcome { Exact, Approximate, Symbolic, Invalid, Indeterminate }
public sealed record MathToolResult(
    bool IsSuccess,
    MathToolOutcome Outcome,
    IReadOnlyDictionary<string, string> Data,
    VerificationStatus Verification,
    IReadOnlyList<string> ProvenanceReferences,
    IReadOnlyList<string> DerivationReferences,
    IReadOnlyList<string> Warnings,
    string DisplaySummary)
{
    public MathToolResult Validate(int maxSummaryLength = 512)
    {
        if (IsSuccess && Outcome is MathToolOutcome.Invalid) throw new ArgumentException("A successful tool result cannot be invalid.");
        if (DisplaySummary is null || DisplaySummary.Length > maxSummaryLength) throw new ArgumentException("Tool result summary exceeds its bound.");
        if (Data.Keys.Any(string.IsNullOrWhiteSpace) || ProvenanceReferences.Any(string.IsNullOrWhiteSpace) || DerivationReferences.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Tool result references must be non-empty.");
        return this;
    }
    public string Serialize() => JsonSerializer.Serialize(Validate());
    public static MathToolResult Failure(MathToolOutcome outcome, string diagnostic, VerificationStatus verification = VerificationStatus.Indeterminate) => new(false, outcome, new Dictionary<string, string> { ["diagnostic"] = diagnostic }, verification, [], [], [], diagnostic);
}
