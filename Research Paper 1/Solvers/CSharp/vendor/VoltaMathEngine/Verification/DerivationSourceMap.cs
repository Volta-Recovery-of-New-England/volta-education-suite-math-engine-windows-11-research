using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Verification;

/// <summary>Records an authoritative parser span or an explicit provenance link for a derivation step.</summary>
public sealed record DerivationSourceLink(
    string StepId,
    string ExpressionPath,
    SourceSpan? SourceSpan,
    string? SourceFragment,
    string? ProvenanceReference);

public sealed record DerivationSourceMap(string SourceText, IReadOnlyList<DerivationSourceLink> Links)
{
    public DerivationSourceMap Validate()
    {
        ArgumentNullException.ThrowIfNull(SourceText);
        ArgumentNullException.ThrowIfNull(Links);
        var steps = new HashSet<string>(StringComparer.Ordinal);
        foreach (var link in Links)
        {
            ArgumentNullException.ThrowIfNull(link);
            if (string.IsNullOrWhiteSpace(link.StepId) || !steps.Add(link.StepId) || string.IsNullOrWhiteSpace(link.ExpressionPath))
                throw new ArgumentException("Source links require unique step identities and expression paths.");
            if (link.SourceSpan is { } span)
            {
                if (span.Start < 0 || span.Length <= 0 || span.Start > SourceText.Length - span.Length ||
                    string.IsNullOrEmpty(link.SourceFragment) ||
                    !SourceText.AsSpan(span.Start, span.Length).SequenceEqual(link.SourceFragment.AsSpan()))
                    throw new ArgumentException("A source span must match its exact source fragment.");
            }
            else if (string.IsNullOrWhiteSpace(link.ProvenanceReference))
                throw new ArgumentException("A step without a meaningful source span requires a provenance reference.");
        }
        return this;
    }

    public SourceSpan? FindSpan(string stepId)
    {
        Validate();
        return Links.SingleOrDefault(link => link.StepId == stepId)?.SourceSpan;
    }
}
