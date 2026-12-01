using VoltaMathEngine.Ai;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

/// <summary>One line of the trace: what was done, the math if there is any, and where it came from.</summary>
public sealed record LabTraceLine(string Caption, string? Math, string Source);

/// <summary>Everything the engine recorded for one entry, in order. It adds nothing of its own.</summary>
public static class LabTraceBuilder
{
    public static IReadOnlyList<LabTraceLine> Build(LabResult? result)
    {
        if (result is null) return [];
        var lines = new List<LabTraceLine>();
        foreach (var entry in LabProvenanceViewer.Build(result.Working)) lines.Add(new(entry.Caption, entry.Math, entry.Source));
        foreach (var record in result.Verification.Records)
            foreach (var line in record.Lines)
                lines.Add(new(line.Label, line.Expression is { } expression ? ReadableMathFormatter.Format(expression) : line.Text, record.Reference));
        return lines;
    }
}

/// <summary>What surrounds one entry: the names it uses, what it is not defined for, and where it stands.</summary>
public sealed record LabEntryContext(string Input, LabVerificationState State, LabMessage? Reason, IReadOnlyList<LabNameUse> Names, IReadOnlyList<LabRestriction> Restrictions);

public static class LabContextBuilder
{
    public static LabEntryContext? Build(LabResult? result)
    {
        if (result is null) return null;
        var report = LabXRay.Analyze(result.Input.Source);
        return new(result.Input.Source, result.Verification.State, result.Banner?.Reason, report?.Names ?? [], report?.Restrictions ?? []);
    }
}

public enum LabAssistantSource { Structure, Model }

public sealed record LabAssistantReply(string Text, LabAssistantSource Source);

/// <summary>
/// Puts an entry into words. The wording comes from the parsed structure; when a local model is ready it may rephrase,
/// and only a rephrasing that passes the gate and adds no number is shown.
/// </summary>
public static class LabAssistantExplainer
{
    public static LabAssistantReply? Explain(LabResult? result)
        => result is not null && LabPlainEnglish.Describe(result.Input.Source) is { } words ? new(words, LabAssistantSource.Structure) : null;

    public static async Task<LabAssistantReply?> ExplainAsync(LabResult? result, LocalRuntime runtime, LabAiConnection connection, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        var structural = Explain(result);
        if (structural is null || !connection.IsReady) return structural;
        var words = await LabPlainEnglish.DescribeAsync(runtime, connection, result!.Input.Source, timeout, cancellationToken).ConfigureAwait(false);
        return words is not null && words != structural.Text ? new(words, LabAssistantSource.Model) : structural;
    }
}
