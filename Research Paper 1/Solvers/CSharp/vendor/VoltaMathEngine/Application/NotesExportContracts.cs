using System.Text;

namespace VoltaMathEngine.Application;

public sealed record NoteOrganizationMetadata(HashSet<string> Tags, string? Folder = null)
{
    public NoteOrganizationMetadata Validate()
    {
        if (Tags is null || Folder is not null && string.IsNullOrWhiteSpace(Folder)) throw new ArgumentException("Note organization metadata is invalid.");
        foreach (var tag in Tags)
            if (string.IsNullOrWhiteSpace(tag) || tag.Length > 80) throw new ArgumentException("Note organization metadata is invalid.");
        return this;
    }
}

public sealed record NoteExportResult(string FormatId, string Content, IReadOnlyList<string> Warnings, bool IsLossy)
{
    public NoteExportResult Validate() => string.IsNullOrWhiteSpace(FormatId) || Content is null || Warnings is null || (IsLossy && Warnings.Count == 0) ? throw new ArgumentException("Note export results require explicit lossiness warnings.") : this;
}

public sealed class NoteExporter
{
    public NoteExportResult Export(NotesDocument document, NoteExportProfile profile)
    {
        ArgumentNullException.ThrowIfNull(document); profile.Validate();
        var omittedKinds = new HashSet<NoteBlockKind>(profile.OmittedKinds ?? new HashSet<NoteBlockKind>());
        var inferredOmissions = new HashSet<NoteBlockKind>(NotesContractKinds.AllBlockKinds);
        inferredOmissions.ExceptWith(profile.StructuralKinds);
        inferredOmissions.ExceptWith(profile.FlattenedKinds);
        omittedKinds.UnionWith(inferredOmissions);
        StringBuilder? structural = null;
        StringBuilder? flattened = null;
        var hasStructural = false;
        var hasFlattened = false;
        void Append(ref StringBuilder? output, ref bool hasContent, string prefix, NoteBlock block)
        {
            output ??= new StringBuilder();
            if (hasContent) output.Append(Environment.NewLine);
            output.Append(prefix).Append(':').Append(block.Id).Append(':').Append(block.Content);
            hasContent = true;
        }
        foreach (var block in document.Blocks)
        {
            if (profile.StructuralKinds.Contains(block.Kind)) Append(ref structural, ref hasStructural, "structural", block);
            if (profile.FlattenedKinds.Contains(block.Kind)) Append(ref flattened, ref hasFlattened, "flattened", block);
        }
        string content;
        if (!hasStructural && !hasFlattened) content = string.Empty;
        else
        {
            var output = new StringBuilder((structural?.Length ?? 0) + (flattened?.Length ?? 0) + (hasStructural && hasFlattened ? Environment.NewLine.Length : 0));
            if (hasStructural) output.Append(structural);
            if (hasStructural && hasFlattened) output.Append(Environment.NewLine);
            if (hasFlattened) output.Append(flattened);
            content = output.ToString();
        }
        IReadOnlyList<string> warnings;
        if (profile.FlattenedKinds.Count == 0 && omittedKinds.Count == 0) warnings = Array.Empty<string>();
        else
        {
            var warningList = new List<string>(2);
            if (profile.FlattenedKinds.Count > 0) warningList.Add($"Export format '{profile.FormatId}' flattened {profile.FlattenedKinds.Count} block categories.");
            if (omittedKinds.Count > 0) warningList.Add($"Export format '{profile.FormatId}' omitted {omittedKinds.Count} block categories.");
            warnings = warningList;
        }
        return new NoteExportResult(profile.FormatId, content, warnings, warnings.Count > 0).Validate();
    }
}
