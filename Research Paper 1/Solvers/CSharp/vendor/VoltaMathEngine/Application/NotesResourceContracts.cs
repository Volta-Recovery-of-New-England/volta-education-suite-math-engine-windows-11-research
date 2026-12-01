using System.Collections.ObjectModel;

namespace VoltaMathEngine.Application;

public sealed record NoteResourceProfile(string ProfileId, int BlockCount, int EmbedCount, IReadOnlyList<string> Operations, int MaximumMilliseconds)
{
    public NoteResourceProfile Validate()
    {
        if (string.IsNullOrWhiteSpace(ProfileId) || BlockCount < 1 || EmbedCount < 0 || Operations is null || Operations.Count == 0 || MaximumMilliseconds < 1) throw new ArgumentException("Resource profiles require concrete scale, operations, and bounded expectations.");
        foreach (var operation in Operations)
            if (string.IsNullOrWhiteSpace(operation)) throw new ArgumentException("Resource profiles require concrete scale, operations, and bounded expectations.");
        if (EmbedCount > BlockCount) throw new ArgumentException("Embed count cannot exceed block count.");
        return this;
    }
}

public static class NoteResourceProfileCatalog
{
    private static readonly IReadOnlyList<NoteResourceProfile> Default = new ReadOnlyCollection<NoteResourceProfile>([
        new NoteResourceProfile("notes.baseline", 100, 4, ["insert", "edit", "search", "save", "reopen"], 500),
        new NoteResourceProfile("notes.long-document", 5000, 250, ["scroll", "search", "collapse", "reorder", "save", "reopen"], 5000)
    ]);
    public static IReadOnlyList<NoteResourceProfile> CreateDefault() => Default;
}

public sealed record NoteResourceRunResult(string ProfileId, int BlockCount, int EmbedCount, TimeSpan Elapsed, bool Passed, IReadOnlyList<string>? CompletedOperations = null, bool SaveReopenSucceeded = false)
{
    public NoteResourceRunResult Validate()
    {
        if (string.IsNullOrWhiteSpace(ProfileId) || BlockCount < 1 || EmbedCount < 0 || Elapsed < TimeSpan.Zero || CompletedOperations is null) throw new ArgumentException("Resource runs require profile, scale, and elapsed measurements.");
        return this;
    }
}

public sealed class NotesResourceHarness
{
    public NoteResourceRunResult Run(NoteResourceProfile profile)
    {
        ArgumentNullException.ThrowIfNull(profile); profile.Validate();
        var started = System.Diagnostics.Stopwatch.GetTimestamp();
        var blocks = new List<NoteBlock>(profile.BlockCount);
        for (var index = 0; index < profile.BlockCount; index++)
        {
            blocks.Add(index < profile.EmbedCount
                ? new NoteBlock($"b{index}", NoteBlockKind.GraphReference, "r", [new NoteReference("s", "1")])
                : new NoteBlock($"b{index}", index % 100 == 0 ? NoteBlockKind.Heading : NoteBlockKind.Paragraph, "r", NoteReferenceCollections.Empty));
        }
        var document = new NotesDocument(DocumentIdentity.Create(), profile.ProfileId, blocks);
        var workspace = new NotesWorkspaceContract(document);
        foreach (var block in blocks)
            if (block.Kind == NoteBlockKind.GraphReference) workspace.RegisterEmbed(new NoteEmbedState(block.Id, block.References![0], "graph"));
        var search = new NoteSearchIndex(); search.Rebuild(document); _ = search.Search("resource block");
        var structure = new NoteStructureIndex(); structure.Rebuild(document);
        var completed = new List<string>(profile.Operations.Count);
        var service = new NotesWorkspaceService(new JsonWorkspaceSerializer());
        var reopenedSuccessfully = false;
        foreach (var operation in profile.Operations)
        {
            switch (operation)
            {
                case "insert":
                    var insertedId = $"inserted-{profile.ProfileId}";
                    workspace.Document.Insert(new NoteBlock(insertedId, NoteBlockKind.Paragraph, "inserted resource block", NoteReferenceCollections.Empty), workspace.Document.Blocks.Count);
                    workspace.Document.Remove(insertedId);
                    break;
                case "edit":
                    var first = workspace.Document.Blocks[0];
                    new NotesCommandSet(workspace.Document).Replace(first with { Content = "edited resource block" });
                    break;
                case "search":
                    _ = search.Search("resource block");
                    break;
                case "scroll":
                    _ = workspace.Document.Blocks.Skip(Math.Max(0, workspace.Document.Blocks.Count / 2)).Take(1).ToArray();
                    break;
                case "collapse":
                    structure.Rebuild(workspace.Document);
                    _ = structure.Headings;
                    break;
                case "reorder":
                    if (workspace.Document.Blocks.Count > 1) workspace.Document.Move(workspace.Document.Blocks[^1].Id, 0);
                    break;
                case "save":
                    _ = service.Save(workspace);
                    break;
                case "reopen":
                    var content = service.Save(workspace);
                    workspace = service.Reopen(content);
                    reopenedSuccessfully = workspace.Document.Blocks.Count == profile.BlockCount;
                    break;
                default:
                    throw new ArgumentException($"Unsupported note resource operation: {operation}", nameof(profile));
            }
            completed.Add(operation);
        }
        var elapsed = System.Diagnostics.Stopwatch.GetElapsedTime(started);
        var embedCount = workspace.Embeds.Count;
        var persistenceSucceeded = !profile.Operations.Contains("reopen") || reopenedSuccessfully;
        return new NoteResourceRunResult(profile.ProfileId, workspace.Document.Blocks.Count, embedCount, elapsed, workspace.Document.Blocks.Count == profile.BlockCount && embedCount == profile.EmbedCount && elapsed <= TimeSpan.FromMilliseconds(profile.MaximumMilliseconds) && completed.SequenceEqual(profile.Operations) && persistenceSucceeded, completed.AsReadOnly(), reopenedSuccessfully).Validate();
    }
}

public sealed record NoteExportProfile(string FormatId, IReadOnlySet<NoteBlockKind> StructuralKinds, IReadOnlySet<NoteBlockKind> FlattenedKinds, bool EmitsLossyWarning, IReadOnlySet<NoteBlockKind>? OmittedKinds = null)
{
    private static readonly IReadOnlySet<NoteBlockKind> EmptyKinds = new HashSet<NoteBlockKind>();
    public NoteExportProfile Validate()
    {
        var omittedKinds = OmittedKinds ?? EmptyKinds;
        if (string.IsNullOrWhiteSpace(FormatId) || StructuralKinds is null || FlattenedKinds is null || StructuralKinds.Overlaps(FlattenedKinds) || StructuralKinds.Overlaps(omittedKinds) || FlattenedKinds.Overlaps(omittedKinds)) throw new ArgumentException("Export profiles must classify block kinds without overlap.");
        ValidateKinds(StructuralKinds);
        ValidateKinds(FlattenedKinds);
        if (OmittedKinds is not null) ValidateKinds(OmittedKinds);
        var implicitOmissions = 0;
        foreach (var kind in NotesContractKinds.AllBlockKinds)
            if (!StructuralKinds.Contains(kind) && !FlattenedKinds.Contains(kind) && !omittedKinds.Contains(kind)) implicitOmissions++;
        if ((FlattenedKinds.Count > 0 || (OmittedKinds?.Count ?? 0) > 0 || implicitOmissions > 0) && !EmitsLossyWarning) throw new ArgumentException("Lossy export profiles must emit a warning.");
        return this;
    }

    private static void ValidateKinds(IEnumerable<NoteBlockKind> kinds)
    {
        foreach (var kind in kinds)
            if (!Enum.IsDefined(kind)) throw new ArgumentException("Export profiles require supported note block kinds.");
    }
}
