using System.Text.Json;

namespace VoltaMathEngine.Application;

public sealed class NotesWorkspaceService(IWorkspaceSerializer serializer)
{
    public NotesWorkspaceContract Create(WorkspaceAggregate workspace, string title)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        var note = new NotesDocument(DocumentIdentity.Create(), title);
        var contract = new NotesWorkspaceContract(note);
        workspace.Attach(contract.ToMathDocument());
        return contract;
    }
    public string Save(NotesWorkspaceContract note)
    {
        ArgumentNullException.ThrowIfNull(note);
        var workspace = new WorkspaceAggregate(WorkspaceIdentity.Create(), new("Notes", DateTimeOffset.UtcNow, DateTimeOffset.UtcNow));
        workspace.Attach(note.ToMathDocument());
        return serializer.Serialize(workspace);
    }
    public NotesWorkspaceContract Reopen(string content)
    {
        var workspace = serializer.Deserialize(content);
        var document = workspace.Documents.SingleOrDefault(item => item.Metadata.Type.Equals("notes", StringComparison.Ordinal)) ?? throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "A notes document was not found.");
        return NotesWorkspaceContract.FromMathDocument(document);
    }
    public NotesWorkspaceContract Import(string content)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(content);
        return Reopen(content);
    }
}

public static class NotesDocumentCodec
{
    private static readonly JsonSerializerOptions Options = new(JsonSerializerDefaults.General) { PropertyNameCaseInsensitive = false };
    public static string Serialize(NotesDocumentState state) { ArgumentNullException.ThrowIfNull(state); return JsonSerializer.Serialize(state.Validate(), Options); }
    public static NotesDocumentState Deserialize(string content)
    {
        if (string.IsNullOrWhiteSpace(content)) throw new ArgumentException("Notes content is required.", nameof(content));
        var state = JsonSerializer.Deserialize<NotesDocumentState>(content, Options) ?? throw new ArgumentException("Notes content is invalid.", nameof(content));
        return state.Validate();
    }
}
