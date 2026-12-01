using System.Collections.ObjectModel;
using System.Text;

namespace VoltaMathEngine.Application;

public sealed class NoteSearchIndex
{
    private readonly Dictionary<string, string> _terms = new(StringComparer.Ordinal);
    private NotesDocument? _document;
    private long _documentRevision;
    private string? _cachedQuery;
    private IReadOnlyList<string>? _cachedMatches;
    public void Rebuild(NotesDocument document)
    {
        ArgumentNullException.ThrowIfNull(document);
        if (ReferenceEquals(_document, document) && _documentRevision == document.Revision) return;
        _terms.EnsureCapacity(document.BlockCount);
        _terms.Clear();
        _cachedQuery = null;
        _cachedMatches = null;
        foreach (var block in document.Blocks)
        {
            StringBuilder? semantic = null;
            void Append(string value) => (semantic ??= new StringBuilder(block.Content)).Append(' ').Append(value);
            if (block.RichContent is not null)
                foreach (var span in block.RichContent.Spans)
                {
                    Append(span.Source);
                    if (span.Metadata is not null)
                    {
                        foreach (var key in span.Metadata.Keys) Append(key);
                        foreach (var value in span.Metadata.Values) Append(value);
                    }
                }
            if (block.MathPresentation is not null)
            {
                Append(block.MathPresentation.CanonicalExpression);
                Append(block.MathPresentation.EditableExpression);
            }
            if (!string.IsNullOrWhiteSpace(block.MathPresentation?.Label)) Append(block.MathPresentation.Label);
            if (block.References is not null)
                foreach (var reference in block.References)
                {
                    Append(reference.SourceObjectId);
                    Append(reference.SourceRevision);
                }
            _terms[block.Id] = semantic?.ToString() ?? block.Content;
        }
        _document = document;
        _documentRevision = document.Revision;
    }
    public IReadOnlyList<string> Search(string query)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(query);
        if (_cachedMatches is not null && string.Equals(_cachedQuery, query, StringComparison.OrdinalIgnoreCase)) return _cachedMatches;
        var matches = new List<string>(_terms.Count);
        foreach (var item in _terms)
            if (item.Value.Contains(query, StringComparison.OrdinalIgnoreCase)) matches.Add(item.Key);
        _cachedQuery = query;
        return _cachedMatches = new ReadOnlyCollection<string>(matches);
    }
}
