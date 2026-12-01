using System.Text.Json;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

/// <summary>A small JSON-backed list for lab records. A missing or damaged file starts empty, and a failed write never throws.</summary>
public sealed class LabRecordStore<T> where T : class
{
    private readonly string? _path;
    private readonly AtomicFileStore _files = new();
    private readonly List<T> _items = [];

    public LabRecordStore(string? path)
    {
        _path = string.IsNullOrWhiteSpace(path) ? null : path;
        if (_path is null) return;
        try
        {
            if (File.Exists(_path) && JsonSerializer.Deserialize<T[]>(File.ReadAllText(_path)) is { } stored) _items.AddRange(stored.Where(item => item is not null));
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { }
    }

    public IReadOnlyList<T> Items => _items;

    public void Add(T item)
    {
        ArgumentNullException.ThrowIfNull(item);
        _items.Add(item);
        Persist();
    }

    public bool Remove(Predicate<T> match)
    {
        var removed = _items.RemoveAll(match) > 0;
        if (removed) Persist();
        return removed;
    }

    public bool Replace(Predicate<T> match, Func<T, T> change)
    {
        var index = _items.FindIndex(match);
        if (index < 0) return false;
        _items[index] = change(_items[index]);
        Persist();
        return true;
    }

    public void Clear()
    {
        _items.Clear();
        Persist();
    }

    private void Persist()
    {
        if (_path is null) return;
        try { _files.Save(_path, JsonSerializer.Serialize(_items)); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }
}
