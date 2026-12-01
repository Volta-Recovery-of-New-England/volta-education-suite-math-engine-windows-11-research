namespace VoltaMathEngine.Installation;

public sealed record ManagedModel(string Id, string Path, long SizeBytes, bool ProviderOwned, bool Active);

public sealed class LocalModelStore
{
    private readonly string _root;
    private readonly Dictionary<string, ManagedModel> _models = new(StringComparer.OrdinalIgnoreCase);
    public LocalModelStore(string root)
    {
        if (string.IsNullOrWhiteSpace(root)) throw new ArgumentException("Model store root is required.", nameof(root));
        _root = Path.GetFullPath(root); Directory.CreateDirectory(_root);
    }
    public IReadOnlyList<ManagedModel> Inventory => _models.Values.OrderBy(model => model.Id, StringComparer.OrdinalIgnoreCase).ToArray();
    public void RegisterVerified(string id, string path, bool providerOwned = false)
    {
        var fullPath = EnsureContained(path);
        if (!File.Exists(fullPath)) throw new FileNotFoundException("Verified model file was not found.", fullPath);
        if (!_models.TryAdd(id, new(id, fullPath, new FileInfo(fullPath).Length, providerOwned, false))) throw new InvalidOperationException("Model is already registered.");
    }
    public void Activate(string id)
    {
        if (!_models.TryGetValue(id, out var model)) throw new KeyNotFoundException("Model is not registered.");
        foreach (var current in _models.Keys.ToArray()) _models[current] = _models[current] with { Active = false };
        _models[id] = model with { Active = true };
    }
    public bool Remove(string id, bool removeProviderOwned = false)
    {
        if (!_models.TryGetValue(id, out var model)) return false;
        if (model.Active) throw new InvalidOperationException("Active model cannot be removed.");
        if (model.ProviderOwned && !removeProviderOwned) return false;
        var path = EnsureContained(model.Path);
        if (File.Exists(path)) File.Delete(path);
        _models.Remove(id); return true;
    }
    public IReadOnlyList<string> FindOrphans() => Directory.EnumerateFiles(_root).Where(path => _models.Values.All(model => !Path.GetFullPath(model.Path).Equals(Path.GetFullPath(path), StringComparison.OrdinalIgnoreCase))).ToArray();
    private string EnsureContained(string path)
    {
        var full = Path.GetFullPath(path);
        var prefix = _root.EndsWith(Path.DirectorySeparatorChar) ? _root : _root + Path.DirectorySeparatorChar;
        if (!full.StartsWith(prefix, StringComparison.OrdinalIgnoreCase)) throw new InvalidOperationException("Model path escapes the managed store.");

        for (var current = full; !current.Equals(_root, StringComparison.OrdinalIgnoreCase); current = Path.GetDirectoryName(current)!)
        {
            if (!File.Exists(current) && !Directory.Exists(current)) continue;
            if ((File.GetAttributes(current) & FileAttributes.ReparsePoint) != 0)
                throw new InvalidOperationException("Model paths cannot traverse reparse points.");
        }

        return full;
    }
}
