namespace VoltaMathEngine.Geometry;

public sealed class GeometryDependencyGraph
{
    private readonly Dictionary<string, GeometryConstructionObject> _objects = new(StringComparer.Ordinal);
    private readonly Dictionary<string, HashSet<string>> _children = new(StringComparer.Ordinal);

    public IReadOnlyDictionary<string, GeometryConstructionObject> Objects => _objects;

    public GeometryOperationResult Add(GeometryConstructionObject candidate)
    {
        candidate.Validate();
        if (_objects.ContainsKey(candidate.Identity.Id))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "duplicate-identity", "A geometry identity is already present.", [candidate.Identity.Id]));
        var missing = candidate.Dependencies.Where(dependency => !_objects.ContainsKey(dependency)).ToArray();
        if (missing.Length > 0)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "missing-dependency", "A construction references an object that is not present.", missing));
        _objects[candidate.Identity.Id] = candidate;
        _children[candidate.Identity.Id] = new HashSet<string>(StringComparer.Ordinal);
        foreach (var dependency in candidate.Dependencies) _children[dependency].Add(candidate.Identity.Id);
        return GeometryOperationResult.Success();
    }

    public GeometryOperationResult Update(GeometryConstructionObject candidate)
    {
        candidate.Validate();
        if (!_objects.ContainsKey(candidate.Identity.Id))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "unknown-identity", "The construction identity does not exist.", [candidate.Identity.Id]));
        var missing = candidate.Dependencies.Where(dependency => !_objects.ContainsKey(dependency)).ToArray();
        if (missing.Length > 0)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "missing-dependency", "A construction references an object that is not present.", missing));

        var old = _objects[candidate.Identity.Id];
        var removed = old.Dependencies.Except(candidate.Dependencies).ToArray();
        var added = candidate.Dependencies.Except(old.Dependencies).ToArray();
        foreach (var dependency in removed) _children[dependency].Remove(candidate.Identity.Id);
        foreach (var dependency in added) _children[dependency].Add(candidate.Identity.Id);
        _objects[candidate.Identity.Id] = candidate;
        if (HasCycle(candidate.Identity.Id, out var cycle))
        {
            foreach (var dependency in added) _children[dependency].Remove(candidate.Identity.Id);
            foreach (var dependency in removed) _children[dependency].Add(candidate.Identity.Id);
            _objects[candidate.Identity.Id] = old;
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.CyclicDependency, "cyclic-dependency", "The construction would introduce a dependency cycle.", cycle));
        }
        return GeometryOperationResult.Success();
    }

    public GeometryOperationResult Remove(string id, bool cascade = false)
    {
        if (!_objects.ContainsKey(id)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "unknown-identity", "The construction identity does not exist.", [id]));
        var descendants = Descendants(id).ToArray();
        if (descendants.Length > 0 && !cascade)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "dependent-objects", "The object has dependent constructions and cannot be removed without an explicit cascade.", descendants));
        foreach (var objectId in descendants.Reverse().Append(id))
        {
            foreach (var dependency in _objects[objectId].Dependencies) _children[dependency].Remove(objectId);
            _children.Remove(objectId);
            _objects.Remove(objectId);
        }
        return GeometryOperationResult.Success();
    }

    public IReadOnlyList<string> GetAffectedOrder(string sourceId)
    {
        if (!_objects.ContainsKey(sourceId)) return Array.Empty<string>();
        var affected = new HashSet<string>(Descendants(sourceId), StringComparer.Ordinal) { sourceId };
        return TopologicalOrder().Where(affected.Contains).ToArray();
    }

    public GeometryOperationResult InvalidateDependents(string sourceId)
    {
        if (!_objects.ContainsKey(sourceId)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "unknown-identity", "The construction identity does not exist.", [sourceId]));
        foreach (var id in Descendants(sourceId)) _objects[id] = _objects[id] with { Validity = GeometryValidity.Unresolved, Revision = checked(_objects[id].Revision + 1) };
        return GeometryOperationResult.Success();
    }

    public void Load(IEnumerable<GeometryConstructionObject> objects)
    {
        _objects.Clear();
        _children.Clear();
        var pending = (objects ?? throw new ArgumentNullException(nameof(objects))).ToList();
        while (pending.Count > 0)
        {
            var nextIndex = pending.FindIndex(item => item.Dependencies.All(_objects.ContainsKey));
            if (nextIndex < 0)
            {
                var blocked = pending[0];
                var failure = Add(blocked);
                var message = failure.Diagnostics.Count > 0 ? failure.Diagnostics[0].Message : "The dependency graph could not be loaded.";
                throw new ArgumentException(message);
            }

            var item = pending[nextIndex];
            pending.RemoveAt(nextIndex);
            var result = Add(item);
            if (!result.IsSuccess) throw new ArgumentException(result.Diagnostics.Count > 0 ? result.Diagnostics[0].Message : "The dependency graph could not be loaded.");
        }
    }    public bool TryGet(string id, out GeometryConstructionObject? value) => _objects.TryGetValue(id, out value);

    private IEnumerable<string> Descendants(string sourceId)
    {
        var visited = new HashSet<string>(StringComparer.Ordinal);
        var pending = new Stack<string>();
        pending.Push(sourceId);
        while (pending.Count > 0)
            foreach (var child in _children[pending.Pop()]) if (visited.Add(child)) pending.Push(child);
        return visited;
    }

    private bool HasCycle(string start, out IReadOnlyList<string> cycle)
    {
        var visiting = new HashSet<string>(StringComparer.Ordinal);
        var visited = new HashSet<string>(StringComparer.Ordinal);
        var path = new List<string>();
        bool Visit(string id)
        {
            if (visiting.Contains(id)) { path.Add(id); return true; }
            if (!visited.Add(id)) return false;
            visiting.Add(id);
            foreach (var dependency in _objects[id].Dependencies) if (Visit(dependency)) { path.Add(id); return true; }
            visiting.Remove(id);
            return false;
        }
        var found = Visit(start);
        cycle = found ? path : Array.Empty<string>();
        return found;
    }

    private IReadOnlyList<string> TopologicalOrder()
    {
        var result = new List<string>(_objects.Count);
        var visited = new HashSet<string>(StringComparer.Ordinal);
        void Visit(string id)
        {
            if (!visited.Add(id)) return;
            foreach (var dependency in _objects[id].Dependencies) Visit(dependency);
            result.Add(id);
        }
        foreach (var id in _objects.Keys) Visit(id);
        return result;
    }
}
