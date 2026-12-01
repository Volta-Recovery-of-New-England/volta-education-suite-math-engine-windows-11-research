namespace VoltaMathEngine.Application;

public sealed record CalculatorLinkState(string CalculatorId, string CredentialReference);

public interface ICalculatorLinkStore
{
    CalculatorLinkState? Load();
    void Save(CalculatorLinkState state);
    void Delete();
}

public sealed class InMemoryCalculatorLinkStore : ICalculatorLinkStore
{
    private CalculatorLinkState? _state;
    public CalculatorLinkState? Load() => _state;
    public void Save(CalculatorLinkState state) => _state = state;
    public void Delete() => _state = null;
}

public sealed class FileCalculatorLinkStore(string path) : ICalculatorLinkStore
{
    private readonly AtomicFileStore _fileStore = new();
    public CalculatorLinkState? Load()
    {
        if (!File.Exists(path)) return null;
        try
        {
            var state = System.Text.Json.JsonSerializer.Deserialize<CalculatorLinkState>(File.ReadAllText(path));
            return state is not null
                && !string.IsNullOrWhiteSpace(state.CalculatorId)
                && !string.IsNullOrWhiteSpace(state.CredentialReference)
                    ? state
                    : null;
        }
        catch (System.Text.Json.JsonException) { return null; }
    }

    public void Save(CalculatorLinkState state)
    {
        ArgumentNullException.ThrowIfNull(state);
        _fileStore.Save(path, System.Text.Json.JsonSerializer.Serialize(state));
    }

    public void Delete()
    {
        if (File.Exists(path)) File.Delete(path);
    }
}

public sealed class CalculatorLinkService(ICalculatorLinkStore store)
{
    private CalculatorLinkState? _current = store?.Load();
    public CalculatorLinkState? Current => _current;
    public bool IsLinked => _current is not null;

    public void Link(string calculatorId, string credentialReference)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(calculatorId);
        ArgumentException.ThrowIfNullOrWhiteSpace(credentialReference);
        var state = new CalculatorLinkState(calculatorId.Trim(), credentialReference.Trim());
        store.Save(state);
        _current = state;
    }

    public bool Unlink()
    {
        if (_current is null) return false;
        store.Delete();
        _current = null;
        return true;
    }
}
