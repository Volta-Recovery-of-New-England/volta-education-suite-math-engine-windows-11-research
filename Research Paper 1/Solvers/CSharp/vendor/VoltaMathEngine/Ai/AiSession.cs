namespace VoltaMathEngine.Ai;

public enum AiSessionState { Created, Active, Ended }
public sealed record AiMessage(string Role, string Content, DateTimeOffset At);
public sealed class AiSession
{
    private readonly List<AiMessage> _messages = [];
    public AiSession(string providerId, string modelId, int maxMessages = 64)
    {
        if (string.IsNullOrWhiteSpace(providerId)) throw new ArgumentException("Provider is required.", nameof(providerId));
        if (string.IsNullOrWhiteSpace(modelId)) throw new ArgumentException("Model is required.", nameof(modelId));
        if (maxMessages < 1) throw new ArgumentOutOfRangeException(nameof(maxMessages));
        SessionId = Guid.NewGuid(); ProviderId = providerId; ModelId = modelId; MaxMessages = maxMessages; CreatedAt = DateTimeOffset.UtcNow; State = AiSessionState.Created;
    }
    public Guid SessionId { get; }
    public string ProviderId { get; }
    public string ModelId { get; }
    public int MaxMessages { get; }
    public DateTimeOffset CreatedAt { get; }
    public DateTimeOffset? EndedAt { get; private set; }
    public AiSessionState State { get; private set; }
    public IReadOnlyList<AiMessage> Messages => _messages;
    public void AddMessage(string role, string content)
    {
        if (State == AiSessionState.Ended) throw new InvalidOperationException("The AI session has ended.");
        if (string.IsNullOrWhiteSpace(role) || string.IsNullOrWhiteSpace(content)) throw new ArgumentException("Message role and content are required.");
        if (_messages.Count >= MaxMessages) _messages.RemoveAt(0);
        _messages.Add(new(role, content, DateTimeOffset.UtcNow)); State = AiSessionState.Active;
    }
    public void Reset()
    { if (State == AiSessionState.Ended) throw new InvalidOperationException("The AI session has ended."); _messages.Clear(); State = AiSessionState.Created; }
    public void End() { _messages.Clear(); EndedAt = DateTimeOffset.UtcNow; State = AiSessionState.Ended; }
}
