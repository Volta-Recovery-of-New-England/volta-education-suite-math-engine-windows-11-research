namespace VoltaMathEngine.Application;

public enum CachedPolicyStateStatus { Empty, Valid, Stale, Corrupt }
public sealed record CachedPolicyState(TeacherPolicy Policy, PolicyAuthenticityState Authenticity, DateTimeOffset ReceivedAt, string Version)
{
    public CachedPolicyState Validate()
    {
        if (Policy is null || string.IsNullOrWhiteSpace(Version) || Policy.Version != Version || Authenticity != PolicyAuthenticityState.Trusted || Policy.Validity != TeacherPolicyValidity.Active || !TeacherPolicyValidator.Validate(Policy).IsValid)
            throw new ArgumentException("Cached policy state is not valid for activation.");
        return this;
    }
}
public sealed record CachedPolicyLoadResult(CachedPolicyStateStatus Status, CachedPolicyState? State, string? Diagnostic)
{
    public bool CanActivate => Status is CachedPolicyStateStatus.Valid or CachedPolicyStateStatus.Stale && State is not null;
}
public interface IPolicyStateStore
{
    CachedPolicyLoadResult Load(DateTimeOffset now, TimeSpan maximumAge);
    bool TrySave(CachedPolicyState state);
}

public sealed class InMemoryPolicyStateStore(CachedPolicyState? initial = null) : IPolicyStateStore
{
    private CachedPolicyState? _state = initial;

    public CachedPolicyLoadResult Load(DateTimeOffset now, TimeSpan maximumAge)
    {
        if (_state is null) return new(CachedPolicyStateStatus.Empty, null, "no cached policy exists");
        try { _state.Validate(); }
        catch (ArgumentException error) { return new(CachedPolicyStateStatus.Corrupt, null, error.Message); }
        var stale = now - _state.ReceivedAt > maximumAge;
        return new(stale ? CachedPolicyStateStatus.Stale : CachedPolicyStateStatus.Valid, _state, stale ? "cached policy is stale" : null);
    }

    public bool TrySave(CachedPolicyState state)
    {
        try { state.Validate(); }
        catch (ArgumentException) { return false; }
        if (_state is not null && state.ReceivedAt < _state.ReceivedAt) return false;
        _state = state;
        return true;
    }
}
