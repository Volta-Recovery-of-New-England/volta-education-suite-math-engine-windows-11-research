using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Application;

public enum CommandResultStatus
{
    Success,
    ValidationFailed,
    Denied,
    Canceled,
    Conflict,
    Failed
}

public sealed record CommandIssue(string Code, string Message);

public sealed record CommandResult<T>(CommandResultStatus Status, T? Value, IReadOnlyList<CommandIssue> Issues)
{
    public bool IsSuccess => Status == CommandResultStatus.Success;
    public static CommandResult<T> Success(T value) => new(CommandResultStatus.Success, value, []);
    public static CommandResult<T> Failure(CommandResultStatus status, string code, string message) => new(status, default, [new(code, message)]);
    public static CommandResult<T> Validation(IReadOnlyList<CommandIssue> issues) => new(CommandResultStatus.ValidationFailed, default, issues);
}

public sealed record CommandContext(string? Actor = null, CancellationToken CancellationToken = default);
public interface IApplicationCommand { string Id { get; } }

public interface ICommandHandler<TCommand, TResult> where TCommand : IApplicationCommand
{
    CommandResult<TResult> Validate(TCommand command, CommandContext context);
    CommandResult<TResult> Execute(TCommand command, CommandContext context);
}

public interface IReversibleCommandHandler<TCommand, TResult> : ICommandHandler<TCommand, TResult> where TCommand : IApplicationCommand
{
    CommandResult<TResult> Reverse(TCommand command, CommandContext context);
}

public sealed record CommandStateChange(string CommandId, CommandResultStatus Status);

public sealed class CommandDispatcher
{
    private interface IEntry
    {
        object Dispatch(IApplicationCommand command, CommandContext context);
        object Reverse(IApplicationCommand command, CommandContext context);
    }

    private sealed class Entry<TCommand, TResult>(ICommandHandler<TCommand, TResult> handler) : IEntry where TCommand : IApplicationCommand
    {
        public object Dispatch(IApplicationCommand command, CommandContext context)
        {
            var typedCommand = (TCommand)command;
            if (context.CancellationToken.IsCancellationRequested) return CommandResult<TResult>.Failure(CommandResultStatus.Canceled, "command.canceled", "Command was canceled before validation.");
            var validation = handler.Validate(typedCommand, context);
            if (!validation.IsSuccess) return validation;
            try
            {
                context.CancellationToken.ThrowIfCancellationRequested();
                return handler.Execute(typedCommand, context);
            }
            catch (OperationCanceledException) { return CommandResult<TResult>.Failure(CommandResultStatus.Canceled, "command.canceled", "Command execution was canceled."); }
            catch (Exception) { return CommandResult<TResult>.Failure(CommandResultStatus.Failed, "command.failed", "Command execution failed."); }
        }

        public object Reverse(IApplicationCommand command, CommandContext context)
        {
            if (handler is not IReversibleCommandHandler<TCommand, TResult> reversible) return CommandResult<TResult>.Failure(CommandResultStatus.Denied, "command.not-reversible", "Command does not support reversal.");
            try { return reversible.Reverse((TCommand)command, context); }
            catch (Exception) { return CommandResult<TResult>.Failure(CommandResultStatus.Failed, "command.reverse-failed", "Command reversal failed."); }
        }
    }

    private readonly Dictionary<string, IEntry> _entries = new(StringComparer.Ordinal);
    public event EventHandler<CommandStateChange>? StateChanged;

    public void Register<TCommand, TResult>(string commandId, ICommandHandler<TCommand, TResult> handler) where TCommand : IApplicationCommand
    {
        if (string.IsNullOrWhiteSpace(commandId)) throw new ArgumentException("Command identity is required.", nameof(commandId));
        ArgumentNullException.ThrowIfNull(handler);
        if (!_entries.TryAdd(commandId, new Entry<TCommand, TResult>(handler))) throw new InvalidOperationException($"Command '{commandId}' is already registered.");
    }

    public CommandResult<TResult> Dispatch<TCommand, TResult>(TCommand command, CommandContext? context = null) where TCommand : IApplicationCommand
        => Run<TCommand, TResult>(command, context ?? new(), reverse: false);

    public CommandResult<TResult> Reverse<TCommand, TResult>(TCommand command, CommandContext? context = null) where TCommand : IApplicationCommand
        => Run<TCommand, TResult>(command, context ?? new(), reverse: true);

    private CommandResult<TResult> Run<TCommand, TResult>(TCommand command, CommandContext context, bool reverse) where TCommand : IApplicationCommand
    {
        ArgumentNullException.ThrowIfNull(command);
        if (!_entries.TryGetValue(command.Id, out var entry)) return CommandResult<TResult>.Failure(CommandResultStatus.Failed, "command.unknown", "Command is not registered.");
        var result = (CommandResult<TResult>)(reverse ? entry.Reverse(command, context) : entry.Dispatch(command, context));
        if (result.IsSuccess) StateChanged?.Invoke(this, new(command.Id, result.Status));
        return result;
    }
}

public sealed record SetDocumentDirtyCommand(string DocumentId, bool IsDirty) : IApplicationCommand
{
    public string Id => "workspace.document-dirty";
}

public sealed class SetDocumentDirtyHandler(WorkspaceApplicationService workspace) : IReversibleCommandHandler<SetDocumentDirtyCommand, WorkspaceState>
{
    private readonly Dictionary<string, Stack<bool>> _previousStates = new(StringComparer.Ordinal);
    public CommandResult<WorkspaceState> Validate(SetDocumentDirtyCommand command, CommandContext context)
    {
        if (string.IsNullOrWhiteSpace(command.DocumentId)) return CommandResult<WorkspaceState>.Validation([new("document.required", "Document identity is required.")]);
        return workspace.HasDocument(command.DocumentId) ? CommandResult<WorkspaceState>.Success(workspace.State) : CommandResult<WorkspaceState>.Validation([new("document.missing", "Document is not open in the workspace.")]);
    }
    public CommandResult<WorkspaceState> Execute(SetDocumentDirtyCommand command, CommandContext context)
    {
        if (!_previousStates.TryGetValue(command.DocumentId, out var history)) _previousStates.Add(command.DocumentId, history = new Stack<bool>());
        history.Push(workspace.State.Documents.Single(document => document.Id.Equals(command.DocumentId, StringComparison.Ordinal)).IsDirty);
        workspace.MarkDirty(command.DocumentId, command.IsDirty);
        return CommandResult<WorkspaceState>.Success(workspace.State);
    }
    public CommandResult<WorkspaceState> Reverse(SetDocumentDirtyCommand command, CommandContext context)
    {
        if (!_previousStates.TryGetValue(command.DocumentId, out var history) || history.Count == 0)
            return CommandResult<WorkspaceState>.Failure(CommandResultStatus.Failed, "command.history.missing", "No prior command state is available.");
        var previous = history.Pop();
        if (history.Count == 0) _previousStates.Remove(command.DocumentId);
        workspace.MarkDirty(command.DocumentId, previous);
        return CommandResult<WorkspaceState>.Success(workspace.State);
    }
}

public enum ConfigurationSource { BuiltInDefault, PersistedUser, RuntimeDetected, SetupChoice, PolicyOverride }
public sealed record ConfigurationIssue(string Code, string Message);
public sealed record ConfigurationPatch(PrecisionSettings? Precision = null, bool? AiEnabled = null, bool? LiquidGlassEnabled = null, string? OllamaEndpoint = null);
public sealed record ApplicationConfiguration(PrecisionSettings Precision, bool AiEnabled, bool LiquidGlassEnabled, string OllamaEndpoint)
{
    public static ApplicationConfiguration Defaults => new(new(), false, true, "http://127.0.0.1:11434");
}
public sealed record ConfigurationLayer(ConfigurationSource Source, ConfigurationPatch Values);
public sealed record ConfigurationValue<T>(T Value, ConfigurationSource Source);
public sealed record EffectiveConfiguration(ApplicationConfiguration Settings, IReadOnlyDictionary<string, ConfigurationSource> Sources, IReadOnlyDictionary<string, string> Reasons);

public sealed class ConfigurationValidator
{
    public IReadOnlyList<ConfigurationIssue> Validate(ApplicationConfiguration configuration)
    {
        var issues = new List<ConfigurationIssue>();
        try { configuration.Precision.Validate(); } catch (ArgumentOutOfRangeException) { issues.Add(new("precision.range", "Precision is outside the supported range.")); }
        if (!Uri.TryCreate(configuration.OllamaEndpoint, UriKind.Absolute, out var endpoint) || endpoint.Scheme is not ("http" or "https")) issues.Add(new("endpoint.invalid", "The local model endpoint is invalid."));
        return issues;
    }
}

public sealed class ConfigurationSourceModel
{
    private readonly ConfigurationValidator _validator = new();
    public EffectiveConfiguration Resolve(IEnumerable<ConfigurationLayer> layers)
    {
        var settings = ApplicationConfiguration.Defaults;
        var sources = new Dictionary<string, ConfigurationSource>(StringComparer.Ordinal) { [nameof(ApplicationConfiguration.Precision)] = ConfigurationSource.BuiltInDefault, [nameof(ApplicationConfiguration.AiEnabled)] = ConfigurationSource.BuiltInDefault, [nameof(ApplicationConfiguration.LiquidGlassEnabled)] = ConfigurationSource.BuiltInDefault, [nameof(ApplicationConfiguration.OllamaEndpoint)] = ConfigurationSource.BuiltInDefault };
        var reasons = sources.Keys.ToDictionary(key => key, _ => "built-in default", StringComparer.Ordinal);
        foreach (var layer in (layers ?? throw new ArgumentNullException(nameof(layers))).OrderBy(layer => Priority(layer.Source)))
        {
            var patch = layer.Values;
            var candidate = settings with { Precision = patch.Precision ?? settings.Precision, AiEnabled = patch.AiEnabled ?? settings.AiEnabled, LiquidGlassEnabled = patch.LiquidGlassEnabled ?? settings.LiquidGlassEnabled, OllamaEndpoint = patch.OllamaEndpoint ?? settings.OllamaEndpoint };
            if (_validator.Validate(candidate).Count > 0) continue;
            if (patch.Precision is not null) { sources[nameof(ApplicationConfiguration.Precision)] = layer.Source; reasons[nameof(ApplicationConfiguration.Precision)] = $"{layer.Source} precedence"; }
            if (patch.AiEnabled is not null) { sources[nameof(ApplicationConfiguration.AiEnabled)] = layer.Source; reasons[nameof(ApplicationConfiguration.AiEnabled)] = $"{layer.Source} precedence"; }
            if (patch.LiquidGlassEnabled is not null) { sources[nameof(ApplicationConfiguration.LiquidGlassEnabled)] = layer.Source; reasons[nameof(ApplicationConfiguration.LiquidGlassEnabled)] = $"{layer.Source} precedence"; }
            if (patch.OllamaEndpoint is not null) { sources[nameof(ApplicationConfiguration.OllamaEndpoint)] = layer.Source; reasons[nameof(ApplicationConfiguration.OllamaEndpoint)] = $"{layer.Source} precedence"; }
            settings = candidate;
        }
        return new(settings, sources, reasons);
    }
    private static int Priority(ConfigurationSource source) => source switch { ConfigurationSource.BuiltInDefault => 0, ConfigurationSource.PersistedUser => 10, ConfigurationSource.SetupChoice => 20, ConfigurationSource.RuntimeDetected => 30, ConfigurationSource.PolicyOverride => 40, _ => throw new ArgumentOutOfRangeException(nameof(source)) };
    public IReadOnlyList<ConfigurationIssue> Validate(ApplicationConfiguration configuration) => _validator.Validate(configuration);
}
