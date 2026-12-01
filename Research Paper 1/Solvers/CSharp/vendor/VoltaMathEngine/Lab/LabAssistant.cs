using System.Text.RegularExpressions;
using VoltaMathEngine.Ai;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

public enum LabAiStatus { Ready, NoModel, Unhealthy, Unavailable }

public sealed record LabAiConnection(LabAiStatus Status, string? ProviderId, string? ModelId, LabMessage? Notice)
{
    public bool IsReady => Status == LabAiStatus.Ready;
}

/// <summary>
/// Reports whether a local model can be used, from the providers the runtime already knows about.
/// It never downloads or installs anything, and the lab works fully when this reports anything but ready.
/// </summary>
public sealed class LabConnectionManager
{
    private readonly LocalRuntime _runtime;

    public LabConnectionManager(LocalRuntime runtime) => _runtime = runtime ?? throw new ArgumentNullException(nameof(runtime));

    /// <param name="preferredModelIds">Models in order of preference; the first one a healthy provider offers is used.</param>
    public LabAiConnection Connect(IReadOnlyList<string> preferredModelIds)
    {
        ArgumentNullException.ThrowIfNull(preferredModelIds);
        var providers = _runtime.Providers;
        if (providers.Count == 0) return new(LabAiStatus.Unavailable, null, null, LabMessages.AiUnavailable);
        if (!providers.Any(provider => provider.Available)) return new(LabAiStatus.Unhealthy, null, null, LabMessages.AiModelUnhealthy);
        var models = _runtime.DiscoverModels().Where(model => model.Available).ToList();
        if (models.Count == 0) return new(LabAiStatus.NoModel, null, null, LabMessages.AiModelMissing);
        for (var index = 0; index < preferredModelIds.Count; index++)
        {
            var match = models.FirstOrDefault(model => model.Id.Equals(preferredModelIds[index], StringComparison.OrdinalIgnoreCase));
            if (match is not null) return new(LabAiStatus.Ready, match.ProviderId, match.Id, index > 0 ? LabMessages.AiFallbackNotice : null);
        }

        var first = models[0];
        return new(LabAiStatus.Ready, first.ProviderId, first.Id, preferredModelIds.Count > 0 ? LabMessages.AiFallbackNotice : null);
    }
}

public enum LabIntentKind { Evaluate, Redirect, Clarify }

/// <summary>
/// What the user appears to want. The restriction field is reserved: it is carried through unchanged and
/// nothing in the lab reads it yet.
/// </summary>
public sealed record LabIntent(LabIntentKind Kind, string SourceText, ModuleIntent Module, string? RestrictionPolicy = null);

/// <summary>Reads a request by its structure only. A model is never asked what the mathematics means.</summary>
public sealed class LabIntentInterpreter
{
    private readonly MathExpressionParser _parser = new();

    public LabIntent Interpret(string? text)
    {
        var source = text?.Trim() ?? string.Empty;
        if (source.Length == 0) return new(LabIntentKind.Clarify, source, ModuleIntent.None);
        var parse = _parser.Parse(source);
        if (!parse.IsSuccess) return new(LabIntentKind.Clarify, source, ModuleIntent.None);
        var module = ModuleIntentDetector.Detect(parse);
        return module != ModuleIntent.None
            ? new(LabIntentKind.Redirect, source, module)
            : new(LabIntentKind.Evaluate, source, ModuleIntent.None);
    }
}

public sealed record LabRedirect(ModuleIntent Module, string PageName, LabMessage Explanation, bool RequiresConfirmation);

/// <summary>Maps a recognised module intent to the page that owns it. The user can always cancel.</summary>
public static class LabRedirectRouter
{
    public static LabRedirect? Route(LabIntent intent)
    {
        ArgumentNullException.ThrowIfNull(intent);
        if (intent.Kind != LabIntentKind.Redirect) return null;
        var page = intent.Module switch
        {
            ModuleIntent.Statistics => "Statistics",
            ModuleIntent.Geometry => "Geometry",
            ModuleIntent.Finance => "Finance",
            _ => null
        };
        return page is null ? null : new(intent.Module, page, LabMessages.RedirectExplain, true);
    }
}

/// <summary>Slot for a future restriction policy. It allows everything and does not look at the intent.</summary>
public interface ILabRestrictionPolicy
{
    bool Allows(LabIntent intent);
}

public sealed class InertLabRestrictionPolicy : ILabRestrictionPolicy
{
    public bool Allows(LabIntent intent) => true;
}

public sealed record LabToolCallLogEntry(DateTimeOffset At, string ToolId, string CorrelationId, bool Succeeded, string Diagnostic);

/// <summary>Sends model tool requests to the existing gateway and keeps a log of every call and its outcome.</summary>
public sealed class LabToolBridge
{
    private readonly ToolInvocationGateway _gateway;
    private readonly List<LabToolCallLogEntry> _log = [];

    public LabToolBridge(ToolInvocationGateway gateway) => _gateway = gateway ?? throw new ArgumentNullException(nameof(gateway));

    public IReadOnlyList<LabToolCallLogEntry> Log => _log;

    public ToolGatewayResponse Invoke(string toolId, IReadOnlyDictionary<string, string> arguments, IReadOnlySet<string> capabilities)
    {
        var correlation = Guid.NewGuid().ToString("N");
        var response = _gateway.Invoke(new(toolId, arguments, capabilities, correlation));
        _log.Add(new(DateTimeOffset.UtcNow, toolId, correlation, response.Result.IsSuccess, response.Diagnostic));
        return response;
    }
}

/// <summary>Packs the current input and result into a bounded block of context text for a model.</summary>
public static class LabContextPacker
{
    public static string Pack(string input, IReadOnlyList<string> resultForms, string verificationLabel, int maxCharacters)
    {
        ArgumentNullException.ThrowIfNull(resultForms);
        if (maxCharacters < 32) throw new ArgumentOutOfRangeException(nameof(maxCharacters));
        var lines = new List<string> { $"input: {input}" };
        lines.AddRange(resultForms.Select(form => $"result: {form}"));
        lines.Add($"verification: {verificationLabel}");
        var packed = string.Join('\n', lines);
        return packed.Length <= maxCharacters ? packed : packed[..maxCharacters];
    }
}

public sealed record LabProseCheck(string Text, int RemovedStatements, IReadOnlyList<string> RemovedExamples);

/// <summary>
/// Hard gate for model prose. Every sentence that states an equality between two parseable expressions is
/// checked by the verification layer, and a sentence that is not proven is removed. Prose with no such
/// statement passes through, since there is nothing for the engine to contradict.
/// </summary>
public sealed class LabProseExpressionChecker
{
    private static readonly Regex Equality = new(@"(?<left>[0-9a-zA-Z\.\+\-\*/\^\(\)\s]+?)\s*=\s*(?<right>[0-9a-zA-Z\.\+\-\*/\^\(\)\s]+)", RegexOptions.Compiled | RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
    private readonly MathExpressionParser _parser = new();
    private readonly ExpressionEquivalenceVerifier _verifier = new();

    public LabProseCheck Check(string? prose)
    {
        if (string.IsNullOrWhiteSpace(prose)) return new(string.Empty, 0, []);
        var sentences = Regex.Split(prose, @"(?<=[\.\!\?])\s+(?=\S)", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
        var kept = new List<string>();
        var removed = new List<string>();
        foreach (var sentence in sentences)
        {
            if (IsProven(sentence)) kept.Add(sentence);
            else removed.Add(sentence);
        }

        return new(string.Join(' ', kept), removed.Count, removed.Take(3).ToArray());
    }

    private bool IsProven(string sentence)
    {
        var equals = sentence.IndexOf('=');
        if (equals <= 0 || equals == sentence.Length - 1) return true;
        var before = sentence[..equals].TrimEnd().Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var after = sentence[(equals + 1)..].TrimStart().Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var left = Nearest(before, fromEnd: true);
        var right = Nearest(after, fromEnd: false);
        if (left is null || right is null) return true;
        try
        {
            return _verifier.VerifyWithNumericalCounterexampleSearch(left, right, AssumptionSet.Empty, 1).Status == ExpressionEquivalenceStatus.ProvenEquivalent;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException)
        {
            return false;
        }
    }

    /// <summary>The longest run of words next to the equals sign that reads as one expression, so sentence words are not mistaken for it.</summary>
    private ExpressionNode? Nearest(string[] words, bool fromEnd)
    {
        var reach = 0;
        while (reach < Math.Min(words.Length, 8) && LooksMathematical(fromEnd ? words[^(reach + 1)] : words[reach])) reach++;
        for (var length = reach; length >= 1; length--)
        {
            var slice = fromEnd ? words[^length..] : words[..length];
            var text = string.Concat(slice).TrimEnd('.', ',', ';', '!', '?');
            if (text.Length == 0) continue;
            var parse = _parser.Parse(text);
            if (parse.IsSuccess && parse.Expression is not null) return parse.Expression;
        }

        return null;
    }

    // A plain word of two or more letters is prose, not a variable product, unless it names a constant.
    private static bool LooksMathematical(string word)
    {
        var core = word.TrimEnd('.', ',', ';', '!', '?');
        if (core.Length == 0 || !core.All(character => char.IsLetterOrDigit(character) || "+-*/^().".Contains(character))) return false;
        return core.Length == 1 || core.Any(character => !char.IsLetter(character)) || core.Equals("pi", StringComparison.OrdinalIgnoreCase);
    }
}
