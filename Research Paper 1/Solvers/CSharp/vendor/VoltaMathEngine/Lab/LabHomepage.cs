using System.Globalization;
using System.Text.Json;
using VoltaMathEngine.Application;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

public enum LabHomepageLayout { Cards, Compact }

/// <summary>Where a quick route goes. The three pages are the same destinations the redirect router names; the rest open lab panels.</summary>
public enum LabRouteTarget { Graph, Statistics, Geometry, Finance, Translate, Practice, Study, WhatIf, CalculatorBridge, Workspaces }

public sealed record LabQuickRoute(string Id, LabMessage Label, LabRouteTarget Target, string? PageName);

/// <summary>The fixed set of one-click destinations on the homepage. They navigate and nothing else.</summary>
public static class LabQuickRoutes
{
    public static IReadOnlyList<LabQuickRoute> All { get; } =
    [
        new("graph", LabMessages.RouteGraph, LabRouteTarget.Graph, "Graph"),
        new("statistics", LabMessages.RouteStatistics, LabRouteTarget.Statistics, "Statistics"),
        new("geometry", LabMessages.RouteGeometry, LabRouteTarget.Geometry, "Geometry"),
        new("finance", LabMessages.RouteFinance, LabRouteTarget.Finance, "Finance"),
        new("translate", LabMessages.RouteTranslate, LabRouteTarget.Translate, null),
        new("practice", LabMessages.RoutePractice, LabRouteTarget.Practice, null),
        new("study", LabMessages.RouteStudy, LabRouteTarget.Study, null),
        new("what-if", LabMessages.RouteWhatIf, LabRouteTarget.WhatIf, null),
        new("bridge", LabMessages.RouteBridge, LabRouteTarget.CalculatorBridge, null),
        new("workspaces", LabMessages.RouteWorkspaces, LabRouteTarget.Workspaces, null)
    ];

    /// <summary>The destination the redirect router uses for a recognised module, so the two never drift apart.</summary>
    public static LabQuickRoute? ForModule(ModuleIntent module)
    {
        var redirect = LabRedirectRouter.Route(new(LabIntentKind.Redirect, string.Empty, module));
        return redirect is null ? null : All.FirstOrDefault(route => route.PageName == redirect.PageName);
    }
}

public sealed record LabStarterPrompt(string Id, LabMessage Label, string Prompt);

/// <summary>A fixed gallery of examples. Choosing one only puts its text in the prompt bar. Nothing runs until the person submits.</summary>
public static class LabStarterPrompts
{
    public static IReadOnlyList<LabStarterPrompt> All { get; } =
    [
        new("power", LabMessages.StarterPower, "2^10"),
        new("trig", LabMessages.StarterTrig, "sin(pi/6)"),
        new("root", LabMessages.StarterRoot, "sqrt(50)"),
        new("simplify", LabMessages.StarterSimplify, "(x^2 - 1)/(x - 1)"),
        new("log", LabMessages.StarterLog, "log(1000, 10)"),
        new("quadratic", LabMessages.StarterQuadratic, "x^2 - 5x + 6")
    ];
}

public sealed record LabDayExperiment(string Id, LabMessage Title, LabMessage Description, string Expression);

/// <summary>The curated list the Experiment of the Day card draws from.</summary>
public static class LabDayExperiments
{
    public static IReadOnlyList<LabDayExperiment> All { get; } =
    [
        new("golden", LabMessages.DayGoldenTitle, LabMessages.DayGoldenText, "(1 + sqrt(5))/2"),
        new("difference-squares", LabMessages.DaySquaresTitle, LabMessages.DaySquaresText, "(x + 3)(x - 3)"),
        new("euler", LabMessages.DayEulerTitle, LabMessages.DayEulerText, "e^(i*pi) + 1"),
        new("compound", LabMessages.DayCompoundTitle, LabMessages.DayCompoundText, "1000(1 + 0.05/12)^(12*10)"),
        new("pythagoras", LabMessages.DayPythagorasTitle, LabMessages.DayPythagorasText, "sqrt(3^2 + 4^2)"),
        new("sine-small", LabMessages.DaySineTitle, LabMessages.DaySineText, "sin(x)/x"),
        new("harmonic", LabMessages.DayHarmonicTitle, LabMessages.DayHarmonicText, "1 + 1/2 + 1/3 + 1/4 + 1/5"),
        new("cubes", LabMessages.DayCubesTitle, LabMessages.DayCubesText, "x^3 - 8")
    ];
}

public sealed record LabTourStep(string Id, LabMessage Title, LabMessage Body, string ControlId);

/// <summary>The onboarding tour. Every step names a control that exists in the lab, by the same id the page uses.</summary>
public static class LabOnboardingTour
{
    public static IReadOnlyList<LabTourStep> Steps { get; } =
    [
        new("prompt", LabMessages.TourPromptTitle, LabMessages.TourPromptBody, "homepage-prompt"),
        new("tools", LabMessages.TourToolsTitle, LabMessages.TourToolsBody, "tools-sidebar"),
        new("workspaces", LabMessages.TourWorkspacesTitle, LabMessages.TourWorkspacesBody, "homepage-recents"),
        new("routes", LabMessages.TourRoutesTitle, LabMessages.TourRoutesBody, "homepage-routes"),
        new("layout", LabMessages.TourLayoutTitle, LabMessages.TourLayoutBody, "homepage-layout")
    ];
}

public enum LabHomeSuggestionKind { Graph, WhatIf, Check }

/// <summary>One proposal on the feed. It says why it was offered and carries the text to start from. Accepting it only prepares the prompt bar.</summary>
public sealed record LabHomeSuggestion(string Key, LabHomeSuggestionKind Kind, LabMessage Title, string Why, string Prompt, DateTimeOffset BasedOn);

public sealed record LabRecentWorkspace(string Id, string Name, DateTimeOffset UpdatedAt, string Description, bool Pinned);

/// <summary>What the prompt bar understood, shown before anything runs. A question replaces the reading when the text is unclear.</summary>
public sealed record LabIntentReading(LabIntent Intent, string Understood, LabMessage? Question, LabQuickRoute? Route)
{
    public bool NeedsAnswer => Question is not null;
}

/// <summary>Everything the homepage remembers between sessions.</summary>
public sealed record LabHomepageState(
    LabHomepageLayout Layout,
    string[] Pins,
    Dictionary<string, DateTimeOffset> DismissedSuggestions,
    Dictionary<string, DateTimeOffset> DayHistory,
    string? DayDismissedOn,
    bool TourSeen)
{
    public static LabHomepageState Default => new(LabHomepageLayout.Cards, [], new(StringComparer.Ordinal), new(StringComparer.Ordinal), null, false);

    internal LabHomepageState Sanitized() => new(
        Enum.IsDefined(Layout) ? Layout : LabHomepageLayout.Cards,
        (Pins ?? []).Where(pin => !string.IsNullOrWhiteSpace(pin)).Distinct(StringComparer.Ordinal).Take(LabHomepageStore.MaximumPins).ToArray(),
        new(DismissedSuggestions ?? [], StringComparer.Ordinal),
        new(DayHistory ?? [], StringComparer.Ordinal),
        DayDismissedOn,
        TourSeen);
}

/// <summary>
/// The homepage's saved choices: layout, pins, dismissed suggestions, the experiment-of-the-day history and whether the tour was
/// shown. A missing or damaged file gives the defaults, and a failed write never throws. Pins hold workspace ids only, never contents.
/// </summary>
public sealed class LabHomepageStore
{
    public const int MaximumPins = 12;
    public const int SuggestionCooldownDays = 14;
    public const int DayRepeatWindow = 5;

    private readonly string _path;
    private readonly Func<DateTimeOffset> _clock;
    private readonly AtomicFileStore _files = new();
    private LabHomepageState _state;

    public LabHomepageStore(string path, Func<DateTimeOffset>? clock = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
        _state = Load();
    }

    public LabHomepageState State => _state;

    public LabHomepageLayout Layout => _state.Layout;

    public IReadOnlyList<string> Pins => _state.Pins;

    public bool TourSeen => _state.TourSeen;

    private LabHomepageState Load()
    {
        try
        {
            if (!File.Exists(_path)) return LabHomepageState.Default;
            return JsonSerializer.Deserialize<LabHomepageState>(File.ReadAllText(_path))?.Sanitized() ?? LabHomepageState.Default;
        }
        catch (Exception exception) when (exception is JsonException or IOException or UnauthorizedAccessException or NotSupportedException)
        {
            return LabHomepageState.Default;
        }
    }

    private void Update(Func<LabHomepageState, LabHomepageState> change)
    {
        _state = change(_state).Sanitized();
        try { _files.Save(_path, JsonSerializer.Serialize(_state)); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }

    // ----- layout -----

    public void SetLayout(LabHomepageLayout layout)
    {
        if (!Enum.IsDefined(layout)) throw new ArgumentOutOfRangeException(nameof(layout));
        Update(state => state with { Layout = layout });
    }

    // ----- pins -----

    public bool IsPinned(string workspaceId) => _state.Pins.Contains(workspaceId, StringComparer.Ordinal);

    /// <summary>Pins a workspace. Returns null on success, or the reason it was refused.</summary>
    public LabMessage? Pin(string workspaceId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(workspaceId);
        if (IsPinned(workspaceId)) return null;
        if (_state.Pins.Length >= MaximumPins) return LabMessages.PinLimit;
        Update(state => state with { Pins = [.. state.Pins, workspaceId] });
        return null;
    }

    public void Unpin(string workspaceId)
    {
        if (IsPinned(workspaceId)) Update(state => state with { Pins = state.Pins.Where(pin => pin != workspaceId).ToArray() });
    }

    /// <summary>Drops pins for workspaces that no longer exist and returns how many were removed.</summary>
    public int PruneStalePins(IEnumerable<string> existingWorkspaceIds)
    {
        var existing = new HashSet<string>(existingWorkspaceIds, StringComparer.Ordinal);
        var stale = _state.Pins.Count(pin => !existing.Contains(pin));
        if (stale > 0) Update(state => state with { Pins = state.Pins.Where(existing.Contains).ToArray() });
        return stale;
    }

    // ----- suggestions -----

    public void DismissSuggestion(string key)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(key);
        var now = _clock();
        Update(state => state with { DismissedSuggestions = new(state.DismissedSuggestions) { [key] = now } });
    }

    public bool IsSuggestionHidden(string key) =>
        _state.DismissedSuggestions.TryGetValue(key, out var at) && _clock() - at < TimeSpan.FromDays(SuggestionCooldownDays);

    // ----- experiment of the day -----

    /// <summary>
    /// One experiment per local day from the curated list, chosen by the date so it holds steady all day, never one shown in the last
    /// few days, and null once the person dismissed today's card.
    /// </summary>
    public LabDayExperiment? ExperimentOfTheDay()
    {
        var today = DateOnly.FromDateTime(_clock().ToLocalTime().DateTime);
        var key = today.ToString("yyyy-MM-dd", CultureInfo.InvariantCulture);
        if (_state.DayDismissedOn == key) return null;
        var all = LabDayExperiments.All;
        var shownToday = _state.DayHistory.FirstOrDefault(pair => pair.Value.ToLocalTime().Date == today.ToDateTime(TimeOnly.MinValue).Date);
        if (shownToday.Key is not null && all.FirstOrDefault(item => item.Id == shownToday.Key) is { } kept) return kept;

        var recent = _state.DayHistory
            .Where(pair => pair.Value.ToLocalTime().Date < today.ToDateTime(TimeOnly.MinValue).Date)
            .OrderByDescending(pair => pair.Value)
            .Take(DayRepeatWindow)
            .Select(pair => pair.Key)
            .ToHashSet(StringComparer.Ordinal);
        var pool = all.Where(item => !recent.Contains(item.Id)).ToArray();
        if (pool.Length == 0) pool = [.. all];
        var chosen = pool[(int)((uint)today.DayNumber % (uint)pool.Length)];
        Update(state => state with { DayHistory = new(state.DayHistory) { [chosen.Id] = _clock() } });
        return chosen;
    }

    public void DismissExperimentOfTheDay()
    {
        var key = DateOnly.FromDateTime(_clock().ToLocalTime().DateTime).ToString("yyyy-MM-dd", CultureInfo.InvariantCulture);
        Update(state => state with { DayDismissedOn = key });
    }

    // ----- tour -----

    public void MarkTourSeen() => Update(state => state with { TourSeen = true });

    /// <summary>Replaying from settings shows the tour again and marks it seen again when it ends.</summary>
    public void ResetTour() => Update(state => state with { TourSeen = false });
}

/// <summary>A walk through the tour. It can be left from any step and never needs the network.</summary>
public sealed class LabTourSession
{
    private readonly LabHomepageStore _store;

    public LabTourSession(LabHomepageStore store)
    {
        _store = store ?? throw new ArgumentNullException(nameof(store));
        Active = !store.TourSeen;
    }

    public bool Active { get; private set; }

    public int Index { get; private set; }

    public LabTourStep? Current => Active ? LabOnboardingTour.Steps[Index] : null;

    public bool IsLast => Index == LabOnboardingTour.Steps.Count - 1;

    /// <summary>Starts the tour again from the first step, as replay from settings does.</summary>
    public void Replay()
    {
        _store.ResetTour();
        Index = 0;
        Active = true;
    }

    public void Next()
    {
        if (!Active) return;
        if (IsLast) Finish();
        else Index++;
    }

    public void Back()
    {
        if (Active && Index > 0) Index--;
    }

    /// <summary>Skipping at any step counts as having seen the tour.</summary>
    public void Skip() => Finish();

    private void Finish()
    {
        Active = false;
        _store.MarkTourSeen();
    }
}

public static class LabHomepage
{
    public const int RecentLimit = 6;
    public const int SuggestionLimit = 3;
    private const int SuggestionLookback = 12;

    /// <summary>
    /// The most recent workspaces first, each with its name, date and a short description, pinned ones marked. Workspaces that are
    /// archived or no longer exist are not listed. Read-only.
    /// </summary>
    public static IReadOnlyList<LabRecentWorkspace> Recents(IEnumerable<LabWorkspaceSummary> summaries, IReadOnlyCollection<string> pins, int limit = RecentLimit)
    {
        ArgumentNullException.ThrowIfNull(summaries);
        return summaries
            .Where(summary => !summary.Archived && summary.Problem is null && !string.IsNullOrWhiteSpace(summary.Id))
            .OrderByDescending(summary => summary.UpdatedAt)
            .Take(Math.Max(0, limit))
            .Select(summary => new LabRecentWorkspace(summary.Id, summary.Name, summary.UpdatedAt, Describe(summary), pins.Contains(summary.Id)))
            .ToArray();
    }

    /// <summary>The pinned workspaces that still exist, in the order they were pinned.</summary>
    public static IReadOnlyList<LabRecentWorkspace> Pinned(IEnumerable<LabWorkspaceSummary> summaries, IReadOnlyList<string> pins)
    {
        ArgumentNullException.ThrowIfNull(summaries);
        var byId = summaries.Where(summary => !summary.Archived && summary.Problem is null).GroupBy(summary => summary.Id).ToDictionary(group => group.Key, group => group.First(), StringComparer.Ordinal);
        return pins.Where(byId.ContainsKey).Select(pin => new LabRecentWorkspace(pin, byId[pin].Name, byId[pin].UpdatedAt, Describe(byId[pin]), true)).ToArray();
    }

    public static string Describe(LabWorkspaceSummary summary)
    {
        var count = string.Format(CultureInfo.CurrentCulture, summary.EntryCount == 1 ? LabMessages.RecentEntryOne.Text : LabMessages.RecentEntryMany.Text, summary.EntryCount);
        var tags = summary.Tags is { Length: > 0 } ? string.Format(CultureInfo.CurrentCulture, LabMessages.RecentTags.Text, string.Join(", ", summary.Tags.Take(3))) : null;
        return tags is null ? count : count + " " + tags;
    }

    /// <summary>
    /// Proposals based on the last few runs. Each says why it was offered, a dismissed one stays hidden for two weeks, the same expression
    /// is never proposed twice for the same kind, and there are never more than three. These are only proposals: nothing is run.
    /// </summary>
    public static IReadOnlyList<LabHomeSuggestion> Suggest(IEnumerable<LabExperiment> experiments, LabHomepageStore store)
    {
        ArgumentNullException.ThrowIfNull(experiments);
        ArgumentNullException.ThrowIfNull(store);
        var result = new List<LabHomeSuggestion>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var run in experiments.OrderByDescending(item => item.At).Take(SuggestionLookback))
        {
            if (string.IsNullOrWhiteSpace(run.Expression)) continue;
            var expression = run.Expression.Trim();
            var parsed = LabEngineBridge.Parse(expression);
            var hasVariables = parsed is not null && LabEngineBridge.FreeVariables(parsed).Count > 0;
            var kind = run.Status != LabVerificationState.Verified ? LabHomeSuggestionKind.Check
                : hasVariables && run.Kind == LabExperimentKind.Evaluation ? LabHomeSuggestionKind.Graph
                : LabHomeSuggestionKind.WhatIf;
            var key = kind + ":" + expression.ToLowerInvariant();
            if (!seen.Add(key) || store.IsSuggestionHidden(key)) continue;
            var (title, why) = kind switch
            {
                LabHomeSuggestionKind.Check => (LabMessages.SuggestCheckTitle, string.Format(CultureInfo.CurrentCulture, LabMessages.SuggestCheckWhy.Text, expression)),
                LabHomeSuggestionKind.Graph => (LabMessages.SuggestGraphTitle, string.Format(CultureInfo.CurrentCulture, LabMessages.SuggestGraphWhy.Text, expression)),
                _ => (LabMessages.SuggestWhatIfTitle, string.Format(CultureInfo.CurrentCulture, LabMessages.SuggestWhatIfWhy.Text, expression))
            };
            result.Add(new(key, kind, title, why, expression, run.At));
            if (result.Count == SuggestionLimit) break;
        }

        return result;
    }

    /// <summary>
    /// Reads what the person typed in the prompt bar by its structure only, through the same interpreter the assistant uses, and says what
    /// the lab understood. Nothing is evaluated here. Unclear text gets a short question instead.
    /// </summary>
    public static LabIntentReading Read(string? text, LabIntentInterpreter? interpreter = null)
    {
        var intent = (interpreter ?? new LabIntentInterpreter()).Interpret(text);
        switch (intent.Kind)
        {
            case LabIntentKind.Clarify:
                return new(intent, string.Empty, string.IsNullOrWhiteSpace(intent.SourceText) ? LabMessages.IntentAskEmpty : LabMessages.IntentAskUnclear, null);
            case LabIntentKind.Redirect:
                var redirect = LabRedirectRouter.Route(intent);
                var route = LabQuickRoutes.ForModule(intent.Module);
                if (redirect is null || route is null) return new(intent, string.Empty, LabMessages.IntentAskUnclear, null);
                return new(intent, string.Format(CultureInfo.CurrentCulture, LabMessages.IntentUnderstoodRedirect.Text, intent.SourceText, route.Label.Text), null, route);
            default:
                return new(intent, string.Format(CultureInfo.CurrentCulture, LabMessages.IntentUnderstoodEvaluate.Text, intent.SourceText), null, null);
        }
    }
}
