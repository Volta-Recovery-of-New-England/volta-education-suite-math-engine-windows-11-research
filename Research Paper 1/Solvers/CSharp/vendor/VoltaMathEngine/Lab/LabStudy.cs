using System.Globalization;

namespace VoltaMathEngine.Lab;

/// <summary>One lesson in the guided path. Its exercises come from the template library, so the engine verifies every answer.</summary>
public sealed record LabLesson(string Id, string Title, string Topic, IReadOnlyList<string> Goals, IReadOnlyList<string> TemplateIds, IReadOnlyList<string> Prerequisites);

/// <summary>An ordered set of lessons, each building on earlier ones. The structure is content; progress lives elsewhere.</summary>
public sealed class LabLessonPath
{
    private readonly List<LabLesson> _lessons = [];

    public LabLessonPath(bool includeBuiltIn = true)
    {
        if (!includeBuiltIn) return;
        foreach (var lesson in BuiltIn) _lessons.Add(lesson);
    }

    public IReadOnlyList<LabLesson> Lessons => _lessons;

    public LabLesson? Find(string id) => _lessons.FirstOrDefault(lesson => lesson.Id == id);

    /// <summary>Removes a lesson that no other lesson depends on.</summary>
    public bool Unregister(string id)
    {
        var index = _lessons.FindIndex(lesson => lesson.Id == id);
        if (index < 0 || _lessons.Any(lesson => lesson.Prerequisites.Contains(id, StringComparer.Ordinal))) return false;
        _lessons.RemoveAt(index);
        return true;
    }

    /// <summary>Adds a lesson after the ones it depends on. Unknown prerequisites and duplicate ids are refused, which also rules out cycles.</summary>
    public bool Register(LabLesson lesson)
    {
        ArgumentNullException.ThrowIfNull(lesson);
        if (string.IsNullOrWhiteSpace(lesson.Id) || _lessons.Any(existing => existing.Id == lesson.Id)) return false;
        if (lesson.Prerequisites.Any(id => Find(id) is null)) return false;
        _lessons.Add(lesson);
        return true;
    }

    /// <summary>The lesson that covers a template, so an exercise can point back to where it is taught.</summary>
    public LabLesson? ForTemplate(string templateId) => _lessons.FirstOrDefault(lesson => lesson.TemplateIds.Contains(templateId, StringComparer.Ordinal));

    /// <summary>The first lesson not yet completed whose prerequisites are all complete, or the first incomplete one if none qualify.</summary>
    public LabLesson? Next(Func<string, bool> isComplete)
    {
        ArgumentNullException.ThrowIfNull(isComplete);
        var open = _lessons.Where(lesson => !isComplete(lesson.Id)).ToList();
        return open.FirstOrDefault(lesson => lesson.Prerequisites.All(isComplete)) ?? open.FirstOrDefault();
    }

    private static IReadOnlyList<LabLesson> BuiltIn { get; } =
    [
        new("order-of-operations", "Order of operations", "Arithmetic", ["Evaluate mixed operations in the right order."], ["arithmetic-1"], []),
        new("brackets-and-powers", "Brackets and powers", "Arithmetic", ["Work through brackets and squares."], ["arithmetic-2"], ["order-of-operations"]),
        new("adding-fractions", "Adding fractions", "Arithmetic", ["Add fractions with different denominators."], ["arithmetic-3"], ["order-of-operations"]),
        new("one-step-equations", "Equations with one unknown", "Linear equations", ["Undo the constant, then undo the multiplier."], ["linear-1"], ["order-of-operations"]),
        new("both-sides", "Unknowns on both sides", "Linear equations", ["Collect the unknown on one side."], ["linear-2"], ["one-step-equations"]),
        new("fractional-answers", "Equations with fractional answers", "Linear equations", ["Leave an exact fraction as the answer."], ["linear-3"], ["one-step-equations", "adding-fractions"]),
        new("whole-roots", "Quadratics with whole roots", "Quadratic equations", ["Find both roots of a quadratic."], ["quadratic-1"], ["both-sides", "brackets-and-powers"]),
        new("general-quadratics", "General quadratics", "Quadratic equations", ["Solve quadratics with any leading coefficient."], ["quadratic-2"], ["whole-roots"])
    ];
}

public sealed record LabLessonCompletion(string LessonId, DateTimeOffset At);

/// <summary>Lessons the person marked complete, and the lesson they last had open. Kept on this device.</summary>
public sealed class LabLessonProgress : ILabLearningRecordSource
{
    private readonly LabRecordStore<LabLessonCompletion> _store;
    private readonly LabPathPosition _position;
    private readonly Func<DateTimeOffset> _clock;
    private readonly LabLessonPath _path;

    public LabLessonProgress(LabLessonPath path, string? file, Func<DateTimeOffset>? clock = null)
    {
        _path = path ?? throw new ArgumentNullException(nameof(path));
        _store = new(file);
        _position = new(file is null ? null : file + ".position");
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
    }

    public bool IsComplete(string lessonId) => _store.Items.Any(item => item.LessonId == lessonId);

    public int CompletedCount => _store.Items.Select(item => item.LessonId).Distinct(StringComparer.Ordinal).Count();

    public string? LastOpened => _position.Current;

    public void Open(string lessonId)
    {
        if (_path.Find(lessonId) is not null) _position.Set(lessonId);
    }

    public bool Complete(string lessonId)
    {
        if (_path.Find(lessonId) is null || IsComplete(lessonId)) return false;
        _store.Add(new(lessonId, _clock()));
        return true;
    }

    public IReadOnlyList<LabLearningRecord> Records()
        => _store.Items.Select(item => new LabLearningRecord("lesson:" + item.LessonId, item.At, _path.Find(item.LessonId)?.Topic ?? string.Empty, LabLearningKind.LessonCompleted, _path.Find(item.LessonId)?.Title ?? item.LessonId)).ToList();
}

/// <summary>Several record sources read as one, so the timeline shows attempts and finished lessons together.</summary>
public sealed class LabCombinedRecordSource(params ILabLearningRecordSource[] sources) : ILabLearningRecordSource
{
    public IReadOnlyList<LabLearningRecord> Records() => sources.SelectMany(source => source.Records()).ToList();
}

internal sealed record LabPathMark(string LessonId);

internal sealed class LabPathPosition
{
    private readonly LabRecordStore<LabPathMark> _store;

    public LabPathPosition(string? file) => _store = new(file);

    public string? Current => _store.Items is { Count: > 0 } items ? items[^1].LessonId : null;

    public void Set(string lessonId)
    {
        _store.Clear();
        _store.Add(new(lessonId));
    }
}

public enum LabMasteryLevel { NoData, Early, Developing, Proficient, Mastered }

/// <summary>An estimate of how well a concept is known, always shown with the number of attempts behind it. It is an estimate, not a grade.</summary>
public sealed record LabMastery(string LessonId, LabMasteryLevel Level, int Attempts, int Correct)
{
    public bool IsEstimate => true;
}

/// <summary>Turns recorded attempts into a level per lesson, using only counts and the most recent attempts.</summary>
public sealed class LabMasteryTracker
{
    public const int Window = 10;
    private readonly LabLessonPath _path;
    private readonly LabAttemptTracker _attempts;

    public LabMasteryTracker(LabLessonPath path, LabAttemptTracker attempts)
    {
        _path = path ?? throw new ArgumentNullException(nameof(path));
        _attempts = attempts ?? throw new ArgumentNullException(nameof(attempts));
    }

    public IReadOnlyList<LabAttempt> AttemptsFor(LabLesson lesson)
        => _attempts.Attempts.Where(attempt => lesson.TemplateIds.Contains(TemplateOf(attempt), StringComparer.Ordinal)).ToList();

    public static string TemplateOf(LabAttempt attempt) => attempt.ExerciseId.Split(':')[0];

    public LabMastery For(LabLesson lesson)
    {
        ArgumentNullException.ThrowIfNull(lesson);
        var recent = AttemptsFor(lesson).TakeLast(Window).ToList();
        var correct = recent.Count(attempt => attempt.Outcome == LabAttemptOutcome.Correct);
        var rate = recent.Count == 0 ? 0 : correct / (double)recent.Count;
        var level = recent.Count == 0 ? LabMasteryLevel.NoData
            : recent.Count < 3 ? LabMasteryLevel.Early
            : rate >= 0.85 && recent.Count >= 5 ? LabMasteryLevel.Mastered
            : rate >= 0.6 ? LabMasteryLevel.Proficient
            : LabMasteryLevel.Developing;
        return new(lesson.Id, level, recent.Count, correct);
    }

    public LabMastery? For(string lessonId) => _path.Find(lessonId) is { } lesson ? For(lesson) : null;

    public IReadOnlyList<LabMastery> All() => _path.Lessons.Select(For).ToList();
}

public enum LabConceptStatus { Open, InProgress, Mastered }

public sealed record LabConceptNode(string LessonId, string Title, int Layer, IReadOnlyList<string> DependsOn, LabConceptStatus Status);

/// <summary>The path drawn as a dependency graph. Each node opens its lesson and shows mastery taken from the record; the map judges nothing itself.</summary>
public static class LabConceptMap
{
    public static IReadOnlyList<LabConceptNode> Build(LabLessonPath path, LabMasteryTracker mastery)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(mastery);
        Dictionary<string, int> layers = [];
        foreach (var lesson in path.Lessons) layers[lesson.Id] = lesson.Prerequisites.Count == 0 ? 0 : lesson.Prerequisites.Max(id => layers[id]) + 1;
        return path.Lessons.Select(lesson =>
        {
            var level = mastery.For(lesson).Level;
            var status = level == LabMasteryLevel.Mastered ? LabConceptStatus.Mastered : level == LabMasteryLevel.NoData ? LabConceptStatus.Open : LabConceptStatus.InProgress;
            return new LabConceptNode(lesson.Id, lesson.Title, layers[lesson.Id], lesson.Prerequisites, status);
        }).ToList();
    }
}

public sealed record LabMissingPrerequisite(LabLesson Lesson, LabMasteryLevel Level);

public enum LabPrerequisiteState { Ready, Missing, Skipped }

public sealed record LabPrerequisiteResult(LabPrerequisiteState State, IReadOnlyList<LabMissingPrerequisite> Missing)
{
    /// <summary>True when the person chose to go on with something missing; the screen should keep saying so.</summary>
    public bool CarriesRisk => State == LabPrerequisiteState.Skipped && Missing.Count > 0;

    /// <summary>The lesson to recommend first: the earliest missing prerequisite.</summary>
    public LabLesson? Recommended => Missing.Count > 0 ? Missing[0].Lesson : null;
}

/// <summary>Reads recorded progress to see whether the background for a lesson is there. It does not judge ability beyond that record.</summary>
public static class LabPrerequisiteChecker
{
    public static LabPrerequisiteResult Check(LabLessonPath path, LabLesson lesson, LabMasteryTracker mastery, LabLessonProgress progress, bool skip = false)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(lesson);
        ArgumentNullException.ThrowIfNull(mastery);
        ArgumentNullException.ThrowIfNull(progress);
        List<LabMissingPrerequisite> missing = [];
        foreach (var id in lesson.Prerequisites)
        {
            if (path.Find(id) is not { } prerequisite) continue;
            var level = mastery.For(prerequisite).Level;
            if (level >= LabMasteryLevel.Proficient || progress.IsComplete(id)) continue;
            missing.Add(new(prerequisite, level));
        }

        return new(skip && missing.Count > 0 ? LabPrerequisiteState.Skipped : missing.Count == 0 ? LabPrerequisiteState.Ready : LabPrerequisiteState.Missing, missing);
    }
}

public enum LabPracticeState { Running, Paused, Finished }

public sealed record LabSessionReview(LabVerifiedExercise Exercise, string Answer, LabAttemptOutcome Outcome, IReadOnlyList<string> VerifiedAnswers);

/// <summary>
/// A run through a set of verified exercises, timed or untimed. Pausing stops the clock, every answer is compared with the
/// engine's verified one, and each attempt is written to the tracker that mastery reads.
/// </summary>
public sealed class LabPracticeSession
{
    private readonly IReadOnlyList<LabVerifiedExercise> _exercises;
    private readonly LabAttemptTracker _tracker;
    private readonly Func<DateTimeOffset> _clock;
    private readonly List<LabSessionReview> _reviews = [];
    private DateTimeOffset _since;
    private TimeSpan _elapsed;

    public LabPracticeSession(IReadOnlyList<LabVerifiedExercise> exercises, LabAttemptTracker tracker, TimeSpan? limit = null, Func<DateTimeOffset>? clock = null)
    {
        _exercises = exercises ?? throw new ArgumentNullException(nameof(exercises));
        _tracker = tracker ?? throw new ArgumentNullException(nameof(tracker));
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
        Limit = limit;
        _since = _clock();
        State = exercises.Count == 0 ? LabPracticeState.Finished : LabPracticeState.Running;
    }

    public TimeSpan? Limit { get; }
    public LabPracticeState State { get; private set; }
    public int Index { get; private set; }
    public int Total => _exercises.Count;
    public IReadOnlyList<LabSessionReview> Reviews => _reviews;
    public LabVerifiedExercise? Current => State == LabPracticeState.Finished || Index >= _exercises.Count ? null : _exercises[Index];
    public bool TimedOut { get; private set; }

    public TimeSpan Elapsed => State == LabPracticeState.Running ? _elapsed + (_clock() - _since) : _elapsed;

    public bool Pause()
    {
        if (State != LabPracticeState.Running) return false;
        _elapsed += _clock() - _since;
        State = LabPracticeState.Paused;
        return true;
    }

    public bool Resume()
    {
        if (State != LabPracticeState.Paused) return false;
        _since = _clock();
        State = LabPracticeState.Running;
        return true;
    }

    /// <summary>Records an answer for the current exercise. A timed session that ran out of time refuses it and finishes.</summary>
    public LabSessionReview? Submit(string? answer, int hintsUsed = 0, int stepsRevealed = 0)
    {
        if (State != LabPracticeState.Running || Current is not { } exercise) return null;
        if (Limit is { } limit && Elapsed > limit)
        {
            TimedOut = true;
            State = LabPracticeState.Finished;
            _elapsed = Elapsed;
            return null;
        }

        var attempt = _tracker.Record(exercise, answer, hintsUsed, stepsRevealed);
        var review = new LabSessionReview(exercise, attempt.Answer, attempt.Outcome, exercise.Answers);
        _reviews.Add(review);
        Index++;
        if (Index >= _exercises.Count)
        {
            _elapsed = Elapsed;
            State = LabPracticeState.Finished;
        }

        return review;
    }

    public int Correct => _reviews.Count(review => review.Outcome == LabAttemptOutcome.Correct);
}

public enum LabReviewStatus { Due, Scheduled, Retired }

public sealed record LabReviewItem(string LessonId, string Title, DateOnly Due, LabReviewStatus Status, int IntervalDays);

public sealed record LabReviewOverride(string LessonId, int IntervalDays);

/// <summary>
/// Plans when to revisit each lesson from its mastery level and the date of the last attempt. Harder concepts return sooner,
/// the person can change an interval, and a concept retained over a long stretch is retired. It never changes the mastery estimate.
/// </summary>
public sealed class LabSpacedReviewScheduler
{
    private readonly LabLessonPath _path;
    private readonly LabMasteryTracker _mastery;
    private readonly LabRecordStore<LabReviewOverride> _overrides;

    public LabSpacedReviewScheduler(LabLessonPath path, LabMasteryTracker mastery, string? overridesFile = null)
    {
        _path = path ?? throw new ArgumentNullException(nameof(path));
        _mastery = mastery ?? throw new ArgumentNullException(nameof(mastery));
        _overrides = new(overridesFile);
    }

    public static int DefaultInterval(LabMasteryLevel level) => level switch
    {
        LabMasteryLevel.Early or LabMasteryLevel.Developing => 1,
        LabMasteryLevel.Proficient => 3,
        LabMasteryLevel.Mastered => 7,
        _ => 0
    };

    public void SetInterval(string lessonId, int days)
    {
        _overrides.Remove(item => item.LessonId == lessonId);
        if (days > 0 && _path.Find(lessonId) is not null) _overrides.Add(new(lessonId, Math.Min(days, 365)));
    }

    public void ClearInterval(string lessonId) => _overrides.Remove(item => item.LessonId == lessonId);

    public IReadOnlyList<LabReviewItem> Schedule(DateOnly today)
    {
        List<LabReviewItem> items = [];
        foreach (var lesson in _path.Lessons)
        {
            var attempts = _mastery.AttemptsFor(lesson);
            if (attempts.Count == 0) continue;
            var level = _mastery.For(lesson).Level;
            var last = DateOnly.FromDateTime(attempts[^1].At.ToLocalTime().DateTime);
            var interval = _overrides.Items.LastOrDefault(item => item.LessonId == lesson.Id)?.IntervalDays ?? DefaultInterval(level);
            var status = IsRetained(attempts) ? LabReviewStatus.Retired : last.AddDays(interval) <= today ? LabReviewStatus.Due : LabReviewStatus.Scheduled;
            items.Add(new(lesson.Id, lesson.Title, last.AddDays(interval), status, interval));
        }

        return items.OrderBy(item => item.Status == LabReviewStatus.Retired).ThenBy(item => item.Due).ToList();
    }

    /// <summary>Retained: good results on three separate days spread over at least thirty days.</summary>
    private static bool IsRetained(IReadOnlyList<LabAttempt> attempts)
    {
        var days = attempts.GroupBy(attempt => DateOnly.FromDateTime(attempt.At.ToLocalTime().DateTime))
            .Select(group => (Day: group.Key, Rate: group.Count(attempt => attempt.Outcome == LabAttemptOutcome.Correct) / (double)group.Count()))
            .Where(day => day.Rate >= 0.8).OrderBy(day => day.Day).ToList();
        return days.Count >= 3 && days[^1].Day.DayNumber - days[0].Day.DayNumber >= 30;
    }
}

/// <summary>A short reference card. The wording is authored and reviewed; the worked example is built and verified by the engine.</summary>
public sealed record LabConceptCard(string LessonId, string Title, string Explanation, LabVerifiedExercise? Example);

public static class LabConceptCards
{
    private static readonly Dictionary<string, string> Explanations = new(StringComparer.Ordinal)
    {
        ["order-of-operations"] = "Brackets first, then powers, then multiplication and division, then addition and subtraction.",
        ["brackets-and-powers"] = "Work out what is inside the brackets before applying the power to the whole result.",
        ["adding-fractions"] = "Give the fractions a common denominator, then add the numerators.",
        ["one-step-equations"] = "Undo the constant first, then divide by the number multiplying the unknown.",
        ["both-sides"] = "Move the unknown to one side, the numbers to the other, then divide.",
        ["fractional-answers"] = "When the division does not come out whole, keep the answer as an exact fraction.",
        ["whole-roots"] = "A quadratic can have two roots. Check each one by putting it back in the equation.",
        ["general-quadratics"] = "With a leading coefficient other than one, the roots may not be whole numbers.",
    };

    public static LabConceptCard? For(LabLessonPath path, LabExerciseTemplateLibrary library, string lessonId, long seed = 1)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(library);
        if (path.Find(lessonId) is not { } lesson || !Explanations.TryGetValue(lessonId, out var text)) return null;
        var template = lesson.TemplateIds.Select(library.Find).FirstOrDefault(found => found is not null);
        var example = template is null ? null : LabExerciseGenerator.Generate(template, 1, seed).Exercises is { Count: > 0 } made ? made[0] : null;
        return new(lesson.Id, lesson.Title, text, example);
    }
}

public enum LabMisconceptionConfidence { Possible, Several }

public sealed record LabMisconceptionMatch(string Id, string Name, string Explanation, LabMisconceptionConfidence Confidence, IReadOnlyList<string> CorrectAnswers);

/// <summary>
/// Compares a wrong answer with the answers a known mistake would give, computed by the engine from the exercise's own values.
/// A match is a suggestion; the verified answer is always returned with it.
/// </summary>
public static class LabMisconceptionDetector
{
    private sealed record Known(string Id, string Name, string Explanation, string Template, Func<IReadOnlyDictionary<string, double>, string> Wrong);

    private static string N(double value) => value.ToString("R", CultureInfo.InvariantCulture);

    private static readonly Known[] KnownMistakes =
    [
        new("skipped-constant", "Skipping the constant", "The constant on the left has to be removed from both sides before dividing.", "linear-1", v => $"{N(v["c"])}/{N(v["a"])}"),
        new("added-constant", "Adding the constant", "A constant that is added on the left is removed by subtracting it, not by adding it.", "linear-1", v => $"({N(v["c"])}+{N(v["b"])})/{N(v["a"])}"),
        new("add-before-multiply", "Adding before multiplying", "Multiplication is done before addition, so the product comes first.", "arithmetic-1", v => $"({N(v["a"])}+{N(v["b"])})*{N(v["c"])}"),
        new("distributed-power", "Squaring each term", "A power applies to everything inside the brackets as a whole, not to each term separately.", "arithmetic-2", v => $"{N(v["a"])}^2+{N(v["b"])}^2-{N(v["c"])}"),
        new("added-across", "Adding across fractions", "Fractions are added over a common denominator. The denominators are not added.", "arithmetic-3", v => $"({N(v["a"])}+{N(v["c"])})/({N(v["b"])}+{N(v["d"])})")    ];

    public static IReadOnlyList<LabMisconceptionMatch> Detect(LabVerifiedExercise exercise, string? answer)
    {
        ArgumentNullException.ThrowIfNull(exercise);
        if (LabAttemptTracker.Compare(exercise, answer) != LabAttemptOutcome.Incorrect) return [];
        var given = Values(answer);
        if (given.Count == 0) return [];
        List<(Known Known, bool Hit)> hits = [];
        foreach (var known in KnownMistakes.Where(item => item.Template == exercise.Exercise.TemplateId))
        {
            if (LabEngineBridge.Parse(known.Wrong(exercise.Exercise.Values)) is not { } node || LabEngineBridge.Evaluate(node) is not { } wrong) continue;
            if (given.Any(value => Math.Abs(value - wrong) <= 1e-9 * Math.Max(1, Math.Abs(wrong)))) hits.Add((known, true));
        }

        var confidence = hits.Count > 1 ? LabMisconceptionConfidence.Several : LabMisconceptionConfidence.Possible;
        return hits.Select(hit => new LabMisconceptionMatch(hit.Known.Id, hit.Known.Name, hit.Known.Explanation, confidence, exercise.Answers)).ToList();
    }

    private static List<double> Values(string? answer)
    {
        List<double> values = [];
        foreach (var part in (answer ?? string.Empty).Split([';', ','], StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries))
        {
            var text = part.Contains('=') ? part[(part.IndexOf('=') + 1)..] : part;
            if (LabEngineBridge.Parse(text) is { } node && LabEngineBridge.Evaluate(node) is { } value) values.Add(value);
        }

        return values;
    }
}

public sealed record LabProgressSummary(int LessonsCompleted, int LessonsTotal, int ConceptsMastered, int Attempts, int Correct, IReadOnlyList<string> ReviewNext);

public static class LabProgressSummaryBuilder
{
    /// <summary>Counts straight from the stored records. Each figure can be traced to the attempt history.</summary>
    public static LabProgressSummary Build(LabLessonPath path, LabLessonProgress lessons, LabAttemptTracker attempts, LabMasteryTracker mastery, LabSpacedReviewScheduler review, DateOnly today)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(lessons);
        ArgumentNullException.ThrowIfNull(attempts);
        ArgumentNullException.ThrowIfNull(mastery);
        ArgumentNullException.ThrowIfNull(review);
        var due = review.Schedule(today).Where(item => item.Status == LabReviewStatus.Due).Select(item => item.Title).ToList();
        return new(lessons.CompletedCount, path.Lessons.Count, mastery.All().Count(item => item.Level == LabMasteryLevel.Mastered), attempts.Attempts.Count, attempts.CorrectCount(), due);
    }
}

public sealed record LabStudyGoal(string Id, string Title, IReadOnlyList<string> LessonIds, LabMasteryLevel Target, DateOnly Due, DateOnly Created);

public sealed record LabGoalProgress(LabStudyGoal Goal, int Reached, int Total, IReadOnlyList<string> Remaining, int DaysLeft);

/// <summary>A target such as mastering a unit by a date. Progress is read from the mastery record and never entered by hand.</summary>
public sealed class LabStudyGoals
{
    private readonly LabRecordStore<LabStudyGoal> _store;
    private readonly LabLessonPath _path;
    private readonly LabMasteryTracker _mastery;

    public LabStudyGoals(LabLessonPath path, LabMasteryTracker mastery, string? file)
    {
        _path = path ?? throw new ArgumentNullException(nameof(path));
        _mastery = mastery ?? throw new ArgumentNullException(nameof(mastery));
        _store = new(file);
    }

    public IReadOnlyList<LabStudyGoal> Goals => _store.Items;

    /// <summary>Sets a goal over a unit's lessons. Unknown lessons, an empty goal or a date already past are refused.</summary>
    public LabStudyGoal? Set(string title, IReadOnlyList<string> lessonIds, LabMasteryLevel target, DateOnly due, DateOnly today)
    {
        if (string.IsNullOrWhiteSpace(title) || lessonIds.Count == 0 || due < today || target < LabMasteryLevel.Proficient) return null;
        if (lessonIds.Any(id => _path.Find(id) is null)) return null;
        var goal = new LabStudyGoal(Guid.NewGuid().ToString("N"), title.Trim(), lessonIds.Distinct(StringComparer.Ordinal).ToList(), target, due, today);
        _store.Add(goal);
        return goal;
    }

    /// <summary>Changes the date or the target level. Goals are easy to change.</summary>
    public bool Change(string id, DateOnly due, LabMasteryLevel target, DateOnly today)
        => due >= today && target >= LabMasteryLevel.Proficient && _store.Replace(goal => goal.Id == id, goal => goal with { Due = due, Target = target });

    public bool Remove(string id) => _store.Remove(goal => goal.Id == id);

    public LabGoalProgress Progress(LabStudyGoal goal, DateOnly today)
    {
        ArgumentNullException.ThrowIfNull(goal);
        var remaining = goal.LessonIds.Where(id => _mastery.For(id) is not { } found || found.Level < goal.Target)
            .Select(id => _path.Find(id)?.Title ?? id).ToList();
        return new(goal, goal.LessonIds.Count - remaining.Count, goal.LessonIds.Count, remaining, goal.Due.DayNumber - today.DayNumber);
    }
}
