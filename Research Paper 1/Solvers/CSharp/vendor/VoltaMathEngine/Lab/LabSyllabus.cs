using System.Text;
using System.Text.RegularExpressions;
using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Lab;

/// <summary>One topic read from a syllabus, with the practice sets that cover it. No practice sets means nothing can be offered for it yet.</summary>
public sealed record LabSyllabusEntry(string Heading, IReadOnlyList<string> Goals, string? Topic, IReadOnlyList<string> TemplateIds)
{
    public bool HasPractice => TemplateIds.Count > 0;
}

public sealed record LabSyllabusPlan(IReadOnlyList<LabSyllabusEntry> Entries, bool UsedModel)
{
    public IReadOnlyList<LabSyllabusEntry> Matched => Entries.Where(entry => entry.HasPractice).ToList();

    public IReadOnlyList<LabSyllabusEntry> Unmatched => Entries.Where(entry => !entry.HasPractice).ToList();
}

/// <summary>
/// Turns a pasted syllabus into custom lessons. The local model may only tidy the outline into topics and goals; it never writes
/// a problem, a value or an answer. Every topic is then matched by fixed keywords to practice sets that already exist, so the engine
/// still creates and checks each exercise. A topic with no matching practice set is reported and left out, not invented.
/// </summary>
public static partial class LabSyllabus
{
    private const int MaxEntries = 60;
    private const int MaxLine = 160;

    private static readonly Dictionary<string, string[]> Keywords = new(StringComparer.Ordinal)
    {
        ["linear-1"] = ["linear equation", "one-step", "one step", "two-step", "solving equation", "solve for", "equations"],
        ["linear-2"] = ["both sides", "multi-step", "multistep"],
        ["linear-3"] = ["fractional answer", "rational solution"],
        ["quadratic-1"] = ["quadratic", "factoring", "factorising", "factorizing", "parabola", "zeros of"],
        ["quadratic-2"] = ["quadratic formula", "leading coefficient", "completing the square"],
        ["arithmetic-1"] = ["order of operations", "pemdas", "bodmas", "arithmetic", "operations"],
        ["arithmetic-2"] = ["bracket", "parenthes", "exponent", "powers", "squares"],
        ["arithmetic-3"] = ["fraction", "rational number"],
        ["calculus-1"] = ["derivative", "differentiat", "power rule", "calculus", "tangent"],
        ["calculus-2"] = ["sum rule", "polynomial derivative", "derivatives of polynomials"],
        ["calculus-3"] = ["product rule", "chain rule", "trigonometric derivative"],
        ["calculus-4"] = ["limit", "continuity", "approaches"],
        ["multivariable-1"] = ["partial derivative", "multivariable", "multivariate", "several variables", "vector calculus"],
        ["multivariable-2"] = ["partial derivative", "multivariable", "multivariate", "gradient"],
        ["linear-algebra-1"] = ["trace", "matrix", "matrices", "linear algebra"],
        ["linear-algebra-2"] = ["determinant", "matrix", "matrices", "linear algebra"],
        ["linear-algebra-3"] = ["determinant", "3 by 3", "3x3", "matrix", "matrices"],
        ["complex-1"] = ["complex number", "imaginary", "modulus", "complex"],
        ["complex-2"] = ["complex number", "imaginary", "complex arithmetic", "complex"]
    };

    [GeneratedRegex(@"^\s*(?:(?:week|unit|chapter|lesson|module|topic|section|day|part)\s*\d+\s*[:.\-–—)]*\s*|\d+(?:\.\d+)*\s*[.):\-–—]\s*|[-*•–]\s*)", RegexOptions.IgnoreCase)]
    private static partial Regex Prefix();

    /// <summary>The built-in reader: headings are unindented lines; indented or bulleted lines under one are its goals.</summary>
    public static LabSyllabusPlan Parse(string? text, LabExerciseTemplateLibrary library)
    {
        ArgumentNullException.ThrowIfNull(library);
        List<(string Heading, List<string> Goals)> outline = [];
        foreach (var raw in (text ?? string.Empty).Split('\n'))
        {
            var line = raw.TrimEnd('\r');
            if (string.IsNullOrWhiteSpace(line) || line.Length > MaxLine) continue;
            var subordinate = outline.Count > 0 && (char.IsWhiteSpace(line[0]) || IsBullet(line));
            var cleaned = Prefix().Replace(line, string.Empty).Trim().TrimEnd(':');
            if (cleaned.Length == 0) continue;
            if (subordinate && outline.Count > 0) { outline[^1].Goals.Add(cleaned); continue; }
            var colon = cleaned.IndexOf(':');
            if (colon > 0 && colon < cleaned.Length - 1 && cleaned[(colon + 1)..].Contains(','))
            {
                var goals = cleaned[(colon + 1)..].Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).ToList();
                outline.Add((cleaned[..colon].Trim(), goals));
            }
            else outline.Add((cleaned, []));
            if (outline.Count >= MaxEntries) break;
        }

        return new(outline.Select(item => Match(item.Heading, item.Goals, library)).ToList(), false);
    }

    private static bool IsBullet(string line)
    {
        var trimmed = line.TrimStart();
        return trimmed.Length > 1 && trimmed[0] is '-' or '•' or '*' or '–' && trimmed[1] == ' ';
    }

    /// <summary>Asks the connected local model to tidy the outline, then matches with the same fixed keywords. Any failure falls back to the built-in reader.</summary>
    public static async Task<LabSyllabusPlan> ParseAsync(LocalRuntime runtime, LabAiConnection connection, string? text, LabExerciseTemplateLibrary library, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(runtime);
        ArgumentNullException.ThrowIfNull(connection);
        ArgumentNullException.ThrowIfNull(library);
        var request = (text ?? string.Empty).Trim();
        if (request.Length > 6000) request = request[..6000];
        var reply = request.Length == 0 ? null : await LabModelCall.AskAsync(runtime, connection, Instruction, request, 800, timeout, cancellationToken).ConfigureAwait(false);
        if (reply is null) return Parse(text, library);
        List<LabSyllabusEntry> entries = [];
        foreach (var line in reply.Split('\n'))
        {
            var parts = line.Split('|', 2);
            var heading = Prefix().Replace(parts[0], string.Empty).Trim();
            if (heading.Length == 0 || heading.Length > 90 || heading.Contains('=') || entries.Count >= MaxEntries) continue;
            var goals = parts.Length > 1 ? parts[1].Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).Where(goal => goal.Length is > 0 and <= MaxLine && !goal.Contains('=')).ToList() : [];
            entries.Add(Match(heading, goals, library));
        }

        return entries.Count == 0 ? Parse(text, library) : new(entries, true);
    }

    private const string Instruction = "You turn a course syllabus into a plain outline. Reply with one line per topic in the form: Topic | goal; goal. "
        + "Use only wording found in the syllabus. Do not solve anything and do not write numbers, equations or answers.";

    private static LabSyllabusEntry Match(string heading, List<string> goals, LabExerciseTemplateLibrary library)
    {
        var haystack = (heading + " " + string.Join(" ", goals)).ToLowerInvariant();
        Dictionary<string, int> topicScore = new(StringComparer.OrdinalIgnoreCase);
        HashSet<string> hits = new(StringComparer.Ordinal);
        foreach (var template in library.Templates)
        {
            if (!Keywords.TryGetValue(template.Id, out var words)) continue;
            var score = words.Count(word => haystack.Contains(word, StringComparison.Ordinal));
            if (score == 0) continue;
            hits.Add(template.Id);
            topicScore[template.Topic] = topicScore.GetValueOrDefault(template.Topic) + score;
        }

        if (topicScore.Count == 0) return new(heading, goals, null, []);
        var best = topicScore.OrderByDescending(pair => pair.Value).ThenBy(pair => pair.Key, StringComparer.OrdinalIgnoreCase).First().Key;
        var ids = library.For(best).Where(template => hits.Contains(template.Id)).OrderBy(template => template.Difficulty).Select(template => template.Id).ToList();
        if (ids.Count == 0) ids = library.For(best).OrderBy(template => template.Difficulty).Select(template => template.Id).ToList();
        return new(heading, goals, best, ids);
    }

    /// <summary>The lessons a plan would add. A heading that already names a lesson in the path is skipped.</summary>
    public static IReadOnlyList<LabLesson> ToLessons(LabSyllabusPlan plan, LabLessonPath path)
    {
        ArgumentNullException.ThrowIfNull(plan);
        ArgumentNullException.ThrowIfNull(path);
        List<LabLesson> lessons = [];
        HashSet<string> taken = new(path.Lessons.Select(lesson => lesson.Id), StringComparer.Ordinal);
        foreach (var entry in plan.Matched)
        {
            if (path.Lessons.Any(lesson => string.Equals(lesson.Title, entry.Heading, StringComparison.OrdinalIgnoreCase))) continue;
            var id = "custom-" + Slug(entry.Heading);
            var unique = id;
            for (var number = 2; !taken.Add(unique); number++) unique = id + "-" + number;
            lessons.Add(new(unique, entry.Heading, entry.Topic ?? string.Empty, entry.Goals, entry.TemplateIds, []));
        }

        return lessons;
    }

    private static string Slug(string text)
    {
        var builder = new StringBuilder();
        foreach (var character in text.ToLowerInvariant())
        {
            if (char.IsLetterOrDigit(character)) builder.Append(character);
            else if (builder.Length > 0 && builder[^1] != '-') builder.Append('-');
        }

        var slug = builder.ToString().Trim('-');
        return slug.Length == 0 ? "lesson" : slug.Length > 40 ? slug[..40].TrimEnd('-') : slug;
    }
}

/// <summary>The lessons a person added from a syllabus. They are saved, and each is registered on the path beside the built-in ones.</summary>
public sealed class LabCustomLessons
{
    private readonly LabRecordStore<LabLesson> _store;

    public LabCustomLessons(string? path) => _store = new(path);

    public IReadOnlyList<LabLesson> Lessons => _store.Items;

    public bool IsCustom(string lessonId) => _store.Items.Any(lesson => lesson.Id == lessonId);

    /// <summary>Registers the saved lessons on a path. Call once after the path is built.</summary>
    public void LoadInto(LabLessonPath path)
    {
        ArgumentNullException.ThrowIfNull(path);
        foreach (var lesson in _store.Items) path.Register(lesson);
    }

    public int Add(LabLessonPath path, IEnumerable<LabLesson> lessons)
    {
        ArgumentNullException.ThrowIfNull(path);
        ArgumentNullException.ThrowIfNull(lessons);
        var added = 0;
        foreach (var lesson in lessons)
        {
            if (!path.Register(lesson)) continue;
            _store.Add(lesson);
            added++;
        }

        return added;
    }

    public bool Remove(LabLessonPath path, string lessonId)
    {
        ArgumentNullException.ThrowIfNull(path);
        if (!IsCustom(lessonId) || !path.Unregister(lessonId)) return false;
        _store.Remove(lesson => lesson.Id == lessonId);
        return true;
    }
}
