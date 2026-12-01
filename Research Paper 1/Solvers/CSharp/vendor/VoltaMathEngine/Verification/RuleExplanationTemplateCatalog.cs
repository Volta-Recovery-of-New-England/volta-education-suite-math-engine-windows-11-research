using System.Text.RegularExpressions;

namespace VoltaMathEngine.Verification;

public enum ExplanationDetailLevel { Concise, Standard, Expanded }

/// <summary>Localized text and principle metadata are kept outside the transformation implementation.</summary>
public sealed record RuleExplanationTemplate(
    string RuleId,
    string PrincipleName,
    string ConciseTemplate,
    string StandardTemplate,
    string ExpandedTemplate,
    IReadOnlyList<string> Placeholders)
{
    public RuleExplanationTemplate Validate()
    {
        if (string.IsNullOrWhiteSpace(RuleId) || string.IsNullOrWhiteSpace(PrincipleName) || Placeholders is null ||
            Placeholders.Any(string.IsNullOrWhiteSpace) || Placeholders.Distinct(StringComparer.Ordinal).Count() != Placeholders.Count)
            throw new ArgumentException("Rule explanation template metadata is incomplete.");
        var expected = Placeholders.ToHashSet(StringComparer.Ordinal);
        foreach (var text in new[] { ConciseTemplate, StandardTemplate, ExpandedTemplate })
        {
            if (string.IsNullOrWhiteSpace(text)) throw new ArgumentException("Every explanation detail level requires a template.");
            var occurrences = Regex.Matches(text, @"{([A-Za-z][A-Za-z0-9_.-]*)}").Select(match => match.Groups[1].Value).ToArray();
            var actual = occurrences.ToHashSet(StringComparer.Ordinal);
            if (!actual.IsSubsetOf(expected) || text.Count(character => character == '{') != occurrences.Length || text.Count(character => character == '}') != occurrences.Length)
                throw new ArgumentException("Explanation templates may only use declared placeholders.");
        }
        var expanded = Regex.Matches(ExpandedTemplate, @"{([A-Za-z][A-Za-z0-9_.-]*)}").Select(match => match.Groups[1].Value).ToHashSet(StringComparer.Ordinal);
        if (!expanded.SetEquals(expected)) throw new ArgumentException("Expanded explanation templates must cover every declared placeholder.");
        return this;
    }

    public string For(ExplanationDetailLevel level) => level switch
    {
        ExplanationDetailLevel.Concise => ConciseTemplate,
        ExplanationDetailLevel.Standard => StandardTemplate,
        ExplanationDetailLevel.Expanded => ExpandedTemplate,
        _ => throw new ArgumentOutOfRangeException(nameof(level))
    };
}

public sealed record RuleExplanationTemplateCatalog(string Version, IReadOnlyList<RuleExplanationTemplate> Templates)
{
    public RuleExplanationTemplateCatalog Validate()
    {
        if (string.IsNullOrWhiteSpace(Version) || Templates is null || Templates.Any(template => template is null))
            throw new ArgumentException("Explanation catalog version and templates are required.");
        foreach (var template in Templates) template.Validate();
        if (Templates.Select(template => template.RuleId).Distinct(StringComparer.Ordinal).Count() != Templates.Count)
            throw new ArgumentException("Explanation catalog rule IDs must be unique.");
        return this;
    }

    public bool TryGet(string ruleId, out RuleExplanationTemplate? template)
    {
        Validate();
        template = Templates.SingleOrDefault(item => string.Equals(item.RuleId, ruleId, StringComparison.Ordinal));
        return template is not null;
    }
}
