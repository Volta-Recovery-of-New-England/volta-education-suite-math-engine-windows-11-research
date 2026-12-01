using System.Globalization;
using System.Text;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Formulas;

public sealed record FormulaSearchMatch(FormulaLibraryEntry Entry, int Score, IReadOnlyList<string> MatchedFields, IReadOnlyList<string> Reasons);

/// <summary>Ranks local catalog metadata deterministically without indexing workspace documents.</summary>
public sealed class FormulaCatalogSearch
{
    private readonly IReadOnlyList<FormulaLibraryEntry> _entries;

    public FormulaCatalogSearch(IEnumerable<FormulaLibraryEntry> entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        _entries = entries.ToArray();
        if (_entries.Any(entry => entry is null)) throw new ArgumentException("Formula search catalog cannot contain null entries.", nameof(entries));
        foreach (var entry in _entries) entry.Validate();
        if (_entries.Select(entry => entry.Id).Distinct(StringComparer.Ordinal).Count() != _entries.Count)
            throw new ArgumentException("Formula search catalog identifiers must be unique.", nameof(entries));
    }

    public IReadOnlyList<FormulaSearchMatch> Search(string query, int maximumResults = 50)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(query);
        if (maximumResults is < 1 or > 1000) throw new ArgumentOutOfRangeException(nameof(maximumResults));
        var normalized = Normalize(query);
        var terms = Terms(normalized);
        if (terms.Length == 0) return [];

        var matches = new List<FormulaSearchMatch>();
        foreach (var entry in _entries)
        {
            var fields = new Dictionary<string, string[]>(StringComparer.Ordinal)
            {
                ["title"] = [Normalize(entry.Title)],
                ["alias"] = entry.Aliases.Select(Normalize).ToArray(),
                ["variable"] = entry.Variables.SelectMany(variable => new[] { Normalize(variable.Name), Normalize(variable.Meaning) }.Concat(variable.Aliases?.Select(Normalize) ?? [])).ToArray(),
                ["category"] = entry.Categories.Select(Normalize).ToArray(),
                ["math-source"] = [Normalize(entry.CanonicalSource)]
            };
            var searchable = string.Join(' ', fields.Values.SelectMany(values => values));
            if (!terms.All(term => searchable.Contains(term, StringComparison.Ordinal))) continue;

            var matched = fields.Where(pair => pair.Value.Any(value => terms.All(term => value.Contains(term, StringComparison.Ordinal)))).Select(pair => pair.Key).ToArray();
            var exact = fields.ToDictionary(pair => pair.Key, pair => pair.Value.Contains(normalized, StringComparer.Ordinal), StringComparer.Ordinal);
            var reasons = new List<string>();
            var score = 0;
            if (exact["title"]) { score = Math.Max(score, 1000); reasons.Add("Exact title match."); }
            if (exact["alias"]) { score = Math.Max(score, 950); reasons.Add("Exact alias match."); }
            if (exact["variable"]) { score = Math.Max(score, 800); reasons.Add("Exact variable-name or meaning match."); }
            if (exact["category"]) { score = Math.Max(score, 700); reasons.Add("Exact category match."); }
            if (exact["math-source"]) { score = Math.Max(score, 650); reasons.Add("Exact normalized math-source match."); }
            foreach (var (field, values) in fields)
            {
                if (values.Any(value => value.StartsWith(normalized, StringComparison.Ordinal)))
                {
                    score = Math.Max(score, field switch { "title" => 750, "alias" => 725, "variable" => 600, _ => 500 });
                    reasons.Add($"Query prefix matches {field} metadata.");
                }
                else if (values.Any(value => terms.All(term => value.Contains(term, StringComparison.Ordinal))) && score == 0)
                {
                    score = field switch { "title" => 500, "alias" => 475, "variable" => 400, "category" => 300, _ => 250 };
                    reasons.Add($"Query terms match {field} metadata.");
                }
            }
            if (reasons.Count == 0) reasons.Add("Query terms occur across formula metadata.");
            matches.Add(new(entry, score, matched, reasons));
        }

        return matches.OrderByDescending(match => match.Score)
            .ThenBy(match => match.Entry.Id, StringComparer.Ordinal).Take(maximumResults).ToArray();
    }

    internal static string Normalize(string value)
    {
        var expanded = value.Normalize(NormalizationForm.FormKD);
        var builder = new StringBuilder(expanded.Length);
        foreach (var character in expanded)
        {
            if (CharUnicodeInfo.GetUnicodeCategory(character) == UnicodeCategory.NonSpacingMark) continue;
            builder.Append(character switch
            {
                'π' or 'Π' => " pi ", 'μ' or 'Μ' => " mu ", 'σ' or 'Σ' => " sigma ", 'θ' or 'Θ' => " theta ",
                'α' or 'Α' => " alpha ", 'β' or 'Β' => " beta ", 'Δ' or 'δ' => " delta ", '√' => " sqrt ",
                '²' => " 2 ", '³' => " 3 ", '×' => " * ", '÷' => " / ", '−' => " - ",
                _ => char.ToLowerInvariant(character).ToString()
            });
        }
        return string.Join(' ', builder.ToString().Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries));
    }

    private static string[] Terms(string normalized)
        => normalized.Split([' ', '*', '/', '+', '-', '^', '(', ')', '=', ',', ':'], StringSplitOptions.RemoveEmptyEntries)
            .Where(term => term.Length > 0).Distinct(StringComparer.Ordinal).ToArray();
}
