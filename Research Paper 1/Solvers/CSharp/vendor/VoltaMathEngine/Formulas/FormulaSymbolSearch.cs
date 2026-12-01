using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Formulas;

public sealed record FormulaSymbolSearchQuery(IReadOnlyList<string> Symbols, IReadOnlyList<string> ContextTerms);
public sealed record FormulaSymbolMatch(string RequestedSymbol, string MatchedSymbol, string SemanticMeaning, string MatchKind);
public sealed record FormulaSymbolSearchResult(FormulaLibraryEntry Entry, int Score, IReadOnlyList<FormulaSymbolMatch> SymbolMatches, IReadOnlyList<string> Reasons);

/// <summary>Finds formulas by selected symbol identity and ranks them by declared mathematical meaning and context.</summary>
public sealed class FormulaSymbolSearch
{
    private readonly IReadOnlyList<FormulaLibraryEntry> _entries;

    public FormulaSymbolSearch(IEnumerable<FormulaLibraryEntry> entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        _entries = entries.ToArray();
        if (_entries.Any(entry => entry is null)) throw new ArgumentException("Formula symbol-search catalog cannot contain null entries.", nameof(entries));
        foreach (var entry in _entries) entry.Validate();
        if (_entries.Select(entry => entry.Id).Distinct(StringComparer.Ordinal).Count() != _entries.Count)
            throw new ArgumentException("Formula symbol-search catalog identifiers must be unique.", nameof(entries));
    }

    public IReadOnlyList<FormulaSymbolSearchResult> Search(FormulaSymbolSearchQuery query, int maximumResults = 50)
    {
        ArgumentNullException.ThrowIfNull(query);
        if (query.Symbols is null || query.ContextTerms is null || query.Symbols.Count == 0 || query.Symbols.Any(string.IsNullOrWhiteSpace) ||
            query.ContextTerms.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Symbol search requires selected symbols and valid context terms.", nameof(query));
        if (maximumResults is < 1 or > 1000) throw new ArgumentOutOfRangeException(nameof(maximumResults));

        var requested = query.Symbols.Select(FormulaCatalogSearch.Normalize).Distinct(StringComparer.Ordinal).ToArray();
        var context = query.ContextTerms.SelectMany(term => FormulaCatalogSearch.Normalize(term).Split(' ', StringSplitOptions.RemoveEmptyEntries))
            .Distinct(StringComparer.Ordinal).ToArray();
        var results = new List<FormulaSymbolSearchResult>();
        foreach (var entry in _entries)
        {
            var matches = new List<FormulaSymbolMatch>();
            foreach (var symbol in requested)
            {
                var variableMatches = entry.Variables.Where(variable =>
                    FormulaCatalogSearch.Normalize(variable.Name) == symbol || variable.Aliases?.Any(alias => FormulaCatalogSearch.Normalize(alias) == symbol) == true)
                    .Select(variable => new FormulaSymbolMatch(symbol, variable.Name, variable.Meaning,
                        FormulaCatalogSearch.Normalize(variable.Name) == symbol ? "variable-name" : "variable-alias"));
                matches.AddRange(variableMatches);
                if (symbol.Length > 0 && entry.CanonicalExpression.TraversePreOrder().OfType<NamedConstantExpression>()
                    .Any(constant => FormulaCatalogSearch.Normalize(constant.Name) == symbol))
                    matches.Add(new(symbol, symbol, "named mathematical constant", "canonical-constant"));
            }
            matches = matches.DistinctBy(match => $"{match.RequestedSymbol}:{match.MatchedSymbol}:{match.MatchKind}").ToList();
            if (requested.Any(symbol => !matches.Any(match => match.RequestedSymbol == symbol))) continue;

            var matchedVariableMeanings = matches.Where(match => match.MatchKind is "variable-name" or "variable-alias")
                .Select(match => FormulaCatalogSearch.Normalize(match.SemanticMeaning)).ToArray();
            var contextualFields = matchedVariableMeanings.Concat([FormulaCatalogSearch.Normalize(entry.Title)])
                .Concat(entry.Categories.Select(FormulaCatalogSearch.Normalize)).ToArray();
            var contextMatches = context.Where(term => contextualFields.Any(field => field.Contains(term, StringComparison.Ordinal))).Distinct(StringComparer.Ordinal).ToArray();
            var reasons = matches.Select(match => $"Symbol '{match.RequestedSymbol}' matches {match.MatchKind} '{match.MatchedSymbol}' with meaning '{match.SemanticMeaning}'.").ToList();
            reasons.AddRange(contextMatches.Select(term => $"Context term '{term}' matches declared formula metadata."));
            var score = matches.Count * 100 + contextMatches.Length * 50 + (context.Length == 0 ? 0 : contextMatches.Length * 25 / context.Length);
            results.Add(new(entry, score, matches, reasons));
        }

        return results.OrderByDescending(result => result.Score).ThenBy(result => result.Entry.Id, StringComparer.Ordinal)
            .Take(maximumResults).ToArray();
    }
}
