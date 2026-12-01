namespace VoltaMathEngine.Formulas;

public enum FormulaReferenceStatus { Current, Updated, Deprecated, Removed, NotFound, VersionAhead }

public sealed record FormulaCatalogSnapshot(int CatalogVersion, IReadOnlyList<FormulaLibraryEntry> Entries, IReadOnlySet<string> RemovedFormulaIds)
{
    public FormulaCatalogSnapshot Validate()
    {
        if (CatalogVersion < 1 || Entries is null || RemovedFormulaIds is null || Entries.Any(entry => entry is null) || RemovedFormulaIds.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Formula catalog snapshot is incomplete.");
        foreach (var entry in Entries) entry.Validate();
        if (Entries.Select(entry => entry.Id).Distinct(StringComparer.Ordinal).Count() != Entries.Count)
            throw new ArgumentException("Formula catalog identifiers must be unique.");
        if (Entries.Any(entry => RemovedFormulaIds.Contains(entry.Id)))
            throw new ArgumentException("An identifier cannot be both active and removed.");
        return this;
    }

    public FormulaReferenceResolution Resolve(string formulaId, int savedContentVersion)
    {
        Validate();
        ArgumentException.ThrowIfNullOrWhiteSpace(formulaId);
        if (savedContentVersion < 1) throw new ArgumentOutOfRangeException(nameof(savedContentVersion));
        var entry = Entries.FirstOrDefault(candidate => candidate.Id.Equals(formulaId, StringComparison.Ordinal));
        if (entry is null)
            return new FormulaReferenceResolution(RemovedFormulaIds.Contains(formulaId) ? FormulaReferenceStatus.Removed : FormulaReferenceStatus.NotFound,
                formulaId, savedContentVersion, null, null).Validate();
        if (savedContentVersion > entry.ContentVersion)
            return new FormulaReferenceResolution(FormulaReferenceStatus.VersionAhead, formulaId, savedContentVersion, entry.ContentVersion, entry).Validate();
        if (entry.IsDeprecated)
            return new FormulaReferenceResolution(FormulaReferenceStatus.Deprecated, formulaId, savedContentVersion, entry.ContentVersion, entry).Validate();
        return new FormulaReferenceResolution(savedContentVersion == entry.ContentVersion ? FormulaReferenceStatus.Current : FormulaReferenceStatus.Updated,
            formulaId, savedContentVersion, entry.ContentVersion, entry).Validate();
    }
}

public sealed record FormulaReferenceResolution(
    FormulaReferenceStatus Status,
    string FormulaId,
    int SavedContentVersion,
    int? CurrentContentVersion,
    FormulaLibraryEntry? Entry)
{
    public FormulaReferenceResolution Validate()
    {
        if (!Enum.IsDefined(Status) || string.IsNullOrWhiteSpace(FormulaId) || SavedContentVersion < 1 || CurrentContentVersion is < 1 ||
            (Status is FormulaReferenceStatus.Current or FormulaReferenceStatus.Updated or FormulaReferenceStatus.Deprecated or FormulaReferenceStatus.VersionAhead) && Entry is null ||
            (Status is FormulaReferenceStatus.Removed or FormulaReferenceStatus.NotFound) && (Entry is not null || CurrentContentVersion is not null) ||
            Entry is not null && (Entry.Id != FormulaId || Entry.ContentVersion != CurrentContentVersion))
            throw new ArgumentException("Formula reference resolution is inconsistent.");
        return this;
    }
}
