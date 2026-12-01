using VoltaMathEngine.Application;
using VoltaMathEngine.Formulas;

namespace VoltaMathEngine.Ui;

/// <summary>Routes stable formula references into the shared Calculator and Notes surfaces.</summary>
public static class FormulaHandoffService
{
    public static void InsertIntoCalculator(CalculatorPage calculator, FormulaLibraryEntry entry)
    {
        ArgumentNullException.ThrowIfNull(calculator);
        ArgumentNullException.ThrowIfNull(entry);
        var coverage = Mu2FormulaLibraryCatalog.Create().CoverageManifest.Entries.SingleOrDefault(item => item.FormulaId == entry.Id)
            ?? throw new KeyNotFoundException("formula-coverage-not-registered:" + entry.Id);
        if (coverage.Status != FormulaCoverageStatus.Executable)
            throw new InvalidOperationException("formula-provider-unavailable:" + (coverage.ProviderId ?? coverage.AvailabilityNote ?? entry.Id));
        calculator.InsertFormulaReference(entry);
    }

    public static NoteBlock InsertIntoNotes(NotesPage notes, FormulaLibraryEntry entry, int index)
    {
        ArgumentNullException.ThrowIfNull(notes);
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        var block = new NoteBlock(Guid.NewGuid().ToString("N"), NoteBlockKind.DisplayMath, entry.CanonicalSource, [])
        {
            MathPresentation = new NoteMathPresentationState(entry.CanonicalExpression.CanonicalForm,
                NoteMathPresentation.LinearSource, SourceExpression: entry.CanonicalSource, FormulaReferenceId: entry.Id)
        };
        notes.Insert(block, index);
        return block;
    }

}
