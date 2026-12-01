using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Verification;

public enum ExplanationReusePart { Before, After, Intermediate, Condition }

public sealed record ExplanationWorkspaceValue(
    string SourceStepId,
    string SourceRevision,
    ExplanationReusePart Part,
    ExpressionNode Expression,
    string CanonicalSource)
{
    public ExplanationWorkspaceValue Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceStepId) || string.IsNullOrWhiteSpace(SourceRevision) ||
            !Enum.IsDefined(Part) || Expression is null || string.IsNullOrWhiteSpace(CanonicalSource))
            throw new ArgumentException("Explanation reuse values require source identity and structured mathematics.");
        var parsed = new MathExpressionParser().Parse(CanonicalSource);
        if (parsed.Expression is null || !parsed.Expression.Equals(Expression))
            throw new ArgumentException("Explanation reuse source does not preserve its canonical expression.");
        return this;
    }
}

/// <summary>Moves canonical expressions and branch conditions into the existing Calculator and Notes editors.</summary>
public sealed class ExplanationWorkspaceReuseService
{
    public ExplanationWorkspaceValue Create(
        string sourceStepId,
        string sourceRevision,
        ExplanationReusePart part,
        ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return new ExplanationWorkspaceValue(sourceStepId, sourceRevision, part, expression, ExpressionSourceSerializer.Serialize(expression)).Validate();
    }

    public ExplanationWorkspaceValue CreateCondition(string sourceBranchId, string sourceRevision, DerivationAlternative branch)
    {
        ArgumentNullException.ThrowIfNull(branch);
        if (branch.Condition is null) throw new InvalidOperationException("The branch has no structured condition to reuse.");
        return Create(sourceBranchId, sourceRevision, ExplanationReusePart.Condition, branch.Condition);
    }

    public void InsertIntoCalculator(ExplanationWorkspaceValue value, CalculatorPage calculator)
    {
        ArgumentNullException.ThrowIfNull(value);
        ArgumentNullException.ThrowIfNull(calculator);
        calculator.SetEntry(value.Validate().CanonicalSource);
    }

    public string InsertIntoNotes(
        ExplanationWorkspaceValue value,
        NotesPage notes,
        int index,
        NoteBlockKind kind = NoteBlockKind.DisplayMath)
    {
        ArgumentNullException.ThrowIfNull(value);
        ArgumentNullException.ThrowIfNull(notes);
        if (kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath))
            throw new ArgumentOutOfRangeException(nameof(kind));
        var validated = value.Validate();
        var id = Guid.NewGuid().ToString("N");
        notes.Insert(new NoteBlock(id, kind, validated.CanonicalSource,
            [new NoteReference(validated.SourceStepId, validated.SourceRevision)]), index);
        return id;
    }
}
