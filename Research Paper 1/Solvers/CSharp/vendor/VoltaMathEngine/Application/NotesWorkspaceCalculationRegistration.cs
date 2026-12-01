namespace VoltaMathEngine.Application;

public sealed partial class NotesWorkspaceContract
{
    public void RegisterCalculation(NoteCalculationState calculation)
    {
        calculation.Validate();
        RequireBlockKind(calculation.BlockId, NoteBlockKind.Calculation, "Calculation block is not present in the note.");
        if (!_calculations.TryAdd(calculation.BlockId, calculation)) throw new InvalidOperationException("Calculation state is already registered for this block.");
        _calculationsSnapshot = null;
    }
    public void UpdateCalculation(NoteCalculationState calculation)
    {
        calculation.Validate();
        if (!_calculations.ContainsKey(calculation.BlockId)) throw new KeyNotFoundException("Calculation state is not registered.");
        RequireBlockKind(calculation.BlockId, NoteBlockKind.Calculation, "Calculation block is not present in the note.");
        _calculations[calculation.BlockId] = calculation;
        _calculationsSnapshot = null;
    }
    public void RegisterEmbed(NoteEmbedState embed)
    {
        embed.Validate();
        RequireEmbedBlock(embed.BlockId);
        if (!_embeds.TryAdd(embed.BlockId, embed)) throw new InvalidOperationException("Embed state is already registered for this block.");
        _embedsSnapshot = null;
    }
    public void UpdateEmbed(NoteEmbedState embed)
    {
        embed.Validate();
        if (!_embeds.ContainsKey(embed.BlockId)) throw new KeyNotFoundException("Embed state is not registered.");
        RequireEmbedBlock(embed.BlockId);
        _embeds[embed.BlockId] = embed;
        _embedsSnapshot = null;
    }
}
