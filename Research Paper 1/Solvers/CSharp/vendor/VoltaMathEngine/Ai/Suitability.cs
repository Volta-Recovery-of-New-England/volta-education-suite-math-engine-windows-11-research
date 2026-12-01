namespace VoltaMathEngine.Ai;

public enum Suitability { Suitable, Marginal, Unsuitable, Unknown }
public sealed record SuitabilityResult(Suitability Outcome, IReadOnlyList<string> Reasons)
{
    public bool IsUsable => Outcome is Suitability.Suitable or Suitability.Marginal;
}
public static class HardwareModelSuitabilityEvaluator
{
    public static SuitabilityResult Evaluate(ModelMetadata model, ProviderDescriptor provider, HardwareProfile hardware, ModelResourceRequirements requirements, long? availableDiskBytes = null)
    {
        var reasons = new List<string>();
        if (!model.Available || !provider.Available) return new(Suitability.Unsuitable, ["The model or provider is unavailable."]);
        if (!model.ProviderId.Equals(provider.Id, StringComparison.OrdinalIgnoreCase)) return new(Suitability.Unsuitable, ["The model belongs to a different provider."]);
        if (requirements.MinimumMemoryBytes is long minimum && hardware.AvailableMemoryBytes < (ulong)Math.Max(0, minimum)) return new(Suitability.Unsuitable, ["Available memory is below the model minimum."]);
        if (requirements.DiskBytes is long disk && availableDiskBytes is long availableDisk && availableDisk < disk) return new(Suitability.Unsuitable, ["Available disk space is below the model requirement."]);
        if (requirements.RequiredAccelerators.Any() && !hardware.Accelerator.Supported) return new(Suitability.Unsuitable, ["A required accelerator is unavailable."]);
        if (requirements.MinimumMemoryBytes is null || requirements.DiskBytes is null || availableDiskBytes is null || !hardware.FactsComplete) return new(Suitability.Unknown, ["One or more resource facts are unknown."]);
        if (requirements.RecommendedMemoryBytes is long recommended && hardware.AvailableMemoryBytes < (ulong)Math.Max(0, recommended)) reasons.Add("The model fits the minimum memory but has a narrow safety margin.");
        return reasons.Count == 0 ? new(Suitability.Suitable, ["The model fits the declared provider and resource requirements."]) : new(Suitability.Marginal, reasons);
    }
}
