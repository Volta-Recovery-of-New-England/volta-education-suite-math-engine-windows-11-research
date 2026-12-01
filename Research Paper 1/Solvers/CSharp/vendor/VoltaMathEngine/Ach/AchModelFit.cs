using System.Globalization;
using System.Text.RegularExpressions;

namespace VoltaMathEngine.Ach;

/// <summary>How demanding a problem is for a language model that has to explain it, from plain arithmetic up to the abstract topics later groups add.</summary>
public enum AchMathDemand { Arithmetic, Algebra, Calculus, Multivariable, Abstract }

/// <summary>The outcome of comparing an attached model with a problem. A null warning means the model is at or above what the problem needs.</summary>
public sealed record AchModelFitResult(string ModelId, double? EstimatedBillions, AchMathDemand Demand, double RequiredBillions, string? Warning);

/// <summary>
/// Compares the attached model's size class with what a problem needs. A model's parameter count is the one capability figure every local model
/// publishes in its name or the catalog, so it stands in for a math benchmark score until the ACH.V corpora have measured the installed tiers.
/// A model whose size cannot be read is never blamed: no warning is issued for it.
/// </summary>
public static partial class AchModelFit
{
    private static readonly IReadOnlyDictionary<AchMathDemand, double> RequiredBillionsByDemand = new Dictionary<AchMathDemand, double>
    {
        [AchMathDemand.Arithmetic] = 0,
        [AchMathDemand.Algebra] = 1,
        [AchMathDemand.Calculus] = 2,
        [AchMathDemand.Multivariable] = 4,
        [AchMathDemand.Abstract] = 7
    };

    public static string Describe(AchMathDemand demand) => demand switch
    {
        AchMathDemand.Arithmetic => "arithmetic",
        AchMathDemand.Algebra => "algebra",
        AchMathDemand.Calculus => "calculus",
        AchMathDemand.Multivariable => "multivariable calculus",
        _ => "abstract algebra and similar topics"
    };

    /// <summary>The demand of a problem, read from its wording and the captions of its recorded steps.</summary>
    public static AchMathDemand Classify(string? question, IEnumerable<string>? stepTexts = null)
    {
        var text = ((question ?? "") + " " + string.Join(" ", stepTexts ?? [])).ToLowerInvariant();
        if (AbstractWords().IsMatch(text)) return AchMathDemand.Abstract;
        var variables = Variables().Matches(DerivativeOperator().Replace(text, " ")).Where(static m => m.Value is not ("e" or "i")).Select(static m => m.Value).Distinct().Count();
        var calculus = CalculusWords().IsMatch(text);
        if (MultivariableWords().IsMatch(text) || (calculus && variables >= 2)) return AchMathDemand.Multivariable;
        if (calculus) return AchMathDemand.Calculus;
        return variables > 0 || text.Contains('=') ? AchMathDemand.Algebra : AchMathDemand.Arithmetic;
    }

    /// <summary>Estimated size in billions of parameters: the catalog's figure when the model is a tier, otherwise the size written in its name ("1b", "3.7b", "270m").</summary>
    public static double? EstimateBillions(string modelId, AchModelCatalog? catalog = null)
    {
        foreach (var tier in (catalog ?? AchModelCatalog.CreateDefault()).Tiers)
            if (Same(modelId, tier.ProviderModelId)) return tier.TotalParametersBillions;
        var match = SizeInName().Match(modelId);
        if (!match.Success) return null;
        var value = double.Parse(match.Groups["n"].Value, CultureInfo.InvariantCulture);
        return match.Groups["u"].Value.Equals("m", StringComparison.OrdinalIgnoreCase) ? value / 1000 : value;
    }

    public static AchModelFitResult Evaluate(string modelId, AchMathDemand demand, AchModelCatalog? catalog = null)
    {
        var size = EstimateBillions(modelId, catalog);
        var required = RequiredBillionsByDemand[demand];
        string? warning = null;
        if (size is { } billions && billions < required)
            warning = $"The attached model ({modelId}, about {billions.ToString("0.#", CultureInfo.InvariantCulture)}B parameters) is below the math level this problem needs ({Describe(demand)}, roughly {required.ToString("0.#", CultureInfo.InvariantCulture)}B or more). "
                + "Its explanation is more likely to be vague or wrong, and more of it will be withheld by the checks. The recorded steps and the answer are unchanged and do not depend on the model.";
        return new(modelId, size, demand, required, warning);
    }

    private static bool Same(string installed, string tierId) => installed.Equals(tierId, StringComparison.OrdinalIgnoreCase) || installed.StartsWith(tierId + ":", StringComparison.OrdinalIgnoreCase);

    [GeneratedRegex(@"(?<![a-z0-9.])(?<n>\d+(?:\.\d+)?)\s*(?<u>[bm])(?![a-z0-9])", RegexOptions.IgnoreCase)]
    private static partial Regex SizeInName();

    [GeneratedRegex(@"\b(group|subgroup|homomorphism|isomorphism|quotient group|ring|ideal|field extension|galois|abelian|permutation group|coset)\b")]
    private static partial Regex AbstractWords();

    [GeneratedRegex(@"∂|∇|partial|gradient|curl|divergence|jacobian|double integral|triple integral|line integral|surface integral")]
    private static partial Regex MultivariableWords();

    [GeneratedRegex(@"d/d|derivative|differentiat|diff\b|∫|integra|\blim|limit|antiderivative|d[a-z]/d[a-z]")]
    private static partial Regex CalculusWords();

    [GeneratedRegex(@"d/d[a-z]|d[a-z]/d[a-z]")]
    private static partial Regex DerivativeOperator();

    [GeneratedRegex(@"(?<![a-z])[a-z](?![a-z(])", RegexOptions.IgnoreCase)]
    private static partial Regex Variables();
}
