namespace VoltaMathEngine.Verification;

/// <summary>Deterministic explanation wording for the simplifier's rewrite rules.</summary>
public static class DefaultRuleExplanationCatalog
{
    public const string Version = "1";

    private static readonly string[] Placeholders = ["principle", "operation", "before", "after"];

    private static RuleExplanationTemplate Rule(string id, string principle, string concise, string standard)
        => new(id, principle, concise, standard,
            $"{standard} Here the {{principle}} was applied during {{operation}}, so {{before}} is rewritten as {{after}} without changing its value.", Placeholders);

    public static RuleExplanationTemplateCatalog Create() => new(Version,
    [
        Rule("exact-constant-fold", "Exact arithmetic", "Evaluate {before} exactly.", "Evaluate the constant arithmetic in {before} exactly, giving {after}."),
        Rule("add-zero", "Additive identity", "Adding zero changes nothing.", "Adding zero leaves a value unchanged, so {before} becomes {after}."),
        Rule("multiply-one", "Multiplicative identity", "Multiplying by one changes nothing.", "Multiplying by one leaves a value unchanged, so {before} becomes {after}."),
        Rule("multiply-zero", "Zero product", "Anything times zero is zero.", "A product with a zero factor is zero, so {before} becomes {after}."),
        Rule("subtract-zero", "Additive identity", "Subtracting zero changes nothing.", "Subtracting zero leaves a value unchanged, so {before} becomes {after}."),
        Rule("divide-one", "Multiplicative identity", "Dividing by one changes nothing.", "Dividing by one leaves a value unchanged, so {before} becomes {after}."),
        Rule("power-one", "Exponent of one", "A power of one is the base itself.", "Raising to the first power leaves the base unchanged, so {before} becomes {after}."),
        Rule("negative-zero", "Zero has no sign", "Negative zero is zero.", "The negative of zero is zero, so {before} becomes {after}."),
        Rule("normalize-negative-exact", "Sign normalization", "Write the sign as part of the number.", "The sign of an exact value is folded into the value, so {before} becomes {after}."),
        Rule("negative-one-factor", "Multiplying by negative one", "Multiplying by -1 negates.", "A factor of negative one is the same as negating, so {before} becomes {after}."),
        Rule("paired-negative-factors", "Product of two negatives", "Two negatives cancel.", "Two negative factors multiply to a positive, so {before} becomes {after}."),
        Rule("double-negation", "Double negation", "Two negations cancel.", "Negating twice returns the original value, so {before} becomes {after}."),
        Rule("combine-like-powers", "Product of powers", "Add exponents of the same base.", "Powers of the same base multiply by adding their exponents, so {before} becomes {after}."),
        Rule("combine-nested-powers", "Power of a power", "Multiply the exponents.", "A power of a power multiplies the exponents, so {before} becomes {after}."),
        Rule("distribute-nonnegative-power", "Power of a product", "Apply the exponent to each factor.", "For a nonnegative base, the exponent applies to each factor, so {before} becomes {after}."),
        Rule("combine-like-terms", "Combining like terms", "Add the coefficients of like terms.", "Terms with the same variable part are added by adding their coefficients, so {before} becomes {after}."),
        Rule("restore-canonical-order", "Canonical ordering", "Put the terms in standard order.", "Terms and factors are reordered into the standard order, so {before} becomes {after}."),
        Rule("cancel-common-factor", "Cancelling a common factor", "Cancel the shared factor.", "A factor shared by numerator and denominator cancels, so {before} becomes {after}; the factor must not be zero.")
    ]);
}
