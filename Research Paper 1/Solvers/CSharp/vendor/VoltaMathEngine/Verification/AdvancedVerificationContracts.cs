using System.Globalization;

namespace VoltaMathEngine.Verification;

public sealed record CanonicalVerificationCase(
    string CaseId,
    string FeatureId,
    string Domain,
    string Input,
    string ExpectedSemantics,
    string ExpectedResult,
    string Assumptions,
    string Provenance,
    VerificationEvidenceClass EvidenceClass = VerificationEvidenceClass.DeterministicRegression)
{
    public void Validate()
    {
        if (new[] { CaseId, FeatureId, Domain, Input, ExpectedSemantics, ExpectedResult, Provenance }.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Canonical cases require identity, domain, input, semantic expectation, result, and provenance.");
        if (EvidenceClass is not (VerificationEvidenceClass.DeterministicRegression or VerificationEvidenceClass.ExactInvariant or VerificationEvidenceClass.PublishedReference))
            throw new ArgumentException("Canonical cases must use deterministic, exact, or published-reference evidence.");
    }
}

public sealed record PropertyVerificationSpec(
    string PropertyId,
    string FeatureId,
    string Domain,
    string Generator,
    string Preconditions,
    string Invariant,
    string Shrinking,
    string ReplayCommand,
    int? Seed,
    VerificationEvidenceClass EvidenceClass = VerificationEvidenceClass.PropertyOrMetamorphic)
{
    public void Validate()
    {
        if (new[] { PropertyId, FeatureId, Domain, Generator, Preconditions, Invariant, Shrinking, ReplayCommand }.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Property specifications require generator, preconditions, invariant, shrinking, and replay metadata.");
        if (EvidenceClass != VerificationEvidenceClass.PropertyOrMetamorphic) throw new ArgumentException("Property specifications use property or metamorphic evidence.");
    }
}

public sealed record MetamorphicRelation(
    string RelationId,
    string Domain,
    string Transformation,
    string ExpectedRelationship,
    string Preconditions,
    string GeneratorScope,
    string DerivationSource,
    string ReplayInformation)
{
    public void Validate()
    {
        if (new[] { RelationId, Domain, Transformation, ExpectedRelationship, Preconditions, GeneratorScope, DerivationSource, ReplayInformation }.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Metamorphic relations require identity, transformation, relationship, scope, derivation, and replay information.");
    }
}

public sealed record OracleAdapterDescriptor(string AdapterId, string Language, string Tool, string Version, IReadOnlyList<string> Operations, IReadOnlyDictionary<string, string> Conventions, bool ProductionDependency = false)
{
    public void Validate()
    {
        if (new[] { AdapterId, Language, Tool, Version }.Any(string.IsNullOrWhiteSpace) || Operations is null || Conventions is null || Operations.Count == 0 || Conventions.Count == 0 || Operations.Any(string.IsNullOrWhiteSpace) || Conventions.Any(pair => string.IsNullOrWhiteSpace(pair.Key) || string.IsNullOrWhiteSpace(pair.Value)))
            throw new ArgumentException("Oracle adapters require identity, version, supported operations, and explicit conventions.");
        if (ProductionDependency) throw new ArgumentException("Verification oracle adapters must not be production dependencies.");
    }
}

public sealed record OracleObservation(string AdapterId, string CaseId, string Status, string Value, string Precision, string Convention, string EvidenceReference)
{
    public void Validate()
    {
        if (new[] { AdapterId, CaseId, Status, Precision, Convention, EvidenceReference }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Oracle observations require structured identity, status, precision, convention, and evidence.");
        if (!Status.Equals("pass", StringComparison.OrdinalIgnoreCase) && !Status.Equals("fail", StringComparison.OrdinalIgnoreCase) && !Status.Equals("not_run", StringComparison.OrdinalIgnoreCase) && !Status.Equals("unknown", StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("Oracle observations must use an explicit status.");
        if (Status.Equals("pass", StringComparison.OrdinalIgnoreCase) && string.IsNullOrWhiteSpace(Value)) throw new ArgumentException("Passing oracle observations require a value.");
    }
}

public sealed record OracleDisagreement(string CaseId, IReadOnlyList<OracleObservation> Observations, string InvestigationStatus, string ResolutionOrLimitation)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(CaseId) || Observations is null || Observations.Any(observation => observation is null) || Observations.Count < 2 || string.IsNullOrWhiteSpace(InvestigationStatus) || string.IsNullOrWhiteSpace(ResolutionOrLimitation)) throw new ArgumentException("Oracle disagreements require two observations and preserved investigation evidence.");
        foreach (var observation in Observations) observation.Validate();
        if (Observations.Any(observation => !observation.CaseId.Equals(CaseId, StringComparison.Ordinal))) throw new ArgumentException("Oracle disagreement observations must reference the disagreement case.");
        if (Observations.Select(observation => observation.AdapterId).Distinct(StringComparer.Ordinal).Count() != Observations.Count) throw new ArgumentException("Oracle disagreements require distinct oracle adapters.");
        if (InvestigationStatus.Equals("resolved", StringComparison.OrdinalIgnoreCase) && ResolutionOrLimitation.Contains("majority", StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("Oracle disagreements cannot be resolved by majority voting.");
    }
}

public enum NumericalComparisonKind { Exact, Absolute, Relative, CombinedAbsoluteRelative, Ulp, Residual, BackwardError, CertifiedEnclosure }

public sealed record NumericalComparisonPolicy(NumericalComparisonKind Kind, double AbsoluteTolerance, double RelativeTolerance, int UlpTolerance, string Quantity, string Rationale, string ConditioningRule)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(Quantity) || string.IsNullOrWhiteSpace(Rationale) || string.IsNullOrWhiteSpace(ConditioningRule)) throw new ArgumentException("Numerical policies require quantity, rationale, and conditioning rule.");
        if (!double.IsFinite(AbsoluteTolerance) || AbsoluteTolerance < 0 || !double.IsFinite(RelativeTolerance) || RelativeTolerance < 0 || UlpTolerance < 0) throw new ArgumentException("Numerical policy tolerances must be finite and non-negative.");
        if (Kind == NumericalComparisonKind.Exact && (AbsoluteTolerance != 0 || RelativeTolerance != 0 || UlpTolerance != 0)) throw new ArgumentException("Exact comparisons cannot declare non-zero tolerances.");
        if (Kind == NumericalComparisonKind.Ulp && UlpTolerance == 0) throw new ArgumentException("ULP comparisons require a positive ULP budget.");
    }

    public bool Accepts(double actual, double expected, double residual = 0)
    {
        if (!double.IsFinite(actual) || !double.IsFinite(expected)) return false;
        if (Kind == NumericalComparisonKind.Exact) return actual.Equals(expected);
        if (Kind == NumericalComparisonKind.Residual || Kind == NumericalComparisonKind.BackwardError) return Math.Abs(residual) <= AbsoluteTolerance;
        if (Kind == NumericalComparisonKind.Ulp) return UlpDistance(actual, expected) <= (ulong)UlpTolerance;
        var scale = Math.Max(Math.Abs(actual), Math.Abs(expected));
        return Math.Abs(actual - expected) <= AbsoluteTolerance + RelativeTolerance * scale;
    }

    private static ulong UlpDistance(double actual, double expected)
    {
        static ulong OrderedBits(double value)
        {
            var bits = unchecked((ulong)BitConverter.DoubleToInt64Bits(value));
            return (bits & 0x8000_0000_0000_0000UL) != 0 ? ~bits + 1 : 0x8000_0000_0000_0000UL + bits;
        }

        var left = OrderedBits(actual);
        var right = OrderedBits(expected);
        return left >= right ? left - right : right - left;
    }
}

public sealed record RigorousBallEnclosure(string CaseId, string Midpoint, string Radius, int PrecisionBits, string Operation, string Backend, bool Certified)
{
    public void Validate()
    {
        if (new[] { CaseId, Midpoint, Radius, Operation, Backend }.Any(string.IsNullOrWhiteSpace) || PrecisionBits < 32) throw new ArgumentException("Rigorous enclosures require a case, midpoint, radius, operation, backend, and useful precision.");
        if (!decimal.TryParse(Radius, NumberStyles.Float, CultureInfo.InvariantCulture, out var radius) || radius < 0) throw new ArgumentException("Enclosure radius must be a non-negative invariant decimal.");
        if (!Certified) throw new ArgumentException("An enclosure record must explicitly identify certified evidence.");
    }
}

public sealed record NumericalPathologyCase(string CaseId, string Family, string Input, string ExpectedBehavior, string QualityMetric, string IndependentAnchor, string CrossPrecisionExpectation)
{
    public void Validate()
    {
        if (new[] { CaseId, Family, Input, ExpectedBehavior, QualityMetric, IndependentAnchor, CrossPrecisionExpectation }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Pathology cases require difficulty family, expected behavior, quality metric, independent anchor, and cross-precision expectation.");
    }
}
