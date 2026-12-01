using System.Collections.ObjectModel;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Verification;

public enum VerificationEvidenceClass { DeterministicRegression, PropertyOrMetamorphic, ExactInvariant, IndependentImplementation, RigorousNumericalEnclosure, PublishedReference, ExhaustiveBoundedEnumeration, SolverOrProof, Fuzz, Mutation, StaticAnalysis, PerformanceOrReliability }
public enum VerificationAssuranceLevel { Internal, Corroborated, Independent, Certified }
public enum VerificationOutcome { Pass, Fail, Warning, NotRun, NotApplicable }
public enum SourceAuthenticity { RetrievedAndChecked, DiscoveredOnly, Unavailable, ScarcityException }

public sealed record VerificationSourceReference(string SourceId, string Locator, SourceAuthenticity Authenticity, string VerificationNote, string? Version = null)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || string.IsNullOrWhiteSpace(Locator)) throw new ArgumentException("A source reference requires a stable identifier and locator.");
        if ((Authenticity == SourceAuthenticity.RetrievedAndChecked || Authenticity == SourceAuthenticity.DiscoveredOnly) && string.IsNullOrWhiteSpace(VerificationNote)) throw new ArgumentException("A source reference requires an explicit verification or limitation note.");
        if (Authenticity == SourceAuthenticity.ScarcityException && !VerificationNote.Contains("attempt", StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("A scarcity exception must document attempted source classes.");
    }
}

public sealed record SignificantVerificationClaim(string ClaimId, string FeatureId, string Domain, string ClaimType, bool IsSignificant, string SpecificationSource, string ExpectedResultSource, string MethodSource, IReadOnlyDictionary<string, string> Assumptions, string? PrecisionPolicy, VerificationEvidenceClass EvidenceClass, VerificationAssuranceLevel Assurance, string ConfidenceCeiling, IReadOnlyList<string> IndependenceRootIds)
{
    public void Validate()
    {
        if (Assumptions is null || IndependenceRootIds is null || string.IsNullOrWhiteSpace(ClaimId) || string.IsNullOrWhiteSpace(FeatureId) || string.IsNullOrWhiteSpace(Domain) || string.IsNullOrWhiteSpace(ClaimType)) throw new ArgumentException("Claims require stable identity, feature, domain, and claim type.");
        if (!IsSignificant) return;
        if (string.IsNullOrWhiteSpace(SpecificationSource) || string.IsNullOrWhiteSpace(ExpectedResultSource) || string.IsNullOrWhiteSpace(MethodSource)) throw new ArgumentException("Significant claims require specification, expected-result, and method provenance.");
        if (IndependenceRootIds.Count == 0 && Assurance >= VerificationAssuranceLevel.Independent) throw new ArgumentException("Independent assurance requires at least one independence root.");
        if (Assurance == VerificationAssuranceLevel.Certified && string.IsNullOrWhiteSpace(PrecisionPolicy)) throw new ArgumentException("Certified claims require an explicit precision or proof policy.");
    }
}

public sealed record IndependenceNode(string Id, string Kind, string Description)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Kind) || string.IsNullOrWhiteSpace(Description)) throw new ArgumentException("Independence nodes require stable identity, kind, and description."); }
}
public sealed record IndependenceEdge(string FromId, string ToId, string Relationship)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(FromId) || string.IsNullOrWhiteSpace(ToId) || string.IsNullOrWhiteSpace(Relationship)) throw new ArgumentException("Independence edges require endpoints and a relationship."); }
}
public sealed record IndependenceGraph(IReadOnlyList<IndependenceNode> Nodes, IReadOnlyList<IndependenceEdge> Edges)
{
    public void Validate()
    {
        if (Nodes is null || Edges is null) throw new ArgumentException("Independence graphs require node and edge collections.");
        if (Nodes.Any(node => node is null) || Edges.Any(edge => edge is null)) throw new ArgumentException("Independence graphs must not contain null records.");
        foreach (var node in Nodes) node.Validate();
        foreach (var edge in Edges) { edge.Validate(); if (!Nodes.Any(node => node.Id == edge.FromId) || !Nodes.Any(node => node.Id == edge.ToId)) throw new ArgumentException("Independence edges must reference declared nodes."); }
        if (Nodes.Select(node => node.Id).Distinct(StringComparer.Ordinal).Count() != Nodes.Count) throw new ArgumentException("Independence node identifiers must be unique.");
    }
    public bool HasMateriallyIndependentRoot(IEnumerable<string> rootIds) => rootIds.Any(root => Nodes.Any(node => node.Id == root));
}

public sealed record ReplayMetadata(string Generator, string GeneratorVersion, int? Seed, string? Counterexample, string ReplayCommand, bool IsReproducible)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(Generator) || string.IsNullOrWhiteSpace(GeneratorVersion) || string.IsNullOrWhiteSpace(ReplayCommand)) throw new ArgumentException("Replay metadata requires generator, version, and replay command.");
        if (IsReproducible && Seed is null && string.IsNullOrWhiteSpace(Counterexample)) throw new ArgumentException("A reproducible randomized result requires a seed or minimized counterexample.");
    }
}

public sealed record EnvironmentFingerprint(string DotnetRuntime, string OperatingSystem, string Architecture, string RepositoryRevision, string WorkingTreeState, IReadOnlyDictionary<string, string> ToolVersions)
{
    public static EnvironmentFingerprint Capture(string repositoryRevision, string workingTreeState, IReadOnlyDictionary<string, string>? toolVersions = null) => new(Environment.Version.ToString(), Environment.OSVersion.VersionString, System.Runtime.InteropServices.RuntimeInformation.ProcessArchitecture.ToString(), repositoryRevision, workingTreeState, new ReadOnlyDictionary<string, string>(new Dictionary<string, string>(toolVersions ?? new Dictionary<string, string>(), StringComparer.Ordinal)));
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(DotnetRuntime) || string.IsNullOrWhiteSpace(OperatingSystem) || string.IsNullOrWhiteSpace(Architecture) || string.IsNullOrWhiteSpace(RepositoryRevision)) throw new ArgumentException("Environment fingerprints require runtime, OS, architecture, and repository revision.");
        if (ToolVersions is null) throw new ArgumentException("Environment fingerprints require a tool-version collection.");
        if (ToolVersions.Keys.Any(key => string.IsNullOrWhiteSpace(key) || key.Contains("token", StringComparison.OrdinalIgnoreCase) || key.Contains("secret", StringComparison.OrdinalIgnoreCase))) throw new ArgumentException("Environment fingerprints must not contain blank, secret, or token fields.");
    }
}

public sealed record VerificationStageResult(string Stage, VerificationOutcome Outcome, string EvidenceReference, string? Diagnostic = null)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(Stage) || string.IsNullOrWhiteSpace(EvidenceReference)) throw new ArgumentException("Verification stage results require a stage and evidence reference."); }
}

public sealed record VerificationBundle(string SchemaVersion, string GateTier, EnvironmentFingerprint Environment, IReadOnlyList<string> SelectedTests, IReadOnlyList<SignificantVerificationClaim> Claims, IndependenceGraph Independence, IReadOnlyList<VerificationStageResult> Stages, IReadOnlyList<ReplayMetadata> Replays, string RetentionPolicy, DateTimeOffset GeneratedAtUtc)
{
    public void Validate()
    {
        if (SchemaVersion != "vf1-vf3/1" && SchemaVersion != "vf4-vf6/1" || string.IsNullOrWhiteSpace(GateTier) || string.IsNullOrWhiteSpace(RetentionPolicy)) throw new ArgumentException("Verification bundles require a supported schema, gate tier, and retention policy.");
        if (Environment is null || SelectedTests is null || Claims is null || Independence is null || Stages is null || Replays is null) throw new ArgumentException("Verification bundles require all evidence collections and environment records.");
        if (Claims.Any(claim => claim is null) || Stages.Any(stage => stage is null) || Replays.Any(replay => replay is null)) throw new ArgumentException("Verification bundles must not contain null evidence records.");
        Environment.Validate(); Independence.Validate(); foreach (var claim in Claims) { claim.Validate(); if (claim.IsSignificant && claim.Assurance >= VerificationAssuranceLevel.Independent && !Independence.HasMateriallyIndependentRoot(claim.IndependenceRootIds)) throw new ArgumentException("Independent claims must reference a declared independence root."); } foreach (var stage in Stages) stage.Validate(); foreach (var replay in Replays) replay.Validate(); if (Stages.Count == 0) throw new ArgumentException("Verification bundles must contain at least one stage result.");
    }
}

public static class VerificationBundleJson
{
    private static readonly JsonSerializerOptions Options = new(JsonSerializerDefaults.Web) { WriteIndented = true, Converters = { new JsonStringEnumConverter() } };
    public static string Serialize(VerificationBundle bundle) { ArgumentNullException.ThrowIfNull(bundle); bundle.Validate(); return JsonSerializer.Serialize(bundle, Options) + Environment.NewLine; }
    public static VerificationBundle Deserialize(string json) { var bundle = JsonSerializer.Deserialize<VerificationBundle>(json, Options) ?? throw new ArgumentException("Verification bundle JSON was empty."); bundle.Validate(); return bundle; }
    public static string Sha256(string content) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(content))).ToLowerInvariant();
}

public sealed record VerificationOwnershipDecision(string Owner, string Domain, IReadOnlyList<string> SharedServices, IReadOnlyList<string> LocalChecks, bool Applicable, string Rationale)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(Owner) || string.IsNullOrWhiteSpace(Domain) || string.IsNullOrWhiteSpace(Rationale)) throw new ArgumentException("Ownership decisions require an owner, domain, and rationale.");
        if (!Applicable && !Rationale.Contains("not applicable", StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("Non-applicable verification services require an explicit rationale.");
        if (SharedServices is null || LocalChecks is null) throw new ArgumentException("Ownership decisions require shared-service and local-check collections.");
        if (Owner.Equals("VF", StringComparison.OrdinalIgnoreCase) && LocalChecks.Count > 0) throw new ArgumentException("VF may own reusable services but not domain-specific correctness checks.");
    }
}
