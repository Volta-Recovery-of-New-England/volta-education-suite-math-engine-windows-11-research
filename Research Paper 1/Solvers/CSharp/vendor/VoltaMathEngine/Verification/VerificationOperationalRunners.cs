using System.Diagnostics;
using System.Security.Cryptography;
using System.Text;

namespace VoltaMathEngine.Verification;

public sealed record FuzzTargetResult(bool Accepted, bool SemanticFailure, string Diagnostic);
public sealed record FuzzCampaignReport(string ProfileId, int Executed, int Rejected, int SemanticFailures, TimeSpan Elapsed, IReadOnlyList<FuzzFinding> Findings, bool BudgetExhausted)
{
    public void Validate()
    {
        if (Findings is not null && Findings.Any(finding => finding is null)) throw new ArgumentException("Fuzz reports cannot contain null findings.");
        if (Findings is not null) foreach (var finding in Findings) finding.Validate();
        if (Findings is null || string.IsNullOrWhiteSpace(ProfileId) || Executed < 0 || Rejected < 0 || SemanticFailures < 0 || Elapsed < TimeSpan.Zero || Rejected > Executed || SemanticFailures > Executed || Findings.Count != SemanticFailures || Findings.Any(finding => finding.ProfileId != ProfileId) || Findings.Select(finding => finding.FindingId).Distinct(StringComparer.Ordinal).Count() != Findings.Count) throw new ArgumentException("Fuzz reports must reconcile executed work and preserve profile ownership.");
    }
}

public static class DeterministicFuzzCampaign
{
    public static FuzzCampaignReport Run(FuzzProfile profile, IReadOnlyList<string> seeds, Func<string, FuzzTargetResult> target)
    {
        profile.Validate();
        if (seeds is null || seeds.Count == 0) throw new ArgumentException("A fuzz campaign requires a non-empty seeded corpus.", nameof(seeds));
        if (seeds.Any(seed => seed is null)) throw new ArgumentException("A fuzz campaign seed corpus cannot contain null entries.", nameof(seeds));
        ArgumentNullException.ThrowIfNull(target);
        var started = Stopwatch.GetTimestamp();
        var findings = new List<FuzzFinding>();
        var executed = 0;
        var rejected = 0;
        var semanticFailures = 0;
        var budgetExhausted = false;
        var caseIndex = 0;
        foreach (var seed in seeds.SelectMany(GenerateMutations).Take(profile.IterationBudget))
        {
            if (Stopwatch.GetElapsedTime(started) >= profile.TimeBudget) { budgetExhausted = true; break; }
            caseIndex++;
            executed++;
            FuzzTargetResult result;
            try { result = target(seed) ?? throw new InvalidOperationException("The fuzz target returned no result."); }
            catch (Exception exception) { result = new(false, true, "unexpected-exception:" + exception.GetType().Name); }
            if (!result.Accepted) rejected++;
            if (result.SemanticFailure)
            {
                semanticFailures++;
                var id = $"fuzz-{FuzzFinding.Hash(seed)[..12]}-{caseIndex:D6}";
                findings.Add(new(id, profile.ProfileId, FuzzFinding.Hash(seed), seed, FuzzDisposition.ReproducibleDefect, "registered-target", "regression-required:" + id, result.Diagnostic));
            }
        }
        return new(profile.ProfileId, executed, rejected, semanticFailures, Stopwatch.GetElapsedTime(started), findings, budgetExhausted);
    }
    private static IEnumerable<string> GenerateMutations(string seed)
    {
        yield return seed;
        yield return seed + "(";
        yield return seed + ")";
        yield return seed.Replace("+", "++", StringComparison.Ordinal);
        yield return seed.Replace("1", "９", StringComparison.Ordinal);
        yield return seed.Length > 0 ? seed[..^1] : "\0";
    }
}

public sealed record ResourceRunResult<T>(ResourceOutcome Outcome, T? Value, TimeSpan Elapsed, long AllocatedBytes, string Diagnostic, bool StateIntact);
public static class ResourceBudgetRunner
{
    public static ResourceRunResult<T> Run<T>(ResourceBudget budget, Func<CancellationToken, T> operation, CancellationToken cancellationToken = default)
    {
        budget.Validate();
        ArgumentNullException.ThrowIfNull(operation);
        using var timeout = new CancellationTokenSource(budget.WallClock);
        using var linked = CancellationTokenSource.CreateLinkedTokenSource(timeout.Token, cancellationToken);
        var before = GC.GetTotalAllocatedBytes(true);
        var started = Stopwatch.GetTimestamp();
        try
        {
            var value = operation(linked.Token);
            var elapsed = Stopwatch.GetElapsedTime(started);
            var allocated = Math.Max(0, GC.GetTotalAllocatedBytes(true) - before);
            if (allocated > budget.MaxAllocations) return new(ResourceOutcome.ResourceLimited, default, elapsed, allocated, "allocation-budget-exceeded", true);
            if (timeout.IsCancellationRequested) return new(ResourceOutcome.ResourceLimited, default, elapsed, allocated, "wall-clock-budget-exceeded", true);
            return new(ResourceOutcome.Completed, value, elapsed, allocated, "completed-within-budget", true);
        }
        catch (OperationCanceledException) when (linked.IsCancellationRequested)
        {
            return new(cancellationToken.IsCancellationRequested ? ResourceOutcome.Cancelled : ResourceOutcome.ResourceLimited, default, Stopwatch.GetElapsedTime(started), Math.Max(0, GC.GetTotalAllocatedBytes(true) - before), "cooperative-stop", true);
        }
        catch (Exception exception)
        {
            return new(ResourceOutcome.Failed, default, Stopwatch.GetElapsedTime(started), Math.Max(0, GC.GetTotalAllocatedBytes(true) - before), "operation-failed:" + exception.GetType().Name, true);
        }
    }
}

public sealed record BenchmarkMeasurement(string BenchmarkId, int InputSize, IReadOnlyList<double> SamplesMilliseconds, double MedianMilliseconds, bool Noisy, string SemanticOperation)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(BenchmarkId) || InputSize < 1 || SamplesMilliseconds.Count == 0 || !double.IsFinite(MedianMilliseconds) || string.IsNullOrWhiteSpace(SemanticOperation)) throw new ArgumentException("Benchmark measurements require finite samples and semantic operation identity."); }
}
public static class DeterministicBenchmarkRunner
{
    public static BenchmarkMeasurement Measure(BenchmarkDefinition definition, int inputSize, Action operation)
    {
        definition.Validate();
        if (!definition.InputSizes.Values.Contains(inputSize) || operation is null) throw new ArgumentException("The benchmark input must be registered and the operation must be supplied.");
        for (var i = 0; i < definition.WarmupCount; i++) operation();
        var samples = new List<double>();
        for (var i = 0; i < definition.MeasurementCount; i++) { var timer = Stopwatch.StartNew(); operation(); timer.Stop(); samples.Add(timer.Elapsed.TotalMilliseconds); }
        samples.Sort();
        var median = samples[samples.Count / 2];
        var noisy = samples.Max() > Math.Max(1, median) * 10;
        return new(definition.BenchmarkId, inputSize, samples, median, noisy, definition.SemanticOperation);
    }
}

public sealed record ArtifactIntegrityResult(bool Valid, string ActualSha256, string ExpectedSha256, string Diagnostic);
public static class ArtifactIntegrityValidator
{
    public static ArtifactIntegrityResult Validate(string artifactPath, ArtifactProvenance provenance)
    {
        provenance.Validate();
        if (!string.Equals(Path.GetFullPath(artifactPath), Path.GetFullPath(provenance.ArtifactPath), StringComparison.OrdinalIgnoreCase)) return new(false, "", provenance.Sha256, "artifact-path-mismatch");
        if (!File.Exists(artifactPath)) return new(false, "", provenance.Sha256, "artifact-missing");
        using var artifact = File.OpenRead(artifactPath);
        var actual = Convert.ToHexString(SHA256.HashData(artifact)).ToLowerInvariant();
        return new(actual.Equals(provenance.Sha256, StringComparison.OrdinalIgnoreCase), actual, provenance.Sha256, actual.Equals(provenance.Sha256, StringComparison.OrdinalIgnoreCase) ? "artifact-hash-matches" : "artifact-hash-mismatch");
    }
}

public sealed record MutationCoverageCorrelation(string Scope, string CoverageGap, string MutationGap, string RecommendedAction, bool Blocking)
{
    public void Validate() { if (new[] { Scope, CoverageGap, MutationGap, RecommendedAction }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Mutation correlation requires both coverage and mutation gaps plus an action."); }
}
public static class MutationCoverageCorrelator
{
    public static MutationCoverageCorrelation Correlate(MutationCoverageEvidence evidence)
    {
        evidence.Validate();
        var coverageGap = evidence.NoCoverage > 0 ? $"{evidence.NoCoverage} mutants lack coverage" : "no mutation no-coverage cases";
        var mutationGap = evidence.Survived > 0 ? $"{evidence.Survived} covered mutants survived" : "no covered survivors";
        var blocking = evidence.HasBlockingSurvivor;
        var action = blocking ? "promote reachable behavior to a regression or document proven equivalence" : "retain scope and monitor changed-file coverage";
        return new(evidence.Scope, coverageGap, mutationGap, action, blocking);
    }
}

public sealed record VerificationTierRun(string Tier, string SourceRevision, TimeSpan Elapsed, string Outcome, bool CacheHit, string EvidenceReference)
{
    public void Validate() { if (new[] { Tier, SourceRevision, Outcome, EvidenceReference }.Any(string.IsNullOrWhiteSpace) || Elapsed < TimeSpan.Zero) throw new ArgumentException("Tier runs require source identity, outcome, timing, and evidence."); }
}
public static class VerificationTierRuntime
{
    public static VerificationTierRun Record(VerificationTier tier, string sourceRevision, TimeSpan elapsed, bool cacheHit, string evidenceReference)
    {
        var run = new VerificationTierRun(tier.ToString(), sourceRevision, elapsed, "completed", cacheHit, evidenceReference);
        run.Validate();
        return run;
    }
}
public sealed record VerificationRunCacheKey(string Tier, string SourceRevision, string ConfigurationFingerprint, string OracleFingerprint, string AssumptionFingerprint)
{
    public void Validate() { if (new[] { Tier, SourceRevision, ConfigurationFingerprint, OracleFingerprint, AssumptionFingerprint }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Verification cache keys require all invalidation inputs."); }
    public string StableHash() => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(string.Join("|", new[] { Tier, SourceRevision, ConfigurationFingerprint, OracleFingerprint, AssumptionFingerprint }.Select(field => $"{field.Length}:{field}"))))).ToLowerInvariant();
}
