using System.ComponentModel;
using System.Diagnostics;
using System.Globalization;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;

namespace VoltaMathEngine.Verification;

public enum SolverStatus { Sat, Unsat, Unknown, Timeout, NotRun }
public sealed record SmtQuery(string QueryId, string FeatureId, string Logic, string Formula, string NegatedClaim, IReadOnlyDictionary<string, string> Assumptions, TimeSpan Budget, string SpecificationSource)
{
    public void Validate()
    {
        if (new[] { QueryId, FeatureId, Logic, Formula, NegatedClaim, SpecificationSource }.Any(string.IsNullOrWhiteSpace) || Assumptions is null || Assumptions.Any(pair => string.IsNullOrWhiteSpace(pair.Key) || string.IsNullOrWhiteSpace(pair.Value)) || Budget <= TimeSpan.Zero) throw new ArgumentException("SMT queries require a bounded, provenance-linked formula.");
    }
}
public sealed record SmtResult(SolverStatus Status, string? Model, string Solver, string Version, TimeSpan Elapsed, string EvidenceReference)
{
    public void Validate()
    {
        if (new[] { Solver, Version, EvidenceReference }.Any(string.IsNullOrWhiteSpace) || Elapsed < TimeSpan.Zero) throw new ArgumentException("SMT results require solver identity, timing, and evidence.");
        if (Status == SolverStatus.Sat && string.IsNullOrWhiteSpace(Model)) throw new ArgumentException("SAT results require an extracted model.");
    }
}
public sealed record SolverDiversityDecision(string QueryId, bool Required, string Reason, string NeutralEncoding, string DisagreementPolicy)
{
    public void Validate() { if (new[] { QueryId, Reason, NeutralEncoding, DisagreementPolicy }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Solver-diversity decisions require selection and escalation policy."); }
}
public sealed record FormalVerificationCandidate(string CandidateId, string Domain, string SelectionRule, string ArtifactLocator, string EncodedClaim, string NonEstablishments)
{
    public void Validate() { if (new[] { CandidateId, Domain, SelectionRule, ArtifactLocator, EncodedClaim, NonEstablishments }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Formal candidates require selection, provenance, claim, and boundary statements."); }
}

public enum FuzzProfileKind { Parser, Serialization, State, Recovery }
public sealed record FuzzProfile(string ProfileId, FuzzProfileKind Kind, string Target, int IterationBudget, TimeSpan TimeBudget, IReadOnlyList<string> Invariants, string CorpusId, string ReplayFormat)
{
    public void Validate()
    {
        if (Invariants is null || new[] { ProfileId, Target, CorpusId, ReplayFormat }.Any(string.IsNullOrWhiteSpace) || IterationBudget <= 0 || TimeBudget <= TimeSpan.Zero || Invariants.Count == 0) throw new ArgumentException("Fuzz profiles require bounded budgets, a target, corpus, replay format, and invariants.");
    }
}
public enum FuzzDisposition { ReproducibleDefect, ExpectedRejection, HarnessDefect, ResourceLimited, Resolved }
public sealed record FuzzFinding(string FindingId, string ProfileId, string InputHash, string MinimizedReproducer, FuzzDisposition Disposition, string Owner, string RegressionId, string RootCause)
{
    public void Validate()
    {
        if (new[] { FindingId, ProfileId, InputHash, MinimizedReproducer, Owner, RootCause }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Fuzz findings require reproducible identity, triage, ownership, and root-cause evidence.");
        if (Disposition == FuzzDisposition.ReproducibleDefect && string.IsNullOrWhiteSpace(RegressionId)) throw new ArgumentException("Reproducible fuzz defects require a promoted regression identifier.");
        if (!InputHash.Equals(Hash(MinimizedReproducer), StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("Fuzz finding input hashes must match the minimized reproducer.");
    }
    public static string Hash(string input) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(input))).ToLowerInvariant();
}

public sealed record MutationCoverageEvidence(string Scope, int Mutants, int Killed, int Survived, int NoCoverage, int Timeout, int Ignored, string CoverageArtifact, string CorrelationArtifact, string ExclusionRationale)
{
    public void Validate()
    {
        if (new[] { Scope, CoverageArtifact, CorrelationArtifact, ExclusionRationale }.Any(string.IsNullOrWhiteSpace) || new[] { Mutants, Killed, Survived, NoCoverage, Timeout, Ignored }.Any(value => value < 0) || Killed + Survived + NoCoverage + Timeout + Ignored != Mutants) throw new ArgumentException("Mutation evidence must reconcile every mutant and expose coverage correlation.");
    }
    public bool HasBlockingSurvivor => Survived > 0 || NoCoverage > 0;
}
public enum SecurityFindingSeverity { Info, Low, Medium, High, Critical }
public sealed record SecurityFinding(string Tool, string Rule, SecurityFindingSeverity Severity, string Path, string Classification, bool Blocking, string Disposition)
{
    public void Validate() { if (new[] { Tool, Rule, Path, Classification, Disposition }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Security findings require tool, rule, location, classification, and disposition."); }
}
public sealed record DependencyComponent(string ComponentId, string Name, string Version, string Ecosystem, bool RuntimeShipped, string Source, string VulnerabilityStatus)
{
    public void Validate() { if (new[] { ComponentId, Name, Version, Ecosystem, Source, VulnerabilityStatus }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("SBOM components require identity, version, ecosystem, source, and vulnerability status."); }
}
public sealed record ArtifactProvenance(string ArtifactPath, string Sha256, string SourceRevision, string BuildConfiguration, string Runtime, string SbomReference, string VerificationManifest, bool ContainsSecrets)
{
    public void Validate()
    {
        if (new[] { ArtifactPath, Sha256, SourceRevision, BuildConfiguration, Runtime, SbomReference, VerificationManifest }.Any(string.IsNullOrWhiteSpace) || Sha256.Length != 64 || Sha256.Any(character => !Uri.IsHexDigit(character))) throw new ArgumentException("Artifact provenance requires a complete source-to-artifact chain.");
    }

    /// <summary>
    /// Gates release on a secret-free chain. Recording that an artifact contains secrets is a valid
    /// observation; shipping one is not.
    /// </summary>
    public void RequireSecretFree()
    {
        Validate();
        if (ContainsSecrets) throw new InvalidOperationException($"Artifact '{ArtifactPath}' at revision '{SourceRevision}' contains secrets and must not be published.");
    }
}

public sealed record BenchmarkDefinition(string BenchmarkId, string SemanticOperation, IReadOnlyDictionary<string, int> InputSizes, string PrecisionContext, int WarmupCount, int MeasurementCount, string Configuration)
{
    public void Validate() { if (new[] { BenchmarkId, SemanticOperation, PrecisionContext, Configuration }.Any(string.IsNullOrWhiteSpace) || InputSizes is null || InputSizes.Count == 0 || InputSizes.Any(pair => string.IsNullOrWhiteSpace(pair.Key) || pair.Value < 1) || WarmupCount < 1 || MeasurementCount < 1) throw new ArgumentException("Benchmarks require semantic operation, input sizes, precision, and controlled measurements."); }
}
public sealed record ResourceBudget(string BudgetId, TimeSpan WallClock, long MaxAllocations, int MaxIterations, long MaxGeneratedObjects)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(BudgetId) || WallClock <= TimeSpan.Zero || MaxAllocations < 0 || MaxIterations < 1 || MaxGeneratedObjects < 0) throw new ArgumentException("Resource budgets must be positive and explicit."); }
}
public enum ResourceOutcome { Completed, Cancelled, ResourceLimited, IncompleteButCorrect, Unsupported, Failed }
public sealed record ResourceObservation(string BudgetId, ResourceOutcome Outcome, TimeSpan Elapsed, long Allocations, int Iterations, string Diagnostic, bool StateIntact)
{
    public void Validate() { if (string.IsNullOrWhiteSpace(BudgetId) || Elapsed < TimeSpan.Zero || Allocations < 0 || Iterations < 0 || string.IsNullOrWhiteSpace(Diagnostic)) throw new ArgumentException("Resource observations require bounded measurements and diagnostics."); }

    /// <summary>
    /// Gates progression on an observation that both completed and left state intact. An observation
    /// recording corrupted state is the evidence that matters most and must remain recordable.
    /// </summary>
    public void RequireIntactState()
    {
        Validate();
        if (!StateIntact) throw new InvalidOperationException($"Resource budget '{BudgetId}' left state corrupted after outcome '{Outcome}': {Diagnostic}");
    }
}

public sealed record ConcurrencyScenario(string ScenarioId, string Target, IReadOnlyList<string> Invariants, int ScheduleBudget, string Reproduction, string FailureInjection, string RecoveryAction)
{
    public void Validate() { if (new[] { ScenarioId, Target, Reproduction, FailureInjection, RecoveryAction }.Any(string.IsNullOrWhiteSpace) || Invariants is null || Invariants.Count == 0 || Invariants.Any(string.IsNullOrWhiteSpace) || ScheduleBudget < 1) throw new ArgumentException("Concurrency scenarios require bounded schedules, invariants, failure injection, and recovery."); }
}
public sealed record RevisionedResult<T>(long Revision, T? Value, bool Applied, bool IsStale, bool IsCancelled, string Diagnostic);
public sealed class RevisionedOperationGate<T>
{
    private long _currentRevision;
    public long CurrentRevision => Interlocked.Read(ref _currentRevision);
    public long Advance() => Interlocked.Increment(ref _currentRevision);
    public RevisionedResult<T> Complete(long revision, T value) => revision == CurrentRevision ? new(revision, value, true, false, false, "applied-current-revision") : new(revision, default, false, true, false, "stale-result-discarded");
    public RevisionedResult<T> Cancel(long revision) => new(revision, default, false, revision != CurrentRevision, true, "cancelled-without-publication");
}
public sealed record RecoveryScenario(string ScenarioId, string FailureStage, string ExpectedPriorState, string RecoveryOperation, string ExpectedPostState)
{
    public void Validate() { if (new[] { ScenarioId, FailureStage, ExpectedPriorState, RecoveryOperation, ExpectedPostState }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Recovery scenarios require failure and post-failure state assertions."); }
}

public sealed record UiAutomationScenario(string ScenarioId, string Window, IReadOnlyList<string> AutomationIds, IReadOnlyList<string> KeyboardActions, string ReadyCondition, string ArtifactPolicy)
{
    public void Validate() { if (new[] { ScenarioId, Window, ReadyCondition, ArtifactPolicy }.Any(string.IsNullOrWhiteSpace) || AutomationIds is null || KeyboardActions is null || AutomationIds.Count == 0 || KeyboardActions.Count == 0 || AutomationIds.Any(string.IsNullOrWhiteSpace) || KeyboardActions.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("UI scenarios require reachable automation IDs, keyboard actions, deterministic readiness, and artifact policy."); }
}
public sealed record VisualInvariant(string InvariantId, string SourceModel, string Relation, string QualityMetric, string Tolerance, string DegenerateCase)
{
    public void Validate() { if (new[] { InvariantId, SourceModel, Relation, QualityMetric, Tolerance, DegenerateCase }.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Visual invariants require a typed source model and semantic quality metric."); }
}

public enum VerificationTier { Fast, Standard, Deep, Group, X }
public sealed record VerificationManifestEntry(string CapabilityId, string Owner, VerificationTier RequiredTier, IReadOnlyList<string> CanonicalCases, IReadOnlyList<string> Properties, IReadOnlyList<string> PathologyFamilies, IReadOnlyList<string> Oracles, IReadOnlyList<string> Scopes, IReadOnlyList<string> Limitations, bool Applicable)
{
    public void Validate()
    {
        if (new[] { CapabilityId, Owner }.Any(string.IsNullOrWhiteSpace) || CanonicalCases is null || Properties is null || PathologyFamilies is null || Oracles is null || Scopes is null || Limitations is null) throw new ArgumentException("Manifest entries require capability, owner, and evidence collections.");
        if (Applicable && CanonicalCases.Count + Properties.Count + Oracles.Count == 0) throw new ArgumentException("Applicable manifest entries require at least one evidence route.");
        if (!Applicable && Limitations.Count == 0) throw new ArgumentException("Not-applicable manifest entries require a limitation.");
    }
}
public sealed record VerificationManifest(string SchemaVersion, string SourceRevision, string EnvironmentFingerprint, IReadOnlyList<VerificationManifestEntry> Entries, IReadOnlyList<string> SelectedTiers, IReadOnlyList<string> InactiveTools, string HandoffState)
{
    public void Validate()
    {
        if (SchemaVersion != "vf7-vf14/1" || new[] { SourceRevision, EnvironmentFingerprint, HandoffState }.Any(string.IsNullOrWhiteSpace) || Entries is null || SelectedTiers is null || InactiveTools is null || Entries.Any(entry => entry is null) || SelectedTiers.Any(string.IsNullOrWhiteSpace) || InactiveTools.Any(string.IsNullOrWhiteSpace) || Entries.Count == 0) throw new ArgumentException("Verification manifests require a supported schema, source/environment identity, entries, and handoff state.");
        foreach (var entry in Entries) entry.Validate();
        if (SelectedTiers.Count == 0) throw new ArgumentException("Verification manifests require selected tiers.");
    }
}
public static class VerificationTierSelector
{
    public static VerificationTier Select(IEnumerable<string> changedPaths)
    {
        ArgumentNullException.ThrowIfNull(changedPaths);
        var paths = changedPaths.ToArray();
        if (paths.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Changed paths must be non-empty.", nameof(changedPaths));
        if (paths.Length == 0) return VerificationTier.Fast;
        if (paths.Any(path => path.Contains("Numerics", StringComparison.OrdinalIgnoreCase) || path.Contains("Parsing", StringComparison.OrdinalIgnoreCase) || path.Contains("Verification", StringComparison.OrdinalIgnoreCase))) return VerificationTier.Deep;
        if (paths.Any(path => path.Contains("Demo", StringComparison.OrdinalIgnoreCase) || path.Contains("Ui", StringComparison.OrdinalIgnoreCase))) return VerificationTier.Standard;
        return VerificationTier.Fast;
    }
}

public static class VerificationExecutionJson
{
    private static readonly JsonSerializerOptions Options = new(JsonSerializerDefaults.Web) { WriteIndented = true };
    public static string Serialize(VerificationManifest manifest) { manifest.Validate(); return JsonSerializer.Serialize(manifest, Options) + Environment.NewLine; }
}

public static class SmtProcessAdapter
{
    public static SmtResult Run(SmtQuery query, string executable, string version = "unknown")
    {
        query.Validate();
        var probe = ExternalVerifierProbe.Probe(executable);
        if (!probe.Available) return new(SolverStatus.NotRun, null, executable, version, TimeSpan.Zero, "solver-unavailable:" + probe.Diagnostic);
        var started = Stopwatch.GetTimestamp();
        try
        {
            using var process = Process.Start(new ProcessStartInfo(executable) { RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false, CreateNoWindow = true });
            if (process is null) return new(SolverStatus.NotRun, null, executable, version, Elapsed(started), "solver-process-not-started");
            var outputTask = process.StandardOutput.ReadToEndAsync();
            var errorTask = process.StandardError.ReadToEndAsync();
            process.StandardInput.WriteLine(query.Formula);
            process.StandardInput.Close();
            if (!process.WaitForExit((int)Math.Clamp(query.Budget.TotalMilliseconds, 1, int.MaxValue))) { try { process.Kill(true); } catch { } Task.WaitAll([outputTask, errorTask], 1000); return new(SolverStatus.Timeout, null, executable, version, Elapsed(started), "solver-timeout"); }
            Task.WaitAll([outputTask, errorTask], 1000);
            var output = outputTask.GetAwaiter().GetResult();
            var error = errorTask.GetAwaiter().GetResult();
            return ParseResponse(query, output, error, process.ExitCode, executable, version, Elapsed(started));
        }
        catch (Exception exception) when (exception is Win32Exception or InvalidOperationException)
        {
            return new(SolverStatus.NotRun, null, executable, version, Elapsed(started), "solver-error:" + exception.GetType().Name);
        }
    }

    internal static SmtResult ParseResponse(SmtQuery query, string output, string errorOutput, int exitCode, string solver, string version, TimeSpan elapsed)
    {
        if (exitCode != 0) return new(SolverStatus.Unknown, null, solver, version, elapsed, "smt-solver-failed:nonzero-exit");
        if (!string.IsNullOrWhiteSpace(errorOutput)) return new(SolverStatus.Unknown, null, solver, version, elapsed, "smt-solver-failed:diagnostic");

        var lines = output.Split(['\r', '\n'], StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        var statuses = lines
            .Where(line => line is "sat" or "unsat" or "unknown")
            .ToArray();
        if (statuses.Length != 1 || lines.Length == 0 || lines[0] != statuses[0]) return new(SolverStatus.Unknown, null, solver, version, elapsed, "smt-response-invalid");
        if (statuses[0] != "sat" && lines.Length > 1) return new(SolverStatus.Unknown, null, solver, version, elapsed, "smt-response-invalid");
        if (statuses[0] == "sat" && lines.Skip(1).Any(line => !line.StartsWith('(') && line != ")")) return new(SolverStatus.Unknown, null, solver, version, elapsed, "smt-response-invalid");

        var status = statuses[0] switch
        {
            "sat" => SolverStatus.Sat,
            "unsat" => SolverStatus.Unsat,
            _ => SolverStatus.Unknown
        };
        return new(status, status == SolverStatus.Sat ? output : null, solver, version, elapsed, "smt:" + query.QueryId);
    }

    private static TimeSpan Elapsed(long started) => Stopwatch.GetElapsedTime(started);
}
public static class ExternalVerifierProbe
{
    public static (bool Available, string Version, string Diagnostic) Probe(string executable, string versionArgument = "--version")
    {
        try
        {
            using var process = Process.Start(new ProcessStartInfo(executable, versionArgument) { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false, CreateNoWindow = true });
            if (process is null) return (false, "", "not-started");
            if (!process.WaitForExit(3000)) { try { process.Kill(); } catch { } return (false, "", "probe-timeout"); }
            var output = process.StandardOutput.ReadToEnd().Trim();
            return process.ExitCode == 0 ? (true, output, "available") : (false, output, "nonzero-exit");
        }
        catch (Exception exception) when (exception is Win32Exception or InvalidOperationException)
        {
            return (false, "", "unavailable:" + exception.GetType().Name);
        }
    }
}
