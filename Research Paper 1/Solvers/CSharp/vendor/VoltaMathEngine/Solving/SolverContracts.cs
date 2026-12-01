using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using AssumptionSet = VoltaMathEngine.Substrate.AssumptionSet;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Solving;

public enum SolveDomain { Real, Complex }
public enum SolvePreference { ExactPreferred, ExactOnly, NumericalAllowed }

/// <summary>What a result guarantees about the solutions it lists. Only the first two justify the words "all solutions".</summary>
public enum SolutionCompleteness { ProvenComplete, CompleteWithinDeclaredFiniteDomain, SearchLimited, LocalOnly, Unknown }

public enum SolveStatus
{
    /// <summary>The solution set is determined: finite, interval, universal, empty, conditional or a family.</summary>
    Solved,
    /// <summary>Some valid solutions are known but the set is not claimed to be complete.</summary>
    Partial,
    /// <summary>The problem is outside the families this solver supports. The original problem is preserved.</summary>
    Unsupported,
    /// <summary>The problem needs an engine that has not been registered.</summary>
    ProviderUnavailable
}

/// <summary>What a solver call is asked to solve, over which symbols, in which domain and with what effort.</summary>
public sealed record SolverRequest
{
    public SolverRequest(ExpressionNode relation, IEnumerable<string> targets, SolveDomain domain = SolveDomain.Real,
        AssumptionSet? assumptions = null, IntervalSet? searchScope = null, SolvePreference preference = SolvePreference.ExactPreferred,
        CasResourceProfile? profile = null, INumericalRootProvider? numericalRoots = null)
    {
        NumericalRoots = numericalRoots;
        Relation = relation ?? throw new ArgumentNullException(nameof(relation));
        Targets = [.. (targets ?? throw new ArgumentNullException(nameof(targets)))];
        Domain = domain;
        Assumptions = assumptions ?? AssumptionSet.Empty;
        SearchScope = searchScope;
        Preference = preference;
        Profile = (profile ?? CasResourceProfile.Standard).Validate();
        if (Targets.IsEmpty) throw new ArgumentException("A solve request needs at least one target symbol.", nameof(targets));
        foreach (var target in Targets) _ = new SymbolExpression(target);
        if (Targets.Distinct(StringComparer.Ordinal).Count() != Targets.Length) throw new ArgumentException("Target symbols must be distinct.", nameof(targets));
        if (!Enum.IsDefined(domain) || !Enum.IsDefined(preference)) throw new ArgumentOutOfRangeException(nameof(domain));
    }

    public ExpressionNode Relation { get; }
    public ImmutableArray<string> Targets { get; }
    public SolveDomain Domain { get; }
    public AssumptionSet Assumptions { get; }
    /// <summary>A real interval the caller restricts the search to, or null when the whole domain is meant.</summary>
    public IntervalSet? SearchScope { get; }
    public SolvePreference Preference { get; }
    public CasResourceProfile Profile { get; }
    /// <summary>The numerical root provider the caller supplies, or null when none is registered. The solver never substitutes its own.</summary>
    public INumericalRootProvider? NumericalRoots { get; }

    /// <summary>The first target, for the common one-unknown case.</summary>
    public string Variable => Targets[0];

    /// <summary>Symbols that appear in the relation but are not targets. They are parameters, not unknowns.</summary>
    public IReadOnlyList<string> FreeParameters => [.. Relation.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name)
        .Where(name => !Targets.Contains(name, StringComparer.Ordinal) && !IsConstantName(name)).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal)];

    internal static bool IsConstantName(string name) => name is "i" or "pi" or "e";
}

/// <summary>One step of the derivation, recording whether it keeps the solution set unchanged or only implies the next relation.</summary>
public sealed record SolveStep(string Rule, SolverTransformationKind Kind, ExpressionNode Before, ExpressionNode After, string Note)
{
    public bool ImplicationOnly => Kind != SolverTransformationKind.EquivalencePreserving;
}

public enum RejectionReason { OutsideDomain, FailsOriginalRelation, ViolatesBranchCondition, ExcludedByAssumption, NumericalFalseRoot }

/// <summary>A candidate that was produced by a transformation and then removed, with the check that removed it.</summary>
public sealed record RejectedCandidate(ExpressionNode Value, RejectionReason Reason, string Detail);

/// <summary>How a returned solution was checked against the original relation.</summary>
public enum SolutionVerification { VerifiedExact, VerifiedByResidual, NotChecked, Indeterminate }

public sealed record SolutionEntry(ExpressionNode Value, int Multiplicity, SolutionVerification Verification, double? Approximation = null, AlgebraicNumber? Algebraic = null);

public enum ParameterRole { Integer, Real }

/// <summary>A parameter bound by a family of solutions, with the role it plays rather than a letter that looks like one.</summary>
public sealed record BoundParameter(string Name, ParameterRole Role);

/// <summary>An infinite family: the template holds for every value of the bound parameters that satisfies the condition.</summary>
public sealed record SolutionFamily(ImmutableArray<BoundParameter> Parameters, ExpressionNode Template, ExpressionNode? Condition = null);

public abstract record SolutionSet
{
    private protected SolutionSet() { }
}

/// <summary>Finitely many solutions, each with its multiplicity.</summary>
public sealed record FiniteSolutionSet(ImmutableArray<SolutionEntry> Entries) : SolutionSet
{
    public int TotalMultiplicity => Entries.Sum(static entry => entry.Multiplicity);
}
/// <summary>
/// An interval endpoint: a rational, an isolated algebraic number, or a closed-form transcendental value such as a logarithm.
/// Rational and algebraic endpoints compare exactly. Transcendental endpoints compare by a double approximation and refuse to
/// order two values whose approximations are indistinguishable but whose forms differ.
/// </summary>
public sealed record SolutionBound(Rational? Rational, AlgebraicNumber? Algebraic, ExpressionNode? Closed = null, double ClosedApproximation = double.NaN)
{
    public static SolutionBound Of(Rational value) => new(value, null);
    public static SolutionBound Of(RealRoot root) => root.Rational is { } rational ? new(rational, null) : new(null, root.Algebraic);
    public static SolutionBound OfClosedForm(ExpressionNode expression, double approximation)
        => double.IsFinite(approximation) ? new(null, null, expression, approximation) : throw new ArgumentException("A closed-form bound needs a finite approximation.", nameof(approximation));

    public bool IsExact => Closed is null;
    public double Approximate() => Rational is { } value ? RealRoot.ToDouble(value) : Algebraic is { } algebraic ? algebraic.Approximate() : ClosedApproximation;
    public ExpressionNode ToExpression() => Rational is { } value ? RationalExpression.From(value) : Algebraic is not null ? PolynomialSolutions.RootCandidate(new RealRoot(null, Algebraic, 1)).Value : Closed!;

    /// <summary>A rational no smaller than the bound and a rational no larger, for choosing sample points between bounds.</summary>
    internal (Rational Low, Rational High) Enclosure()
    {
        if (Rational is { } value) return (value, value);
        if (Algebraic is { } algebraic) return (algebraic.LowerBound, algebraic.UpperBound);
        var approximate = ClosedApproximation;
        var margin = Math.Max(1e-9, Math.Abs(approximate) * 1e-9);
        return (FromDouble(approximate - margin), FromDouble(approximate + margin));
    }

    internal SolutionBound Refined() => Algebraic is { } algebraic ? new(null, algebraic.Refined()) : this;

    internal static Rational FromDouble(double value)
    {
        const long scale = 1L << 40;
        return new Rational(new BigInteger(Math.Round(value * scale)), scale);
    }

    /// <summary>Compares two bounds. Distinct algebraic numbers are refined until their isolating intervals separate.</summary>
    public static int Compare(SolutionBound a, SolutionBound b)
    {
        if (a.Closed is not null || b.Closed is not null) return CompareClosed(a, b);
        if (a.Rational is { } ar && b.Rational is { } br) return ar.CompareTo(br);
        if (a.Rational is { } rationalA) return -Compare(b, SolutionBound.Of(rationalA));
        var left = a.Algebraic!;
        if (b.Rational is { } rationalB)
        {
            for (var i = 0; i < 512; i++)
            {
                if (left.UpperBound < rationalB) return -1;
                if (left.LowerBound > rationalB) return 1;
                left = left.Refined();
            }
            return 0;
        }
        var right = b.Algebraic!;
        for (var i = 0; i < 512; i++)
        {
            if (left.UpperBound < right.LowerBound) return -1;
            if (left.LowerBound > right.UpperBound) return 1;
            if (left.DefiningPolynomial.Equals(right.DefiningPolynomial) && left.LowerBound == right.LowerBound && left.UpperBound == right.UpperBound) return 0;
            left = left.Refined();
            right = right.Refined();
        }
        return 0;
    }

    private static int CompareClosed(SolutionBound a, SolutionBound b)
    {
        if (a.Closed is not null && b.Closed is not null && a.Closed.Equals(b.Closed)) return 0;
        var x = a.Approximate();
        var y = b.Approximate();
        if (Math.Abs(x - y) <= 1e-12 * Math.Max(1, Math.Max(Math.Abs(x), Math.Abs(y))))
            throw new InvalidOperationException("Two endpoints are too close to order by approximation.");
        return x < y ? -1 : 1;
    }
}

/// <summary>One interval of real values. A null bound is unbounded on that side.</summary>
public sealed record SolutionInterval(SolutionBound? Lower, bool LowerClosed, SolutionBound? Upper, bool UpperClosed)
{
    public static SolutionInterval Point(SolutionBound value) => new(value, true, value, true);
}

/// <summary>Real values described by intervals, as inequalities produce. Endpoints may be irrational.</summary>
public sealed record IntervalSolutionSet(ImmutableArray<SolutionInterval> Intervals) : SolutionSet
{
    /// <summary>The same set as a rational interval set, or null when some endpoint is irrational.</summary>
    public IntervalSet? ToIntervalSet()
    {
        var parts = new List<RealInterval?>();
        foreach (var interval in Intervals)
        {
            if (interval.Lower is { Rational: null } || interval.Upper is { Rational: null }) return null;
            parts.Add(RealInterval.Create(interval.Lower?.Rational, interval.LowerClosed, interval.Upper?.Rational, interval.UpperClosed));
        }
        return IntervalSet.Of([.. parts]);
    }

    public static IntervalSolutionSet From(IntervalSet set)
        => new([.. set.Intervals.Select(static i => new SolutionInterval(i.Lower is { } l ? SolutionBound.Of(l) : null, i.LowerClosed, i.Upper is { } u ? SolutionBound.Of(u) : null, i.UpperClosed))]);
}

/// <summary>Proven to contain no solutions in the declared domain.</summary>
public sealed record EmptySolutionSet : SolutionSet;

/// <summary>Every value of the target in the declared domain is a solution.</summary>
public sealed record UniversalSolutionSet : SolutionSet;

public sealed record FamilySolutionSet(ImmutableArray<SolutionFamily> Families) : SolutionSet;

/// <summary>Different outcomes depending on the value of a parameter. Each condition is a relation over the free parameters.</summary>
public sealed record ConditionalBranch(ExpressionNode Condition, SolutionSet Solutions);
public sealed record ConditionalSolutionSet(ImmutableArray<ConditionalBranch> Branches) : SolutionSet;

/// <summary>A solution set the solver could not determine.</summary>
public sealed record UnresolvedSolutionSet(string Reason) : SolutionSet;

/// <summary>A condition the solver reports, tied to the stable diagnostic code so callers can turn it into the user-facing error.</summary>
public sealed record SolverDiagnosticNote(Application.CasDiagnosticCode Code, string Detail);

/// <summary>
/// The outcome of a solve call. Construction checks the invariants that keep a result honest: the original problem is kept,
/// "all solutions" claims carry a justifying completeness, and an unsupported result carries no solutions.
/// </summary>
public sealed record SolveResult
{
    public SolveResult(SolverRequest problem, SolveStatus status, SolutionSet solutions, SolutionCompleteness completeness, string strategy,
        string? fallbackReason = null, IEnumerable<SolveStep>? steps = null, IEnumerable<RejectedCandidate>? rejected = null,
        IEnumerable<SolverDiagnosticNote>? diagnostics = null, DomainSet? domain = null, string? providerId = null, string? completenessNote = null)
    {
        Problem = problem ?? throw new ArgumentNullException(nameof(problem));
        Status = status;
        Solutions = solutions ?? throw new ArgumentNullException(nameof(solutions));
        Completeness = completeness;
        Strategy = strategy;
        FallbackReason = fallbackReason;
        Steps = [.. steps ?? []];
        Rejected = [.. rejected ?? []];
        Diagnostics = [.. diagnostics ?? []];
        Domain = domain;
        ProviderId = providerId;
        CompletenessNote = completenessNote;
        Validate();
    }

    public SolverRequest Problem { get; }
    public SolveStatus Status { get; }
    public SolutionSet Solutions { get; }
    public SolutionCompleteness Completeness { get; }
    /// <summary>The strategy that produced this result, as recorded by the dispatcher.</summary>
    public string Strategy { get; }
    /// <summary>Why an earlier strategy was passed over, when one was.</summary>
    public string? FallbackReason { get; }
    public ImmutableArray<SolveStep> Steps { get; }
    public ImmutableArray<RejectedCandidate> Rejected { get; }
    public ImmutableArray<SolverDiagnosticNote> Diagnostics { get; }
    /// <summary>The restriction the original relation places on the target, applied as the last stage.</summary>
    public DomainSet? Domain { get; }
    public string? ProviderId { get; }
    public string? CompletenessNote { get; }

    /// <summary>True when the result may be described as listing every solution.</summary>
    public bool ClaimsAllSolutions => Status == SolveStatus.Solved && Completeness is SolutionCompleteness.ProvenComplete or SolutionCompleteness.CompleteWithinDeclaredFiniteDomain;

    /// <summary>True when some step only implied the next relation, so every candidate had to be checked against the original.</summary>
    public bool UsedImplicationOnlySteps => Steps.Any(static step => step.ImplicationOnly);

    private void Validate()
    {
        if (!Enum.IsDefined(Status) || !Enum.IsDefined(Completeness)) throw new ArgumentException("The solve result has an undefined status or completeness.");
        if (string.IsNullOrWhiteSpace(Strategy)) throw new ArgumentException("A solve result must record the strategy that produced it.");
        if (Status == SolveStatus.Solved && Completeness is SolutionCompleteness.LocalOnly or SolutionCompleteness.Unknown)
            throw new ArgumentException("A solved result cannot be local-only or of unknown completeness.");
        if (Status is SolveStatus.Unsupported or SolveStatus.ProviderUnavailable)
        {
            if (Solutions is not UnresolvedSolutionSet) throw new ArgumentException("An unsupported or provider-unavailable result carries no solutions.");
            if (Completeness != SolutionCompleteness.Unknown) throw new ArgumentException("An unsupported or provider-unavailable result has unknown completeness.");
        }
        if (Status == SolveStatus.ProviderUnavailable && string.IsNullOrWhiteSpace(ProviderId)) throw new ArgumentException("A provider-unavailable result names the provider.");
        if (Status == SolveStatus.Partial && Completeness is SolutionCompleteness.ProvenComplete or SolutionCompleteness.CompleteWithinDeclaredFiniteDomain)
            throw new ArgumentException("A partial result cannot claim completeness.");
        if (Status is SolveStatus.Solved or SolveStatus.Partial && Solutions is UnresolvedSolutionSet)
            throw new ArgumentException("A solved or partial result needs a determined solution set.");
        if (Solutions is FiniteSolutionSet finite)
        {
            if (finite.Entries.Any(static entry => entry.Multiplicity < 1)) throw new ArgumentException("A solution multiplicity is at least one.");
            if (UsedImplicationOnlySteps && finite.Entries.Any(static entry => entry.Verification is SolutionVerification.NotChecked))
                throw new ArgumentException("After an implication-only step every returned candidate must have been checked against the original relation.");
        }
        if (Solutions is FamilySolutionSet family && family.Families.Any(static f => f.Parameters.IsDefaultOrEmpty))
            throw new ArgumentException("A solution family must bind at least one parameter.");
        if (Solutions is ConditionalSolutionSet conditional && conditional.Branches.Length < 2)
            throw new ArgumentException("A conditional solution set needs at least two branches.");
    }

    /// <summary>The result for a problem outside the supported families. The problem is carried unchanged.</summary>
    public static SolveResult Unsupported(SolverRequest problem, string strategy, string reason, string? fallbackReason = null)
        => new(problem, SolveStatus.Unsupported, new UnresolvedSolutionSet(reason), SolutionCompleteness.Unknown, strategy, fallbackReason ?? reason,
            diagnostics: [new(Application.CasDiagnosticCode.UnsupportedOperation, reason)]);

    /// <summary>The result for a problem that needs an engine nobody has registered. Reported the same way as every other missing provider.</summary>
    public static SolveResult ProviderMissing(SolverRequest problem, string strategy, string providerId)
        => new(problem, SolveStatus.ProviderUnavailable, new UnresolvedSolutionSet("provider-unavailable:" + providerId), SolutionCompleteness.Unknown,
            strategy, "provider-unavailable:" + providerId, providerId: providerId,
            diagnostics: [new(Application.CasDiagnosticCode.UnsupportedOperation, "provider-unavailable:" + providerId)]);
}
