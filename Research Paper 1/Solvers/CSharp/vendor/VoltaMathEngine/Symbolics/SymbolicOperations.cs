using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public sealed record SymbolicOperation(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler);
public enum SimplificationProfile { Conservative, Aggressive }
public enum CasResourceProfileKind { Conservative, Standard, HighCapability }

public sealed record CasResourceProfile(
    CasResourceProfileKind Kind,
    int MaxRewriteSteps,
    int MaxCandidateSearch,
    int MaxTermGrowth,
    int MaxIterations)
{
    public static CasResourceProfile Conservative { get; } = new(CasResourceProfileKind.Conservative, 24, 32, 128, 64);
    public static CasResourceProfile Standard { get; } = new(CasResourceProfileKind.Standard, 100, 128, 512, 256);
    public static CasResourceProfile HighCapability { get; } = new(CasResourceProfileKind.HighCapability, 400, 512, 2048, 1024);

    public CasResourceProfile Validate()
    {
        if (!Enum.IsDefined(Kind)) throw new ArgumentOutOfRangeException(nameof(Kind));
        if (MaxRewriteSteps < 0) throw new ArgumentOutOfRangeException(nameof(MaxRewriteSteps));
        if (MaxCandidateSearch < 0) throw new ArgumentOutOfRangeException(nameof(MaxCandidateSearch));
        if (MaxTermGrowth < 0) throw new ArgumentOutOfRangeException(nameof(MaxTermGrowth));
        if (MaxIterations < 0) throw new ArgumentOutOfRangeException(nameof(MaxIterations));
        return this;
    }
}
public sealed class SymbolicOperationRegistry
{
    private readonly Dictionary<string, SymbolicOperation> _operations = new(StringComparer.OrdinalIgnoreCase);
    private readonly HashSet<string> _providerOwners = new(StringComparer.OrdinalIgnoreCase);
    /// <summary>True for an operation whose own engine reads the structural forms the generic provider gate refuses for every other operation.</summary>
    public bool OwnsProviderForms(string name) => _providerOwners.Contains(name);
    public void Register(SymbolicOperation operation, bool ownsProviderForms = false)
    {
        if (!_operations.TryAdd(operation.Name, operation)) throw new InvalidOperationException($"Symbolic operation '{operation.Name}' is already registered.");
        if (ownsProviderForms) _providerOwners.Add(operation.Name);
    }
    public SymbolicOperation Resolve(string name) => _operations.TryGetValue(name, out var operation) ? operation : throw new KeyNotFoundException($"Symbolic operation '{name}' is not registered.");
    public IReadOnlyList<SymbolicOperation> List() => _operations.Values.OrderBy(operation => operation.Name, StringComparer.OrdinalIgnoreCase).ToArray();
}
public sealed class SymbolicFunctionRegistry
{
    private readonly Dictionary<string, Func<FunctionExpression, SymbolicContext, SymbolicResult>> _handlers = new(StringComparer.OrdinalIgnoreCase);
    public void Register(string name, Func<FunctionExpression, SymbolicContext, SymbolicResult> handler)
    { if (!_handlers.TryAdd(name, handler)) throw new InvalidOperationException($"Symbolic function '{name}' is already registered."); }
    public SymbolicResult Evaluate(FunctionExpression function, SymbolicContext context) => _handlers.TryGetValue(function.Name, out var handler) ? handler(function, context) : SymbolicResult.Unchanged(function, "function");
}

public enum AssumptionPredicateKind { Positive, Negative, Nonzero, Real, Integer, Rational, Complex }
public sealed record AssumptionContext(IReadOnlyDictionary<string, string> Values)
{
    public static AssumptionContext Empty => new(new Dictionary<string, string>(StringComparer.Ordinal));
    public bool Has(string symbol, string assumption) => Values.TryGetValue(symbol, out var value) && value.Equals(assumption, StringComparison.OrdinalIgnoreCase);
    public bool Has(string symbol, AssumptionPredicateKind predicate) => Has(symbol, predicate.ToString().ToLowerInvariant());
    public AssumptionContext With(string symbol, AssumptionPredicateKind predicate)
    {
        _ = new SymbolExpression(symbol);
        var values = new Dictionary<string, string>(Values, StringComparer.Ordinal) { [symbol] = predicate.ToString().ToLowerInvariant() };
        return new(values);
    }
}
public sealed record SymbolicContext(AssumptionContext Assumptions, int RewriteBudget = 100, ComplexBranchConvention BranchConvention = ComplexBranchConvention.Principal, EvaluationDomainPreference DomainPreference = EvaluationDomainPreference.Inferred, SimplificationProfile Profile = SimplificationProfile.Aggressive, CasResourceProfile? ResourceProfile = null)
{
    public CasResourceProfile EffectiveResourceProfile => (ResourceProfile ?? CasResourceProfile.Standard).Validate();
    public int EffectiveRewriteBudget => Math.Min(RewriteBudget, EffectiveResourceProfile.MaxRewriteSteps);

    public SymbolicContext Validate()
    {
        ArgumentNullException.ThrowIfNull(Assumptions);
        if (RewriteBudget < 0) throw new ArgumentOutOfRangeException(nameof(RewriteBudget));
        if (!Enum.IsDefined(BranchConvention)) throw new ArgumentOutOfRangeException(nameof(BranchConvention));
        if (!Enum.IsDefined(DomainPreference)) throw new ArgumentOutOfRangeException(nameof(DomainPreference));
        if (!Enum.IsDefined(Profile)) throw new ArgumentOutOfRangeException(nameof(Profile));
        EffectiveResourceProfile.Validate();
        return this;
    }
}

public sealed class SymbolicEvaluationPipeline
{
    private readonly SymbolicOperationRegistry _registry;
    public SymbolicEvaluationPipeline(SymbolicOperationRegistry registry) => _registry = registry;
    public SymbolicResult Evaluate(string operation, ExpressionNode expression, SymbolicContext? context = null)
    {
        SymbolicContext? active = null;
        try
        {
            active = (context ?? new(AssumptionContext.Empty)).Validate();
            // Symbolic work on calculus, series and matrix forms would reorder or discard terms the owning engine has not defined.
            // The differentiate operation is the owner of diff objects; it refuses forms that need any other provider itself.
            if (operation is not (Calculus.CalculusOperations.Differentiate or Calculus.CalculusOperations.Integrate) && !_registry.OwnsProviderForms(operation) && StructuralProviders.FirstRequired(expression) is { } provider)
                return FailureWithContext(SymbolicResult.Failed("provider-unavailable:" + provider, operation), active);
            return _registry.Resolve(operation).Handler(expression, active) with { BranchConvention = active.BranchConvention, DomainPreference = active.DomainPreference };
        }
        catch (KeyNotFoundException error) { return FailureWithContext(SymbolicResult.Failed(error.Message, operation), active); }
        catch (ArgumentException error) { return FailureWithContext(SymbolicResult.Failed(error.Message, operation), active); }
    }

    private static SymbolicResult FailureWithContext(SymbolicResult result, SymbolicContext? context) => context is null
        ? result
        : result with { BranchConvention = context.BranchConvention, DomainPreference = context.DomainPreference };
}
