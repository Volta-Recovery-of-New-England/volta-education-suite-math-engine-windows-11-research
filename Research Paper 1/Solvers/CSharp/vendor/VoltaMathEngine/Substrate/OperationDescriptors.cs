using System.Collections.Immutable;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>One typed overload of an operation. The provider, when present, must be registered before the overload can run. A numerical fallback marks an overload whose result is an approximation when no exact method applies.</summary>
public sealed record OperationDescriptor(string OperationId, ImmutableArray<string> ParameterDomains, string ResultDomainId,
    string? RequiredProviderId = null, string? Condition = null, ImmutableArray<string> BinderRoles = default,
    ImmutableArray<string> ContextRequirements = default, bool ExplainsSteps = false, string? OwningDomain = null, bool NumericalFallback = false)
{
    public string Signature => $"{OperationId}({string.Join(",", ParameterDomains)})";
}

public sealed record OperationDispatch(OperationDescriptor? Selected, int TotalCost, SubstrateDiagnostic Diagnostic);

/// <summary>
/// Typed multi-dispatch over operation overloads. An exact domain match wins; otherwise the overload reachable through the
/// cheapest promotions wins, preferring overloads that need no lossy promotion. Equal-rank candidates are reported, never chosen.
/// </summary>
public sealed class OperationDescriptorRegistry
{
    private readonly NumericDomainGraph graph;
    private readonly List<OperationDescriptor> descriptors = [];

    public OperationDescriptorRegistry(NumericDomainGraph graph) => this.graph = graph ?? throw new ArgumentNullException(nameof(graph));

    public SubstrateDiagnostic Register(OperationDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.OperationId) || descriptor.ParameterDomains.IsDefault || string.IsNullOrWhiteSpace(descriptor.ResultDomainId)
            || descriptor.ParameterDomains.Any(string.IsNullOrWhiteSpace)
            || (!descriptor.BinderRoles.IsDefaultOrEmpty && descriptor.BinderRoles.Any(string.IsNullOrWhiteSpace))
            || (!descriptor.ContextRequirements.IsDefaultOrEmpty && descriptor.ContextRequirements.Any(string.IsNullOrWhiteSpace)))
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.OperationId ?? "", "An overload needs an operation id, parameter domains and a result domain.");
        if (descriptors.Any(existing => existing.OperationId == descriptor.OperationId && existing.ParameterDomains.SequenceEqual(descriptor.ParameterDomains)))
            return new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.Signature, "This overload is already registered.");
        descriptors.Add(descriptor);
        return SubstrateDiagnostic.None;
    }

    public IReadOnlyList<OperationDescriptor> List() => [.. descriptors.OrderBy(static d => d.Signature, StringComparer.Ordinal)];
    /// <summary>One discovery surface over every registered overload, optionally narrowed to one owning domain. Implementations stay with their owners.</summary>
    public IReadOnlyList<OperationDescriptor> Discover(string? owningDomain = null)
        => [.. List().Where(d => owningDomain is null || string.Equals(d.OwningDomain, owningDomain, StringComparison.Ordinal))];

    public IReadOnlyList<OperationDescriptor> Overloads(string operationId) => [.. List().Where(d => d.OperationId == operationId)];

    public OperationDispatch Dispatch(string operationId, IReadOnlyList<string> argumentDomains)
    {
        var overloads = Overloads(operationId);
        if (overloads.Count == 0) return new(null, 0, new(SubstrateRefusalKind.UnknownIdentifier, operationId, "No operation is registered under this id."));
        var candidates = new List<(OperationDescriptor Descriptor, int Cost, bool Lossy)>();
        foreach (var overload in overloads.Where(o => o.ParameterDomains.Length == argumentDomains.Count))
        {
            var cost = 0;
            var lossy = false;
            var viable = true;
            for (var index = 0; index < argumentDomains.Count && viable; index++)
            {
                if (argumentDomains[index] == overload.ParameterDomains[index]) continue;
                var path = graph.Resolve(argumentDomains[index], overload.ParameterDomains[index]).Path;
                if (path is null) viable = false;
                else { cost += path.TotalCost; lossy |= path.IsLossy; }
            }
            if (viable) candidates.Add((overload, cost, lossy));
        }
        if (candidates.Count == 0)
            return new(null, 0, new(SubstrateRefusalKind.OutsideDomain, operationId, $"No overload accepts ({string.Join(",", argumentDomains)}). Available: {string.Join("; ", overloads.Select(o => o.Signature))}."));
        var best = candidates.OrderBy(static c => c.Lossy).ThenBy(static c => c.Cost).ToList();
        var top = best.Where(c => c.Lossy == best[0].Lossy && c.Cost == best[0].Cost).ToList();
        if (top.Count > 1)
            return new(null, 0, new(SubstrateRefusalKind.InvalidDescriptor, operationId, "Ambiguous overloads: " + string.Join(" | ", top.Select(c => c.Descriptor.Signature).Order(StringComparer.Ordinal))));
        return new(top[0].Descriptor, top[0].Cost, SubstrateDiagnostic.None);
    }
}

public enum CapabilitySupport { Supported, SupportedWithConditions, ProviderUnavailable, Unsupported, SupportedNumericalFallback }

public sealed record CapabilityIntrospection(string OperationId, CapabilitySupport Support, string? ProviderId, string Detail);

/// <summary>
/// Answers whether an operation can run, without running it. Provider requirements come from the structural provider table,
/// so introspection and execution cannot disagree about what is missing. Policy state is a separate concern and is not read here.
/// </summary>
public static class CapabilityIntrospector
{
    public static CapabilityIntrospection Introspect(SymbolicOperationRegistry operations, string operationId, ExpressionNode? expression = null,
        OperationDescriptorRegistry? descriptors = null)
    {
        ArgumentNullException.ThrowIfNull(operations);
        if (!operations.List().Any(operation => operation.Name.Equals(operationId, StringComparison.OrdinalIgnoreCase)))
            return new(operationId, CapabilitySupport.Unsupported, null, "No operation is registered under this id.");
        if (expression is not null && StructuralProviders.FirstRequired(expression) is { } provider)
            return new(operationId, CapabilitySupport.ProviderUnavailable, provider, "provider-unavailable:" + provider);
        var overloads = descriptors?.Overloads(operationId) ?? [];
        if (overloads.Count > 0 && overloads.All(static overload => overload.RequiredProviderId is not null))
        {
            var needed = overloads.Select(static overload => overload.RequiredProviderId!).Order(StringComparer.Ordinal).First();
            return new(operationId, CapabilitySupport.ProviderUnavailable, needed, "provider-unavailable:" + needed);
        }
        if (overloads.Any(static overload => overload.NumericalFallback))
        {
            var conditions = overloads.Where(static o => o.Condition is not null).Select(static o => o.Condition!).Order(StringComparer.Ordinal).ToList();
            return new(operationId, CapabilitySupport.SupportedNumericalFallback, null,
                conditions.Count == 0 ? "numerical-fallback" : "numerical-fallback; " + string.Join("; ", conditions));
        }
        if (overloads.Any(static overload => overload.Condition is not null))
            return new(operationId, CapabilitySupport.SupportedWithConditions, null, string.Join("; ", overloads.Where(static o => o.Condition is not null).Select(static o => o.Condition!).Order(StringComparer.Ordinal)));
        return new(operationId, CapabilitySupport.Supported, null, "The operation is registered.");
    }

    /// <summary>Operation ids with no capability definition and capability ids that name no operation, so the two lists can be kept aligned.</summary>
    public static (IReadOnlyList<string> OperationsWithoutCapability, IReadOnlyList<string> CapabilitiesWithoutOperation) Reconcile(
        SymbolicOperationRegistry operations, CapabilityRegistry capabilities)
    {
        var operationIds = operations.List().Select(static o => o.Name).ToHashSet(StringComparer.OrdinalIgnoreCase);
        var capabilityIds = capabilities.All().Select(static c => c.Id).ToHashSet(StringComparer.OrdinalIgnoreCase);
        return ([.. operationIds.Where(id => !capabilityIds.Contains(id)).Order(StringComparer.Ordinal)],
                [.. capabilityIds.Where(id => !operationIds.Contains(id)).Order(StringComparer.Ordinal)]);
    }
}

/// <summary>The pure callable surface: an operation applied to an expression with no UI, session or parsing state involved.</summary>
public static class MathCallable
{
    public static SymbolicResult Invoke(SymbolicEngine engine, string operationId, ExpressionNode expression, SymbolicContext? context = null)
    {
        ArgumentNullException.ThrowIfNull(engine);
        ArgumentNullException.ThrowIfNull(expression);
        return engine.Pipeline.Evaluate(operationId, expression, context);
    }
}
