using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Verification;

public sealed record CasCapabilityCase(string Id, string Operation, ExpressionNode Expression, SymbolicContext Context, Func<SymbolicResult, bool> Acceptance)
{
    public CasCapabilityCase Validate()
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(Id); ArgumentException.ThrowIfNullOrWhiteSpace(Operation);
        ArgumentNullException.ThrowIfNull(Expression); ArgumentNullException.ThrowIfNull(Context); ArgumentNullException.ThrowIfNull(Acceptance);
        Context.Validate();
        return this;
    }
}

public sealed record CasCapabilityOutcome(string Id, SymbolicResult Result, bool Passed);

public sealed class CasCapabilityCatalog
{
    private readonly Dictionary<string, CasCapabilityCase> _cases = new(StringComparer.Ordinal);

    public void Add(CasCapabilityCase capabilityCase)
    {
        capabilityCase.Validate();
        if (!_cases.TryAdd(capabilityCase.Id, capabilityCase)) throw new InvalidOperationException($"CAS capability case '{capabilityCase.Id}' is already registered.");
    }

    public IReadOnlyList<CasCapabilityOutcome> Run(SymbolicEngine engine)
    {
        ArgumentNullException.ThrowIfNull(engine);
        return _cases.Values.OrderBy(item => item.Id, StringComparer.Ordinal)
            .Select(item => { var result = engine.Pipeline.Evaluate(item.Operation, item.Expression, item.Context); return new CasCapabilityOutcome(item.Id, result, item.Acceptance(result)); })
            .ToArray();
    }

    public static CasCapabilityCatalog CreateCoreCatalog()
    {
        var catalog = new CasCapabilityCatalog();
        catalog.Add(new("exact-discriminant", "discriminant", new BinaryExpression("-", new BinaryExpression("^", new SymbolExpression("x"), LiteralExpression.Integer(2)), LiteralExpression.Integer(1)), new(AssumptionContext.Empty), result => result.IsSuccess));
        catalog.Add(new("resource-exhaustion", "simplify", new BinaryExpression("+", new SymbolExpression("x"), LiteralExpression.Integer(0)), new(AssumptionContext.Empty, 100, ResourceProfile: new(CasResourceProfileKind.Conservative, 0, 0, 0, 0)), result => result.Status == SymbolicResultStatus.Failed));
        catalog.Add(new("unsupported-domain", "discriminant", new FunctionExpression("sin", [new SymbolExpression("x")]), new(AssumptionContext.Empty), result => result.Status == SymbolicResultStatus.Failed));
        return catalog;
    }
}
