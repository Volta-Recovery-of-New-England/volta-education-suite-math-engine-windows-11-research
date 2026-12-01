using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Ui;

public interface ICalculatorExecutionAdapter
{
    ApplicationEvaluation Execute(string source, PrecisionSettings? precision = null);
    ApplicationEvaluation Execute(string source, EvaluationContext context) => Execute(source, (context ?? throw new ArgumentNullException(nameof(context))).NumericalPrecision);
    ApplicationEvaluation Execute(string source, EvaluationContext context, SymbolTable? symbols) => Execute(source, context);
    ApplicationEvaluation Execute(string source, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings) => Execute(source, context, symbols);

    SymbolicResult Invoke(string operation, string source, SymbolicContext? context = null) => SymbolicResult.Failed("Operations are not available from this adapter.", operation);
    VoltaMathEngine.Substrate.CapabilityIntrospection Introspect(string operation, string? source = null) => new(operation, VoltaMathEngine.Substrate.CapabilitySupport.Unsupported, null, "Operations are not available from this adapter.");

    Task<ApplicationEvaluation> ExecuteAsync(string source, PrecisionSettings? precision = null, CancellationToken cancellationToken = default) =>
        Task.FromResult(Execute(source, precision));
    Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, CancellationToken cancellationToken = default) =>
        Task.FromResult(Execute(source, context));
    Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, SymbolTable? symbols, CancellationToken cancellationToken = default) =>
        ExecuteAsync(source, context, cancellationToken);
    Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings, CancellationToken cancellationToken = default) =>
        ExecuteAsync(source, context, symbols, cancellationToken);
}

/// <summary>
/// Calculator-specific translation seam over the production application service.
/// Mathematical parsing, evaluation, result contracts, and diagnostics remain owned by the application layer.
/// </summary>
public sealed class CalculatorExecutionAdapter : ICalculatorExecutionAdapter
{
    private readonly IMathApplicationService _applicationService;

    public CalculatorExecutionAdapter(IMathApplicationService applicationService) =>
        _applicationService = applicationService ?? throw new ArgumentNullException(nameof(applicationService));

    public SymbolicResult Invoke(string operation, string source, SymbolicContext? context = null) => _applicationService.Invoke(operation, source, context);
    public VoltaMathEngine.Substrate.CapabilityIntrospection Introspect(string operation, string? source = null) => _applicationService.Introspect(operation, source);

    public ApplicationEvaluation Execute(string source, PrecisionSettings? precision = null) =>
        _applicationService.Evaluate(source, precision);

    public ApplicationEvaluation Execute(string source, EvaluationContext context) =>
        _applicationService.Evaluate(source, context);

    public ApplicationEvaluation Execute(string source, EvaluationContext context, SymbolTable? symbols) =>
        _applicationService.Evaluate(source, context, symbols);

    public ApplicationEvaluation Execute(string source, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings) =>
        _applicationService.Evaluate(source, context, symbols, bindings);

    public Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, CancellationToken cancellationToken = default) =>
        Task.FromResult(_applicationService.Evaluate(source, context));

    public Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, SymbolTable? symbols, CancellationToken cancellationToken = default) =>
        Task.FromResult(_applicationService.Evaluate(source, context, symbols));

    public Task<ApplicationEvaluation> ExecuteAsync(string source, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings, CancellationToken cancellationToken = default) =>
        Task.FromResult(_applicationService.Evaluate(source, context, symbols, bindings));
}
