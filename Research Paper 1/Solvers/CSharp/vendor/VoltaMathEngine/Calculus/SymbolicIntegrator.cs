using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Indefinite integration. The search runs a fixed, documented strategy order; every antiderivative it returns has been differentiated back to the
/// integrand. When no strategy applies the integral is returned unevaluated, which says nothing about whether an elementary antiderivative exists.
/// </summary>
public static class SymbolicIntegrator
{
    public static AntiderivativeResult Integrate(ExpressionNode integrand, string variable, IntegrationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(integrand);
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        options ??= new IntegrationOptions();
        var unevaluated = new BoundExpression("integral", variable, integrand);
        if (integrand.TraversePreOrder().Any(static n => n is MatrixExpression or CompositeExpression))
            return Failure(CalculusStatus.Unsupported, integrand, variable, unevaluated, [], "Integration is defined here for scalar expressions of one real variable.");

        var engine = new IntegrationEngine(variable, options) { RequestedSubstitution = options.Substitution, RequestedParts = options.Parts };
        ExpressionNode? antiderivative;
        try { antiderivative = engine.Solve(integrand); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException)
        {
            return Failure(CalculusStatus.Unevaluated, integrand, variable, unevaluated, engine.Attempted, "The search stopped: " + exception.Message);
        }
        if (antiderivative is null)
            return Failure(CalculusStatus.Unevaluated, integrand, variable, unevaluated, engine.Attempted,
                engine.ExhaustedBudget ? "The search budget was exhausted before an antiderivative was found." : "No registered integration rule produced a verified antiderivative. This does not show that none exists.");

        var perComponent = engine.Conditions.Any(static c => c.Relation == DomainRelation.NonZero || c.Relation == DomainRelation.Positive);
        var conditions = engine.Conditions.ToImmutableArray();
        if (engine.Residuals.Count > 0)
            return new(CalculusStatus.PartiallyUnevaluated, integrand, variable, antiderivative, IntegrationConstant.Default(perComponent), conditions, [.. engine.Steps],
                [.. engine.Attempted], engine.Selected, engine.PartialVerification ?? AntiderivativeVerification.NotAttempted("The solved part was not verified."), [.. engine.Residuals],
                "Part of the integrand has no registered rule and is kept as an exact integral.");

        var verification = options.VerifyResult ? AntiderivativeChecker.Check(IntegrationEngine.NormalizeExponentials(integrand), antiderivative, variable) : AntiderivativeVerification.NotAttempted("Verification was disabled for this request.");
        if (options.VerifyResult && !verification.Verified)
            return Failure(CalculusStatus.Unevaluated, integrand, variable, unevaluated, engine.Attempted, "A candidate was found but did not differentiate back to the integrand, so it was discarded.");
        return new(CalculusStatus.Exact, integrand, variable, antiderivative, IntegrationConstant.Default(perComponent), conditions, [.. engine.Steps],
            [.. engine.Attempted], engine.Selected, verification, []);
    }

    private static AntiderivativeResult Failure(CalculusStatus status, ExpressionNode integrand, string variable, ExpressionNode unevaluated, IEnumerable<string> attempted, string diagnostic)
        => new(status, integrand, variable, unevaluated, IntegrationConstant.Default(false), [], [], [.. attempted], null,
            AntiderivativeVerification.NotAttempted(diagnostic), [integrand], diagnostic);
}
