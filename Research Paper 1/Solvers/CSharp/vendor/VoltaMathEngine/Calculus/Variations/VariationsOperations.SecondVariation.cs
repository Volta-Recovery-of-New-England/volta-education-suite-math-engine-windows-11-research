using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.Variations;

internal static partial class VariationsOperations
{
    // secondvariation(L, x, y, curve, a, b)
    private static SymbolicResult EvaluateSecondVariation(ExpressionNode expression)
    {
        if (!TryCall(expression, "secondvariation", SecondVariationTest, 6, 6, out var call, out var failure)) return failure!;
        var independent = Names(call.Arguments[1], "independent variable");
        if (independent.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable");
        var unknowns = Names(call.Arguments[2], "unknown functions");
        var curves = Items(call.Arguments[3]);
        if (curves.Count != unknowns.Count)
            throw new VariationsStop(VariationsDisposition.Refused, $"give one curve for each unknown: {unknowns.Count} expected, {curves.Count} given");
        var space = new JetSpace(independent[0], unknowns);
        var analysis = SecondVariation.Analyze(call.Arguments[0], space, curves, call.Arguments[4], call.Arguments[5]);
        return Report(SecondVariationTest, Symbol(analysis.Verdict), analysis.Disposition, analysis.Status, analysis.Conditions, analysis.Detail, analysis.Notes);
    }
}
