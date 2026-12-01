using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.Variations;

internal static partial class VariationsOperations
{
    private const double FaaDiBrunoAgreement = 1e-9;

    // faadibruno(f, u, g, x, a, n) or faadibruno(f, u, g, vector(x, y), vector(a, b), vector(n1, n2)): ∂^α of f(g(x)) at a, by composing Taylor jets.
    private static SymbolicResult EvaluateFaaDiBruno(ExpressionNode expression)
    {
        if (!TryCall(expression, "faadibruno", FaaDiBruno, 6, 6, out var call, out var failure)) return failure!;
        var f = call.Arguments[0];
        if (call.Arguments[1] is not SymbolExpression { Name: var u })
            throw new VariationsStop(VariationsDisposition.Refused, "the second argument names the variable u of the outer function f(u)");
        var g = call.Arguments[2];
        var variables = Names(call.Arguments[3], "variables");
        if (variables.Contains(u, StringComparer.Ordinal))
            throw new VariationsStop(VariationsDisposition.Refused, $"the outer variable {u} cannot also be a variable of the inner function");
        var point = PointValues(call.Arguments[4], variables.Count);
        var orders = Items(call.Arguments[5]);
        if (orders.Count != variables.Count)
            throw new VariationsStop(VariationsDisposition.Refused, "give one order of differentiation for each variable");
        var alpha = orders.Select(o => Integer(o, "order of differentiation", 0)).ToArray();
        var degree = alpha.Sum();
        if (degree > TaylorMode.MaximumDegree)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the total order {degree} is above the Taylor-mode limit of {TaylorMode.MaximumDegree}");

        double value;
        int directions;
        AdTape inner, outer;
        try
        {
            inner = AdTracer.Trace([g], variables, point);
            outer = AdTracer.Trace([f], [u], [inner.Output(0)]);
            double Coefficient(double[] direction)
            {
                var gJet = TaylorMode.Directional(inner, point, direction, degree)[0];
                return TaylorMode.Propagate(outer, [gJet], degree)[0][degree];
            }
            (value, directions) = TaylorTensor.Partial(alpha, Coefficient);
        }
        catch (AdException ex)
        {
            var disposition = ex.Message.StartsWith(AdCodes.ResourceLimited, StringComparison.Ordinal) ? VariationsDisposition.ResourceLimited : VariationsDisposition.Refused;
            return Report(FaaDiBruno, Symbol("none"), disposition, AmpStatus.Formal, [], ex.Message.TrimEnd('.'));
        }
        if (!double.IsFinite(value))
            return Report(FaaDiBruno, Symbol("none"), VariationsDisposition.ResourceLimited, AmpStatus.Formal, [], "the derivative overflowed double precision");

        var answer = NumericalOperations.Number(value);
        var extra = new List<string>
        {
            $"Label: {AdCodes.Taylor}. The jet of g at a along each direction was propagated through the tape of g, and that jet was propagated through the tape of f at u = g(a) = {AdTracer.Number(inner.Output(0))}.",
            "Composing truncated Taylor series is Faà di Bruno's formula: the sum over set partitions of the derivatives of f at g(a) times products of derivatives of g, carried out in floating point.",
            directions == 1
                ? $"One propagation of degree {degree} gave the derivative."
                : $"The mixed partial came from {directions} directional propagations of degree {degree}, combined through an interpolation system checked to be nonsingular in exact arithmetic.",
        };
        extra.AddRange(inner.Notes);
        extra.AddRange(outer.Notes);
        var flags = inner.Flags.Concat(outer.Flags).Distinct().ToList();
        if (flags.Count > 0)
            return Report(FaaDiBruno, answer, VariationsDisposition.Unknown, AmpStatus.Numerical, [],
                $"the composition is not smooth at the point ({string.Join("; ", flags)}), so the series of the branch taken may not be the function's", extra);

        // An independent check: substitute u = g into f and differentiate exactly, then evaluate at the point.
        double? direct = null;
        string why = "";
        try
        {
            var partial = new PartialDerivativeTable(VariationalAlgebra.Substitute(f, [u], [g]), variables).Get(alpha);
            if (DoubleFunction.TryCompileN(partial, variables, out var compiled) && double.IsFinite(compiled(point))) direct = compiled(point);
            else why = "the directly differentiated expression could not be evaluated at the point";
        }
        catch (VariationsStop stop) { why = stop.Message; }

        if (direct is not { } d)
            return Report(FaaDiBruno, answer, VariationsDisposition.Unverified, AmpStatus.Numerical,
                [new("check against direct differentiation", VariationsDisposition.Unverified, AmpStatus.Formal, why)],
                "the Taylor-mode value could not be checked against direct differentiation", extra);
        var gap = Math.Abs(d - value) / Math.Max(1, Math.Abs(d));
        if (gap > FaaDiBrunoAgreement)
            return Report(FaaDiBruno, answer, VariationsDisposition.Unknown, AmpStatus.Numerical,
                [new("check against direct differentiation", VariationsDisposition.Failed, AmpStatus.Numerical, $"direct differentiation gives {AdTracer.Number(d)}, a relative gap of {AdTracer.Number(gap)}")],
                "the Taylor-mode value and direct differentiation disagree", extra);
        // Both routes run in floating point, so their agreement corroborates the Taylor-mode value without proving it: the check is not verified.
        return Report(FaaDiBruno, answer, VariationsDisposition.Proven, AmpStatus.Numerical,
            [new("check against direct differentiation", VariationsDisposition.Unverified, AmpStatus.Numerical,
                $"differentiating f(g(x)) directly and evaluating at the point gives {AdTracer.Number(d)}, within a relative {AdTracer.Number(FaaDiBrunoAgreement)} of the Taylor-mode value; agreement of two floating-point routes is numerical evidence, not a proof")],
            "", extra);
    }

    private static double[] PointValues(ExpressionNode node, int count)
    {
        var items = Items(node);
        if (items.Count != count) throw new VariationsStop(VariationsDisposition.Refused, $"the point needs {count} coordinate{(count == 1 ? "" : "s")}, one for each variable");
        var values = new double[count];
        for (var i = 0; i < count; i++)
            if (!NumericalOperations.TryConstant(items[i], out values[i]) || !double.IsFinite(values[i]))
                throw new VariationsStop(VariationsDisposition.Refused, "each coordinate of the point must be a number");
        return values;
    }
}
