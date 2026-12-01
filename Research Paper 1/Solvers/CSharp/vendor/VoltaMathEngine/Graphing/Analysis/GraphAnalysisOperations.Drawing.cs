using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>The relations of a region and how its and/or/not structure combines their truth values, for drawing the region on the 2D graph.</summary>
    /// <param name="Relations">Each relation as its operator and the left side minus the right side, in the order they appear.</param>
    /// <param name="Combine">Membership from the sign (−1, 0 or 1) of each relation's difference, in the order of <paramref name="Relations"/>.</param>
    internal sealed record RegionShape(IReadOnlyList<(string Operator, ExpressionNode Difference)> Relations, Func<IReadOnlyList<int>, bool> Combine);

    /// <summary>The region of a regionmember call read the same way the call reads it: relations joined by and, or and not.</summary>
    internal static RegionShape RegionRelations(ExpressionNode region, string x, string y)
    {
        var relations = new List<(string Operator, ExpressionNode Difference)>();
        Collect(region);
        if (relations.Count == 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the region must be written with relations such as x^2 + y^2 < 1, joined by and, or and not");
        return new(relations, signs =>
        {
            var index = 0;
            return Walk(region);
            bool Walk(ExpressionNode n) => n switch
            {
                BinaryExpression { Operator: "and" } b => Walk(b.Left) & Walk(b.Right),
                BinaryExpression { Operator: "or" } b => Walk(b.Left) | Walk(b.Right),
                UnaryExpression { Operator: "not" or "!" } u => !Walk(u.Operand),
                FunctionExpression { Name: "not" } f => !Walk(f.Arguments[0]),
                _ => Holds(relations[index].Operator, signs[index++]),
            };
        });

        void Collect(ExpressionNode node)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "and" or "or" } b: Collect(b.Left); Collect(b.Right); break;
                case UnaryExpression { Operator: "not" or "!" } u: Collect(u.Operand); break;
                case FunctionExpression { Name: "not", Arguments.Length: 1 } n: Collect(n.Arguments[0]); break;
                case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "=" or "==" or "!=" } b:
                    var difference = Normal(Ex.Sub(b.Left, b.Right));
                    if (Ex.FreeSymbols(difference).Any(s => s != x && s != y)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the relation {Show(node)} uses a name other than {x} and {y}");
                    relations.Add((b.Operator, difference));
                    break;
                default: throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"{Show(node)} is not a relation; write the region with <, ≤, >, ≥, = joined by and, or and not");
            }
        }
    }

    /// <summary>The perturbation sizes ε at which extremalcheck compares the functional with its value at the candidate.</summary>
    internal static IReadOnlyList<double> ExtremalEpsilons { get; } = [1e-1, 1e-2, -1e-2, -1e-1];

    /// <summary>The perturbation direction η = sin(π(x − a)/(b − a)) of extremalcheck, which vanishes at both ends so the end values are kept.</summary>
    internal static ExpressionNode ExtremalEta(string x, ExpressionNode a, ExpressionNode b)
        => Ex.Fn("sin", Ex.Div(Ex.Mul(Ex.Sym("pi"), Ex.Sub(Ex.Sym(x), a)), Ex.Sub(b, a)));

    /// <summary>
    /// J(curve) = ∫ₐᵇ L(x, curve, curve′, curve″) dx by Simpson's rule on 2000 panels, with y1 and y2 in L standing for y′ and y″, as extremalcheck
    /// computes it.
    /// </summary>
    internal static double ExtremalFunctional(ExpressionNode lagrangian, string x, string y, ExpressionNode curve, double lo, double hi)
    {
        var c1 = D(curve, x); var c2 = D(c1, x);
        var g = Compile(Ex.Substitute(Ex.Substitute(Ex.Substitute(lagrangian, y + "2", c2), y + "1", c1), y, curve), x);
        const int panels = 2000; var h = (hi - lo) / panels; var sum = g(lo) + g(hi);
        for (var k = 1; k < panels; k++) sum += (k % 2 == 1 ? 4 : 2) * g(lo + k * h);
        return sum * h / 3;
    }
}
