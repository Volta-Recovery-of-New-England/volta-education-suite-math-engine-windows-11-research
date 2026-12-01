using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// Collects like terms, merges powers and cancels shared factors in every arithmetic part of an expression that is a ratio of exact polynomials,
/// and reduces the imaginary unit (i^2 = -1, including a complex denominator). A rewrite is kept only when it is no larger than what it replaces,
/// so a product of sums stays factored.
/// </summary>
internal static class AlgebraicNormalizer
{
    internal sealed record Outcome(ExpressionNode Expression, IReadOnlyList<ExpressionNode> Conditions);

    private const int MaximumTerms = 200;

    internal static Outcome Normalize(ExpressionNode expression)
    {
        var conditions = new List<ExpressionNode>();
        return new(Visit(expression, conditions), conditions);
    }

    private static ExpressionNode Visit(ExpressionNode node, List<ExpressionNode> conditions)
    {
        switch (node)
        {
            case SymbolExpression or LiteralExpression or NumericValueExpression or NamedConstantExpression:
                return node;
            case FunctionExpression { Arguments.Length: 1 } function when ComplexPartName(function.Name):
                var inner = Visit(function.Arguments[0], conditions);
                return FoldComplexPart(function.Name, inner) ?? new FunctionExpression(function.Name, [inner]);
            case UnaryExpression { Operator: "-" } or BinaryExpression { Operator: "+" or "-" or "*" or "/" or "^" }:
                if (TryWhole(node, conditions) is { } whole) return whole;
                break;
        }
        return node switch
        {
            UnaryExpression unary => new UnaryExpression(unary.Operator, Visit(unary.Operand, conditions)),
            BinaryExpression binary => new BinaryExpression(binary.Operator, Visit(binary.Left, conditions), Visit(binary.Right, conditions)),
            FunctionExpression { Name: var name } when name.Equals("vector", StringComparison.OrdinalIgnoreCase) => node,
            FunctionExpression function => new FunctionExpression(function.Name, function.Arguments.Select(argument => Visit(argument, conditions)).ToArray()),
            _ => node
        };
    }

    private static bool ComplexPartName(string name) => name.ToLowerInvariant() is "abs" or "re" or "im" or "conj";

    private static Rational? ConstantOf(SparsePolynomial polynomial)
    {
        if (polynomial.IsZero) return Rational.Zero;
        return polynomial.Terms.Count == 1 && polynomial.Terms.Keys.Single().Exponents.Count == 0 ? polynomial.Terms.Values.Single() : null;
    }

    /// <summary>abs, re, im and conj of an exact number a + b*i are exact: |3 + 4i| is 5, re(3 + 4i) is 3, conj(3 + 4i) is 3 - 4i.</summary>
    private static ExpressionNode? FoldComplexPart(string name, ExpressionNode argument)
    {
        if (argument.TraversePreOrder().Any(static node => node is not (SymbolExpression { Name: "i" } or LiteralExpression or NumericValueExpression or UnaryExpression or BinaryExpression))) return null;
        if (!SolverSupport.TryRationalFunction(argument, out var numerator, out var denominator)) return null;
        numerator = PolynomialAlgebra.ReduceImaginaryUnit(numerator);
        denominator = PolynomialAlgebra.ReduceImaginaryUnit(denominator);
        if (ConstantOf(denominator) is not { } divisor || divisor == Rational.Zero) return null;
        if (Names(numerator).Any(static symbol => symbol != "i") || numerator.DegreeIn("i") > 1) return null;
        if (ConstantOf(numerator.CoefficientOf("i", 0)) is not { } realTop || ConstantOf(numerator.CoefficientOf("i", 1)) is not { } imaginaryTop) return null;
        var (real, imaginary) = (realTop / divisor, imaginaryTop / divisor);
        switch (name.ToLowerInvariant())
        {
            case "re": return Ex.Rat(real);
            case "im": return Ex.Rat(imaginary);
            case "abs":
                var square = real * real + imaginary * imaginary;
                return PolynomialFactoring.TryRationalSquareRoot(square, out var root) ? Ex.Rat(root) : Ex.Fn("sqrt", Ex.Rat(square));
            default:
                var unit = new PolynomialMonomial(new Dictionary<string, int> { ["i"] = 1 });
                return PolynomialAlgebra.Render(SparsePolynomial.FromTerm(new PolynomialMonomial(), real).Add(SparsePolynomial.FromTerm(unit, -imaginary)));
        }
    }

    /// <summary>Stands in for the parts of an expression that are not arithmetic (functions of a variable, pi, e) so the arithmetic around them can be collected.</summary>
    private sealed class Atoms(Func<ExpressionNode, ExpressionNode> visit)
    {
        private readonly List<(string Name, ExpressionNode Node)> _entries = [];

        internal ExpressionNode Replace(ExpressionNode node) => node switch
        {
            UnaryExpression unary => new UnaryExpression(unary.Operator, Replace(unary.Operand)),
            BinaryExpression binary => new BinaryExpression(binary.Operator, Replace(binary.Left), Replace(binary.Right)),
            NamedConstantExpression { Name: "pi" or "e" } => Register(node),
            FunctionExpression { Name: var name } when !name.Equals("vector", StringComparison.OrdinalIgnoreCase) && node.TraversePreOrder().OfType<SymbolExpression>().Any(static symbol => symbol.Name != "i") => Register(visit(node)),
            _ => node
        };

        private ExpressionNode Register(ExpressionNode node)
        {
            var existing = _entries.FindIndex(entry => entry.Node.CanonicalForm == node.CanonicalForm);
            if (existing >= 0) return new SymbolExpression(_entries[existing].Name);
            var name = "atom_" + _entries.Count + "_x";
            _entries.Add((name, node));
            return new SymbolExpression(name);
        }

        internal ExpressionNode Restore(ExpressionNode node) => node switch
        {
            SymbolExpression symbol when _entries.FindIndex(entry => entry.Name == symbol.Name) is var index and >= 0 => _entries[index].Node,
            UnaryExpression unary => new UnaryExpression(unary.Operator, Restore(unary.Operand)),
            BinaryExpression binary => new BinaryExpression(binary.Operator, Restore(binary.Left), Restore(binary.Right)),
            _ => node
        };
    }

    private static ExpressionNode? TryWhole(ExpressionNode node, List<ExpressionNode> conditions)
    {
        var atoms = new Atoms(child => Visit(child, conditions));
        return TryWhole(node, atoms.Replace(node), atoms, conditions);
    }

    private static ExpressionNode? TryWhole(ExpressionNode node, ExpressionNode atomized, Atoms atoms, List<ExpressionNode> conditions)
    {
        if (!SolverSupport.TryRationalFunction(atomized, out var numerator, out var denominator)) return null;
        if (numerator.Terms.Count > MaximumTerms || denominator.Terms.Count > MaximumTerms) return null;
        var names = Names(numerator).Union(Names(denominator), StringComparer.Ordinal).ToArray();
        var numeric = names.All(static name => name == "i");
        if (!numeric && HasProductOfSums(node)) return null;

        numerator = PolynomialAlgebra.ReduceImaginaryUnit(numerator);
        denominator = PolynomialAlgebra.ReduceImaginaryUnit(denominator);
        if (denominator.IsZero) return null;
        var added = new List<ExpressionNode>();
        if (denominator.DegreeIn("i") >= 1)
        {
            if (Names(denominator).Any(static name => name != "i") || denominator.DegreeIn("i") != 1) return null;
            var real = denominator.CoefficientOf("i", 0);
            var imaginary = denominator.CoefficientOf("i", 1);
            var unit = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { ["i"] = 1 }), Rational.One);
            var conjugate = real.Subtract(imaginary.Multiply(unit));
            numerator = PolynomialAlgebra.ReduceImaginaryUnit(numerator.Multiply(conjugate));
            denominator = PolynomialAlgebra.ReduceImaginaryUnit(denominator.Multiply(conjugate));
        }
        if (numerator.IsZero) return Accept(node, LiteralExpression.Integer(0), conditions, added, atoms);

        (numerator, denominator) = CancelMonomial(numerator, denominator, added);
        var variables = Names(numerator).Union(Names(denominator), StringComparer.Ordinal).ToArray();
        if (variables.Length == 1 && numerator.DegreeIn(variables[0]) >= 1 && denominator.DegreeIn(variables[0]) >= 1)
        {
            var common = numerator.Gcd(denominator, variables[0]);
            if (common.DegreeIn(variables[0]) >= 1)
            {
                numerator = numerator.DivideBy(common, variables[0]).Quotient;
                denominator = denominator.DivideBy(common, variables[0]).Quotient;
                added.Add(new BinaryExpression("!=", PolynomialAlgebra.Render(common), LiteralExpression.Integer(0)));
            }
        }
        var replacement = PolynomialAlgebra.RenderQuotient(numerator, denominator);
        return Accept(node, replacement, conditions, added, atoms);
    }

    private static ExpressionNode? Accept(ExpressionNode original, ExpressionNode replacement, List<ExpressionNode> conditions, List<ExpressionNode> added, Atoms atoms)
    {
        replacement = atoms.Restore(replacement);
        if (replacement.CanonicalForm == original.CanonicalForm) return null;
        if (Size(replacement) > Size(original)) return null;
        conditions.AddRange(added.Select(atoms.Restore));
        return replacement;
    }

    /// <summary>Removes the variables every term of both polynomials shares, recording that each removed variable must be nonzero.</summary>
    private static (SparsePolynomial Numerator, SparsePolynomial Denominator) CancelMonomial(SparsePolynomial numerator, SparsePolynomial denominator, List<ExpressionNode> added)
    {
        if (denominator.Terms.Count == 0) return (numerator, denominator);
        var shared = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var name in Names(numerator).Union(Names(denominator), StringComparer.Ordinal))
        {
            var lowest = numerator.Terms.Keys.Concat(denominator.Terms.Keys).Min(monomial => monomial.Exponents.GetValueOrDefault(name));
            if (lowest > 0 && name != "i") shared[name] = lowest;
        }
        if (shared.Count == 0) return (numerator, denominator);
        SparsePolynomial Strip(SparsePolynomial polynomial) => polynomial.Terms.Aggregate(SparsePolynomial.Zero, (sum, pair) => sum.Add(SparsePolynomial.FromTerm(
            new PolynomialMonomial(pair.Key.Exponents.ToDictionary(item => item.Key, item => item.Value - shared.GetValueOrDefault(item.Key)).Where(item => item.Value > 0).ToDictionary(item => item.Key, item => item.Value)), pair.Value)));
        foreach (var name in shared.Keys.OrderBy(static name => name, StringComparer.Ordinal))
            added.Add(new BinaryExpression("!=", new SymbolExpression(name), LiteralExpression.Integer(0)));
        return (Strip(numerator), Strip(denominator));
    }

    private static IEnumerable<string> Names(SparsePolynomial polynomial) => polynomial.Terms.Keys.SelectMany(static monomial => monomial.Exponents.Keys).Distinct(StringComparer.Ordinal);

    private static int Size(ExpressionNode node) => node.TraversePreOrder().Count();

    private static bool HasProductOfSums(ExpressionNode expression) => expression.TraversePreOrder().Any(node => node switch
    {
        BinaryExpression { Operator: "*", Left: var left, Right: var right } => ContainsSum(left) && ContainsSum(right),
        BinaryExpression { Operator: "^", Left: var left } => ContainsSum(left),
        _ => false
    });

    private static bool ContainsSum(ExpressionNode expression) => expression.TraversePreOrder().Any(static node => node is BinaryExpression { Operator: "+" or "-" });
}
