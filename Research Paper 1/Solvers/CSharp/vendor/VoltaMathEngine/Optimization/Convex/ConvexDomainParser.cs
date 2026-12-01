using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>A domain the parser accepted, or the reason it refused one.</summary>
internal sealed record DomainParse(ConvexDomain? Domain, string? Refusal);

/// <summary>
/// Reads a declared domain: real for all of ℝⁿ, inequalities, and posdef(M) for an affine symmetric matrix M. An inequality in one variable with an affine
/// side becomes a bound on that variable; an affine inequality in several variables is a half-space; any other g ≤ 0 is accepted only when g has a convex
/// derivation on the box of the bounds. A domain that is not convex, has no interior, or is not declared is refused; nothing is assumed.
/// </summary>
internal static class ConvexDomainParser
{
    internal static DomainParse Parse(ExpressionNode f, IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> parts)
    {
        var parameters = Ex.FreeSymbols(f).Where(s => !variables.Contains(s)).ToList();
        if (parameters.Count > 0)
            return Refuse($"{string.Join(", ", parameters)} {(parameters.Count == 1 ? "is not a variable" : "are not variables")}: give a value or list it with the variables");
        if (parts.Count == 0) return Refuse("declare the domain, for example real or x > 0");

        var ranges = variables.ToDictionary(static v => v, VariableRange.Whole, StringComparer.Ordinal);
        var halfSpaces = new List<DomainConstraint>();
        var deferred = new List<(ExpressionNode G, bool Strict, string Text)>();
        var matrices = new List<MatrixExpression>();
        foreach (var part in parts)
        {
            switch (part)
            {
                case SymbolExpression { Name: "real" or "reals" }:
                    break;
                case FunctionExpression { Name: "posdef", Arguments: [MatrixExpression matrix] }:
                    {
                        if (matrix.Rows != matrix.Columns) return Refuse("posdef needs a square matrix");
                        for (var i = 0; i < matrix.Rows; i++)
                            for (var j = 0; j < matrix.Columns; j++)
                            {
                                if (matrix[i, j].CanonicalForm != matrix[j, i].CanonicalForm) return Refuse("posdef needs a symmetric matrix");
                                if (Ex.FreeSymbols(matrix[i, j]).Any(s => !variables.Contains(s))) return Refuse("every entry of the matrix in posdef must use only the variables");
                                if (AffineForm.TryRead(matrix[i, j], variables) is null) return Refuse("every entry of the matrix in posdef must be affine in the variables, so that the set is convex");
                            }
                        matrices.Add(matrix);
                        // A positive definite matrix has positive diagonal entries.
                        for (var i = 0; i < matrix.Rows; i++)
                            if (Bound(Ex.Neg(matrix[i, i]), strict: true) is { } refusal) return Refuse(refusal);
                        break;
                    }
                case BinaryExpression { Operator: "!=" or "≠" }:
                    return Refuse($"{VariationalAlgebra.Text(part)} does not describe a convex set; give one side, such as x > 0");
                case BinaryExpression { Operator: "=" or "==" }:
                    return Refuse($"{VariationalAlgebra.Text(part)} describes a lower-dimensional set; substitute it into the function instead");
                case BinaryExpression { Operator: "<" or "<=" or "≤" or ">" or ">=" or "≥" } relation:
                    {
                        var lessThan = relation.Operator is "<" or "<=" or "≤";
                        var strict = relation.Operator is "<" or ">";
                        var g = lessThan ? Ex.Sub(relation.Left, relation.Right) : Ex.Sub(relation.Right, relation.Left);
                        if (Ex.FreeSymbols(g).Any(s => !variables.Contains(s))) return Refuse($"{VariationalAlgebra.Text(part)} uses a symbol that is not a variable");
                        if (Bound(g, strict) is { } refusal) return Refuse(refusal);
                        break;
                    }
                default:
                    return Refuse($"write each part of the domain as an inequality, real, or posdef(M); {VariationalAlgebra.Text(part)} is none of these");
            }
        }

        foreach (var range in ranges.Values)
            if (range is { Lower: { } lo, Upper: { } hi } && lo >= hi) return Refuse($"the domain has no interior: {range.Text}");

        var box = new ConvexDomain([.. variables], [.. variables.Select(v => ranges[v])], [], []);
        var constraints = new List<DomainConstraint>(halfSpaces);
        foreach (var (g, strict, text) in deferred)
        {
            var derivation = DisciplinedConvexity.Derive(g, box);
            if (!derivation.Curvature.IsConvex())
                return Refuse($"{text} is not shown to describe a convex set, because {VariationalAlgebra.Text(g)} is not shown to be convex");
            constraints.Add(new(g, strict, text));
        }
        var domain = box with { Constraints = [.. constraints], PositiveDefinite = [.. matrices] };
        if (SignProver.InteriorPoint(domain) is null) return Refuse("no point strictly inside the domain was found, so it is treated as having no interior");
        return new(domain, null);

        // g ≤ 0 (or g < 0): a bound, a half-space, a constant check, or a nonlinear constraint to check later.
        string? Bound(ExpressionNode g, bool strict)
        {
            var text = $"{VariationalAlgebra.Text(Ex.Tidy(g))} {(strict ? "<" : "≤")} 0";
            if (!variables.Any(v => Ex.Mentions(g, v)))
            {
                var (sign, _) = DisciplinedConvexity.ConstantSign(g);
                if (strict ? sign.IsNegative : sign.IsNonPositive) return null;
                return $"{text} is not true, so the domain is empty";
            }
            if (AffineForm.TryRead(g, variables) is not { } affine)
            {
                deferred.Add((g, strict, text));
                return null;
            }
            var used = affine.Variables.ToList();
            if (used.Count > 1)
            {
                halfSpaces.Add(new(affine.ToExpression(), strict, text));
                return null;
            }
            var v = used[0];
            var a = affine.Coefficients[v];
            var end = -affine.Constant / a;
            ranges[v] = a > Rational.Zero ? ranges[v].Tighten(null, false, end, !strict) : ranges[v].Tighten(end, !strict, null, false);
            return null;
        }
    }

    /// <summary>
    /// The interval of one variable on which f is defined, read from the requirements of f (denominators nonzero, logarithms of positive numbers, square
    /// roots of nonnegative numbers, fractional powers of nonnegative numbers) when each is an affine condition on that variable. Null with a reason
    /// otherwise, including a nonzero condition, which cuts the line into pieces.
    /// </summary>
    internal static (VariableRange? Range, string? Refusal) NaturalInterval(ExpressionNode f, string x)
    {
        var range = VariableRange.Whole(x);
        foreach (var (subject, relation) in Requirements(f))
        {
            if (!Ex.Mentions(subject, x)) continue;
            if (HoldsEverywhere(subject, relation, x)) continue;
            if (AffineForm.TryRead(subject, [x]) is not { } affine || affine.Variables.Count() != 1)
                return (null, $"the domain of {VariationalAlgebra.Text(f)} is not read as an interval, because it needs {VariationalAlgebra.Text(subject)} {Word(relation)}");
            if (relation == DomainRelation.NonZero)
                return (null, $"{VariationalAlgebra.Text(f)} needs {VariationalAlgebra.Text(subject)} ≠ 0, which is not an interval; give the domain as an argument");
            var a = affine.Coefficients[x];
            var end = -affine.Constant / a;
            var closed = relation == DomainRelation.NonNegative;
            range = a > Rational.Zero ? range.Tighten(end, closed, null, false) : range.Tighten(null, false, end, closed);
        }
        if (range is { Lower: { } lo, Upper: { } hi } && lo >= hi) return (null, $"the domain of {VariationalAlgebra.Text(f)} has no interior");
        return (range, null);
    }

    /// <summary>A requirement that holds at every real x, such as 1 + x² ≥ 0, so it does not bound the interval.</summary>
    private static bool HoldsEverywhere(ExpressionNode subject, DomainRelation relation, string x)
    {
        var line = ConvexDomain.Box([VariableRange.Whole(x)]);
        return relation switch
        {
            DomainRelation.NonNegative => SignProver.Prove(subject, line, strict: false).Proven,
            DomainRelation.Positive or DomainRelation.NonZero => SignProver.Prove(subject, line, strict: true).Proven
                || relation == DomainRelation.NonZero && SignProver.Prove(Ex.Neg(subject), line, strict: true).Proven,
            _ => false,
        };
    }

    /// <summary>The conditions under which f is defined, from <see cref="LimitFunctionValue.Requirements"/> and fractional powers, which need a nonnegative base.</summary>
    internal static IEnumerable<(ExpressionNode Subject, DomainRelation Relation)> Requirements(ExpressionNode f)
    {
        foreach (var condition in LimitFunctionValue.Requirements(f))
            if (condition.Relation != DomainRelation.Holds) yield return (condition.Subject, condition.Relation);
        foreach (var node in f.TraversePreOrder())
            if (node is BinaryExpression { Operator: "^", Left: var b, Right: var e } && Ex.TryRational(e, out var q) && !q.Denominator.IsOne && q.Denominator.IsEven)
                yield return (b, q < Rational.Zero ? DomainRelation.Positive : DomainRelation.NonNegative);
    }

    internal static string Word(DomainRelation relation) => relation switch
    {
        DomainRelation.NonZero => "≠ 0",
        DomainRelation.Positive => "> 0",
        DomainRelation.NonNegative => "≥ 0",
        _ => "to hold",
    };

    private static DomainParse Refuse(string reason) => new(null, reason);
}
