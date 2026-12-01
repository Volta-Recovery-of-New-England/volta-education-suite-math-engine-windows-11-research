using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class SymbolicTraversal
{
    public static ExpressionNode Replace(ExpressionNode root, Func<ExpressionNode, ExpressionNode?> replacement)
    {
        var direct = replacement(root);
        if (direct is not null) return direct;
        if (root.Children.IsDefaultOrEmpty) return root;
        var children = root.Children.Select(child => Replace(child, replacement)).ToImmutableArray();
        return Rebuild(root, children);
    }

    /// <summary>
    /// Renames free occurrences of <paramref name="oldName"/>. A nested binder with the same name shadows it inside its
    /// body only; its limits are outside the binder and are renamed.
    /// </summary>
    public static ExpressionNode RenameFree(ExpressionNode node, string oldName, string newName)
    {
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name.Equals(oldName, StringComparison.OrdinalIgnoreCase):
                return new SymbolExpression(newName);
            case BoundExpression bound:
                var body = bound.BinderName.Equals(oldName, StringComparison.OrdinalIgnoreCase) ? bound.Body : RenameFree(bound.Body, oldName, newName);
                return new BoundExpression(bound.BinderKind, bound.BinderName, body,
                    bound.Lower is null ? null : RenameFree(bound.Lower, oldName, newName),
                    bound.Upper is null ? null : RenameFree(bound.Upper, oldName, newName));
            default:
                return node.Children.IsDefaultOrEmpty ? node : Rebuild(node, node.Children.Select(child => RenameFree(child, oldName, newName)).ToImmutableArray());
        }
    }

    public static ExpressionNode Rebuild(ExpressionNode root, ImmutableArray<ExpressionNode> children) => root switch
    {
        UnaryExpression unary => new UnaryExpression(unary.Operator, children[0]),
        BinaryExpression binary => new BinaryExpression(binary.Operator, children[0], children[1]),
        FunctionExpression function => new FunctionExpression(function.Name, children),
        CompositeExpression => new CompositeExpression(children),
        VoltaMathEngine.Substrate.ExtensionExpression extension => new VoltaMathEngine.Substrate.ExtensionExpression(extension.FamilyId, extension.SchemaVersion, extension.Payload, children),
        BoundExpression bound => new BoundExpression(bound.BinderKind, bound.BinderName, children[0], children.Length == 3 ? children[1] : null, children.Length == 3 ? children[2] : null),
        PiecewiseExpression piecewise => RebuildPiecewise(piecewise, children),
        MatrixExpression matrix => new MatrixExpression(matrix.Rows, matrix.Columns, children),
        _ when children.IsEmpty => root,
        _ => throw new InvalidOperationException("A leaf expression cannot be rebuilt with children.")
    };

    private static PiecewiseExpression RebuildPiecewise(PiecewiseExpression piecewise, ImmutableArray<ExpressionNode> children)
    {
        var branches = piecewise.Branches.Select((_, index) => new PiecewiseExpression.Branch(children[index * 2], children[index * 2 + 1]));
        var otherwise = piecewise.Otherwise is null ? null : children[^1];
        return new PiecewiseExpression(branches, otherwise);
    }
}
