using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ui;

/// <summary>Adds, removes and reorders the branches of a piecewise expression without losing the others.</summary>
public static class PiecewiseBranchEditor
{
    public static PiecewiseExpression AddBranch(PiecewiseExpression piecewise, int index, ExpressionNode condition, ExpressionNode value)
    {
        ArgumentNullException.ThrowIfNull(piecewise);
        if (index < 0 || index > piecewise.Branches.Length) throw new ArgumentOutOfRangeException(nameof(index));
        var branches = piecewise.Branches.ToList();
        branches.Insert(index, new PiecewiseExpression.Branch(condition, value));
        return new PiecewiseExpression(branches, piecewise.Otherwise);
    }

    /// <summary>Removes one branch. The last remaining branch cannot be removed, because a piecewise expression needs one.</summary>
    public static PiecewiseExpression RemoveBranch(PiecewiseExpression piecewise, int index)
    {
        ArgumentNullException.ThrowIfNull(piecewise);
        if (index < 0 || index >= piecewise.Branches.Length) throw new ArgumentOutOfRangeException(nameof(index));
        if (piecewise.Branches.Length == 1) throw new InvalidOperationException("A piecewise expression keeps at least one branch.");
        var branches = piecewise.Branches.ToList();
        branches.RemoveAt(index);
        return new PiecewiseExpression(branches, piecewise.Otherwise);
    }

    /// <summary>Moves a branch to a new position. Branch order is evaluation order, so this can change the value.</summary>
    public static PiecewiseExpression MoveBranch(PiecewiseExpression piecewise, int from, int to)
    {
        ArgumentNullException.ThrowIfNull(piecewise);
        if (from < 0 || from >= piecewise.Branches.Length) throw new ArgumentOutOfRangeException(nameof(from));
        if (to < 0 || to >= piecewise.Branches.Length) throw new ArgumentOutOfRangeException(nameof(to));
        var branches = piecewise.Branches.ToList();
        var moved = branches[from];
        branches.RemoveAt(from);
        branches.Insert(to, moved);
        return new PiecewiseExpression(branches, piecewise.Otherwise);
    }
}
