using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Multivariable;

/// <summary>The relation f(x1,...,xn) = c with the identity of its source, so that editing either side updates the object.</summary>
public sealed record LevelSet
{
    public LevelSet(MultivariableFunction source, ExpressionNode level)
    {
        Source = source ?? throw new ArgumentNullException(nameof(source));
        Level = level ?? throw new ArgumentNullException(nameof(level));
        if (Ex.FreeSymbols(level).Any(symbol => source.Variables.Contains(symbol, StringComparer.Ordinal)))
            throw new ArgumentException("The level value must not depend on the function variables.", nameof(level));
    }

    public MultivariableFunction Source { get; }

    /// <summary>The level kept exactly as given, never reduced to a double.</summary>
    public ExpressionNode Level { get; }

    public ImmutableArray<string> Variables => Source.Variables;
    public MultivariableDomain Domain => Source.Domain;
    public string SourceIdentity => Source.CanonicalText;

    /// <summary>The equation f = c, over the source domain.</summary>
    public ExpressionNode Relation => new BinaryExpression("==", Source.Body, Level);

    public LevelSet WithLevel(ExpressionNode level) => new(Source, level);
    public LevelSet WithSource(MultivariableFunction source) => new(source, Level);

    /// <summary>True when the point lies on the level set, judged numerically and only where the point is in the domain.</summary>
    public bool Contains(IReadOnlyList<double> point, double tolerance = 1e-9)
    {
        var value = Source.EvaluateApproximate(point);
        if (!value.IsDefined || !DoubleFunction.TryCompile(Level, "\u0000", out var level, out _)) return false;
        return Math.Abs(value.Approximate!.Value - level(0)) <= tolerance * Math.Max(1.0, Math.Abs(level(0)));
    }
}

/// <summary>Why a graphing handoff could not be built.</summary>
public sealed record GraphHandoffDiagnostic(string Code, string Message);

/// <summary>The level curve of a two-variable function as an implicit relation for the 2D graph. The variables are renamed to x and y in their declared order.</summary>
public sealed record LevelCurveHandoff(bool IsSupported, ImplicitRelationPlotObject? Relation, ImmutableArray<string> VariableMap, string SourceIdentity, GraphHandoffDiagnostic? Diagnostic = null);

/// <summary>The level surface of a three-variable function as a 3D implicit surface. The variables are renamed to x, y and z in their declared order.</summary>
public sealed record LevelSurfaceHandoff(bool IsSupported, Graph3DImplicitSurface? Surface, ImmutableArray<string> VariableMap, string SourceIdentity, long Revision, GraphHandoffDiagnostic? Diagnostic = null);

public static class LevelSetBridge
{
    internal static readonly string[] AxisNames = ["x", "y", "z"];

    /// <summary>Level curves go to the implicit-relation interface of the 2D graph; no contour renderer lives here.</summary>
    public static LevelCurveHandoff ToLevelCurve(LevelSet level, double halfWidth = 10, string? id = null)
    {
        if (level.Variables.Length != 2)
            return new(false, null, level.Variables, level.SourceIdentity, new("level-curve-needs-two-variables", "A level curve needs a function of exactly two variables."));
        var renamed = Rename(level.Source.Body, level.Variables, 2, out var shifted);
        var relation = new BinaryExpression("==", renamed, ShiftLevel(level.Level));
        var domain = new GraphDomainInterval(-halfWidth, halfWidth);
        var plot = new ImplicitRelationPlotObject(id ?? "level:" + level.SourceIdentity, ExpressionSourceSerializer.Serialize(relation), domain, domain);
        return new(true, plot.Validate(), [.. AxisNames.Take(2)], level.SourceIdentity, shifted ? new("variables-renamed", "The variables were renamed to x and y in their declared order.") : null);
    }

    /// <summary>Level surfaces go to the isosurface interface of the 3D graph, carrying the source identity and a revision so edits invalidate the link.</summary>
    public static LevelSurfaceHandoff ToLevelSurface(LevelSet level, double halfWidth = 5, string? id = null, long revision = 0)
    {
        if (level.Variables.Length != 3)
            return new(false, null, level.Variables, level.SourceIdentity, revision, new("level-surface-needs-three-variables", "A level surface needs a function of exactly three variables."));
        var renamed = Rename(level.Source.Body, level.Variables, 3, out var shifted);
        var identity = id ?? "level:" + level.SourceIdentity;
        var interval = Graph3DDomainInterval.FromDoubles(-halfWidth, halfWidth);
        var surface = new Graph3DImplicitSurface(identity, ExpressionSourceSerializer.Serialize(renamed), new(interval, interval, interval),
            new(ExpressionSourceSerializer.Serialize(level.Level), LevelValue(level.Level), level.Level is LiteralExpression or UnaryExpression ? Numerics.Exactness.Exact : Numerics.Exactness.Approximate),
            Dependencies: new HashSet<string> { level.SourceIdentity }, Revision: revision);
        return new(true, surface.Validate(), [.. AxisNames], level.SourceIdentity, revision, shifted ? new("variables-renamed", "The variables were renamed to x, y and z in their declared order.") : null);
    }

    private static ExpressionNode ShiftLevel(ExpressionNode level) => level;

    private static double LevelValue(ExpressionNode level)
        => DoubleFunction.TryCompile(level, "\u0000", out var f, out _) ? f(0) : 0;

    internal static ExpressionNode Rename(ExpressionNode body, ImmutableArray<string> variables, int count, out bool renamed)
    {
        renamed = false;
        var current = body;
        var temporaries = new string[count];
        for (var i = 0; i < count; i++)
        {
            temporaries[i] = "zz_tmp" + i;
            current = Ex.Substitute(current, variables[i], Ex.Sym(temporaries[i]));
            renamed |= variables[i] != AxisNames[i];
        }
        for (var i = 0; i < count; i++) current = Ex.Substitute(current, temporaries[i], Ex.Sym(AxisNames[i]));
        return current;
    }
}
