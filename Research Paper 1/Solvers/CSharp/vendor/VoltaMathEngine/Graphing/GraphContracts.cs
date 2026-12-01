using VoltaMathEngine.Calculus;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

public enum CartesianOrientation { YFromX, XFromY }
public enum GraphInteractionMode { Neutral, Pan, ZoomBox, Trace, PointInspection, RegionSelection, AnalysisPlacement }
public enum GraphDiagnosticKind { UnsupportedValue, EvaluationFailure, DomainExhausted, BudgetExhausted, InsufficientConfidence, StaleResult }
public enum GraphLayerKind { Grid, Axes, Plots, Data, Analysis, Trace, Annotations, Interaction }

public sealed record GraphDiagnostic(GraphDiagnosticKind Kind, string Code, string Message, double? Parameter = null);
public sealed record GraphSample(double Parameter, GraphCoordinate? Coordinate, GraphDiagnostic? Diagnostic = null);
public sealed record GraphPolyline(IReadOnlyList<GraphCoordinate> Points, IReadOnlyList<GraphDiagnostic> Diagnostics, IReadOnlyList<IReadOnlyList<GraphCoordinate>>? Segments = null)
{
    public bool IsEmpty => Points.Count == 0;
    public IReadOnlyList<IReadOnlyList<GraphCoordinate>> ContinuousSegments => Segments ?? (Points.Count == 0 ? [] : [Points]);
}
public sealed record GraphPresentationMetadata(string? Label = null, bool IsVisible = true, int ZIndex = 0, string? ColorToken = null, string? LinePattern = null, double Thickness = 1, string? MarkerMode = null, double Opacity = 1, bool IsLabelVisible = true, string? ColorHex = null, IReadOnlyList<string>? BranchColorHexes = null)
{
    public GraphPresentationMetadata Validate() { if (BranchColorHexes?.Any(static hex => !System.Text.RegularExpressions.Regex.IsMatch(hex ?? "", "^#[0-9A-Fa-f]{6}$", System.Text.RegularExpressions.RegexOptions.CultureInvariant)) == true || !double.IsFinite(Thickness) || Thickness <= 0 || Thickness > 32 || !double.IsFinite(Opacity) || Opacity is < 0 or > 1 || ColorHex is not null && !System.Text.RegularExpressions.Regex.IsMatch(ColorHex, "^#[0-9A-Fa-f]{6}$", System.Text.RegularExpressions.RegexOptions.CultureInvariant)) throw new ArgumentException("Graph presentation metadata is invalid."); return this; }
}
public sealed record GraphFamilyBinding(string FamilyId, string ParameterName, double Value);
public sealed record GraphDomainInterval(double Minimum, double Maximum, bool IncludeMinimum = true, bool IncludeMaximum = true)
{
    public GraphDomainInterval Validate()
    {
        if (!double.IsFinite(Minimum) || !double.IsFinite(Maximum) || Minimum > Maximum) throw new ArgumentException("Domain interval is invalid.");
        return this;
    }
    public bool Contains(double value) => value >= Minimum && value <= Maximum && (IncludeMinimum || value != Minimum) && (IncludeMaximum || value != Maximum);
}
public sealed record GraphDomainSet(IReadOnlyList<GraphDomainInterval> Intervals)
{
    public GraphDomainSet Validate() { if (Intervals is null || Intervals.Count == 0) throw new ArgumentException("A domain set requires at least one interval."); foreach (var interval in Intervals) interval.Validate(); return this; }
    public bool Contains(double value) => Validate().Intervals.Any(interval => interval.Contains(value));
}

public interface IGraphExpressionService
{
    GraphExpressionResult Prepare(string source, string independentVariable, EvaluationContext context, SymbolTable? symbols = null);
    GraphSample Evaluate(GraphExpressionResult expression, double parameter, CancellationToken cancellationToken = default);
}

public sealed record GraphExpressionResult(
    string Source,
    string IndependentVariable,
    ExpressionNode? Expression,
    EvaluationContext Context,
    IReadOnlySet<string> Dependencies,
    string? Diagnostic,
    SymbolTable? Symbols = null)
{
    public bool IsSuccess => Expression is not null && Diagnostic is null;
}

public sealed class ApplicationGraphExpressionService : IGraphExpressionService
{
    private readonly IMathApplicationService _application;
    public ApplicationGraphExpressionService(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));

    public GraphExpressionResult Prepare(string source, string independentVariable, EvaluationContext context, SymbolTable? symbols = null)
    {
        if (string.IsNullOrWhiteSpace(source)) return new(source ?? string.Empty, independentVariable, null, context.Validate(), new HashSet<string>(), "An expression is required.");
        var dependentVariable = independentVariable.Equals("x", StringComparison.OrdinalIgnoreCase) ? "y" : "x";
        var graphSource = NormalizeFunctionForm(source, dependentVariable);
        // The variable being plotted against is not a function: "x(5)" is 5x.
        if (independentVariable.Length == 1 && char.IsLetter(independentVariable[0]))
            graphSource = System.Text.RegularExpressions.Regex.Replace(graphSource, @"(?<![A-Za-z0-9_'])" + System.Text.RegularExpressions.Regex.Escape(independentVariable) + @"\s*\(", independentVariable + "*(");
        var result = _application.Evaluate(graphSource, context.Validate(), symbols);
        if (!result.Parse.IsSuccess || result.Parse.Expression is null) return new(source, independentVariable, null, context, new HashSet<string>(), result.Parse.Diagnostic ?? "Expression could not be parsed.");
        var parsedExpression = result.Parse.Expression;
        var expression = parsedExpression;
        if (expression is BinaryExpression { Operator: "=" or "==", Left: SymbolExpression left } assignment && left.Name.Equals(dependentVariable, StringComparison.OrdinalIgnoreCase))
            expression = assignment.Right;
        else if (expression is BinaryExpression { Operator: "=" or "==", Right: SymbolExpression right } reverseAssignment && right.Name.Equals(dependentVariable, StringComparison.OrdinalIgnoreCase))
            expression = reverseAssignment.Left;
        else if (expression is BinaryExpression { Operator: "=" or "==" } equation && TrySolveLinearEquation(equation, dependentVariable, out var solved))
            expression = solved;
        if (CalculusCommands.IsCalculusObject(expression) && CalculusGraphForm(result.Symbolic) is { } calculusForm)
            expression = calculusForm;
        if (expression.TraversePreOrder().OfType<BinaryExpression>().Any(binary => binary.Operator is "=" or "=="))
            return new(source, independentVariable, null, context, new HashSet<string>(), "The graph expression did not produce drawable geometry.", symbols);
        if (parsedExpression is BinaryExpression { Operator: "=" or "==" } && expression.TraversePreOrder().OfType<SymbolExpression>().Any(symbol => symbol.Name.Equals(dependentVariable, StringComparison.OrdinalIgnoreCase)))
            return new(source, independentVariable, null, context, new HashSet<string>(), "The graph expression did not produce drawable geometry.", symbols);
        var dependencies = expression.TraversePreOrder().OfType<SymbolExpression>()
            .Concat(parsedExpression.TraversePreOrder().OfType<SymbolExpression>())
            .Select(symbol => symbol.Name).Where(name => !name.Equals(independentVariable, StringComparison.OrdinalIgnoreCase) && !SymbolTable.BuiltInNames.Contains(name))
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        foreach (var function in parsedExpression.TraversePreOrder().OfType<FunctionExpression>())
            if (!SymbolTable.BuiltInNames.Contains(function.Name)) dependencies.Add(function.Name);
        if (symbols is not null)
            foreach (var dependency in dependencies.ToArray()) AddSymbolDependencies(dependency, symbols, dependencies, new HashSet<string>(StringComparer.OrdinalIgnoreCase));
        return new(source, independentVariable, expression, context, dependencies, null, symbols);
    }

    /// <summary>The closed form a calculus object graphs as: its derivative, its antiderivative with the constant of integration taken as zero, or its value.</summary>
    private static ExpressionNode? CalculusGraphForm(SymbolicResult? symbolic)
    {
        if (symbolic is not { Status: SymbolicResultStatus.Evaluated or SymbolicResultStatus.Conditional, Expression: { } closed }) return null;
        if (closed is BinaryExpression { Operator: "+", Right: SymbolExpression { Name: "C" } } withConstant) closed = withConstant.Left;
        return HasNoCalculusObject(closed) ? closed : null;
    }

    private static bool HasNoCalculusObject(ExpressionNode node) => !node.TraversePreOrder().Any(CalculusCommands.IsCalculusObject);

    private static void AddSymbolDependencies(string name, SymbolTable symbols, ISet<string> dependencies, ISet<string> visiting)
    {
        if (!visiting.Add(name) || !symbols.TryResolve(name, out var entry) || entry is null) return;
        foreach (var dependency in entry.Dependencies.Where(candidate => !SymbolTable.BuiltInNames.Contains(candidate)))
        {
            dependencies.Add(dependency);
            AddSymbolDependencies(dependency, symbols, dependencies, visiting);
        }
        visiting.Remove(name);
    }

    private static string NormalizeFunctionForm(string source, string independentVariable)
    {
        var trimmed = source.Trim();
        var equals = trimmed.IndexOf('=');
        if (equals > 0 && (equals + 1 >= trimmed.Length || trimmed[equals + 1] != '=') && trimmed[..equals].Trim().Equals(independentVariable, StringComparison.OrdinalIgnoreCase))
            return trimmed[(equals + 1)..].Trim();
        return source;
    }

    private sealed record LinearForm(ExpressionNode? Coefficient, ExpressionNode Constant);

    private static bool TrySolveLinearEquation(BinaryExpression equation, string variable, out ExpressionNode expression)
    {
        expression = null!;
        if (!TryBuildLinearForm(equation.Left, variable, out var left) || !TryBuildLinearForm(equation.Right, variable, out var right) || left.Coefficient is null && right.Coefficient is null)
            return false;
        var coefficient = Subtract(left.Coefficient ?? LiteralExpression.Integer(0), right.Coefficient ?? LiteralExpression.Integer(0));
        if (coefficient is null) return false;
        expression = new BinaryExpression("/", Subtract(right.Constant, left.Constant)!, coefficient);
        return true;
    }

    private static bool TryBuildLinearForm(ExpressionNode node, string variable, out LinearForm form)
    {
        if (node is SymbolExpression symbol && symbol.Name.Equals(variable, StringComparison.OrdinalIgnoreCase))
        {
            form = new(LiteralExpression.Integer(1), LiteralExpression.Integer(0));
            return true;
        }
        if (node is UnaryExpression unary && unary.Operator is "+" or "-" && TryBuildLinearForm(unary.Operand, variable, out var unaryForm))
        {
            form = unary.Operator == "+" ? unaryForm : new(Negate(unaryForm.Coefficient), Negate(unaryForm.Constant)!);
            return true;
        }
        if (node is BinaryExpression binary)
        {
            if (binary.Operator is "+" or "-" && TryBuildLinearForm(binary.Left, variable, out var left) && TryBuildLinearForm(binary.Right, variable, out var right))
            {
                form = binary.Operator == "+"
                    ? new(Add(left.Coefficient, right.Coefficient), Add(left.Constant, right.Constant)!)
                    : new(Subtract(left.Coefficient, right.Coefficient), Subtract(left.Constant, right.Constant)!);
                return true;
            }
            if (binary.Operator is "*" or "/" && TryBuildLinearForm(binary.Left, variable, out var productLeft) && TryBuildLinearForm(binary.Right, variable, out var productRight))
            {
                var leftHasVariable = productLeft.Coefficient is not null;
                var rightHasVariable = productRight.Coefficient is not null;
                if (binary.Operator == "*" && leftHasVariable && rightHasVariable) { form = null!; return false; }
                if (binary.Operator == "*")
                {
                    form = leftHasVariable
                        ? new(Multiply(productLeft.Coefficient, productRight.Constant), Multiply(productLeft.Constant, productRight.Constant)!)
                        : rightHasVariable
                            ? new(Multiply(productRight.Coefficient, productLeft.Constant), Multiply(productRight.Constant, productLeft.Constant)!)
                            : new(null, Multiply(productLeft.Constant, productRight.Constant)!);
                    return true;
                }
                if (rightHasVariable) { form = null!; return false; }
                form = new(Divide(productLeft.Coefficient, productRight.Constant), Divide(productLeft.Constant, productRight.Constant)!);
                return true;
            }
        }
        if (node is not null && node.TraversePreOrder().OfType<SymbolExpression>().Any(symbol => symbol.Name.Equals(variable, StringComparison.OrdinalIgnoreCase)))
        {
            form = null!;
            return false;
        }
        form = new(null, node!);
        return true;
    }

    private static ExpressionNode? Add(ExpressionNode? left, ExpressionNode? right) => left is null ? right : right is null ? left : new BinaryExpression("+", left, right);
    private static ExpressionNode? Subtract(ExpressionNode? left, ExpressionNode? right) => left is null ? Negate(right) : right is null ? left : new BinaryExpression("-", left, right);
    private static ExpressionNode? Multiply(ExpressionNode? left, ExpressionNode? right) => left is null || right is null ? null : new BinaryExpression("*", left, right);
    private static ExpressionNode? Divide(ExpressionNode? left, ExpressionNode? right) => left is null ? null : right is null ? null : new BinaryExpression("/", left, right);
    private static ExpressionNode? Negate(ExpressionNode? value) => value is null ? null : new UnaryExpression("-", value);

    public GraphSample Evaluate(GraphExpressionResult expression, double parameter, CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();
        if (!expression.IsSuccess || !double.IsFinite(parameter)) return new(parameter, null, new(GraphDiagnosticKind.EvaluationFailure, "graph.expression-invalid", expression.Diagnostic ?? "Expression is invalid.", parameter));
        var substitution = SubstitutionService.Apply(
            expression.Expression!,
            [new KeyValuePair<string, ExpressionNode>(expression.IndependentVariable, new NumericValueExpression(NumericValue.Approximate(parameter)))],
            SubstitutionMode.Simultaneous);
        if (!substitution.IsSuccess || substitution.Expression is null)
            return new(parameter, null, new(GraphDiagnosticKind.EvaluationFailure, "graph.substitution-failed", substitution.Diagnostic ?? "The graph parameter could not be applied.", parameter));
        var result = _application.Evaluate(ExpressionSourceSerializer.Serialize(substitution.Expression), expression.Context, expression.Symbols);
        if (result.Evaluation?.IsSuccess != true || result.Evaluation.Value!.Kind == NumericKind.Complex)
            return new(parameter, null, new(result.Evaluation?.FailureKind is null ? GraphDiagnosticKind.UnsupportedValue : GraphDiagnosticKind.EvaluationFailure,
                "graph.evaluation-failed", result.Evaluation?.Diagnostic ?? "The expression did not produce a real value.", parameter));
        var value = result.Evaluation.Value.ToDouble();
        return double.IsFinite(value)
            ? new(parameter, expression.IndependentVariable.Equals("x", StringComparison.OrdinalIgnoreCase) ? new(parameter, value) : new(value, parameter))
            : new(parameter, null, new(GraphDiagnosticKind.EvaluationFailure, "graph.non-finite", "The expression produced a non-finite value.", parameter));
    }
}

public sealed record CartesianPlotObject(
    string Id,
    string Source,
    CartesianOrientation Orientation = CartesianOrientation.YFromX,
    GraphDomainInterval? Domain = null,
    EvaluationContext? Context = null,
    GraphPresentationMetadata? Presentation = null,
    GraphFamilyBinding? FamilyBinding = null,
    GraphDomainSet? DomainSet = null)
{
    public string IndependentVariable => Orientation == CartesianOrientation.YFromX ? "x" : "y";
    public CartesianPlotObject Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("Plot identity is required.", nameof(Id));
        if (string.IsNullOrWhiteSpace(Source)) throw new ArgumentException("Plot expression is required.", nameof(Source));
        Domain?.Validate(); DomainSet?.Validate(); Presentation?.Validate(); if (Domain is not null && DomainSet is not null) throw new ArgumentException("A Cartesian plot cannot specify both a single domain and a domain set."); return this;
    }
}

public sealed record GraphLayer(GraphLayerKind Kind, bool IsVisible, int ZIndex, IReadOnlyList<object> Items, long Revision);
public sealed record GraphRenderState(IReadOnlyList<GraphLayer> Layers, IReadOnlyList<GraphDiagnostic> Diagnostics, long ViewportRevision)
{
    public static GraphRenderState Empty => new([], [], 0);
}

public sealed class GraphInteractionState
{
    public GraphInteractionMode Mode { get; private set; }
    public GraphCoordinate? Anchor { get; private set; }
    public void Begin(GraphInteractionMode mode, GraphCoordinate? anchor = null) { if (!Enum.IsDefined(mode)) throw new ArgumentOutOfRangeException(nameof(mode)); Mode = mode; Anchor = anchor; }
    public void Cancel() { Mode = GraphInteractionMode.Neutral; Anchor = null; }
    public void OnFocusLost() => Cancel();
}
