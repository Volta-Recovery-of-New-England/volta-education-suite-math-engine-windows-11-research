using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>A map from n variables to m exact component expressions. Row order is the component order and column order is the variable order.</summary>
public sealed record VectorFunction
{
    public VectorFunction(ImmutableArray<string> variables, ImmutableArray<ExpressionNode> components, string? name = null)
    {
        if (variables.IsDefaultOrEmpty) throw new ArgumentException("A vector function needs at least one variable.", nameof(variables));
        if (components.IsDefaultOrEmpty) throw new ArgumentException("A vector function needs at least one component.", nameof(components));
        if (variables.Distinct(StringComparer.Ordinal).Count() != variables.Length) throw new ArgumentException("Variable names must be distinct.", nameof(variables));
        Variables = variables;
        Components = components;
        Name = name;
    }

    public ImmutableArray<string> Variables { get; }
    public ImmutableArray<ExpressionNode> Components { get; }
    public string? Name { get; }
    public int InputDimension => Variables.Length;
    public int OutputDimension => Components.Length;

    public static VectorFunction Parse(IReadOnlyList<string> components, IReadOnlyList<string> variables)
    {
        var parser = new Parsing.MathExpressionParser();
        var nodes = components.Select(text =>
        {
            var parsed = parser.Parse(text);
            return parsed.IsSuccess && parsed.Expression is not null ? parsed.Expression : throw new ArgumentException("Cannot parse '" + text + "': " + parsed.Diagnostic, nameof(components));
        });
        return new([.. variables], [.. nodes]);
    }

    public MultivariableFunction Component(int index) => new(Variables, Components[index]);

    public double[]? EvaluateApproximate(IReadOnlyList<double> point)
    {
        if (point.Count != InputDimension) return null;
        var values = new double[OutputDimension];
        for (var i = 0; i < values.Length; i++)
        {
            if (!DoubleFunction.TryCompileN(Components[i], Variables, out var f)) return null;
            values[i] = f([.. point]);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }

    /// <summary>The domain shared by every component: a point is inside only when it is inside each component's domain.</summary>
    public DomainMembership Contains(IReadOnlyList<double> point)
    {
        var result = DomainMembership.Inside;
        for (var i = 0; i < OutputDimension; i++)
        {
            var membership = Component(i).Domain.Contains(point);
            if (membership == DomainMembership.Outside) return DomainMembership.Outside;
            if (membership == DomainMembership.Unknown) result = DomainMembership.Unknown;
        }
        return result;
    }

    /// <summary>Substitutes each inner component for the matching variable of this map, giving the composition as a map of the inner variables.</summary>
    public VectorFunction ComposeWith(VectorFunction inner)
    {
        if (inner.OutputDimension != InputDimension) throw new ArgumentException("The inner map must have as many components as this map has variables.", nameof(inner));
        var temporaries = Variables.Select(static (_, i) => "zz_tmp" + i).ToArray();
        var composed = Components.Select(component =>
        {
            var current = component;
            for (var i = 0; i < Variables.Length; i++) current = Ex.Substitute(current, Variables[i], Ex.Sym(temporaries[i]));
            for (var i = 0; i < Variables.Length; i++) current = Ex.Substitute(current, temporaries[i], inner.Components[i]);
            return Ex.SimplifyKeeping(current, []);
        });
        return new(inner.Variables, [.. composed]);
    }
}

public sealed record JacobianResult(CalculusStatus Status, VectorFunction Source, ExpressionMatrix? Matrix, ImmutableArray<DomainCondition> Conditions, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Matrix is not null;
}

public sealed record JacobianAtPoint(DifferentiabilityStatus Differentiability, JacobianResult Jacobian, ImmutableArray<ExpressionNode> Point,
    ExpressionMatrix? Exact, double[][]? Approximate, string? Diagnostic = null);

public sealed record MatrixDeterminant(CalculusStatus Status, ExpressionNode? Value, string ProviderId, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Value is not null;
}

public sealed record HessianResult(CalculusStatus Status, MultivariableFunction Source, ExpressionMatrix? Matrix, bool SymmetryEstablished, ImmutableArray<DomainCondition> Conditions, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Matrix is not null;
}

public sealed record HessianAtPoint(DifferentiabilityStatus Differentiability, HessianResult Hessian, ImmutableArray<ExpressionNode> Point,
    ExpressionMatrix? Exact, double[][]? Approximate, bool SymmetricAtPoint, string? Diagnostic = null);

/// <summary>The best linear approximation of a map at a point: the derivative matrix applied to a displacement.</summary>
public sealed record TotalDerivativeMap(VectorFunction Source, ImmutableArray<ExpressionNode> Point, JacobianAtPoint Derivative)
{
    public bool IsDefined => Derivative.Approximate is not null;

    /// <summary>Applies the derivative matrix to a displacement h, giving one dot product per row.</summary>
    public double[]? Apply(IReadOnlyList<double> displacement)
    {
        if (Derivative.Approximate is not { } rows || displacement.Count != Source.InputDimension) return null;
        return [.. rows.Select(row => row.Zip(displacement, static (a, b) => a * b).Sum())];
    }

    /// <summary>f(p) + Df(p) h, an approximation whose gap from f(p + h) is reported by <see cref="ErrorAt"/>.</summary>
    public double[]? LinearApproximation(IReadOnlyList<double> displacement)
    {
        var baseValue = Source.EvaluateApproximate(PointDoubles());
        var step = Apply(displacement);
        return baseValue is null || step is null ? null : [.. baseValue.Zip(step, static (a, b) => a + b)];
    }

    public double? ErrorAt(IReadOnlyList<double> displacement)
    {
        var approximation = LinearApproximation(displacement);
        var actual = Source.EvaluateApproximate([.. PointDoubles().Zip(displacement, static (a, b) => a + b)]);
        if (approximation is null || actual is null) return null;
        return Math.Sqrt(approximation.Zip(actual, static (a, b) => (a - b) * (a - b)).Sum());
    }

    private double[] PointDoubles() => [.. Point.Select(static p => DoubleFunction.TryCompile(p, "\u0000", out var f, out _) ? f(0) : double.NaN)];
}

public sealed record ChainRuleResult(CalculusStatus Status, JacobianResult? Outer, JacobianResult? Inner, ExpressionMatrix? Product, ExpressionMatrix? Direct,
    bool? Agrees, string? Diagnostic = null);

public enum LocalInvertibility { LocallyInvertible, NotEstablished, ProviderUnavailable, NotSquare, OutsideDomain }

public sealed record InverseFunctionLocalTest(LocalInvertibility Status, TheoremApplication Theorem, MatrixDeterminant? Determinant, string? Diagnostic = null);

public sealed record ImplicitFunctionLocalTest(LocalInvertibility Status, TheoremApplication Theorem, MatrixDeterminant? DependentBlockDeterminant, string? Diagnostic = null);

/// <summary>
/// Builds Jacobians, Hessians and the derived linear maps. Differentiation uses the single-variable engine; determinants, products and
/// eigenvalues go through the matrix provider and are refused while none is registered.
/// </summary>
public sealed class JacobianOperator(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly PartialDerivatives _partials = new(options);

    // ---- Jacobian ----

    public JacobianResult Jacobian(VectorFunction function)
    {
        ArgumentNullException.ThrowIfNull(function);
        var rows = new List<ImmutableArray<ExpressionNode>>();
        var conditions = new List<DomainCondition>();
        for (var i = 0; i < function.OutputDimension; i++)
        {
            var entries = new List<ExpressionNode>();
            for (var j = 0; j < function.InputDimension; j++)
            {
                var partial = _partials.First(function.Component(i), function.Variables[j]);
                if (!partial.IsExact)
                    return new(partial.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : partial.Status, function, null, [], partial.Diagnostic ?? "A partial derivative was not computed.");
                entries.Add(partial.Expression!);
                foreach (var condition in partial.Conditions)
                    if (!conditions.Any(c => c.Relation == condition.Relation && c.Subject.Equals(condition.Subject))) conditions.Add(condition);
            }
            rows.Add([.. entries]);
        }
        return new(CalculusStatus.Exact, function, new([.. rows]), [.. conditions]);
    }

    public JacobianAtPoint AtPoint(VectorFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var jacobian = Jacobian(function);
        var pointArray = point.ToImmutableArray();
        if (point.Count != function.InputDimension)
            return new(DifferentiabilityStatus.NotEstablished, jacobian, pointArray, null, null, "The point has the wrong number of coordinates.");
        var numeric = ToDoubles(point);
        if (numeric is null) return new(DifferentiabilityStatus.NotEstablished, jacobian, pointArray, null, null, "The point is not a numeric constant.");
        if (function.Contains(numeric) == DomainMembership.Outside)
            return new(DifferentiabilityStatus.OutsideDomain, jacobian, pointArray, null, null, "The point lies outside the domain.");
        if (!jacobian.IsExact) return new(DifferentiabilityStatus.NotEstablished, jacobian, pointArray, null, null, jacobian.Diagnostic);

        var approximate = new double[function.OutputDimension][];
        for (var i = 0; i < approximate.Length; i++)
        {
            approximate[i] = new double[function.InputDimension];
            for (var j = 0; j < function.InputDimension; j++)
            {
                if (!DoubleFunction.TryCompileN(jacobian.Matrix![i, j], function.Variables, out var entry) || !double.IsFinite(approximate[i][j] = entry([.. numeric])))
                    return new(DifferentiabilityStatus.NotEstablished, jacobian, pointArray, null, null, "A partial derivative is not defined at this point.");
            }
        }

        var exact = jacobian.Matrix!.Map(entry =>
        {
            var current = entry;
            for (var k = 0; k < function.Variables.Length; k++) current = Ex.Substitute(current, function.Variables[k], point[k]);
            return Ex.SimplifyKeeping(current, []);
        });
        var interior = Enumerable.Range(0, function.OutputDimension).All(i => StrictlyInterior(function.Component(i).Domain, numeric));
        return new(interior ? DifferentiabilityStatus.ContinuouslyDifferentiable : DifferentiabilityStatus.NotEstablished, jacobian, pointArray, exact, approximate,
            interior ? null : "The point is on the boundary of a component domain or a domain is not fully described, so differentiability is not established.");
    }

    // ---- determinant ----

    /// <summary>The determinant of a square Jacobian. A one by one determinant is its single entry; larger sizes are the matrix provider's work.</summary>
    public MatrixDeterminant Determinant(JacobianResult jacobian)
    {
        if (!jacobian.IsExact) return new(CalculusStatus.Unevaluated, null, _options.Matrix.ProviderId, jacobian.Diagnostic ?? "The Jacobian was not computed.");
        return DeterminantOf(jacobian.Matrix!);
    }

    public MatrixDeterminant DeterminantAtPoint(JacobianAtPoint jacobian)
    {
        if (jacobian.Exact is null) return new(CalculusStatus.Unevaluated, null, _options.Matrix.ProviderId, jacobian.Diagnostic ?? "The Jacobian is not defined at the point.");
        return DeterminantOf(jacobian.Exact);
    }

    private MatrixDeterminant DeterminantOf(ExpressionMatrix matrix)
    {
        var id = _options.Matrix.ProviderId;
        if (!matrix.IsSquare) return new(CalculusStatus.Unsupported, null, id, "The determinant is defined only for a square matrix.");
        if (matrix.RowCount == 1) return new(CalculusStatus.Exact, Ex.SimplifyKeeping(matrix[0, 0], []), id);
        var outcome = _options.Matrix.Determinant(matrix);
        if (!outcome.Available) return new(CalculusStatus.ProviderUnavailable, null, id, outcome.Diagnostic);
        return outcome.Value is null
            ? new(CalculusStatus.Unevaluated, null, id, outcome.Diagnostic ?? "The provider did not return a determinant.")
            : new(CalculusStatus.Exact, Ex.SimplifyKeeping(outcome.Value, []), id);
    }

    // ---- Hessian ----

    public HessianResult Hessian(MultivariableFunction function)
    {
        ArgumentNullException.ThrowIfNull(function);
        var n = function.Arity;
        var rows = new List<ImmutableArray<ExpressionNode>>();
        var conditions = new List<DomainCondition>();
        for (var i = 0; i < n; i++)
        {
            var entries = new List<ExpressionNode>();
            for (var j = 0; j < n; j++)
            {
                var partial = _partials.Mixed(function, function.Variables[i], function.Variables[j]);
                if (!partial.IsExact)
                    return new(partial.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : partial.Status, function, null, false, [], partial.Diagnostic ?? "A second partial was not computed.");
                entries.Add(partial.Expression!);
                foreach (var condition in partial.Conditions)
                    if (!conditions.Any(c => c.Relation == condition.Relation && c.Subject.Equals(condition.Subject))) conditions.Add(condition);
            }
            rows.Add([.. entries]);
        }
        var matrix = new ExpressionMatrix([.. rows]);
        var symmetric = true;
        for (var i = 0; i < n && symmetric; i++)
            for (var j = i + 1; j < n; j++)
                if (!Ex.IsZero(Ex.SimplifyKeeping(Ex.Sub(matrix[i, j], matrix[j, i]), []))) { symmetric = false; break; }
        return new(CalculusStatus.Exact, function, matrix, symmetric, [.. conditions]);
    }

    public HessianAtPoint HessianAt(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var hessian = Hessian(function);
        var pointArray = point.ToImmutableArray();
        if (point.Count != function.Arity) return new(DifferentiabilityStatus.NotEstablished, hessian, pointArray, null, null, false, "The point has the wrong number of coordinates.");
        var numeric = ToDoubles(point);
        if (numeric is null) return new(DifferentiabilityStatus.NotEstablished, hessian, pointArray, null, null, false, "The point is not a numeric constant.");
        if (function.Domain.Contains(numeric) == DomainMembership.Outside)
            return new(DifferentiabilityStatus.OutsideDomain, hessian, pointArray, null, null, false, "The point lies outside the domain.");
        if (!hessian.IsExact) return new(DifferentiabilityStatus.NotEstablished, hessian, pointArray, null, null, false, hessian.Diagnostic);

        var n = function.Arity;
        var approximate = new double[n][];
        for (var i = 0; i < n; i++)
        {
            approximate[i] = new double[n];
            for (var j = 0; j < n; j++)
                if (!DoubleFunction.TryCompileN(hessian.Matrix![i, j], function.Variables, out var entry) || !double.IsFinite(approximate[i][j] = entry([.. numeric])))
                    return new(DifferentiabilityStatus.NotEstablished, hessian, pointArray, null, null, false, "A second partial derivative is not defined at this point.");
        }
        var symmetricAtPoint = Enumerable.Range(0, n).All(i => Enumerable.Range(0, n).All(j => Math.Abs(approximate[i][j] - approximate[j][i]) <= 1e-9 * Math.Max(1.0, Math.Abs(approximate[i][j]))));
        var exact = hessian.Matrix!.Map(entry =>
        {
            var current = entry;
            for (var k = 0; k < function.Variables.Length; k++) current = Ex.Substitute(current, function.Variables[k], point[k]);
            return Ex.SimplifyKeeping(current, []);
        });
        var interior = StrictlyInterior(function.Domain, numeric);
        return new(interior ? DifferentiabilityStatus.ContinuouslyDifferentiable : DifferentiabilityStatus.NotEstablished, hessian, pointArray, exact, approximate, symmetricAtPoint,
            interior ? null : "The point is on the boundary of the domain or the domain is not fully described, so the second derivatives are not established.");
    }

    // ---- total derivative and chain rule ----

    public TotalDerivativeMap TotalDerivative(VectorFunction function, IReadOnlyList<ExpressionNode> point)
        => new(function, [.. point], AtPoint(function, point));

    /// <summary>
    /// The chain rule for the composite outer(inner(x)). The product J_outer(inner(x)) J_inner(x) uses the matrix provider; the Jacobian of the
    /// substituted composition is computed independently and compared, so a provider error cannot pass unnoticed.
    /// </summary>
    public ChainRuleResult ChainRule(VectorFunction outer, VectorFunction inner)
    {
        if (inner.OutputDimension != outer.InputDimension)
            return new(CalculusStatus.Unsupported, null, null, null, null, null, "The inner map must have as many components as the outer map has variables.");
        var outerJacobian = Jacobian(outer);
        var innerJacobian = Jacobian(inner);
        if (!outerJacobian.IsExact || !innerJacobian.IsExact)
            return new(CalculusStatus.Unevaluated, outerJacobian, innerJacobian, null, null, null, outerJacobian.Diagnostic ?? innerJacobian.Diagnostic);

        var substituted = outerJacobian.Matrix!.Map(entry =>
        {
            var temporaries = outer.Variables.Select(static (_, i) => "zz_tmp" + i).ToArray();
            var current = entry;
            for (var i = 0; i < outer.Variables.Length; i++) current = Ex.Substitute(current, outer.Variables[i], Ex.Sym(temporaries[i]));
            for (var i = 0; i < outer.Variables.Length; i++) current = Ex.Substitute(current, temporaries[i], inner.Components[i]);
            return current;
        });
        var product = _options.Matrix.Multiply(substituted, innerJacobian.Matrix!);
        var direct = Jacobian(outer.ComposeWith(inner));
        if (!product.Available)
            return new(CalculusStatus.ProviderUnavailable, outerJacobian, innerJacobian, null, direct.Matrix, null, product.Diagnostic);
        if (product.Value is null)
            return new(CalculusStatus.Unevaluated, outerJacobian, innerJacobian, null, direct.Matrix, null, product.Diagnostic);
        if (!direct.IsExact)
            return new(CalculusStatus.Exact, outerJacobian, innerJacobian, product.Value, null, null, "The composition could not be differentiated directly, so the product is unchecked.");

        var agrees = MatricesAgree(product.Value, direct.Matrix!, inner.Variables);
        return new(CalculusStatus.Exact, outerJacobian, innerJacobian, product.Value, direct.Matrix, agrees,
            agrees ? null : "The product and the directly differentiated composition disagree.");
    }

    private static bool MatricesAgree(ExpressionMatrix a, ExpressionMatrix b, ImmutableArray<string> variables)
    {
        if (a.RowCount != b.RowCount || a.ColumnCount != b.ColumnCount) return false;
        double[][] samples = [[0.7, -1.3, 1.9, 0.35], [1.1, 0.4, -0.8, 1.6], [-0.5, 2.2, 0.3, -1.1]];
        for (var i = 0; i < a.RowCount; i++)
            for (var j = 0; j < a.ColumnCount; j++)
            {
                if (Ex.IsZero(Ex.SimplifyKeeping(Ex.Sub(a[i, j], b[i, j]), []))) continue;
                if (!DoubleFunction.TryCompileN(a[i, j], variables, out var left) || !DoubleFunction.TryCompileN(b[i, j], variables, out var right)) return false;
                foreach (var sample in samples)
                {
                    var point = new double[variables.Length];
                    for (var k = 0; k < point.Length; k++) point[k] = sample[k % sample.Length];
                    var (x, y) = (left(point), right(point));
                    if (double.IsFinite(x) && double.IsFinite(y) && Math.Abs(x - y) > 1e-8 * Math.Max(1.0, Math.Max(Math.Abs(x), Math.Abs(y)))) return false;
                }
            }
        return true;
    }

    // ---- local inverse and implicit function tests ----

    public InverseFunctionLocalTest InverseLocalTest(VectorFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var theorem = (PrerequisiteStatus continuous, PrerequisiteStatus square, PrerequisiteStatus nonzero, string evidence) => new TheoremApplication("Inverse function theorem",
        [
            new("The map is continuously differentiable near the point", continuous, evidence),
            new("The map has as many components as variables", square, function.OutputDimension + " components, " + function.InputDimension + " variables."),
            new("The Jacobian determinant is nonzero at the point", nonzero, "See the determinant.")
        ]);
        if (function.OutputDimension != function.InputDimension)
            return new(LocalInvertibility.NotSquare, theorem(PrerequisiteStatus.Unknown, PrerequisiteStatus.Disproven, PrerequisiteStatus.Unknown, "Not evaluated."), null, "A local inverse needs equally many components and variables.");
        var at = AtPoint(function, point);
        if (at.Differentiability == DifferentiabilityStatus.OutsideDomain)
            return new(LocalInvertibility.OutsideDomain, theorem(PrerequisiteStatus.Disproven, PrerequisiteStatus.Verified, PrerequisiteStatus.Unknown, "The point is outside the domain."), null, at.Diagnostic);
        var continuous = at.Differentiability == DifferentiabilityStatus.ContinuouslyDifferentiable ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown;
        var determinant = DeterminantAtPoint(at);
        if (determinant.Status == CalculusStatus.ProviderUnavailable)
            return new(LocalInvertibility.ProviderUnavailable, theorem(continuous, PrerequisiteStatus.Verified, PrerequisiteStatus.Unknown, "Smooth elementary components."), determinant, determinant.Diagnostic);
        var nonzero = DeterminantStatus(determinant);
        var application = theorem(continuous, PrerequisiteStatus.Verified, nonzero, "Smooth elementary components inside the domain.");
        return new(application.IsApplicable ? LocalInvertibility.LocallyInvertible : LocalInvertibility.NotEstablished, application, determinant,
            application.IsApplicable ? null : "The prerequisites of the inverse function theorem are not all verified, so no local inverse is claimed.");
    }

    /// <summary>
    /// Tests the implicit function theorem for F(x, y) = 0 near a point: the Jacobian of F with respect to the dependent variables must be
    /// nonsingular there. This does not construct the implicit function.
    /// </summary>
    public ImplicitFunctionLocalTest ImplicitLocalTest(VectorFunction relations, IReadOnlyList<string> dependent, IReadOnlyList<ExpressionNode> point)
    {
        TheoremApplication Theorem(PrerequisiteStatus continuous, PrerequisiteStatus square, PrerequisiteStatus nonzero, string evidence) => new("Implicit function theorem",
        [
            new("The relations are continuously differentiable near the point", continuous, evidence),
            new("There are as many relations as dependent variables", square, relations.OutputDimension + " relations, " + dependent.Count + " dependent variables."),
            new("The Jacobian with respect to the dependent variables is nonsingular at the point", nonzero, "See the determinant.")
        ]);
        if (relations.OutputDimension != dependent.Count || dependent.Any(d => !relations.Variables.Contains(d, StringComparer.Ordinal)))
            return new(LocalInvertibility.NotSquare, Theorem(PrerequisiteStatus.Unknown, PrerequisiteStatus.Disproven, PrerequisiteStatus.Unknown, "Not evaluated."), null,
                "The relations must equal the dependent variables in number, and each dependent variable must be a variable of the relations.");
        var at = AtPoint(relations, point);
        if (at.Exact is null)
            return new(at.Differentiability == DifferentiabilityStatus.OutsideDomain ? LocalInvertibility.OutsideDomain : LocalInvertibility.NotEstablished,
                Theorem(PrerequisiteStatus.Unknown, PrerequisiteStatus.Verified, PrerequisiteStatus.Unknown, at.Diagnostic ?? "The Jacobian is not defined at the point."), null, at.Diagnostic);
        var columns = dependent.Select(d => relations.Variables.IndexOf(d)).ToArray();
        var block = ExpressionMatrix.FromRows(Enumerable.Range(0, at.Exact.RowCount).Select(i => columns.Select(c => at.Exact[i, c])));
        var determinant = DeterminantOf(block);
        if (determinant.Status == CalculusStatus.ProviderUnavailable)
            return new(LocalInvertibility.ProviderUnavailable, Theorem(PrerequisiteStatus.Unknown, PrerequisiteStatus.Verified, PrerequisiteStatus.Unknown, "Smooth elementary components."), determinant, determinant.Diagnostic);
        var continuous = at.Differentiability == DifferentiabilityStatus.ContinuouslyDifferentiable ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown;
        var application = Theorem(continuous, PrerequisiteStatus.Verified, DeterminantStatus(determinant), "Smooth elementary components inside the domain.");
        return new(application.IsApplicable ? LocalInvertibility.LocallyInvertible : LocalInvertibility.NotEstablished, application, determinant,
            application.IsApplicable ? null : "The prerequisites of the implicit function theorem are not all verified, so no local implicit function is claimed.");
    }

    private static PrerequisiteStatus DeterminantStatus(MatrixDeterminant determinant)
    {
        if (!determinant.IsExact) return PrerequisiteStatus.Unknown;
        if (Ex.IsZero(determinant.Value!)) return PrerequisiteStatus.Disproven;
        return DoubleFunction.TryCompile(determinant.Value!, "\u0000", out var f, out _) && double.IsFinite(f(0)) && Math.Abs(f(0)) > 1e-9 && !Ex.IsZero(determinant.Value!)
            ? PrerequisiteStatus.Verified
            : PrerequisiteStatus.Unknown;
    }

    // ---- helpers ----

    internal static double[]? ToDoubles(IReadOnlyList<ExpressionNode> point)
    {
        var values = new double[point.Count];
        for (var i = 0; i < values.Length; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var f, out _)) return null;
            values[i] = f(0);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }

    internal static bool StrictlyInterior(MultivariableDomain domain, double[] point)
    {
        if (!domain.IsFullyResolved || domain.Contains(point) != DomainMembership.Inside) return false;
        const double step = 1e-6;
        for (var i = 0; i < point.Length; i++)
            foreach (var sign in new[] { -1.0, 1.0 })
            {
                var moved = (double[])point.Clone();
                moved[i] += sign * step * Math.Max(1.0, Math.Abs(point[i]));
                if (domain.Contains(moved) != DomainMembership.Inside) return false;
            }
        return true;
    }
}
