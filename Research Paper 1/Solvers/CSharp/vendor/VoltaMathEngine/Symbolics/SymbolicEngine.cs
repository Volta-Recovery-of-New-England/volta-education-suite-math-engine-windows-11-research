using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public sealed class SymbolicEngine
{
    public SymbolicEngine()
    {
        Registry.Register(new("canonicalize", "Deterministic structural canonicalization", (expression, _) => SymbolicResult.Evaluated(Canonicalize(expression), "canonicalize")));
        Registry.Register(new("simplify", "Bounded safe simplification", (expression, context) => Simplify(expression, context)));
        Registry.Register(new("expand", "Bounded algebraic expansion", (expression, context) => ExpressionExpansionService.Expand(expression, context.RewriteBudget)));
        Registry.Register(new("factor-common", "Extract common exact factors", (expression, _) => CommonFactorExtractionService.Extract(Canonicalize(expression))));
        Registry.Register(new("factor", "Dispatch exact polynomial factorization", (expression, _) => PolynomialFactorizationService.Factor(expression)));
        Registry.Register(new("partial-fractions", "Exact univariate partial-fraction decomposition", (expression, _) => PartialFractions(expression)));
        Registry.Register(new("resultant", "Exact polynomial resultant", (expression, _) => PolynomialInvariant(expression, discriminant: false)));
        Registry.Register(new("discriminant", "Exact polynomial discriminant", (expression, _) => PolynomialInvariant(expression, discriminant: true)));
        Registry.Register(new("radical-canonicalize", "Exact radical canonicalization", (expression, context) => RadicalCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new("nth-root-canonicalize", "Exact integer nth-root canonicalization", (expression, context) => NthRootCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new("exponential-canonicalize", "Safe exponential canonicalization", (expression, context) => ExponentialCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new("logarithm-canonicalize", "Safe logarithm canonicalization", (expression, context) => LogarithmCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new("exact-trigonometric-value", "Exact canonical trigonometric values", (expression, context) => ExactTrigonometricValueService.Canonicalize(expression, context)));
        Registry.Register(new("trigonometric-identity", "Safe trigonometric parity identities", (expression, context) => TrigonometricIdentityService.Canonicalize(expression, context)));
        Registry.Register(new("inverse-trigonometric-canonicalize", "Exact inverse trigonometric base values", (expression, context) => InverseTrigonometricCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new("hyperbolic-canonicalize", "Exact hyperbolic base values", (expression, context) => HyperbolicCanonicalizationService.Canonicalize(expression, context)));
        Registry.Register(new(Calculus.CalculusOperations.Differentiate, "Exact symbolic differentiation of a diff object", Calculus.CalculusOperations.Evaluate));
        Registry.Register(new(Calculus.CalculusOperations.Integrate, "Exact symbolic antiderivative of an indefinite integral object", Calculus.CalculusOperations.EvaluateIntegral));
        Registry.Register(new(Multivariable.MultivariableOperations.PartialDerivative, "Exact partial derivative of a partial object", Multivariable.MultivariableOperations.EvaluatePartial), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Gradient, "Exact gradient vector of a grad object", Multivariable.MultivariableOperations.EvaluateGradient), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Divergence, "Exact divergence of a vector field", Multivariable.MultivariableOperations.EvaluateDivergence), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Curl, "Exact curl of a vector field", Multivariable.MultivariableOperations.EvaluateCurl), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Laplacian, "Exact Laplacian of a scalar function", Multivariable.MultivariableOperations.EvaluateLaplacian), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Hessian, "Exact Hessian matrix of a scalar function", Multivariable.MultivariableOperations.EvaluateHessian), true);
        Registry.Register(new(Multivariable.MultivariableOperations.Jacobian, "Exact Jacobian matrix of a vector function", Multivariable.MultivariableOperations.EvaluateJacobian), true);
        Registry.Register(new(Multivariable.MultivariableOperations.JacobianDeterminant, "Exact determinant of a square Jacobian", Multivariable.MultivariableOperations.EvaluateJacobianDeterminant), true);
        Registry.Register(new(Multivariable.MultivariableOperations.CriticalPointClassification, "Minimum, maximum or saddle at a critical point by the Hessian", Multivariable.MultivariableOperations.EvaluateClassification), true);
        Registry.Register(new(Multivariable.MultivariableOperations.ConstrainedExtrema, "Candidates for a function under one equality constraint by Lagrange multipliers", Multivariable.MultivariableOperations.EvaluateConstrainedExtrema), true);
        Registry.Register(new(Multivariable.MultivariableOperations.GlobalExtrema, "Proven global minimum and maximum over a box", Multivariable.MultivariableOperations.EvaluateGlobalExtrema), true);
        Registry.Register(new(Multivariable.MultivariableOperations.MultipleIntegral, "Exact double and triple integrals over iterated bounds", Multivariable.MultivariableOperations.EvaluateMultipleIntegral), true);
        foreach (var (name, description, handler) in Calculus.CalculusAnalysisOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Multivariable.MultivariableAnalysisOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in LinearAlgebra.LinearAlgebraOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.NumericalOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.ScalarRootOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.LpDualityOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.IterativeOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.ConstrainedOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in LinearAlgebra.VectorSpaceOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DifferentialEquations.OdeOperations.All) Registry.Register(new(name, description, (e, c) => DifferentialEquations.OdeSupport.Polish(handler(e, c))), true);
        foreach (var (name, description, handler) in DifferentialEquations.Dynamics.DynamicsOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DifferentialEquations.Analytic.AnalyticOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Calculus.Amp.AsymptoticOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Calculus.Variations.VariationsOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Calculus.AutoDiff.AutoDiffOperations.All) Registry.Register(new(name, description, (e, _) => handler(e)), true);
        foreach (var (name, description, handler) in Optimization.Convex.ConvexityOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Optimization.Conic.ConicFormOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Optimization.Nonlinear.NonlinearOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Optimization.QuasiNewton.QuasiNewtonOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.SystemOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in NumericalMethods.Approximation.ApproximationOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in FunctionSpaces.IntegralEquationOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DynamicsControl.DynamicsControlOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in FunctionSpaces.FunctionAnalysisOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Acceleration.AccelerationOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in StructuredLinearAlgebra.StructuredOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Polytopes.PolytopeOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in OptimalTransport.OptimalTransportOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in MinimalSurfaces.MinimalSurfaceOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in PolynomialOptimization.PolynomialOptimizationOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in LinearSystems.LinearSystemOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Groebner.GroebnerOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in FunctionBehavior.FunctionBehaviorOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DifferentialEquations.Nullclines.NullclineOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Optimization.Proximal.ProximalOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Spectral.SpectralOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in RandomMatrices.RandomMatrixOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Spectral.FourierSeriesOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Spectral.PoissonSummationOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Spectral.WaveletOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Spectral.UncertaintyOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in SpecialFunctions.SpecialFunctionOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in SpecialFunctions.Named.NamedFunctionOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Transforms.TransformOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Multivariable.Streamlines.StreamlineOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DifferentialGeometry.CurveGeometryOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in DifferentialGeometry.SurfaceGeometryOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in Graphing.Analysis.GraphAnalysisOperations.All) Registry.Register(new(name, description, handler), true);
        foreach (var (name, description, handler) in CrossDimensional.CrossDimensionalOperations.All) Registry.Register(new(name, description, handler), true);
        Registry.Register(new("substitute","Symbol substitution", (expression, _) => SymbolicResult.Unchanged(expression, "substitute")));
        Functions.Register("sin", (function, _) => function.Arguments.Length == 1 && function.Arguments[0].Equals(LiteralExpression.Integer(0)) ? SymbolicResult.Evaluated(LiteralExpression.Integer(0), "sin-zero") : SymbolicResult.Unchanged(function, "sin"));
        Functions.Register("cos", (function, _) => function.Arguments.Length == 1 && function.Arguments[0].Equals(LiteralExpression.Integer(0)) ? SymbolicResult.Evaluated(LiteralExpression.Integer(1), "cos-zero") : SymbolicResult.Unchanged(function, "cos"));
    }
    public SymbolicOperationRegistry Registry { get; } = new();
    public SymbolicFunctionRegistry Functions { get; } = new();
    public SymbolicEvaluationPipeline Pipeline => new(Registry);
    public SymbolicResult EvaluateFunction(FunctionExpression function, SymbolicContext? context = null)
    {
        var active = (context ?? new(AssumptionContext.Empty)).Validate();
        if (function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 1 && function.Arguments[0] is BinaryExpression { Operator: "^", Left: SymbolExpression symbol, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } })
        {
            var result = active.Assumptions.Has(symbol.Name, AssumptionPredicateKind.Positive)
                ? SymbolicResult.Evaluated(symbol, "sqrt-square", active.Assumptions.Values)
                : SymbolicResult.Conditional(function, new Dictionary<string, string> { [symbol.Name] = "positive" }, "sqrt-square");
            return result with { BranchConvention = active.BranchConvention, DomainPreference = active.DomainPreference };
        }
        return Functions.Evaluate(function, active) with { BranchConvention = active.BranchConvention, DomainPreference = active.DomainPreference };
    }
    public static ExpressionNode Canonicalize(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return expression switch
        {
            BinaryExpression binary => FlattenAndSort(binary.Operator, new BinaryExpression(binary.Operator, Canonicalize(binary.Left), Canonicalize(binary.Right))),
            UnaryExpression unary => new UnaryExpression(unary.Operator, Canonicalize(unary.Operand)),
            FunctionExpression function => new FunctionExpression(function.Name, function.Arguments.Select(Canonicalize)),
            CompositeExpression composite => new CompositeExpression(composite.Members.Select(Canonicalize)),
            BoundExpression bound => new BoundExpression(bound.BinderKind, bound.BinderName, Canonicalize(bound.Body), bound.Lower is null ? null : Canonicalize(bound.Lower), bound.Upper is null ? null : Canonicalize(bound.Upper)),
            MatrixExpression matrix => new MatrixExpression(matrix.Rows, matrix.Columns, matrix.Children.Select(Canonicalize)),
            PiecewiseExpression piecewise => new PiecewiseExpression(piecewise.Branches.Select(branch => new PiecewiseExpression.Branch(Canonicalize(branch.Condition), Canonicalize(branch.Value))), piecewise.Otherwise is null ? null : Canonicalize(piecewise.Otherwise)),
            _ => expression
        };
    }

    private static SymbolicResult PartialFractions(ExpressionNode expression)
    {
        if (expression is not BinaryExpression { Operator: "/", Left: var numeratorExpression, Right: var denominatorExpression })
            return SymbolicResult.Failed("Partial fractions require a rational expression.", "partial-fractions");
        if (!SparsePolynomial.TryFromExpression(numeratorExpression, out var numerator) || !SparsePolynomial.TryFromExpression(denominatorExpression, out var denominator))
            return SymbolicResult.Failed("Partial fractions require an exact polynomial numerator and denominator.", "partial-fractions");
        var variables = expression.TraversePreOrder().OfType<SymbolExpression>().Select(symbol => symbol.Name).Distinct(StringComparer.OrdinalIgnoreCase).ToArray();
        if (variables.Length > 1) return SymbolicResult.Failed("Partial fractions require one declared variable.", "partial-fractions");
        var variable = variables.FirstOrDefault() ?? "x";
        try { return SymbolicResult.Evaluated(PartialFractionDecomposition.Decompose(numerator, denominator, variable).ToExpression(), "partial-fractions"); }
        catch (InvalidOperationException error) { return SymbolicResult.Failed(error.Message, "partial-fractions"); }
        catch (DivideByZeroException error) { return SymbolicResult.Failed(error.Message, "partial-fractions"); }
    }

    private static SymbolicResult PolynomialInvariant(ExpressionNode expression, bool discriminant)
    {
        IReadOnlyList<ExpressionNode> operands = discriminant ? [expression] : expression is CompositeExpression composite && composite.Members.Length == 2 ? composite.Members : [];
        if (operands.Count == 0 || !SparsePolynomial.TryFromExpression(operands[0], out var polynomial)) return SymbolicResult.Failed("Polynomial invariant requires exact polynomial operands.", discriminant ? "discriminant" : "resultant");
        SparsePolynomial? secondPolynomial = null;
        if (!discriminant && !SparsePolynomial.TryFromExpression(operands[1], out secondPolynomial)) return SymbolicResult.Failed("Polynomial invariant requires exact polynomial operands.", "resultant");
        var variables = operands.SelectMany(item => item.TraversePreOrder()).OfType<SymbolExpression>().Select(symbol => symbol.Name).Distinct(StringComparer.OrdinalIgnoreCase).ToArray();
        if (variables.Length > 1) return SymbolicResult.Failed("Polynomial invariant requires one declared variable.", discriminant ? "discriminant" : "resultant");
        var variable = variables.FirstOrDefault() ?? "x";
        try
        {
            var value = discriminant ? PolynomialInvariants.Discriminant(polynomial, variable) : PolynomialInvariants.Resultant(polynomial, secondPolynomial!, variable);
            return SymbolicResult.Evaluated(value.Denominator == System.Numerics.BigInteger.One ? LiteralExpression.Integer(value.Numerator) : new NumericValueExpression(NumericValue.Rational(value)), discriminant ? "discriminant" : "resultant");
        }
        catch (InvalidOperationException error) { return SymbolicResult.Failed(error.Message, discriminant ? "discriminant" : "resultant"); }
        catch (DivideByZeroException error) { return SymbolicResult.Failed(error.Message, discriminant ? "discriminant" : "resultant"); }
    }
    public static SymbolicResult Simplify(ExpressionNode expression, SymbolicContext context)
    {
        if (context.ResourceProfile is { MaxRewriteSteps: 0 } && context.RewriteBudget > 0)
            return SymbolicResult.Failed("Simplification budget exhausted.", "simplify");
        if (expression is PiecewiseExpression piecewise)
            return SimplifyPiecewise(piecewise, context);
        var allRules = new[]
        {
            new RewriteRule("exact-constant-fold", ExactConstantFolder.TryFold, node => node),
            new RewriteRule("add-zero", RemoveAddZero, node => node),
            new RewriteRule("multiply-one", RemoveMultiplyOne, node => node),
            new RewriteRule("multiply-zero", RemoveMultiplyZero, node => node),
            new RewriteRule("subtract-zero", RemoveSubtractZero, node => node),
            new RewriteRule("divide-one", RemoveDivideOne, node => node),
            new RewriteRule("power-one", RemovePowerOne, node => node),
            new RewriteRule("negative-zero", RemoveNegativeZero, node => node),
            new RewriteRule("normalize-negative-exact", NormalizeNegativeExact, node => node),
            new RewriteRule("negative-one-factor", RemoveNegativeOneFactor, node => node),
            new RewriteRule("paired-negative-factors", RemovePairedNegativeFactors, node => node),
            new RewriteRule("double-negation", node => node is UnaryExpression { Operator: "-", Operand: UnaryExpression { Operator: "-" } } unary ? unary.Operand : null, node => ((UnaryExpression)node).Operand),
            new RewriteRule("combine-like-powers", CombineLikePowers, node => node),
            new RewriteRule("combine-nested-powers", CombineNestedPowers, node => node),
            new RewriteRule("distribute-nonnegative-power", DistributeNonnegativePower, node => node),
            new RewriteRule("combine-like-terms", CombineLikeTerms, node => node),
            new RewriteRule("restore-canonical-order", RestoreCanonicalOrder, node => node)
        };
        var selectedRules = context.Profile == SimplificationProfile.Conservative
            ? allRules.Where(rule => rule.Name is not ("combine-like-powers" or "distribute-nonnegative-power" or "combine-like-terms")).ToArray()
            : allRules;
        var result = new RewriteEngine(selectedRules).ApplyToFixpoint(Canonicalize(expression), context.EffectiveRewriteBudget);
        if (TryCancelCommonFactor(result.Expression, out var canceled, out var condition))
            return condition is null
                ? SymbolicResult.Evaluated(canceled!, "simplify") with { Rules = result.AppliedRules.Append("cancel-common-factor").ToArray() }
                : SymbolicResult.Conditional(canceled!, new Dictionary<string, string> { [condition] = "nonzero" }, "simplify") with { Rules = result.AppliedRules.Append("cancel-common-factor").ToArray() };
        return result.BudgetExhausted ? SymbolicResult.Failed("Simplification budget exhausted.", "simplify") : result.AppliedRules.Count == 0 ? SymbolicResult.Unchanged(result.Expression, "simplify") : SymbolicResult.Evaluated(result.Expression, "simplify") with { Rules = result.AppliedRules.ToArray() };
    }

    private static SymbolicResult SimplifyPiecewise(PiecewiseExpression piecewise, SymbolicContext context)
    {
        var branches = new List<PiecewiseExpression.Branch>();
        foreach (var branch in piecewise.Branches)
        {
            var condition = BooleanConditionService.Simplify(branch.Condition, context.Assumptions);
            if (condition.Truth == ConditionTruthValue.False) continue;
            if (condition.Truth == ConditionTruthValue.True)
            {
                var value = Canonicalize(branch.Value);
                if (branches.Count == 0)
                    return new SymbolicResult(value, SymbolicResultStatus.Evaluated, new Dictionary<string, string>(), Operation: "piecewise-select");

                return SymbolicResult.Evaluated(new PiecewiseExpression(branches, value), "piecewise-select");
            }
            branches.Add(new PiecewiseExpression.Branch(condition.Expression, Canonicalize(branch.Value)));
        }
        if (branches.Count == 0)
        {
            var otherwise = piecewise.Otherwise is null ? null : Canonicalize(piecewise.Otherwise);
            return otherwise is null ? SymbolicResult.Failed("Piecewise expression has no satisfiable branch.", "piecewise") : SymbolicResult.Evaluated(otherwise, "piecewise-otherwise");
        }
        var canonicalOtherwise = piecewise.Otherwise is null ? null : Canonicalize(piecewise.Otherwise);
        var result = new PiecewiseExpression(branches, canonicalOtherwise);
        return SymbolicResult.Unchanged(result, "piecewise");
    }
    public static ExpressionNode Substitute(ExpressionNode expression, IReadOnlyDictionary<string, ExpressionNode> substitutions) => SubstitutionService.Apply(expression, substitutions).Expression ?? expression;
    private static ExpressionNode FlattenAndSort(string op, BinaryExpression root)
    {
        if (op is not ("+" or "*")) return root;
        var terms = new List<ExpressionNode>(); void Collect(ExpressionNode node) { if (node is BinaryExpression binary && binary.Operator == op) { Collect(binary.Left); Collect(binary.Right); } else terms.Add(node); }
        Collect(root);
        // Matrix and vector products do not commute, so their written order is part of their meaning.
        var commutes = op == "+" || !terms.Any(static term => term.TraversePreOrder().Any(static node => node is MatrixExpression || node is FunctionExpression { Name: var name } && name.Equals("vector", StringComparison.OrdinalIgnoreCase)));
        var ordered = commutes ? terms.OrderBy(term => term, Comparer<ExpressionNode>.Create(CanonicalExpressionOrdering.Compare)).ToArray() : terms.ToArray();
        ExpressionNode result = ordered[0];
        for (var index = 1; index < ordered.Length; index++) result = new BinaryExpression(op, result, ordered[index]);
        return result;
    }

    private static ExpressionNode? RemoveAddZero(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "+" } binary) return null;
        if (binary.Left is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }) return binary.Right;
        return binary.Right is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" } ? binary.Left : null;
    }

    private static ExpressionNode? RemoveMultiplyOne(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "*" } binary) return null;
        if (binary.Left is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "1" }) return RemoveCanonicalAddZero(binary.Right);
        return binary.Right is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "1" } ? RemoveCanonicalAddZero(binary.Left) : null;
    }

    private static ExpressionNode RemoveCanonicalAddZero(ExpressionNode expression) => expression is BinaryExpression { Operator: "+", Left: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" } } binary ? binary.Right : expression;

    private static ExpressionNode? RemoveMultiplyZero(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "*" } binary) return null;
        return binary.Left is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }
            || binary.Right is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }
            ? LiteralExpression.Integer(0)
            : null;
    }

    private static ExpressionNode? RemoveSubtractZero(ExpressionNode node) => node is BinaryExpression { Operator: "-", Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" } } binary ? binary.Left : null;
    private static ExpressionNode? RemoveDivideOne(ExpressionNode node) => node is BinaryExpression { Operator: "/", Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "1" } } binary ? binary.Left : null;
    private static ExpressionNode? RemovePowerOne(ExpressionNode node) => node is BinaryExpression { Operator: "^", Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "1" } } binary ? binary.Left : null;
    private static ExpressionNode? RemoveNegativeZero(ExpressionNode node) => node is UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" } } ? LiteralExpression.Integer(0) : null;

    private static ExpressionNode? NormalizeNegativeExact(ExpressionNode node)
    {
        if (node is UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value } })
            return LiteralExpression.Integer(-System.Numerics.BigInteger.Parse(value));
        if (node is UnaryExpression { Operator: "-", Operand: NumericValueExpression { Value: { Exactness: VoltaMathEngine.Numerics.Exactness.Exact, Kind: VoltaMathEngine.Numerics.NumericKind.Integer, IntegerValue: var integer } } })
            return new NumericValueExpression(VoltaMathEngine.Numerics.NumericValue.Integer(-integer));
        if (node is UnaryExpression { Operator: "-", Operand: NumericValueExpression { Value: { Exactness: VoltaMathEngine.Numerics.Exactness.Exact, Kind: VoltaMathEngine.Numerics.NumericKind.Rational, RationalValue: var rational } } })
            return new NumericValueExpression(VoltaMathEngine.Numerics.NumericValue.Rational(-rational));
        return null;
    }

    private static ExpressionNode? RemoveNegativeOneFactor(ExpressionNode node) => node is BinaryExpression { Operator: "*", Left: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "-1" } } binary
        ? new UnaryExpression("-", binary.Right)
        : null;

    private static ExpressionNode? RemovePairedNegativeFactors(ExpressionNode node) => node is BinaryExpression { Operator: "*", Left: UnaryExpression { Operator: "-", Operand: var left }, Right: UnaryExpression { Operator: "-", Operand: var right } }
        ? new BinaryExpression("*", left, right)
        : null;

    private static ExpressionNode? RestoreCanonicalOrder(ExpressionNode node)
    {
        var canonical = Canonicalize(node);
        return canonical.Equals(node) ? null : canonical;
    }

    private static ExpressionNode? CombineLikePowers(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "*", Left: BinaryExpression { Operator: "^", Left: var leftBase, Right: var leftExponent }, Right: BinaryExpression { Operator: "^", Left: var rightBase, Right: var rightExponent } }) return null;
        if (!leftBase.Equals(rightBase) || !TryGetNonnegativeInteger(leftExponent, out var leftPower) || !TryGetNonnegativeInteger(rightExponent, out var rightPower)) return null;
        return new BinaryExpression("^", leftBase, LiteralExpression.Integer(leftPower + rightPower));
    }

    private static ExpressionNode? CombineNestedPowers(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "^", Left: BinaryExpression { Operator: "^", Left: var baseExpression, Right: var innerExponent }, Right: var outerExponent }) return null;
        if (!TryGetNonnegativeInteger(innerExponent, out var innerPower) || !TryGetNonnegativeInteger(outerExponent, out var outerPower)) return null;
        return new BinaryExpression("^", baseExpression, LiteralExpression.Integer(innerPower * outerPower));
    }

    private static ExpressionNode? DistributeNonnegativePower(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "^", Left: BinaryExpression { Operator: "*", Left: var left, Right: var right }, Right: var exponent }) return null;
        if (!TryGetNonnegativeInteger(exponent, out var power) || power < 2) return null;
        return new BinaryExpression("*", new BinaryExpression("^", left, LiteralExpression.Integer(power)), new BinaryExpression("^", right, LiteralExpression.Integer(power)));
    }

    private static bool TryGetNonnegativeInteger(ExpressionNode node, out System.Numerics.BigInteger value)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var literal }:
                value = System.Numerics.BigInteger.Parse(literal);
                return value >= 0;
            case NumericValueExpression { Value: { Exactness: VoltaMathEngine.Numerics.Exactness.Exact, Kind: VoltaMathEngine.Numerics.NumericKind.Integer, IntegerValue: var integer } }:
                value = integer;
                return value >= 0;
            default:
                value = default;
                return false;
        }
    }

    private static ExpressionNode? CombineLikeTerms(ExpressionNode node)
    {
        if (node is not BinaryExpression { Operator: "+" or "-", Left: var left, Right: var right } binary) return null;
        if (binary.Operator == "-") right = new UnaryExpression("-", right);
        if (!TryDecomposeTerm(left, out var leftCoefficient, out var leftMonomial) || !TryDecomposeTerm(right, out var rightCoefficient, out var rightMonomial)) return null;
        if (leftMonomial is null || rightMonomial is null || !leftMonomial.Equals(rightMonomial)) return null;
        var coefficient = leftCoefficient + rightCoefficient;
        return coefficient == Rational.Zero ? LiteralExpression.Integer(0) : BuildTerm(coefficient, leftMonomial);
    }

    private static bool TryDecomposeTerm(ExpressionNode term, out Rational coefficient, out ExpressionNode? monomial)
    {
        if (TryGetExactRational(term, out coefficient))
        {
            monomial = null;
            return true;
        }

        coefficient = Rational.One;
        var factors = new List<ExpressionNode>();
        CollectProductFactors(term, factors, ref coefficient);
        if (factors.Count == 0)
        {
            monomial = null;
            return false;
        }
        var product = factors.Count == 1 ? factors[0] : factors.Skip(1).Aggregate((ExpressionNode)factors[0], (current, factor) => new BinaryExpression("*", current, factor));
        monomial = Canonicalize(product);
        return true;
    }

    private static void CollectProductFactors(ExpressionNode node, List<ExpressionNode> factors, ref Rational coefficient)
    {
        if (node is UnaryExpression { Operator: "-", Operand: var operand })
        {
            coefficient = -coefficient;
            CollectProductFactors(operand, factors, ref coefficient);
            return;
        }
        if (node is BinaryExpression { Operator: "*", Left: var left, Right: var right })
        {
            CollectProductFactors(left, factors, ref coefficient);
            CollectProductFactors(right, factors, ref coefficient);
            return;
        }
        if (TryGetExactRational(node, out var numeric)) coefficient *= numeric;
        else factors.Add(node);
    }

    private static ExpressionNode BuildTerm(Rational coefficient, ExpressionNode monomial)
    {
        ExpressionNode coefficientExpression = coefficient.Denominator == System.Numerics.BigInteger.One
            ? LiteralExpression.Integer(coefficient.Numerator)
            : new NumericValueExpression(NumericValue.Rational(coefficient));
        return coefficient == Rational.One ? monomial : new BinaryExpression("*", coefficientExpression, monomial);
    }

    private static bool TryGetExactRational(ExpressionNode node, out Rational value)
    {
        if (node is UnaryExpression { Operator: "-", Operand: var operand } && TryGetExactRational(operand, out var positive))
        {
            value = -positive;
            return true;
        }
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var integer }:
                value = new Rational(System.Numerics.BigInteger.Parse(integer), System.Numerics.BigInteger.One);
                return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var integer } }:
                value = new Rational(integer, System.Numerics.BigInteger.One);
                return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Rational, RationalValue: var rational } }:
                value = rational;
                return true;
            default:
                value = default;
                return false;
        }
    }

    private static bool TryCancelCommonFactor(ExpressionNode? expression, out ExpressionNode? canceled, out string? condition)
    {
        canceled = null;
        condition = null;
        if (expression is not BinaryExpression { Operator: "/", Left: var numerator, Right: var denominator }) return false;
        var numeratorFactors = ProductFactors(numerator);
        var denominatorFactors = ProductFactors(denominator);
        for (var denominatorIndex = 0; denominatorIndex < denominatorFactors.Count; denominatorIndex++)
        {
            var denominatorFactor = denominatorFactors[denominatorIndex];
            var numeratorIndex = numeratorFactors.FindIndex(factor => factor.Equals(denominatorFactor));
            if (numeratorIndex < 0) continue;
            var denominatorIsNumeric = TryGetExactRational(denominatorFactor, out var denominatorValue);
            if (denominatorIsNumeric && denominatorValue.Numerator.IsZero) continue;
            numeratorFactors.RemoveAt(numeratorIndex);
            denominatorFactors.RemoveAt(denominatorIndex);
            canceled = BuildProductOrOne(numeratorFactors);
            if (denominatorFactors.Count > 0) canceled = new BinaryExpression("/", canceled, BuildProductOrOne(denominatorFactors));
            condition = denominatorIsNumeric ? null : denominatorFactor.CanonicalForm;
            return true;
        }
        return false;
    }

    private static List<ExpressionNode> ProductFactors(ExpressionNode expression)
    {
        var factors = new List<ExpressionNode>();
        void Collect(ExpressionNode node)
        {
            if (node is BinaryExpression { Operator: "*", Left: var left, Right: var right }) { Collect(left); Collect(right); }
            else factors.Add(node);
        }
        Collect(expression);
        return factors;
    }

    private static ExpressionNode BuildProductOrOne(IReadOnlyList<ExpressionNode> factors)
    {
        if (factors.Count == 0) return LiteralExpression.Integer(1);
        return factors.Skip(1).Aggregate(factors[0], (current, factor) => new BinaryExpression("*", current, factor));
    }
}
