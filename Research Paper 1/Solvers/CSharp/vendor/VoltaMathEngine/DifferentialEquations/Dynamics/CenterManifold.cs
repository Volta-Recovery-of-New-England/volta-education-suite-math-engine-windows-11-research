using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// The outcome of a centre-manifold or normal-form request. The coordinates are (u, v) = T⁻¹(x − x*) with u on the centre subspace and v on the
/// hyperbolic one; <see cref="Graph"/> holds vᵢ = hᵢ(u), <see cref="Field"/> the reduced field (or the normal form) in u, and
/// <see cref="Parametrization"/> x − x* = T(u, h(u)). Every polynomial is exact through total degree <see cref="Order"/>; the remainder beyond it is
/// not bounded. The lists are null when nothing was computed.
/// </summary>
/// <param name="CenterDimension">The number of eigenvalues on the imaginary axis, counted with multiplicity, when the spectrum was isolated.</param>
internal sealed record CenterManifoldResult(
    string Operation,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    int? CenterDimension,
    ImmutableArray<DynamicsCondition> Conditions,
    string Detail,
    ExactMatrix? Transform = null,
    IReadOnlyList<string>? CenterVariables = null,
    IReadOnlyList<string>? HyperbolicVariables = null,
    IReadOnlyList<SparsePolynomial>? Graph = null,
    IReadOnlyList<SparsePolynomial>? Field = null,
    IReadOnlyList<SparsePolynomial>? Parametrization = null,
    int? Order = null,
    IReadOnlyDictionary<string, Rational>? Coefficients = null);

/// <summary>
/// Centre-manifold reduction and normal forms at an equilibrium. The input is checked exactly (equilibrium, spectrum on the imaginary axis), the
/// characteristic polynomial is split over the rationals into a centre factor and a hyperbolic factor, and the linear part is block-diagonalized by
/// the kernels of the two factors evaluated at the Jacobian. The Taylor coefficients of the graph then come from the homological equations of
/// <see cref="InvariantGraph"/>, one exact Sylvester solve per order, and the reduced field from substituting the graph into the centre components.
/// The Taylor jet of a centre manifold is unique even though the manifold itself need not be, so the coefficients are exact. When an irreducible
/// factor has roots both on and off the imaginary axis the split is not defined over the rationals and the request is refused. Normal forms are built
/// for a one-dimensional centre only; the planar first Lyapunov coefficient is in <see cref="HopfCoefficient"/>.
/// </summary>
internal static class CenterManifold
{
    private const string TaylorOperation = "centre-manifold Taylor graph";
    private const string ReducedOperation = "reduced field on the centre manifold";
    private const string NormalFormOperation = "normal form";

    /// <summary>The Taylor coefficients of the graph v = h(u) of the centre manifold through <paramref name="order"/>.</summary>
    internal static CenterManifoldResult TaylorGraph(PolynomialVectorField field, IReadOnlyList<Rational> point, int order) =>
        Reduce(TaylorOperation, field, point, order).Result!;

    /// <summary>The field restricted to the centre manifold, u' = A_c u + f(u, h(u)), through <paramref name="order"/>.</summary>
    internal static CenterManifoldResult ReducedField(PolynomialVectorField field, IReadOnlyList<Rational> point, int order) =>
        Reduce(ReducedOperation, field, point, order).Result!;

    /// <summary>
    /// A normal form of the reduced field through <paramref name="order"/>, for a one-dimensional centre. The reduced field u' = a uᵐ + … has zero linear
    /// part, so every monomial is resonant and the Poincaré–Dulac form is the reduced field itself. A near-identity change of coordinates removes all
    /// terms except y' = a yᵐ + b y²ᵐ⁻¹, where the residue of 1/f at 0 is an invariant: b = −a²·Res₀(1/f). That needs the reduced field through degree
    /// 2m − 1; with less, only a yᵐ is reported. A centre of dimension two or more is refused: there the homological operator is singular, a complement
    /// to its range must be chosen, and this route does not choose one.
    /// </summary>
    internal static CenterManifoldResult NormalForm(PolynomialVectorField field, IReadOnlyList<Rational> point, int order)
    {
        var (result, solution) = Reduce(NormalFormOperation, field, point, order);
        if (solution is null) return result!;
        if (solution.GraphVariables.Length != 1)
            return result! with
            {
                Disposition = DynamicsDisposition.Refused,
                Graph = null,
                Field = null,
                Parametrization = null,
                Detail = $"a normal form is built for a one-dimensional centre only; this centre has dimension {solution.GraphVariables.Length}, where the homological " +
                         "operator is singular and a complement to its range would have to be chosen (the planar Hopf coefficient has its own route)",
            };
        var name = solution.GraphVariables[0];
        var f = TruncatedMultivariateSeries.FromPolynomial(solution.ReducedField[0], [name], order);
        if (f.Valuation is not { } m)
            return result! with
            {
                Disposition = DynamicsDisposition.Unknown,
                Field = null,
                Detail = $"the reduced field vanishes through degree {order}, so its leading degree m is not determined at this order",
            };
        var a = f.Coefficient(m);
        var y = PolynomialVectorField.Variable(name);
        var coefficients = new Dictionary<string, Rational> { ["m"] = new(m, 1), ["a"] = a };
        var conditions = result!.Conditions.ToList();
        SparsePolynomial normal;
        if (order >= 2 * m - 1)
        {
            // 1/f = u⁻ᵐ · 1/(f/uᵐ); the residue is the coefficient of u^(m−1) in 1/(f/uᵐ).
            var shifted = Enumerable.Range(0, m).Select(k => f.Coefficient(m + k)).ToArray();
            var reciprocal = PowerSeriesToolkit.Reciprocal(shifted, m)!;
            var residue = reciprocal[m - 1];
            var b = -(a * a) * residue;
            coefficients["b"] = b;
            coefficients["residue"] = residue;
            normal = y.Power(m).Scale(a).Add(y.Power(2 * m - 1).Scale(b));
            conditions.Add(new("normal-form coefficient b", DynamicsDisposition.Proven, AmpStatus.Exact, "residue of 1/f at the equilibrium",
                $"Res₀(1/f) = {residue}, so b = −a²·Res₀(1/f) = {b}"));
        }
        else
        {
            normal = y.Power(m).Scale(a);
            conditions.Add(new("normal-form coefficient b", DynamicsDisposition.Unknown, AmpStatus.Exact, "residue of 1/f at the equilibrium",
                $"b needs the reduced field through degree {2 * m - 1}; it was computed through degree {order}"));
        }
        return result with
        {
            Field = [normal],
            Coefficients = coefficients,
            Conditions = [.. conditions],
            Detail = $"y' = {PolynomialVectorField.Render(normal)} after a near-identity change of coordinates; m = {m}, a = {a}" +
                     (coefficients.TryGetValue("b", out var bValue) ? $", b = {bValue}" : $", b not determined below order {2 * m - 1}"),
        };
    }

    private static (CenterManifoldResult? Result, InvariantGraphSolution? Solution) Reduce(string operation, PolynomialVectorField field, IReadOnlyList<Rational> point, int order)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(point);
        CenterManifoldResult Refused(string detail, int? center = null, ImmutableArray<DynamicsCondition> conditions = default) =>
            new(operation, DynamicsDisposition.Refused, AmpStatus.Exact, center, conditions.IsDefault ? [] : conditions, detail);
        if (order < 2) return (Refused("the order must be at least two"), null);
        if (point.Count != field.Dimension) return (Refused("the point needs one coordinate per state variable"), null);
        if (!field.Parameters.IsEmpty) return (Refused($"every parameter must have a value; unsubstituted: {string.Join(", ", field.Parameters)}"), null);
        if (field.EvaluateAt(point) is not { } residual || residual.Any(static v => v != Rational.Zero))
            return (Refused("the point is not an equilibrium of the field"), null);
        var jacobian = field.JacobianAt(point)!;
        var characteristic = jacobian.CharacteristicPolynomial();
        if (!characteristic.IsOk) return (Refused("the characteristic polynomial could not be formed: " + characteristic.Diagnostic), null);
        var chi = characteristic.Value;
        var zeros = chi.TakeWhile(static c => c == Rational.Zero).Count();
        var (pairs, complete) = LocalBifurcations.ImaginaryAxis(chi);
        if (!complete) return (new(operation, DynamicsDisposition.Unknown, AmpStatus.Exact, null, [], "the eigenvalues on the imaginary axis could not be isolated"), null);
        var center = zeros + 2 * pairs.Sum(static r => r.Multiplicity);
        if (center == 0) return (Refused("the equilibrium is hyperbolic, so its centre manifold is the point itself"), null);
        var spectrum = new DynamicsCondition("centre subspace", DynamicsDisposition.Proven, AmpStatus.Exact, "exact characteristic polynomial",
            $"{center} eigenvalue(s) on the imaginary axis ({zeros} at zero)");
        if (order > InvariantGraph.MaximumOrder)
            return (new(operation, DynamicsDisposition.ResourceLimited, AmpStatus.Exact, center, [spectrum], $"centre manifolds are computed through order {InvariantGraph.MaximumOrder} at most"), null);

        if (Split(chi) is not var (centerFactor, hyperbolicFactor, splitDetail))
            return (Refused(SplitFailure(chi), center, [spectrum]), null);
        var centerBasis = jacobian.EvaluatePolynomial(centerFactor).NullSpaceBasis();
        var hyperbolicBasis = hyperbolicFactor.Length == 1 ? [] : jacobian.EvaluatePolynomial(hyperbolicFactor).NullSpaceBasis();
        var n = field.Dimension;
        if (centerBasis.Length != center || centerBasis.Length + hyperbolicBasis.Length != n)
            return (new(operation, DynamicsDisposition.Contradiction, AmpStatus.Exact, center, [spectrum],
                $"the kernels of the centre and hyperbolic factors have dimensions {centerBasis.Length} and {hyperbolicBasis.Length}, which do not split the space"), null);
        var columns = centerBasis.Concat(hyperbolicBasis).ToArray();
        var transform = new ExactMatrix(n, n, Enumerable.Range(0, n * n).Select(k => columns[k % n][k / n]));
        var split = new DynamicsCondition("centre and hyperbolic subspaces over the rationals", DynamicsDisposition.Proven, AmpStatus.Exact,
            "kernels of the factors of the characteristic polynomial at the Jacobian", splitDetail);
        var (centerNames, hyperbolicNames) = InvariantGraph.Names(field, transform, center);
        var translated = field.TranslatedTo(point);
        var outcome = InvariantGraph.Solve(translated, transform, center, order, centerNames, hyperbolicNames);
        if (outcome.Solution is not { } solution)
            return (new(operation, outcome.Disposition, AmpStatus.Exact, center, [spectrum, split], outcome.Detail, transform, centerNames, hyperbolicNames), null);
        var homological = new DynamicsCondition($"{operation} to order {order}: homological equations", DynamicsDisposition.Proven, AmpStatus.Exact,
            ExactMatrixEquations.SylvesterMethod, outcome.Detail);
        return (new(operation, DynamicsDisposition.Proven, AmpStatus.Exact, center, [spectrum, split, homological],
            $"{operation} exact through degree {order} in u = ({string.Join(", ", centerNames)}), v = ({string.Join(", ", hyperbolicNames)}), (u, v) = T⁻¹(x − x*)",
            transform, centerNames, hyperbolicNames, solution.Graph, solution.ReducedField, solution.Parametrization, order), solution);
    }

    /// <summary>
    /// χ = χ_c·χ_h over the rationals with every root of χ_c on the imaginary axis and none of χ_h, or null when some factor that could not be split
    /// further has roots of both kinds or its roots on the axis could not be isolated. Coefficients are constant first.
    /// </summary>
    private static (ImmutableArray<Rational> Center, ImmutableArray<Rational> Hyperbolic, string Detail)? Split(ImmutableArray<Rational> chi)
    {
        var factorization = PolynomialFactoring.Factor(new RPoly(chi));
        var center = RPoly.One;
        var hyperbolic = RPoly.One;
        foreach (var factor in factorization.Factors.Concat(factorization.Unfactored))
        {
            var coefficients = factor.Poly.Coefficients.ToImmutableArray();
            var (pairs, complete) = LocalBifurcations.ImaginaryAxis(coefficients);
            if (!complete) return null;
            var onAxis = (coefficients[0] == Rational.Zero ? 1 : 0) + 2 * pairs.Count;
            var power = factor.Poly.Pow(factor.Multiplicity);
            if (onAxis == 0) hyperbolic = hyperbolic.Mul(power);
            else if (onAxis == factor.Poly.Degree) center = center.Mul(power);
            else return null;
        }
        return ([.. center.Coefficients], [.. hyperbolic.Coefficients],
            $"det(λI − A) = χ_c·χ_h with χ_c coefficients [{string.Join(", ", center.Coefficients)}] and χ_h coefficients [{string.Join(", ", hyperbolic.Coefficients)}] (constant first)");
    }

    private static string SplitFailure(ImmutableArray<Rational> chi) =>
        $"the characteristic polynomial (coefficients [{string.Join(", ", chi)}], constant first) has a factor that could not be split over the rationals " +
        "and has roots both on and off the imaginary axis, so the centre subspace is not known to be defined over the rationals and the change of " +
        "coordinates to a block-diagonal linear part is not built";
}
