using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// A vector field F(x1, ..., xn) = (F1, ..., Fn) with the variable order fixed. The field is a descriptor: it keeps its components exactly and
/// derives its domain from them, so an operator can say where its result is valid.
/// </summary>
public sealed record VectorField
{
    public VectorField(ImmutableArray<string> variables, ImmutableArray<ExpressionNode> components, ImmutableArray<ExpressionNode> restrictions = default, string? name = null)
    {
        if (variables.IsDefaultOrEmpty) throw new ArgumentException("A vector field needs at least one variable.", nameof(variables));
        if (components.Length != variables.Length)
            throw new ArgumentException("A vector field needs one component for each variable: " + variables.Length + " variables but " + components.Length + " components.", nameof(components));
        if (variables.Distinct(StringComparer.Ordinal).Count() != variables.Length) throw new ArgumentException("Variable names must be distinct.", nameof(variables));
        Variables = variables;
        Components = components;
        Restrictions = restrictions.IsDefault ? [] : restrictions;
        Name = name;
    }

    public ImmutableArray<string> Variables { get; }
    public ImmutableArray<ExpressionNode> Components { get; }
    public ImmutableArray<ExpressionNode> Restrictions { get; }
    public string? Name { get; }
    public int Dimension => Variables.Length;

    public static VectorField Parse(IReadOnlyList<string> components, IReadOnlyList<string> variables, IReadOnlyList<string>? restrictions = null)
    {
        var parser = new Parsing.MathExpressionParser();
        ExpressionNode ParseOne(string text)
        {
            var parsed = parser.Parse(text);
            return parsed.IsSuccess && parsed.Expression is not null ? parsed.Expression : throw new ArgumentException("Cannot parse '" + text + "': " + parsed.Diagnostic);
        }
        return new([.. variables], [.. components.Select(ParseOne)], [.. (restrictions ?? []).Select(ParseOne)]);
    }

    public string CanonicalText => "F(" + string.Join(",", Variables) + ")=(" + string.Join(",", Components.Select(static c => c.CanonicalForm)) + ")"
        + (Restrictions.IsEmpty ? "" : " on " + string.Join(" and ", Restrictions.Select(static r => r.CanonicalForm)));

    public MultivariableFunction Component(int index) => new(Variables, Components[index], Restrictions);

    public VectorFunction ToVectorFunction() => new(Variables, Components, Name);

    public ExpressionVector ToExpressionVector() => new(Components, Variables);

    /// <summary>The domain where every component is defined, together with any explicit restriction.</summary>
    public MultivariableDomain Domain
    {
        get
        {
            var constraints = new List<DomainCondition>();
            var unresolved = new List<ExpressionNode>();
            for (var i = 0; i < Dimension; i++)
            {
                var domain = Component(i).Domain;
                foreach (var c in domain.Constraints)
                    if (!constraints.Any(x => x.Relation == c.Relation && x.Subject.Equals(c.Subject))) constraints.Add(c);
                foreach (var u in domain.Unresolved)
                    if (!unresolved.Any(x => x.Equals(u))) unresolved.Add(u);
            }
            return new(Variables, [.. constraints], [.. unresolved]);
        }
    }

    public double[]? EvaluateApproximate(IReadOnlyList<double> point) => ToVectorFunction().EvaluateApproximate(point);
}

/// <summary>How firmly an expression was shown to be zero. Only <see cref="Proven"/> is a proof.</summary>
public enum ZeroStatus { Proven, NumericallyConsistent, NonZero, Unknown }

/// <summary>The outcome of testing an expression for being identically zero on a field's domain, with a witness point when it is not.</summary>
public sealed record ZeroCheck(ZeroStatus Status, ImmutableArray<double> Witness = default, double? WitnessValue = null)
{
    public bool IsProven => Status == ZeroStatus.Proven;
}

/// <summary>A scalar result of a field operator such as divergence, with the conditions under which it holds.</summary>
public sealed record FieldScalarResult(CalculusStatus Status, VectorField Source, string OperatorId, ExpressionNode? Expression, ImmutableArray<DomainCondition> Conditions,
    ZeroCheck Zero, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Expression is not null;
}

/// <summary>The two curl operators are different objects. A three-dimensional field has a vector curl; a planar field has a scalar curl.</summary>
public enum CurlKind { Vector3, Scalar2D, Unsupported }

public sealed record CurlResult(CalculusStatus Status, CurlKind Kind, VectorField Source, ExpressionVector? Vector, ExpressionNode? Scalar, ImmutableArray<DomainCondition> Conditions,
    ZeroCheck Zero, string? Diagnostic = null)
{
    public string OperatorId => Kind switch { CurlKind.Vector3 => "curl.vector-3d", CurlKind.Scalar2D => "curl.scalar-2d", _ => "curl.unsupported" };
    public bool IsExact => Status == CalculusStatus.Exact && (Vector is not null || Scalar is not null);
}

public enum PotentialStatus { Verified, NumericallyConsistent, Rejected, Unverified }

public sealed record PotentialVerification(PotentialStatus Status, ImmutableArray<ZeroCheck> ComponentResiduals, bool CoversFieldDomain, string? Diagnostic = null)
{
    /// <summary>True only when every residual component is proven zero and the potential is defined wherever the field is.</summary>
    public bool Verified => Status == PotentialStatus.Verified && CoversFieldDomain;
}

public enum PotentialConstructionStatus { Constructed, NotConservative, Unevaluated }

public sealed record PotentialConstruction(PotentialConstructionStatus Status, VectorField Source, MultivariableFunction? Potential, PotentialVerification? Verification,
    ImmutableArray<CalculusRuleStep> Steps, string? Diagnostic = null)
{
    public bool IsVerified => Status == PotentialConstructionStatus.Constructed && Verification is { Verified: true };
}

public enum ConservativeVerdict { Conservative, NotConservative, Unknown }

public enum ConservativeBasis { None, CurlNonzero, SimplyConnectedDomain, VerifiedGlobalPotential, ClosedLoopCirculation }

public sealed record LoopWitness(string Description, double Circulation, double Scale);

public sealed record ConservativeResult(ConservativeVerdict Verdict, ConservativeBasis Basis, VectorField Source, ZeroCheck Curl, bool DomainSimplyConnectedEstablished,
    PotentialConstruction? Potential, LoopWitness? Loop, string? Diagnostic = null);

/// <summary>Everything the field analysis established, each part carrying its own status.</summary>
public sealed record VectorFieldAnalysis(VectorField Field, FieldScalarResult Divergence, CurlResult Curl, ConservativeResult Conservative, ImmutableArray<string> Notes)
{
    public bool? Solenoidal => Divergence.Zero.Status switch { ZeroStatus.Proven => true, ZeroStatus.NonZero => false, _ => null };
    public bool? Irrotational => Curl.Zero.Status switch { ZeroStatus.Proven => true, ZeroStatus.NonZero => false, _ => null };
}

/// <summary>Divergence, curl, Laplacians, potentials and the conservative-field test, built on the partial-derivative service.</summary>
public sealed class VectorFieldOperator(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly PartialDerivatives _partials = new(options);
    private readonly GradientOperator _gradients = new(options);

    // ---- helpers ----

    private PartialResult Partial(VectorField field, int component, int variable) => _partials.First(field.Component(component), field.Variables[variable]);

    private static void Merge(List<DomainCondition> into, IEnumerable<DomainCondition> more)
    {
        foreach (var c in more)
            if (!into.Any(x => x.Relation == c.Relation && x.Subject.Equals(c.Subject))) into.Add(c);
    }

    /// <summary>True when the expression is shown to be zero as an identity, first by simplification and then by the exact equivalence checker.</summary>
    internal static bool IsZeroSymbolic(ExpressionNode expression)
    {
        if (RationalFunctionIdentity.IsIdenticallyZero(expression) == true) return true;
        var simplified = Ex.SimplifyKeeping(expression, []);
        if (Ex.IsZero(simplified)) return true;
        var outcome = new Verification.ExpressionEquivalenceVerifier().VerifyExact(simplified, Ex.Int(0), Verification.AssumptionSet.Empty);
        return outcome.Status is Verification.ExpressionEquivalenceStatus.ProvenEquivalent or Verification.ExpressionEquivalenceStatus.EquivalentSubjectToConditions;
    }

    /// <summary>Tests whether an expression is identically zero on the field's domain: symbolically first, then by sampling inside the domain.</summary>
    internal static ZeroCheck CheckZero(ExpressionNode expression, VectorField field)
    {
        if (IsZeroSymbolic(expression)) return new(ZeroStatus.Proven);
        if (!DoubleFunction.TryCompileN(expression, field.Variables, out var f)) return new(ZeroStatus.Unknown);
        var domain = field.ToVectorFunction();
        var rng = new Random(7919);
        var tested = 0;
        for (var attempt = 0; attempt < 400 && tested < 24; attempt++)
        {
            var point = new double[field.Dimension];
            for (var i = 0; i < point.Length; i++) point[i] = Math.Round(-2.5 + 5.0 * rng.NextDouble(), 3);
            if (domain.Contains(point) != DomainMembership.Inside || !Satisfies(field, point)) continue;
            var value = f(point);
            if (!double.IsFinite(value)) continue;
            tested++;
            if (Math.Abs(value) > 1e-7 * Math.Max(1.0, Scale(field, point))) return new(ZeroStatus.NonZero, [.. point], value);
        }
        return tested >= 8 ? new(ZeroStatus.NumericallyConsistent) : new(ZeroStatus.Unknown);
    }

    private static double Scale(VectorField field, double[] point) => field.EvaluateApproximate(point)?.Max(Math.Abs) ?? 1.0;

    private static bool Satisfies(VectorField field, double[] point)
    {
        foreach (var restriction in field.Restrictions)
        {
            var scalar = new MultivariableFunction(field.Variables, Ex.Int(0), [restriction]);
            if (scalar.Domain.Contains(point) != DomainMembership.Inside) return false;
        }
        return true;
    }

    // ---- divergence ----

    public FieldScalarResult Divergence(VectorField field)
    {
        ArgumentNullException.ThrowIfNull(field);
        var conditions = new List<DomainCondition>();
        ExpressionNode sum = Ex.Int(0);
        for (var i = 0; i < field.Dimension; i++)
        {
            var partial = Partial(field, i, i);
            if (!partial.IsExact) return new(partial.Status, field, "divergence", null, [.. conditions], new(ZeroStatus.Unknown), partial.Diagnostic);
            Merge(conditions, partial.Conditions);
            sum = Ex.Add(sum, partial.Expression!);
        }
        var value = Ex.SimplifyKeeping(sum, []);
        if (IsZeroSymbolic(value)) value = Ex.Int(0);
        return new(CalculusStatus.Exact, field, "divergence", value, [.. conditions], CheckZero(value, field));
    }

    // ---- curl ----

    public CurlResult Curl(VectorField field)
    {
        ArgumentNullException.ThrowIfNull(field);
        var conditions = new List<DomainCondition>();
        CurlResult Failed(PartialResult failure, CurlKind kind) => new(failure.Status, kind, field, null, null, [.. conditions], new(ZeroStatus.Unknown), failure.Diagnostic);

        if (field.Dimension == 2)
        {
            var dQdx = Partial(field, 1, 0);
            if (!dQdx.IsExact) return Failed(dQdx, CurlKind.Scalar2D);
            var dPdy = Partial(field, 0, 1);
            if (!dPdy.IsExact) return Failed(dPdy, CurlKind.Scalar2D);
            Merge(conditions, dQdx.Conditions);
            Merge(conditions, dPdy.Conditions);
            var scalar = Ex.SimplifyKeeping(Ex.Sub(dQdx.Expression!, dPdy.Expression!), []);
            if (IsZeroSymbolic(scalar)) scalar = Ex.Int(0);
            return new(CalculusStatus.Exact, CurlKind.Scalar2D, field, null, scalar, [.. conditions], CheckZero(scalar, field));
        }
        if (field.Dimension != 3)
            return new(CalculusStatus.Unsupported, CurlKind.Unsupported, field, null, null, [], new(ZeroStatus.Unknown), "Curl is defined for planar fields (scalar curl) and spatial fields (vector curl), not for " + field.Dimension + " variables.");

        ExpressionNode D(int component, int variable, out PartialResult? failure)
        {
            var partial = Partial(field, component, variable);
            failure = partial.IsExact ? null : partial;
            if (partial.IsExact) Merge(conditions, partial.Conditions);
            return partial.Expression ?? Ex.Int(0);
        }
        var parts = new ExpressionNode[3];
        (int Minuend, int MinuendVariable, int Subtrahend, int SubtrahendVariable)[] pattern = [(2, 1, 1, 2), (0, 2, 2, 0), (1, 0, 0, 1)];
        for (var k = 0; k < 3; k++)
        {
            var (a, av, b, bv) = pattern[k];
            var left = D(a, av, out var f1);
            if (f1 is not null) return Failed(f1, CurlKind.Vector3);
            var right = D(b, bv, out var f2);
            if (f2 is not null) return Failed(f2, CurlKind.Vector3);
            parts[k] = Ex.SimplifyKeeping(Ex.Sub(left, right), []);
            if (IsZeroSymbolic(parts[k])) parts[k] = Ex.Int(0);
        }
        var checks = parts.Select(p => CheckZero(p, field)).ToArray();
        var overall = checks.Any(static c => c.Status == ZeroStatus.NonZero) ? checks.First(static c => c.Status == ZeroStatus.NonZero)
            : checks.All(static c => c.IsProven) ? new ZeroCheck(ZeroStatus.Proven)
            : checks.Any(static c => c.Status == ZeroStatus.Unknown) ? new ZeroCheck(ZeroStatus.Unknown) : new ZeroCheck(ZeroStatus.NumericallyConsistent);
        return new(CalculusStatus.Exact, CurlKind.Vector3, field, new(parts.ToImmutableArray(), field.Variables), null, [.. conditions], overall);
    }

    // ---- Laplacians ----

    public FieldScalarResult Laplacian(MultivariableFunction function)
    {
        ArgumentNullException.ThrowIfNull(function);
        var asField = new VectorField(function.Variables, [.. function.Variables.Select(static _ => (ExpressionNode)Ex.Int(0))], function.Restrictions);
        var conditions = new List<DomainCondition>();
        ExpressionNode sum = Ex.Int(0);
        foreach (var variable in function.Variables)
        {
            var second = _partials.Nth(function, variable, 2);
            if (!second.IsExact) return new(second.Status, asField, "laplacian", null, [.. conditions], new(ZeroStatus.Unknown), second.Diagnostic);
            Merge(conditions, second.Conditions);
            sum = Ex.Add(sum, second.Expression!);
        }
        var value = Ex.SimplifyKeeping(sum, []);
        if (IsZeroSymbolic(value)) value = Ex.Int(0);
        var probe = new VectorField(function.Variables, [.. function.Variables.Select(_ => function.Body)], function.Restrictions);
        return new(CalculusStatus.Exact, asField, "laplacian", value, [.. conditions], CheckZero(value, probe));
    }

    /// <summary>The Laplacian of each component of a field in Cartesian coordinates.</summary>
    public (CalculusStatus Status, ImmutableArray<FieldScalarResult> Components, string? Diagnostic) VectorLaplacian(VectorField field)
    {
        var results = ImmutableArray.CreateBuilder<FieldScalarResult>();
        for (var i = 0; i < field.Dimension; i++)
        {
            var laplacian = Laplacian(field.Component(i));
            results.Add(laplacian);
            if (!laplacian.IsExact) return (laplacian.Status, results.ToImmutable(), laplacian.Diagnostic);
        }
        return (CalculusStatus.Exact, results.ToImmutable(), null);
    }

    // ---- potentials ----

    /// <summary>Checks that the gradient of a claimed potential equals the field, and that the potential is defined everywhere the field is.</summary>
    public PotentialVerification VerifyPotential(VectorField field, MultivariableFunction potential)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(potential);
        if (!potential.Variables.SequenceEqual(field.Variables))
            return new(PotentialStatus.Unverified, [], false, "The potential is written in (" + string.Join(", ", potential.Variables) + ") but the field in (" + string.Join(", ", field.Variables) + ").");
        var gradient = _gradients.Gradient(potential);
        if (!gradient.IsExact) return new(PotentialStatus.Unverified, [], false, "The gradient of the potential could not be formed" + (gradient.Diagnostic is null ? "." : ": " + gradient.Diagnostic));
        var residuals = field.Components.Select((c, i) => CheckZero(Ex.SimplifyKeeping(Ex.Sub(c, gradient.Vector!.Components[i]), []), field)).ToImmutableArray();
        var covers = Covers(field.Domain, potential.Domain, potential);
        var status = residuals.Any(static r => r.Status == ZeroStatus.NonZero) ? PotentialStatus.Rejected
            : residuals.All(static r => r.IsProven) ? PotentialStatus.Verified
            : residuals.Any(static r => r.Status == ZeroStatus.Unknown) ? PotentialStatus.Unverified : PotentialStatus.NumericallyConsistent;
        var note = status == PotentialStatus.Verified && !covers
            ? "The gradient matches, but the potential is undefined somewhere the field is defined, so it is a potential on a smaller domain only."
            : status == PotentialStatus.Rejected ? "The gradient of the claimed potential differs from the field." : null;
        return new(status, residuals, covers, note);
    }

    private static bool Covers(MultivariableDomain fieldDomain, MultivariableDomain potentialDomain, MultivariableFunction potential)
    {
        if (!potentialDomain.IsFullyResolved) return false;
        foreach (var needed in potentialDomain.Constraints)
        {
            var supplied = fieldDomain.Constraints.Any(c => c.Subject.Equals(needed.Subject)
                && (c.Relation == needed.Relation || (c.Relation == DomainRelation.NonZero && needed.Relation is DomainRelation.Positive && IsSumOfSquares(needed.Subject))));
            if (!supplied) return false;
        }
        return true;
    }

    /// <summary>A sum of squares is never negative, so its absolute value is itself; this keeps a logarithm potential differentiable by rational rules.</summary>
    private static ExpressionNode DropAbsOfSumOfSquares(ExpressionNode node)
        => IntegrationEngine.Replace(node, static n => n is FunctionExpression { Name: "abs", Arguments: [var argument] } && IsSumOfSquares(argument) ? argument : null);

    private static bool IsSumOfSquares(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "+" } sum => IsSumOfSquares(sum.Left) && IsSumOfSquares(sum.Right),
        BinaryExpression { Operator: "^" } power => Ex.TryRational(power.Right, out var exponent) && exponent.Denominator == 1 && exponent.Numerator > 0 && exponent.Numerator % 2 == 0,
        _ => false
    };

    /// <summary>
    /// Builds a potential by integrating the first component in the first variable, then each remaining component in its own variable after
    /// subtracting what is already accounted for. A residual that still depends on an earlier variable means no potential exists.
    /// </summary>
    public PotentialConstruction ConstructPotential(VectorField field)
    {
        ArgumentNullException.ThrowIfNull(field);
        var steps = new List<CalculusRuleStep>();
        ExpressionNode potential = Ex.Int(0);
        for (var k = 0; k < field.Dimension; k++)
        {
            var variable = field.Variables[k];
            var accounted = _partials.First(new MultivariableFunction(field.Variables, potential, field.Restrictions), variable);
            if (!accounted.IsExact) return new(PotentialConstructionStatus.Unevaluated, field, null, null, [.. steps], accounted.Diagnostic);
            var residual = Ex.SimplifyKeeping(Ex.Sub(field.Components[k], accounted.Expression!), []);
            if (IsZeroSymbolic(residual)) residual = Ex.Int(0);
            for (var j = 0; j < k; j++)
                if (Ex.Mentions(residual, field.Variables[j]))
                    return new(PotentialConstructionStatus.NotConservative, field, null, null, [.. steps],
                        "After integrating, the remaining part of component " + (k + 1) + " still depends on '" + field.Variables[j] + "', so no function has this gradient.");
            if (Ex.IsZero(residual)) { steps.Add(new("field.potential.nothing-left", "Component " + (k + 1) + " is already accounted for.")); continue; }
            var integrated = SymbolicIntegrator.Integrate(residual, variable);
            if (!integrated.IsExact)
                return new(PotentialConstructionStatus.Unevaluated, field, null, null, [.. steps], "The integral of " + residual.CanonicalForm + " in '" + variable + "' has no verified closed form" + (integrated.Diagnostic is null ? "." : ": " + integrated.Diagnostic));
            steps.Add(new("field.potential.integrate", "Integrate component " + (k + 1) + " in '" + variable + "'.", residual, integrated.Antiderivative));
            potential = Ex.Add(potential, DropAbsOfSumOfSquares(integrated.Antiderivative));
        }
        var function = new MultivariableFunction(field.Variables, Ex.SimplifyKeeping(potential, []), field.Restrictions);
        var verification = VerifyPotential(field, function);
        return verification.Status switch
        {
            PotentialStatus.Rejected => new(PotentialConstructionStatus.NotConservative, field, null, verification, [.. steps], "The constructed candidate does not differentiate back to the field, so no potential was found."),
            _ => new(PotentialConstructionStatus.Constructed, field, function, verification, [.. steps], verification.Diagnostic)
        };
    }

    // ---- conservative test ----

    public ConservativeResult IsConservative(VectorField field)
    {
        ArgumentNullException.ThrowIfNull(field);
        var curl = Curl(field);
        if (curl.Kind == CurlKind.Unsupported)
            return new(ConservativeVerdict.Unknown, ConservativeBasis.None, field, new(ZeroStatus.Unknown), false, null, null, curl.Diagnostic);
        if (!curl.IsExact)
            return new(ConservativeVerdict.Unknown, ConservativeBasis.None, field, new(ZeroStatus.Unknown), false, null, null, "The curl could not be formed" + (curl.Diagnostic is null ? "." : ": " + curl.Diagnostic));
        var simplyConnected = IsSimplyConnectedEstablished(field.Domain);

        if (curl.Zero.Status == ZeroStatus.NonZero)
            return new(ConservativeVerdict.NotConservative, ConservativeBasis.CurlNonzero, field, curl.Zero, simplyConnected, null, null,
                "The curl is nonzero at a point of the domain, so some small closed loop has nonzero circulation.");

        var potential = curl.Zero.IsProven ? ConstructPotential(field) : null;
        if (curl.Zero.IsProven && potential!.IsVerified)
            return new(ConservativeVerdict.Conservative, ConservativeBasis.VerifiedGlobalPotential, field, curl.Zero, simplyConnected, potential, null);
        if (curl.Zero.IsProven && simplyConnected)
            return new(ConservativeVerdict.Conservative, ConservativeBasis.SimplyConnectedDomain, field, curl.Zero, true, potential,
                null, "The curl is zero on a domain with no holes, which makes the field conservative; no closed-form potential was found.");

        var loop = FindCirculation(field);
        if (loop is not null)
            return new(ConservativeVerdict.NotConservative, ConservativeBasis.ClosedLoopCirculation, field, curl.Zero, simplyConnected, potential, loop,
                "A closed loop inside the domain has nonzero circulation even though the curl is zero, so the domain has a hole the field winds around.");

        var reason = curl.Zero.IsProven
            ? "The curl is zero, but the domain is not shown to be free of holes and no potential defined on the whole domain was found, so conservativeness is not established."
            : "The curl was not proven zero, so conservativeness is not established.";
        return new(ConservativeVerdict.Unknown, ConservativeBasis.None, field, curl.Zero, simplyConnected, potential, null, reason);
    }

    /// <summary>
    /// A domain with no constraints at all, or only half-space constraints, has no holes. Anything else, such as a removed point or a
    /// denominator, is not shown to be simply connected.
    /// </summary>
    internal static bool IsSimplyConnectedEstablished(MultivariableDomain domain)
    {
        if (!domain.IsFullyResolved) return false;
        var differentiator = new CalculusDifferentiator();
        foreach (var constraint in domain.Constraints)
        {
            if (constraint.Relation is DomainRelation.NonZero) return false;
            foreach (var a in domain.Variables)
            {
                var first = differentiator.Differentiate(constraint.Subject, a);
                if (first.Status != CalculusStatus.Exact || first.Expression is null) return false;
                foreach (var b in domain.Variables)
                {
                    var second = differentiator.Differentiate(first.Expression, b);
                    if (second.Status != CalculusStatus.Exact || second.Expression is null || !Ex.IsZero(Ex.SimplifyKeeping(second.Expression, []))) return false;
                }
            }
        }
        return true;
    }

    /// <summary>Integrates the field around circles that lie in the domain. A conservative field has zero circulation on every closed loop.</summary>
    private static LoopWitness? FindCirculation(VectorField field)
    {
        if (field.Dimension is not (2 or 3)) return null;
        var compiled = new Func<double[], double>[field.Dimension];
        for (var i = 0; i < compiled.Length; i++)
            if (!DoubleFunction.TryCompileN(field.Components[i], field.Variables, out compiled[i]!)) return null;
        var vector = field.ToVectorFunction();
        double[] centers = [-2, -1, 0, 1, 2];
        double[] radii = [0.5, 1, 2];
        const int steps = 1600;
        var planes = field.Dimension == 2 ? new[] { (0, 1) } : new[] { (0, 1), (0, 2), (1, 2) };
        foreach (var (a, b) in planes)
            foreach (var ca in centers)
                foreach (var cb in centers)
                    foreach (var radius in radii)
                    {
                        var (circulation, scale, inside) = Circulation(compiled, vector, field.Dimension, a, b, ca, cb, radius, steps);
                        if (!inside) continue;
                        if (Math.Abs(circulation) > 1e-6 * Math.Max(1.0, scale))
                            return new("circle of radius " + radius.ToString("G", CultureInfo.InvariantCulture) + " about (" + ca.ToString("G", CultureInfo.InvariantCulture) + ", " + cb.ToString("G", CultureInfo.InvariantCulture)
                                + ") in the (" + field.Variables[a] + ", " + field.Variables[b] + ") plane", circulation, scale);
                    }
        return null;
    }

    private static (double Circulation, double Scale, bool Inside) Circulation(Func<double[], double>[] f, VectorFunction domain, int dimension, int a, int b, double ca, double cb, double radius, int steps)
    {
        var h = 2 * Math.PI / steps;
        var samples = new double[steps];
        var magnitudes = new double[steps];
        for (var s = 0; s < steps; s++)
        {
            var t = s * h;
            var point = new double[dimension];
            point[a] = ca + radius * Math.Cos(t);
            point[b] = cb + radius * Math.Sin(t);
            if (domain.Contains(point) != DomainMembership.Inside) return (0, 0, false);
            var velocity = new double[dimension];
            velocity[a] = -radius * Math.Sin(t);
            velocity[b] = radius * Math.Cos(t);
            var integrand = 0.0;
            var magnitude = 0.0;
            for (var i = 0; i < dimension; i++)
            {
                var value = f[i](point);
                if (!double.IsFinite(value)) return (0, 0, false);
                integrand += value * velocity[i];
                magnitude += value * value;
            }
            samples[s] = integrand;
            magnitudes[s] = Math.Sqrt(magnitude) * radius;
        }
        // A loop that runs close to a pole is not resolved by this many samples, so its circulation would be meaningless.
        var top = magnitudes.Max();
        for (var s = 0; s < steps; s++)
        {
            var next = (s + 1) % steps;
            if (Math.Abs(magnitudes[next] - magnitudes[s]) > 0.05 * top || Math.Abs(samples[next] - samples[s]) > 0.05 * top) return (0, 0, false);
        }
        return (samples.Sum() * h, samples.Sum(Math.Abs) * h, true);
    }

    // ---- analysis ----

    public VectorFieldAnalysis Analyze(VectorField field)
    {
        var notes = ImmutableArray.CreateBuilder<string>();
        var divergence = Divergence(field);
        var curl = Curl(field);
        var conservative = IsConservative(field);
        if (!field.Domain.IsFullyResolved) notes.Add("Part of the domain could not be resolved, so results hold only where the field is defined.");
        if (curl.Kind == CurlKind.Unsupported) notes.Add(curl.Diagnostic ?? "Curl is unsupported for this dimension.");
        if (divergence.Zero.Status == ZeroStatus.NumericallyConsistent) notes.Add("The divergence vanishes at every sampled point, which is not a proof.");
        if (curl.Zero.Status == ZeroStatus.NumericallyConsistent) notes.Add("The curl vanishes at every sampled point, which is not a proof.");
        return new(field, divergence, curl, conservative, notes.ToImmutable());
    }
}

/// <summary>Hands a vector field to the 3D scene as a real field object, so it can be drawn and updated with the rest of the scene.</summary>
public static class VectorFieldSceneBridge
{
    /// <summary>A spatial field becomes a 3D vector field. A planar field is lifted into the z = 0 slab with a zero third component.</summary>
    public static GradientSceneBridge.SceneHandoff<Graph3DVectorField> Field(VectorField field, double halfWidth = 5, long revision = 0, string? id = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        if (field.Dimension is not (2 or 3))
            return new(false, null, field.CanonicalText, revision, "Only planar and spatial fields can be drawn in 3D.");
        var names = field.Dimension == 3 ? field.Variables : field.Variables.Add("zz_lift");
        var parts = field.Components.Select(c => ExpressionSourceSerializer.Serialize(LevelSetBridge.Rename(c, names, 3, out _))).ToList();
        if (field.Dimension == 2) parts.Add("0");
        var wide = Graph3DDomainInterval.FromDoubles(-halfWidth, halfWidth);
        var flat = field.Dimension == 2 ? Graph3DDomainInterval.FromDoubles(0, 0) : wide;
        var scene = new Graph3DVectorField(id ?? "field:" + field.CanonicalText, parts[0], parts[1], parts[2], new(wide, wide, flat),
            Dependencies: new HashSet<string> { field.CanonicalText }, Revision: revision);
        return new(true, scene.Validate(), field.CanonicalText, revision);
    }
}
