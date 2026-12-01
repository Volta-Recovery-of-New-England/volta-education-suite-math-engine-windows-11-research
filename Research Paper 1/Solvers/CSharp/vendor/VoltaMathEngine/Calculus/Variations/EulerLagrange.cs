using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>The Euler–Lagrange system of a functional J[y] = ∫ L dx with the checks made on it.</summary>
internal sealed record EulerLagrangeSystem(
    JetSpace Space,
    ExpressionNode Lagrangian,
    int LagrangianOrder,
    IReadOnlyList<ExpressionNode> Expressions,
    IReadOnlyList<VariationsCondition> Conditions,
    IReadOnlyList<string> Notes)
{
    /// <summary>The order of the equations when the highest derivative actually occurs, 2k for a Lagrangian of order k.</summary>
    internal int EquationOrder => 2 * LagrangianOrder;
}

/// <summary>
/// The first variation and the Euler–Lagrange (Euler–Poisson) equations of J[y] = ∫ L(x, y, y′, …, y^(k)) dx. The equations are the Euler operator applied
/// to L; the derivation is replayed by checking the integration-by-parts identity Σ_j ∂L/∂y_j η^(j) = E(L) η + D(B) exactly in the jets of y and η, which
/// ties the interior term and the boundary term together. A solution of the equations is a stationary function; whether it is a minimum is a separate question.
/// </summary>
internal static class EulerLagrange
{
    internal static EulerLagrangeSystem Derive(ExpressionNode lagrangian, JetSpace space, int smoothness)
    {
        var k = space.Order(lagrangian);
        if (smoothness < 2 * k)
            throw new VariationsStop(VariationsDisposition.Refused,
                $"the Lagrangian has derivatives of order {k}, so the strong form of the Euler–Lagrange equation needs admissible functions in C^{2 * k}; the declared class is C^{smoothness}");

        IReadOnlyList<ExpressionNode> expressions;
        try { expressions = [.. space.Unknowns.Select(u => space.Euler(lagrangian, u))]; }
        catch (VariationsStop stop) when (stop.Disposition == VariationsDisposition.Refused)
        {
            throw new VariationsStop(VariationsDisposition.Refused, $"the Lagrangian must be differentiable to order {2 * k} on the admissible class: {stop.Message}");
        }

        var conditions = new List<VariationsCondition> { FirstVariationIdentity(lagrangian, space, expressions) };
        var notes = new List<string>();
        var unknownList = string.Join(", ", space.Unknowns);
        var jets = space.Unknowns.Count == 1
            ? $"vector({string.Join(", ", Enumerable.Range(0, 2 * k + 1).Select(j => JetSpace.Name(space.Unknowns[0], j)))})"
            : "the jets of each unknown";
        notes.Add(k == 0
            ? "The Lagrangian has no derivatives, so the condition is algebraic, not a differential equation."
            : $"Order {2 * k} in {unknownList}, written with {JetSpace.Name(space.Unknowns[0], 1)} for the first derivative and so on, which odeorder and odereduce read with the unknowns {jets}.");
        notes.Add("A function that satisfies these equations is stationary. Whether it is a minimum needs the second variation.");

        var nullDecisions = expressions.Select(VariationalAlgebra.DecideZero).ToArray();
        if (nullDecisions.All(static d => d.Value == true))
            notes.Add("The Euler–Lagrange expression is identically zero, decided exactly: L is a null Lagrangian, and every admissible function is stationary.");

        if (k > 0) conditions.Add(HighestDerivativeCoefficient(lagrangian, space, k));

        if (space.Unknowns.Count == 1 && k == 1)
        {
            var y = space.Unknowns[0];
            // y2 = 0 making the equation vanish identically means every straight line is an extremal; substitution decides it exactly.
            var withoutCurvature = Ex.Substitute(expressions[0], JetSpace.Name(y, 2), Ex.Int(0));
            if (Ex.Mentions(expressions[0], JetSpace.Name(y, 2)) && VariationalAlgebra.DecideZero(withoutCurvature).Value == true)
                notes.Add($"Setting {JetSpace.Name(y, 2)} = 0 makes the equation vanish identically, decided exactly, so every straight line {y} = c1 {space.Independent} + c2 is an extremal.");
            if (VariationalAlgebra.DecideZero(JetSpace.Partial(lagrangian, space.Independent)).Value == true)
                notes.Add($"L does not depend on {space.Independent} explicitly, so the Beltrami quantity L − {JetSpace.Name(y, 1)} ∂L/∂{JetSpace.Name(y, 1)} is constant along every extremal. noether derives it and checks it.");
        }
        return new(space, lagrangian, k, expressions, conditions, notes);
    }

    /// <summary>
    /// Checks Σ_u Σ_j ∂L/∂u_j η_u,j − Σ_u E_u(L) η_u − D(Σ_u Σ_m p_u,m η_u,m) = 0 exactly, with η a second set of jets. This is the integration by parts
    /// that produces both the equations and the boundary term, so it is false if either is wrong.
    /// </summary>
    internal static VariationsCondition FirstVariationIdentity(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> expressions)
    {
        const string name = "first variation";
        var variations = space.Unknowns.Select(static u => $"zz_variation_of_{u}").ToArray();
        var extended = new JetSpace(space.Independent, [.. space.Unknowns, .. variations]);
        ExpressionNode integrand = Ex.Int(0), interior = Ex.Int(0), boundary = Ex.Int(0);
        for (var i = 0; i < space.Unknowns.Count; i++)
        {
            var u = space.Unknowns[i];
            var k = Math.Max(0, space.OrderIn(lagrangian, u));
            for (var j = 0; j <= k; j++) integrand = Ex.Add(integrand, Ex.Mul(JetSpace.Partial(lagrangian, JetSpace.Name(u, j)), JetSpace.Jet(variations[i], j)));
            interior = Ex.Add(interior, Ex.Mul(expressions[i], JetSpace.Jet(variations[i], 0)));
            for (var m = 0; m < k; m++) boundary = Ex.Add(boundary, Ex.Mul(space.BoundaryCoefficient(lagrangian, u, m), JetSpace.Jet(variations[i], m)));
        }
        ZeroDecision decision;
        try { decision = VariationalAlgebra.DecideZero(Ex.Sub(Ex.Sub(integrand, interior), extended.Total(boundary))); }
        catch (VariationsStop stop) { return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"the identity could not be formed ({stop.Message})"); }
        return decision.Value switch
        {
            true => VariationsCondition.Exact(name, "δJ = ∫ Σ E(L) η dx plus the boundary term, checked exactly as an identity in the derivatives of y and of the variation η"),
            false => new(name, VariationsDisposition.Failed, decision.Status, "the integrand of δJ differs from the Euler–Lagrange term plus the derivative of the boundary term"),
            _ => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "the integration-by-parts identity could not be decided exactly for this Lagrangian"),
        };
    }

    /// <summary>
    /// The coefficient of the highest derivative, ∂²L/∂y_k² (a Hessian determinant for several unknowns). Identically zero means the equation is not of order 2k
    /// and cannot be solved for the highest derivative. Not identically zero is all that is decided: it may still vanish along a particular curve.
    /// </summary>
    private static VariationsCondition HighestDerivativeCoefficient(ExpressionNode lagrangian, JetSpace space, int k)
    {
        const string name = "highest-derivative coefficient";
        var tops = space.Unknowns.Select(u => JetSpace.Name(u, k)).ToArray();
        var hessian = tops.Select(a => tops.Select(b => JetSpace.Partial(JetSpace.Partial(lagrangian, a), b)).ToArray()).ToArray();
        if (hessian.Length > 3) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "the Hessian determinant is formed for at most three unknowns");
        var determinant = JetSpace.Compact(Determinant(hessian));
        var what = tops.Length == 1 ? $"∂²L/∂{tops[0]}²" : "the Hessian determinant of L in " + string.Join(", ", tops);
        var shown = ReadableMathFormatter.Format(VariationalAlgebra.Display(determinant));
        if (Ex.TryRational(determinant, out var constant))
            return constant == Rational.Zero
                ? new(name, VariationsDisposition.Failed, AmpStatus.Exact, $"{what} is identically zero, so the equation is not of order {2 * k} and cannot be solved for the highest derivative")
                : VariationsCondition.Exact(name, $"{what} = {shown}, a nonzero constant, so the equation can be solved for the highest derivative everywhere");
        var decision = VariationalAlgebra.DecideZero(determinant);
        return decision.Value switch
        {
            true => new(name, VariationsDisposition.Failed, AmpStatus.Exact, $"{what} is identically zero, so the equation is not of order {2 * k} and cannot be solved for the highest derivative"),
            false => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"{what} = {shown} is not identically zero, but where it vanishes along a curve the equation cannot be solved for the highest derivative; that it vanishes nowhere is not decided"),
            _ => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"whether {what} = {shown} vanishes could not be decided"),
        };
    }

    internal static ExpressionNode Determinant(ExpressionNode[][] m) => m.Length switch
    {
        1 => m[0][0],
        2 => Ex.Sub(Ex.Mul(m[0][0], m[1][1]), Ex.Mul(m[0][1], m[1][0])),
        _ => Ex.Add(Ex.Sub(Ex.Mul(m[0][0], Ex.Sub(Ex.Mul(m[1][1], m[2][2]), Ex.Mul(m[1][2], m[2][1]))),
                           Ex.Mul(m[0][1], Ex.Sub(Ex.Mul(m[1][0], m[2][2]), Ex.Mul(m[1][2], m[2][0])))),
                    Ex.Mul(m[0][2], Ex.Sub(Ex.Mul(m[1][0], m[2][1]), Ex.Mul(m[1][1], m[2][0])))),
    };

    internal static ExpressionNode Equation(ExpressionNode left, ExpressionNode right) => new BinaryExpression("=", left, right);
}

/// <summary>
/// The Euler–Lagrange equation of a first-order Lagrangian in several independent variables, ∂L/∂u − Σ_i D_i(∂L/∂u_(x_i)) = 0. It is a partial differential
/// equation, produced and not solved. Jets are written u_x for ∂u/∂x and u_xy for ∂²u/∂x∂y, with the variables in the order they were listed.
/// </summary>
internal static class FieldEulerLagrange
{
    internal static (ExpressionNode Expression, IReadOnlyList<string> Notes) Derive(ExpressionNode lagrangian, IReadOnlyList<string> variables, string unknown, int smoothness)
    {
        if (variables.Any(static v => v.Length != 1))
            throw new VariationsStop(VariationsDisposition.Refused, "with several independent variables, name each with one letter, so the derivative u_xy is unambiguous");
        if (smoothness < 2) throw new VariationsStop(VariationsDisposition.Refused, $"the strong form needs admissible functions in C^2; the declared class is C^{smoothness}");
        string First(int i) => $"{unknown}_{variables[i]}";
        string Second(int i, int j) => $"{unknown}_{variables[Math.Min(i, j)]}{variables[Math.Max(i, j)]}";
        foreach (var symbol in Ex.FreeSymbols(lagrangian))
            if (symbol.StartsWith(unknown + "_", StringComparison.Ordinal) && !Enumerable.Range(0, variables.Count).Any(i => First(i) == symbol))
                throw new VariationsStop(VariationsDisposition.Refused, $"{symbol} is not a first derivative of {unknown}; only first-order Lagrangians are supported in several variables");

        ExpressionNode TotalIn(ExpressionNode f, int i)
        {
            var sum = Ex.Add(JetSpace.Partial(f, variables[i]), Ex.Mul(JetSpace.Partial(f, unknown), Ex.Sym(First(i))));
            for (var j = 0; j < variables.Count; j++) sum = Ex.Add(sum, Ex.Mul(JetSpace.Partial(f, First(j)), Ex.Sym(Second(j, i))));
            return JetSpace.Compact(sum);
        }

        var expression = JetSpace.Partial(lagrangian, unknown);
        for (var i = 0; i < variables.Count; i++) expression = Ex.Sub(expression, TotalIn(JetSpace.Partial(lagrangian, First(i)), i));
        expression = JetSpace.Compact(expression);
        return (expression,
        [
            $"Written with {First(0)} for ∂{unknown}/∂{variables[0]} and {Second(0, 0)} for the second derivative.",
            "A function that satisfies this equation is stationary. Whether it is a minimum needs the second variation.",
        ]);
    }
}
