using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>A generator ξ ∂x + Σ η_i ∂y_i with a gauge term Φ, and what Noether's theorem makes of it for one Lagrangian.</summary>
internal sealed record NoetherCheck(
    ExpressionNode Xi,
    IReadOnlyList<ExpressionNode> Eta,
    ExpressionNode Phi,
    ExpressionNode SymmetryCondition,
    ZeroDecision Symmetry,
    ExpressionNode Conserved,
    VariationsCondition Identity);

internal sealed record NoetherSearchResult(IReadOnlyList<NoetherCheck> Symmetries, int Unknowns, IReadOnlyList<string> Notes);

/// <summary>
/// Noether's theorem for J[y] = ∫ L dx. A generator is a variational symmetry when pr X(L) + L D(ξ) = D(Φ), where pr X is the prolonged generator with
/// η^(j) = D^j(Q) + ξ y_(j+1) and Q = η − y′ ξ is the characteristic. The conserved quantity is I = ξ L + Σ_m p_m D^m(Q) − Φ, with p_m the boundary
/// coefficients of the first variation. Both are checked by the identity pr X(L) + L D(ξ) − D(Φ) = Σ Q E(L) + D(I), which holds for every generator, so
/// the conserved quantity is conserved along every extremal exactly when the symmetry condition vanishes.
/// </summary>
internal static class Noether
{
    /// <summary>The highest total degree the symmetry search accepts for ξ and η.</summary>
    internal const int MaximumSearchDegree = 3;

    /// <summary>The most unknown coefficients the symmetry search accepts.</summary>
    internal const int MaximumSearchUnknowns = 160;

    internal static NoetherCheck Check(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> expressions, ExpressionNode xi, IReadOnlyList<ExpressionNode> eta, ExpressionNode phi)
    {
        var (condition, conserved, characteristic) = Build(lagrangian, space, xi, eta, phi);
        var symmetry = VariationalAlgebra.DecideZero(condition);
        return new(xi, eta, phi, condition, symmetry, conserved, Identity(space, condition, conserved, characteristic, expressions));
    }

    private static (ExpressionNode Condition, ExpressionNode Conserved, ExpressionNode[] Characteristic) Build(
        ExpressionNode lagrangian, JetSpace space, ExpressionNode xi, IReadOnlyList<ExpressionNode> eta, ExpressionNode phi)
    {
        var condition = Ex.Add(Ex.Mul(xi, JetSpace.Partial(lagrangian, space.Independent)), Ex.Mul(lagrangian, space.Total(xi)));
        condition = Ex.Sub(condition, space.Total(phi));
        var conserved = Ex.Sub(Ex.Mul(xi, lagrangian), phi);
        var characteristic = new ExpressionNode[space.Unknowns.Count];
        for (var i = 0; i < space.Unknowns.Count; i++)
        {
            var u = space.Unknowns[i];
            var k = Math.Max(0, space.OrderIn(lagrangian, u));
            characteristic[i] = JetSpace.Compact(Ex.Sub(eta[i], Ex.Mul(JetSpace.Jet(u, 1), xi)));
            var derivatives = new ExpressionNode[k + 1];
            derivatives[0] = characteristic[i];
            for (var m = 1; m <= k; m++) derivatives[m] = space.Total(derivatives[m - 1]);
            for (var j = 0; j <= k; j++)
            {
                var name = JetSpace.Name(u, j);
                if (!Ex.Mentions(lagrangian, name)) continue;
                var prolonged = JetSpace.Compact(Ex.Add(derivatives[j], Ex.Mul(xi, JetSpace.Jet(u, j + 1))));
                condition = Ex.Add(condition, Ex.Mul(JetSpace.Partial(lagrangian, name), prolonged));
            }
            for (var m = 0; m < k; m++)
                conserved = Ex.Add(conserved, Ex.Mul(space.BoundaryCoefficient(lagrangian, u, m), derivatives[m]));
        }
        return (JetSpace.Compact(condition), JetSpace.Compact(conserved), characteristic);
    }

    /// <summary>Checks pr X(L) + L D(ξ) − D(Φ) − Σ Q E(L) − D(I) = 0 exactly. It ties the conserved quantity to the symmetry condition and the equations.</summary>
    internal static VariationsCondition Identity(JetSpace space, ExpressionNode condition, ExpressionNode conserved, ExpressionNode[] characteristic, IReadOnlyList<ExpressionNode> expressions)
    {
        const string name = "Noether identity";
        ExpressionNode residual = Ex.Sub(condition, space.Total(conserved));
        for (var i = 0; i < characteristic.Length; i++) residual = Ex.Sub(residual, Ex.Mul(characteristic[i], expressions[i]));
        var decision = VariationalAlgebra.DecideZero(JetSpace.Compact(residual));
        const string what = "the symmetry condition equals the characteristic times the Euler–Lagrange expression plus the total derivative of the conserved quantity";
        return decision.Value switch
        {
            true => VariationsCondition.Exact(name, what),
            false => new(name, VariationsDisposition.Failed, decision.Status, $"{what} fails, so the conserved quantity is wrong"),
            null => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"whether {what} could not be decided"),
        };
    }

    /// <summary>
    /// Every point symmetry with ξ and each η_i polynomials of total degree at most d in x and the unknowns, and Φ of degree at most d + 1. The symmetry
    /// condition is linear in the unknown coefficients, so clearing the denominator of L and equating the coefficient of every monomial in x and the jets
    /// to zero gives a linear system over the rationals, and its exact null space is the complete set of such symmetries.
    /// </summary>
    internal static NoetherSearchResult Search(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> expressions, int degree)
    {
        if (RationalForm.TryFrom(lagrangian) is null)
            throw new VariationsStop(VariationsDisposition.Refused, "the search needs a Lagrangian that is a rational function of x and the derivatives; for another Lagrangian, give a generator to noether to check it");
        if (degree < 0 || degree > MaximumSearchDegree)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the search accepts degrees from 0 to {MaximumSearchDegree}");

        string[] variables = [space.Independent, .. space.Unknowns];
        var generatorMonomials = MultiIndices.UpToDegree(variables.Length, degree);
        var gaugeMonomials = MultiIndices.UpToDegree(variables.Length, degree + 1).Where(static a => a.Sum() > 0).ToArray();
        var unknownCount = gaugeMonomials.Length + (1 + space.Unknowns.Count) * generatorMonomials.Count;
        if (unknownCount > MaximumSearchUnknowns)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the ansatz has {unknownCount} unknown coefficients and the search accepts {MaximumSearchUnknowns}; lower the degree");

        // Columns: the gauge coefficients first, then the generator coefficients from the highest degree down, so the free columns of the reduced system,
        // which become the basis, are the low-degree generator coefficients.
        var columns = new List<(int Slot, int[] Alpha)>();
        foreach (var alpha in gaugeMonomials) columns.Add((-1, alpha));
        for (var slot = 0; slot <= space.Unknowns.Count; slot++)
            foreach (var alpha in generatorMonomials.OrderByDescending(static a => a.Sum())) columns.Add((slot, alpha));
        var coefficientNames = Enumerable.Range(0, columns.Count).Select(static c => $"zz_coefficient_{c}").ToArray();

        var symbolic = Assemble(columns, variables, c => Ex.Sym(coefficientNames[c]), space.Unknowns.Count);
        var (condition, _, _) = Build(lagrangian, space, symbolic.Xi, symbolic.Eta, symbolic.Phi);
        if (RationalForm.TryFrom(condition) is not { } form)
            throw new VariationsStop(VariationsDisposition.Unknown, "the symmetry condition did not reduce to a rational function, so the linear system could not be formed");

        var index = coefficientNames.Select(static (n, i) => (n, i)).ToDictionary(static p => p.n, static p => p.i, StringComparer.Ordinal);
        var rows = new Dictionary<string, Rational[]>(StringComparer.Ordinal);
        foreach (var (monomial, value) in form.Numerator.Terms)
        {
            var column = -1;
            var rest = new List<string>();
            foreach (var (symbol, power) in monomial.Exponents.OrderBy(static p => p.Key, StringComparer.Ordinal))
            {
                if (index.TryGetValue(symbol, out var c))
                {
                    if (power != 1 || column >= 0) throw new VariationsStop(VariationsDisposition.Unknown, "the symmetry condition is not linear in the unknown coefficients");
                    column = c;
                }
                else rest.Add($"{symbol}^{power}");
            }
            if (column < 0) throw new VariationsStop(VariationsDisposition.Unknown, "the symmetry condition has a part that does not depend on the generator");
            var key = string.Join("*", rest);
            if (!rows.TryGetValue(key, out var row)) rows[key] = row = Enumerable.Repeat(Rational.Zero, columns.Count).ToArray();
            row[column] += value;
        }

        var matrix = new Rational[Math.Max(1, rows.Count), columns.Count];
        for (var i = 0; i < matrix.GetLength(0); i++)
            for (var j = 0; j < columns.Count; j++) matrix[i, j] = Rational.Zero;
        var r = 0;
        foreach (var row in rows.Values) { for (var j = 0; j < columns.Count; j++) matrix[r, j] = row[j]; r++; }

        var found = new List<NoetherCheck>();
        foreach (var vector in FieldLinearAlgebra.Nullspace(matrix))
        {
            var generator = Assemble(columns, variables, c => Ex.Rat(vector[c]), space.Unknowns.Count);
            // Re-checked from the generator alone, independently of the linear system that produced it.
            found.Add(Check(lagrangian, space, expressions, Tidy(generator.Xi), [.. generator.Eta.Select(Tidy)], Tidy(generator.Phi)));
        }
        var notes = new List<string>
        {
            $"The search covers every generator with ξ and η polynomials of degree at most {degree} in {string.Join(", ", variables)} and Φ of degree at most {degree + 1}: {unknownCount} unknown coefficients, solved exactly over the rationals, so no symmetry of that form is missed.",
            "Symmetries whose generator depends on derivatives, such as the one behind the Runge–Lenz vector of the Kepler problem, are outside this search; give such a generator to noether to check it.",
        };
        var parameters = Ex.FreeSymbols(lagrangian).Where(s => s != space.Independent && !space.IsJet(s, out _, out _)).OrderBy(static s => s, StringComparer.Ordinal).ToArray();
        if (parameters.Length > 0)
            notes.Add($"The parameter{(parameters.Length == 1 ? "" : "s")} {string.Join(", ", parameters)} {(parameters.Length == 1 ? "is" : "are")} treated as symbols, so a symmetry found holds for every value; one that exists only for a special value is not found.");
        return new(found, unknownCount, notes);
    }

    private static ExpressionNode Tidy(ExpressionNode expression) => VariationalAlgebra.Display(JetSpace.Compact(expression));

    private static (ExpressionNode Xi, ExpressionNode[] Eta, ExpressionNode Phi) Assemble(
        List<(int Slot, int[] Alpha)> columns, string[] variables, Func<int, ExpressionNode> coefficient, int unknowns)
    {
        var sums = Enumerable.Range(0, unknowns + 2).Select(static _ => (ExpressionNode)Ex.Int(0)).ToArray();
        for (var c = 0; c < columns.Count; c++)
        {
            var (slot, alpha) = columns[c];
            ExpressionNode term = coefficient(c);
            for (var v = 0; v < variables.Length; v++)
                if (alpha[v] > 0) term = Ex.Mul(term, alpha[v] == 1 ? Ex.Sym(variables[v]) : Ex.Pow(Ex.Sym(variables[v]), alpha[v]));
            var target = slot < 0 ? unknowns + 1 : slot;
            sums[target] = Ex.Add(sums[target], term);
        }
        return (sums[0], sums[1..(unknowns + 1)], sums[unknowns + 1]);
    }

    internal static string Describe(NoetherCheck check, JetSpace space)
    {
        var parts = new List<string> { $"ξ = {VariationalAlgebra.Text(check.Xi)}" };
        for (var i = 0; i < space.Unknowns.Count; i++)
            parts.Add($"η{(space.Unknowns.Count == 1 ? "" : "_" + space.Unknowns[i])} = {VariationalAlgebra.Text(check.Eta[i])}");
        if (!Ex.IsZero(Ex.Tidy(check.Phi))) parts.Add($"Φ = {VariationalAlgebra.Text(check.Phi)}");
        return string.Join(", ", parts);
    }

    internal static string Text(ExpressionNode expression) => ReadableMathFormatter.Format(VariationalAlgebra.Display(expression));
}
