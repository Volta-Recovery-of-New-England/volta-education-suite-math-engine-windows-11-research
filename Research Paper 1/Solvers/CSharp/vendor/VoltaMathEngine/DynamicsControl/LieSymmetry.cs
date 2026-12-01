using VoltaMathEngine.Calculus;
using FieldLinearAlgebra = VoltaMathEngine.Calculus.Amp.FieldLinearAlgebra;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>A first-order equation y′ = ω(x, y), with the branch chosen when it was solved for y′ from another form.</summary>
internal sealed record LieEquation(ExpressionNode Omega, string? Branch);

/// <summary>The residual of the linearized symmetry condition and whether it was decided to be identically zero.</summary>
internal sealed record LieCheck(ExpressionNode Residual, bool? Symmetry);

/// <summary>A generator X = ξ∂ₓ + η∂ᵧ found by the search, already checked by its own residual; trivial when η − ξω ≡ 0.</summary>
internal sealed record LieGenerator(ExpressionNode Xi, ExpressionNode Eta, bool? Verified, bool Trivial);

internal sealed record LieSearchResult(IReadOnlyList<LieGenerator> Generators, int Unknowns, int Degree);

/// <summary>
/// The reduction of y′ = ω by a symmetry: canonical coordinates r, s with X(r) = 0 and X(s) = 1, the reduced equation ds/dr = G(r), the solution
/// written as F(x, y) = C (or r = C when the reduced equation degenerates), an explicit y when one was found, and the substitution check.
/// </summary>
internal sealed record LieReduction(
    ExpressionNode R, ExpressionNode S, ExpressionNode? Reduced, ExpressionNode? Quadrature, ExpressionNode Invariant,
    ExpressionNode? Explicit, bool Degenerate, bool? Verified, string Route);

/// <summary>
/// Point symmetries of first-order ordinary differential equations: the linearized symmetry condition
/// η_x + (η_y − ξ_x)ω − ξ_y ω² − ξω_x − ηω_y = 0, an exact search over polynomial infinitesimals, and reduction to a quadrature in canonical coordinates.
/// A symmetry is claimed only when the residual is decided to be exactly zero, an empty search never means that no symmetry exists, and every reduction
/// is checked by substitution into the original equation.
/// </summary>
internal static class LieSymmetry
{
    internal const int MaximumSearchDegree = 4;

    internal const string ConstantName = "C";

    private const string PrimePlaceholder = "zz_lie_derivative";

    /// <summary>Reads ω from ω itself, from y′ = ω written with diff(y, x), or from any relation in x, y and diff(y, x), solved for the derivative.</summary>
    internal static LieEquation Equation(ExpressionNode node, string x, string y)
    {
        var dependentPrime = y + "_prime";
        foreach (var n in node.TraversePreOrder())
        {
            if (n is FunctionExpression { Name: "diff" } d && d.Arguments.Length >= 3 && !(Ex.TryRational(d.Arguments[2], out var order) && order == Rational.One))
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedOrder, "the symmetry analysis here takes first-order equations y′ = ω(x, y); second and higher order equations are not supported in this release.");
            if (n is SymbolExpression s && s.Name.StartsWith(dependentPrime, StringComparison.Ordinal) && s.Name != dependentPrime + "1")
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedOrder, "the symmetry analysis here takes first-order equations y′ = ω(x, y); second and higher order equations are not supported in this release.");
            if (n is FunctionExpression { Name: "vector" or "list" or "matrix" })
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedOrder, "systems of equations are not supported in this release; give one first-order equation y′ = ω(x, y).");
        }
        var marked = SymbolicTraversal.Replace(node, n => n switch
        {
            FunctionExpression { Name: "diff" } d when d.Arguments.Length >= 2 && d.Arguments[0] is SymbolExpression { } f && f.Name == y && d.Arguments[1] is SymbolExpression { } v && v.Name == x => Ex.Sym(PrimePlaceholder),
            SymbolExpression s when s.Name == dependentPrime + "1" => Ex.Sym(PrimePlaceholder),
            _ => null,
        });
        if (marked.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "diff" }))
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the only derivative the equation may contain is the derivative of {y} with respect to {x}.");
        if (marked is not BinaryExpression { Operator: "=" } relation)
        {
            if (Ex.Mentions(marked, PrimePlaceholder))
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "an expression with a derivative in it is not an equation; write it as a relation such as diff(y, x) = ω.");
            return new(marked, null);
        }
        if (relation.Left is SymbolExpression { Name: PrimePlaceholder } && !Ex.Mentions(relation.Right, PrimePlaceholder)) return new(relation.Right, null);
        if (relation.Right is SymbolExpression { Name: PrimePlaceholder } && !Ex.Mentions(relation.Left, PrimePlaceholder)) return new(relation.Left, null);
        if (!Ex.Mentions(relation, PrimePlaceholder))
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the relation does not contain the derivative of {y} with respect to {x}.");
        // A relation linear in y′, a y′ + b = 0, is solved exactly as y′ = −b/a.
        var difference = Ex.Sub(relation.Left, relation.Right);
        var slope = VariationalAlgebra.D(difference, PrimePlaceholder);
        if (!Ex.Mentions(slope, PrimePlaceholder) || VariationalAlgebra.IsIdenticallyZero(VariationalAlgebra.D(slope, PrimePlaceholder)) == true)
        {
            if (VariationalAlgebra.IsIdenticallyZero(slope) == true)
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the derivative cancels from the relation, so it does not define y′.");
            var rest = Ex.Substitute(difference, PrimePlaceholder, Ex.Int(0));
            return new(VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Neg(Ex.Div(rest, slope)))), null);
        }
        SolveResult solved;
        try { solved = EquationSolver.Solve(new SolverRequest(relation, [PrimePlaceholder])); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the relation could not be solved for the derivative ({ex.Message}).");
        }
        if (solved.Status != SolveStatus.Solved || solved.Solutions is not FiniteSolutionSet { Entries.Length: > 0 } set)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the relation could not be solved for the derivative in closed form; write it as diff(y, x) = ω.");
        var branches = set.Entries.Select(static e => e.Value).ToArray();
        var branch = branches.Length == 1 ? null
            : $"The relation was solved for {y}′ and has {branches.Length} branches, {string.Join("; ", branches.Select(static b => VariationalAlgebra.Text(b)))}; the first is used.";
        return new(branches[0], branch);
    }

    /// <summary>The residual η_x + (η_y − ξ_x)ω − ξ_y ω² − ξω_x − ηω_y, simplified, and whether it is identically zero.</summary>
    internal static LieCheck Check(ExpressionNode omega, string x, string y, ExpressionNode xi, ExpressionNode eta)
    {
        var raw = Residual(omega, x, y, xi, eta);
        var simplified = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(raw));
        var zero = VariationalAlgebra.IsIdenticallyZero(simplified);
        return new(zero == true ? Ex.Int(0) : simplified, zero);
    }

    internal static ExpressionNode Residual(ExpressionNode omega, string x, string y, ExpressionNode xi, ExpressionNode eta)
    {
        var etaX = VariationalAlgebra.D(eta, x);
        var etaY = VariationalAlgebra.D(eta, y);
        var xiX = VariationalAlgebra.D(xi, x);
        var xiY = VariationalAlgebra.D(xi, y);
        var omegaX = VariationalAlgebra.D(omega, x);
        var omegaY = VariationalAlgebra.D(omega, y);
        return Ex.Sub(
            Ex.Sub(Ex.Add(etaX, Ex.Mul(Ex.Sub(etaY, xiX), omega)), Ex.Mul(xiY, Ex.Pow(omega, 2))),
            Ex.Add(Ex.Mul(xi, omegaX), Ex.Mul(eta, omegaY)));
    }

    /// <summary>
    /// Every generator with ξ and η polynomials in x and y of total degree at most <paramref name="degree"/>, found exactly: the residual numerator is
    /// linear in the unknown coefficients, each coefficient of a monomial in x and y must vanish, and the rational nullspace is the family.
    /// </summary>
    internal static LieSearchResult Search(ExpressionNode omega, string x, string y, int degree)
    {
        if (degree < 0 || degree > MaximumSearchDegree)
            throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the search accepts polynomial degrees from 0 to {MaximumSearchDegree}.");
        if (RationalForm.TryFrom(omega) is null)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the polynomial search needs ω to be a rational function of x and y; for another ω, give a generator to liecheck or liesolve.");
        var monomials = MultiIndices.UpToDegree(2, degree).OrderByDescending(static a => a.Sum()).ToArray();
        // Columns: the ξ coefficients and then the η coefficients, each from the highest degree down, so the free columns of the reduced system, which
        // become the basis, are the low-degree coefficients.
        var columns = new List<(int Slot, int[] Alpha)>();
        for (var slot = 0; slot < 2; slot++)
            foreach (var alpha in monomials) columns.Add((slot, alpha));
        var names = Enumerable.Range(0, columns.Count).Select(static c => $"zz_lie_coefficient_{c}").ToArray();
        var (xi, eta) = Assemble(columns, x, y, c => Ex.Sym(names[c]));
        if (RationalForm.TryFrom(Residual(omega, x, y, xi, eta)) is not { } form)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the symmetry condition did not reduce to a rational function, so the linear system could not be formed.");

        var index = names.Select(static (n, i) => (n, i)).ToDictionary(static p => p.n, static p => p.i, StringComparer.Ordinal);
        var rows = new Dictionary<string, Rational[]>(StringComparer.Ordinal);
        foreach (var (monomial, value) in form.Numerator.Terms)
        {
            var column = -1;
            var rest = new List<string>();
            foreach (var (symbol, power) in monomial.Exponents.OrderBy(static p => p.Key, StringComparer.Ordinal))
            {
                if (index.TryGetValue(symbol, out var c))
                {
                    if (power != 1 || column >= 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the symmetry condition is not linear in the unknown coefficients.");
                    column = c;
                }
                else rest.Add($"{symbol}^{power}");
            }
            if (column < 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the symmetry condition has a part that does not depend on the generator.");
            var key = string.Join("*", rest);
            if (!rows.TryGetValue(key, out var row)) rows[key] = row = Enumerable.Repeat(Rational.Zero, columns.Count).ToArray();
            row[column] += value;
        }
        var matrix = new Rational[Math.Max(1, rows.Count), columns.Count];
        for (var i = 0; i < matrix.GetLength(0); i++)
            for (var j = 0; j < columns.Count; j++) matrix[i, j] = Rational.Zero;
        var r = 0;
        foreach (var row in rows.Values) { for (var j = 0; j < columns.Count; j++) matrix[r, j] = row[j]; r++; }

        var found = new List<LieGenerator>();
        foreach (var vector in FieldLinearAlgebra.Nullspace(matrix))
        {
            var (gx, gy) = Assemble(columns, x, y, c => Ex.Rat(vector[c]));
            gx = VariationalAlgebra.Display(VariationalAlgebra.Simplify(gx));
            gy = VariationalAlgebra.Display(VariationalAlgebra.Simplify(gy));
            // Re-checked from the generator alone, independently of the linear system that produced it.
            var check = Check(omega, x, y, gx, gy);
            var trivial = VariationalAlgebra.IsIdenticallyZero(Ex.Sub(gy, Ex.Mul(gx, omega))) == true;
            found.Add(new(gx, gy, check.Symmetry, trivial));
        }
        return new(found, columns.Count, degree);
    }

    private static (ExpressionNode Xi, ExpressionNode Eta) Assemble(List<(int Slot, int[] Alpha)> columns, string x, string y, Func<int, ExpressionNode> coefficient)
    {
        var sums = new ExpressionNode[] { Ex.Int(0), Ex.Int(0) };
        for (var c = 0; c < columns.Count; c++)
        {
            var (slot, alpha) = columns[c];
            ExpressionNode term = coefficient(c);
            if (alpha[0] > 0) term = Ex.Mul(term, alpha[0] == 1 ? Ex.Sym(x) : Ex.Pow(Ex.Sym(x), alpha[0]));
            if (alpha[1] > 0) term = Ex.Mul(term, alpha[1] == 1 ? Ex.Sym(y) : Ex.Pow(Ex.Sym(y), alpha[1]));
            sums[slot] = Ex.Add(sums[slot], term);
        }
        return (Ex.Tidy(sums[0]), Ex.Tidy(sums[1]));
    }

    /// <summary>
    /// Canonical coordinates for X = ξ∂ₓ + η∂ᵧ in the cases with a closed form: ξ ≡ 0 gives r = x, s = ∫dy/η; η ≡ 0 gives r = y, s = ∫dx/ξ; ξ = ξ(x)
    /// and η = η(y) give r = ∫dy/η − ∫dx/ξ, s = ∫dx/ξ. Each pair is checked by X(r) = 0 and X(s) = 1 before it is used.
    /// </summary>
    internal static (ExpressionNode R, ExpressionNode S, string Route) CanonicalCoordinates(ExpressionNode xi, ExpressionNode eta, string x, string y)
    {
        var xiZero = VariationalAlgebra.IsIdenticallyZero(xi) == true;
        var etaZero = VariationalAlgebra.IsIdenticallyZero(eta) == true;
        if (xiZero && etaZero)
            throw new DynamicsStop(DynamicsControlCodes.SingularVectorField, "X = 0 everywhere, so it generates no transformation and canonical coordinates are not defined.");
        ExpressionNode r, s;
        string route;
        if (xiZero)
        {
            (r, s, route) = (Ex.Sym(x), Integrate(Ex.Div(Ex.Int(1), eta), y), $"ξ = 0, so r = {x} and s = ∫ d{y}/η");
        }
        else if (etaZero)
        {
            (r, s, route) = (Ex.Sym(y), Integrate(Ex.Div(Ex.Int(1), xi), x), $"η = 0, so r = {y} and s = ∫ d{x}/ξ");
        }
        else if (!Ex.Mentions(xi, y) && !Ex.Mentions(eta, x))
        {
            s = Integrate(Ex.Div(Ex.Int(1), xi), x);
            r = Ex.Sub(Integrate(Ex.Div(Ex.Int(1), eta), y), s);
            route = $"ξ depends on {x} only and η on {y} only, so r = ∫ d{y}/η − ∫ d{x}/ξ and s = ∫ d{x}/ξ";
            // r = ln|Q| is invariant exactly when Q is, so a sum of logarithms is replaced by the product it stands for.
            if (ExponentiatedLogarithms(r) is { } product) { r = product; route += $", with r replaced by the invariant e^r with absolute values dropped"; }
        }
        else
        {
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedCanonicalCoordinates, "canonical coordinates are found here when ξ = 0, η = 0, or ξ depends on x only and η on y only; for other generators the characteristic equation dx/ξ = dy/η is not solved.");
        }
        r = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(r));
        s = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(s));
        var xr = Apply(xi, eta, r, x, y);
        var xs = Apply(xi, eta, s, x, y);
        if (VariationalAlgebra.IsIdenticallyZero(xr) != true || VariationalAlgebra.IsIdenticallyZero(Ex.Sub(xs, Ex.Int(1))) != true)
            throw new DynamicsStop(DynamicsControlCodes.Unverified, $"the canonical coordinates r = {VariationalAlgebra.Text(r)}, s = {VariationalAlgebra.Text(s)} were not confirmed to satisfy X(r) = 0 and X(s) = 1.");
        return (r, s, route);
    }

    private static ExpressionNode Apply(ExpressionNode xi, ExpressionNode eta, ExpressionNode f, string x, string y)
    {
        var g = Smooth(f);
        return Ex.Add(Ex.Mul(xi, VariationalAlgebra.D(g, x)), Ex.Mul(eta, VariationalAlgebra.D(g, y)));
    }

    /// <summary>
    /// The expression with every ln|u| replaced by ln u. The two have the same derivative u′/u wherever u ≠ 0, so derivatives, and the checks built
    /// from them, are unchanged; only the derivative is ever taken of this form.
    /// </summary>
    internal static ExpressionNode Smooth(ExpressionNode expression) => SymbolicTraversal.Replace(expression, static n =>
        n is FunctionExpression { Name: "ln" or "log", Arguments: [FunctionExpression { Name: "abs", Arguments: [var inner] }] } log ? new FunctionExpression(log.Name, [inner]) : null);

    private static ExpressionNode Integrate(ExpressionNode integrand, string variable)
    {
        var result = SymbolicIntegrator.Integrate(VariationalAlgebra.Simplify(integrand), variable);
        if (!result.IsExact)
            throw new DynamicsStop(DynamicsControlCodes.Unverified, $"no exact antiderivative of {VariationalAlgebra.Text(integrand)} with respect to {variable} was found, so the quadrature is left undone.");
        return Ex.Tidy(result.Antiderivative);
    }

    /// <summary>For r = Σ kᵢ ln(fᵢ) with integer kᵢ (the fᵢ possibly inside abs), the product Π fᵢ^kᵢ; null when r has another term.</summary>
    internal static ExpressionNode? ExponentiatedLogarithms(ExpressionNode r)
    {
        var factors = new List<(ExpressionNode Base, long Power)>();
        bool Collect(ExpressionNode node, long sign)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "+" } add: return Collect(add.Left, sign) && Collect(add.Right, sign);
                case BinaryExpression { Operator: "-" } sub: return Collect(sub.Left, sign) && Collect(sub.Right, -sign);
                case UnaryExpression { Operator: "-" } neg: return Collect(neg.Operand, -sign);
                case BinaryExpression { Operator: "*" } mul when Ex.TryRational(mul.Left, out var k) && k.Denominator == 1: return Collect(mul.Right, sign * (long)k.Numerator);
                case FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } log:
                    var argument = log.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } abs ? abs.Arguments[0] : log.Arguments[0];
                    factors.Add((argument, sign));
                    return true;
                default: return false;
            }
        }
        if (!Collect(r, 1) || factors.Count == 0) return null;
        ExpressionNode product = Ex.Int(1);
        foreach (var (b, p) in factors) product = Ex.Mul(product, p == 1 ? b : Ex.Pow(b, p));
        return Ex.Tidy(product);
    }

    /// <summary>Reduces y′ = ω by the symmetry X to a quadrature in canonical coordinates, solves it, and checks the solution in the original equation.</summary>
    internal static LieReduction Solve(ExpressionNode omega, string x, string y, ExpressionNode xi, ExpressionNode eta)
    {
        var check = Check(omega, x, y, xi, eta);
        if (check.Symmetry != true)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, check.Symmetry == false
                ? $"X is not a symmetry of the equation: the residual of the symmetry condition is {VariationalAlgebra.Text(check.Residual)}."
                : "whether X is a symmetry of the equation was not decided, so no reduction is claimed.");
        var (r, s, route) = CanonicalCoordinates(xi, eta, x, y);
        var (smoothR, smoothS) = (Smooth(r), Smooth(s));
        var numerator = VariationalAlgebra.Simplify(Ex.Add(VariationalAlgebra.D(smoothS, x), Ex.Mul(VariationalAlgebra.D(smoothS, y), omega)));
        var denominator = VariationalAlgebra.Simplify(Ex.Add(VariationalAlgebra.D(smoothR, x), Ex.Mul(VariationalAlgebra.D(smoothR, y), omega)));
        var constant = Ex.Sym(ConstantName);
        if (VariationalAlgebra.IsIdenticallyZero(denominator) == true)
        {
            // dr/dx = 0 along every solution: r itself is a first integral, and the solutions are its level curves.
            var explicitLevel = Checked(omega, x, y, SolveFor(Ex.Sub(smoothR, constant), y));
            var verifiedLevel = Verify(omega, x, y, Ex.Sub(r, constant));
            return new(r, s, null, null, r, explicitLevel, true, verifiedLevel, route);
        }
        var rho = "zz_lie_r";
        var reducedXy = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Div(numerator, denominator)));
        ExpressionNode reduced;
        if (Ex.Mentions(r, y))
        {
            var back = SolveFor(Ex.Sub(smoothR, Ex.Sym(rho)), y) ?? throw new DynamicsStop(DynamicsControlCodes.Unverified, $"r = {VariationalAlgebra.Text(r)} could not be solved for {y}, so the reduced equation was not written in r alone.");
            reduced = Ex.Substitute(reducedXy, y, back);
        }
        else
        {
            var back = SolveFor(Ex.Sub(smoothR, Ex.Sym(rho)), x) ?? throw new DynamicsStop(DynamicsControlCodes.Unverified, $"r = {VariationalAlgebra.Text(r)} could not be solved for {x}, so the reduced equation was not written in r alone.");
            reduced = Ex.Substitute(reducedXy, x, back);
        }
        reduced = RationalForm.TryFrom(reduced) is { } rationalReduced ? Ex.Tidy(rationalReduced.CancelSymbolFactors().ToExpression()) : VariationalAlgebra.RationalOverAtoms(reduced) ?? VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(reduced));
        reduced = EliminateSpurious(reduced, x);
        reduced = EliminateSpurious(reduced, y);
        if (Ex.Mentions(reduced, x) || Ex.Mentions(reduced, y))
            throw new DynamicsStop(DynamicsControlCodes.Unverified, $"the reduced equation ds/dr = {VariationalAlgebra.Text(reduced)} still depends on {x} or {y} after simplification, so the quadrature is not claimed.");
        var quadrature = Integrate(reduced, rho);
        var invariant = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Sub(s, Ex.Substitute(quadrature, rho, r))));
        var explicitSolution = Checked(omega, x, y, SolveFor(Ex.Sub(Smooth(invariant), constant), y));
        var verified = Verify(omega, x, y, Ex.Sub(invariant, constant));
        var r0 = Ex.Sym("r");
        return new(r, s, Ex.Substitute(reduced, rho, r0), Ex.Substitute(quadrature, rho, r0), invariant, explicitSolution, false, verified, route);
    }

    /// <summary>
    /// Removes a variable that appears in the expression only through a common factor that cancels, such as x³ above and below. The variable is set to
    /// a sample value, and the result is kept only when the difference from the original is proved identically zero, so a genuine dependence stays.
    /// </summary>
    private static ExpressionNode EliminateSpurious(ExpressionNode expression, string variable)
    {
        if (!Ex.Mentions(expression, variable)) return expression;
        foreach (var sample in new[] { 1, 2, 3 })
        {
            ExpressionNode candidate;
            try
            {
                candidate = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Substitute(expression, variable, LiteralExpression.Integer(sample))));
                candidate = RationalForm.TryFrom(candidate) is { } form ? Ex.Tidy(form.CancelSymbolFactors().ToExpression()) : candidate;
            }
            catch (Exception exception) when (exception is ArithmeticException or InvalidOperationException or ArgumentException)
            {
                continue;
            }
            if (Ex.Mentions(candidate, variable)) continue;
            if (VariationalAlgebra.IsIdenticallyZero(Ex.Sub(expression, candidate)) == true) return candidate;
        }
        return expression;
    }

    /// <summary>
    /// The single solution of expression = 0 for the variable, or null. An equation linear in the variable once its denominator is cleared is solved
    /// directly; otherwise the equation solver is asked, and a conditional answer is used only when every branch that has a solution gives the same one.
    /// Every use of the result is checked afterwards by substitution, so a root brought in by clearing a denominator cannot pass unnoticed.
    /// </summary>
    private static ExpressionNode? SolveFor(ExpressionNode expression, string variable)
    {
        if (!Ex.Mentions(expression, variable)) return null;
        try
        {
            var cleared = RationalForm.TryFrom(expression) is { } form ? form.Numerator.ToDisplayExpression() : VariationalAlgebra.ClearedNumerator(expression) ?? expression;
            var slope = VariationalAlgebra.D(cleared, variable);
            if (!Ex.Mentions(slope, variable) && VariationalAlgebra.IsIdenticallyZero(slope) == false)
                return VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Neg(Ex.Div(Ex.Substitute(cleared, variable, Ex.Int(0)), slope))));
        }
        catch (VariationsStop) { }
        try
        {
            var result = EquationSolver.Solve(new SolverRequest(new BinaryExpression("=", expression, Ex.Int(0)), [variable]));
            if (result.Status != SolveStatus.Solved) return null;
            var values = new List<ExpressionNode>();
            void Collect(SolutionSet set)
            {
                switch (set)
                {
                    case FiniteSolutionSet finite: values.AddRange(finite.Entries.Select(static e => e.Value)); break;
                    case ConditionalSolutionSet conditional: foreach (var branch in conditional.Branches) Collect(branch.Solutions); break;
                    case EmptySolutionSet: break;
                    default: values.Add(Ex.Sym(variable)); break;
                }
            }
            Collect(result.Solutions);
            var distinct = values.DistinctBy(static v => v.CanonicalForm).ToArray();
            return distinct is [var only] && !Ex.Mentions(only, variable) ? only : null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
    }

    /// <summary>An explicit solution y(x) is kept only when y′ − ω is decided to be identically zero after substituting it.</summary>
    private static ExpressionNode? Checked(ExpressionNode omega, string x, string y, ExpressionNode? solution)
    {
        if (solution is null) return null;
        try
        {
            var difference = Ex.Sub(VariationalAlgebra.D(solution, x), Ex.Substitute(omega, y, solution));
            return VariationalAlgebra.IsIdenticallyZero(difference) == true ? solution : null;
        }
        catch (VariationsStop) { return null; }
    }

    /// <summary>The level curves of F solve y′ = ω exactly when F_x + F_y ω ≡ 0, which is −F_x/F_y − ω ≡ 0 wherever F_y ≠ 0.</summary>
    private static bool? Verify(ExpressionNode omega, string x, string y, ExpressionNode level)
    {
        try
        {
            var smooth = Smooth(level);
            var fy = VariationalAlgebra.D(smooth, y);
            if (VariationalAlgebra.IsIdenticallyZero(fy) == true) return false;
            return VariationalAlgebra.IsIdenticallyZero(Ex.Add(VariationalAlgebra.D(smooth, x), Ex.Mul(fy, omega)));
        }
        catch (VariationsStop) { return null; }
    }
}
