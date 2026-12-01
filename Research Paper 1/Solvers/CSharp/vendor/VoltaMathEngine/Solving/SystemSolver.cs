using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>One solution of a system: a value for each unknown, in the order of <see cref="TupleSolutionSet.Unknowns"/>.</summary>
public sealed record SolutionTuple(ImmutableArray<SolutionEntry> Values, SolutionVerification Verification);

/// <summary>Finitely many solutions of a system, each a tuple of values.</summary>
public sealed record TupleSolutionSet(ImmutableArray<string> Unknowns, ImmutableArray<SolutionTuple> Tuples) : SolutionSet;

/// <summary>A solution set described by free parameters, one component per unknown.</summary>
public sealed record ParametricTupleSolutionSet(ImmutableArray<string> Unknowns, ImmutableArray<ExpressionNode> Components, ImmutableArray<BoundParameter> Parameters) : SolutionSet;

/// <summary>
/// Systems of equations. A single linear equation gives a parametric family. Systems with two or more linear equations belong to
/// the matrix provider. Polynomial systems are solved by substitution when an equation is linear in an unknown, and by a resultant
/// when two unknowns remain. Anything beyond polynomial form needs the numerical provider.
/// </summary>
public static class SystemSolver
{
    private sealed class NeedsProvider(string id) : Exception(id) { public string Id { get; } = id; }
    private sealed class Declined(string reason) : Exception(reason) { }

    private sealed record Value(ExpressionNode Expression, double Approximation, Rational? Exact);

    private const int MaximumSylvesterSize = 8;

    public static IReadOnlyList<ExpressionNode> Equations(ExpressionNode relation)
    {
        var list = new List<ExpressionNode>();
        void Walk(ExpressionNode node)
        {
            if (node is BinaryExpression { Operator: "and" or "&&" } conjunction) { Walk(conjunction.Left); Walk(conjunction.Right); }
            else list.Add(node);
        }
        Walk(relation);
        return list;
    }

    public static SolveResult Solve(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        const string Id = "system";
        if (request.Domain != SolveDomain.Real) return SolveResult.Unsupported(request, Id, "Systems are solved in the real domain only.");
        if (StructuralProviders.FirstRequired(request.Relation) is { } structural) return SolveResult.ProviderMissing(request, "structural-form", structural);

        var originals = new List<(ExpressionNode Left, ExpressionNode Right)>();
        foreach (var node in Equations(request.Relation))
        {
            if (node is BinaryExpression { Operator: "=" or "==" } equality) originals.Add((equality.Left, equality.Right));
            else return SolveResult.Unsupported(request, Id, "Every member of a system must be an equation.");
        }
        var unknowns = request.Targets.ToList();
        var parameters = request.FreeParameters;

        var polynomials = new List<SparsePolynomial>();
        foreach (var (left, right) in originals)
        {
            if (!TryPolynomial(Sub(left, right), out var polynomial))
                return SolveResult.ProviderMissing(request, "numerical-system", SolverProviders.NumericalRootMethods);
            polynomials.Add(polynomial);
        }
        var steps = new List<SolveStep>();
        var live = polynomials.Where(static p => !p.IsZero).ToList();
        if (live.Any(static p => p.TotalDegree == 0))
            return Finish(request, new EmptySolutionSet(), steps, "The equations contradict each other.");
        if (live.Count == 0) return Finish(request, new UniversalSolutionSet(), steps, "Every equation is an identity.");

        var linear = live.All(static p => p.TotalDegree <= 1);
        if (linear)
        {
            if (live.Count == 1 && unknowns.Count >= 2) return SingleLinear(request, live[0], unknowns, steps);
        }
        if (parameters.Count > 0)
            return SolveResult.Unsupported(request, Id, "A nonlinear system with free parameters is not supported.");

        try
        {
            var gaps = new List<string>();
            var tuples = SolveRecursive(live, unknowns, steps, request, gaps);
            return Package(request, originals, unknowns, tuples, steps, gaps);
        }
        catch (NeedsProvider missing)
        {
            return SolveResult.ProviderMissing(request, "system-elimination", missing.Id);
        }
        catch (Declined declined)
        {
            return SolveResult.Unsupported(request, Id, declined.Message);
        }
    }

    private static SolveResult Finish(SolverRequest request, SolutionSet set, List<SolveStep> steps, string note)
        => new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, "system", steps: steps, completenessNote: note);

    // ---- one linear equation ----

    private static SolveResult SingleLinear(SolverRequest request, SparsePolynomial polynomial, List<string> unknowns, List<SolveStep> steps)
    {
        var present = unknowns.Where(u => polynomial.DegreeIn(u) > 0).ToList();
        if (present.Count == 0) return Finish(request, new EmptySolutionSet(), steps, "The equation does not involve the unknowns.");
        var lead = present[0];
        var coefficient = polynomial.CoefficientOf(lead, 1);
        if (!Isolation.IsConstant(coefficient))
            return SolveResult.Unsupported(request, "parametric-linear-system", "The leading coefficient depends on a parameter.");
        var taken = Symbols(request.Relation).ToList();
        var parameters = new List<BoundParameter>();
        var assignment = new Dictionary<string, ExpressionNode>();
        foreach (var other in unknowns.Where(u => u != lead))
        {
            var name = EquationSolver.FreshParameter(taken.Concat(parameters.Select(p => p.Name)));
            parameters.Add(new(name, ParameterRole.Real));
            assignment[other] = Sym(name);
        }
        var c = Isolation.ConstantOf(coefficient);
        var rest = polynomial.Subtract(SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [lead] = 1 }), c));
        var leadValue = SymbolicEngine.Substitute(rest.Scale(-Rational.One / c).ToExpression(), assignment);
        var components = unknowns.Select(u => u == lead ? leadValue : assignment[u]).ToImmutableArray();
        steps.Add(EquationSolver.Step("solve-for-one-unknown", SolverTransformationKind.EquivalencePreserving, request.Relation, Equation(Sym(lead), leadValue),
            "One equation in several unknowns leaves the others free."));
        return new(request, SolveStatus.Solved, new ParametricTupleSolutionSet([.. unknowns], components, [.. parameters]), SolutionCompleteness.ProvenComplete,
            "parametric-linear-system", steps: steps, completenessNote: "Every solution is obtained by choosing the free parameters.");
    }

    // ---- recursion ----

    private static List<Dictionary<string, Value>> SolveRecursive(List<SparsePolynomial> equations, List<string> unknowns, List<SolveStep> steps, SolverRequest request, List<string> gaps)
    {
        var live = equations.Where(static p => !p.IsZero).ToList();
        if (live.Any(static p => p.TotalDegree == 0)) return [];
        if (unknowns.Count == 0) return live.Count == 0 ? [new()] : [];
        var needed = unknowns.Where(u => live.Any(p => p.DegreeIn(u) > 0)).ToList();
        if (needed.Count < unknowns.Count) throw new Declined("An unknown is not determined by the equations.");
        if (live.Count < unknowns.Count) throw new Declined("There are fewer independent equations than unknowns.");

        if (unknowns.Count == 1)
        {
            var roots = SolveUnivariate(live, unknowns[0], request);
            foreach (var root in roots)
                steps.Add(EquationSolver.Step("solve-remaining", SolverTransformationKind.EquivalencePreserving, live[0].ToExpression(), Equation(Sym(unknowns[0]), root[unknowns[0]].Expression),
                    $"Solve the equation that is left for {unknowns[0]}."));
            return roots;
        }

        foreach (var equation in live.OrderBy(static p => p.TotalDegree))
        foreach (var variable in unknowns)
        {
            if (equation.DegreeIn(variable) != 1) continue;
            var coefficient = equation.CoefficientOf(variable, 1);
            if (!Isolation.IsConstant(coefficient) || coefficient.IsZero) continue;
            var c = Isolation.ConstantOf(coefficient);
            var rest = equation.Subtract(SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [variable] = 1 }), c));
            var replacement = rest.Scale(-Rational.One / c);
            steps.Add(EquationSolver.Step("substitute", SolverTransformationKind.Elimination, equation.ToExpression(), Equation(Sym(variable), replacement.ToExpression()),
                $"Solve one equation for {variable}, then replace {variable} with that in the other equations."));
            var remaining = live.Where(p => !ReferenceEquals(p, equation)).Select(p => p.Compose(variable, replacement)).ToList();
            foreach (var left in remaining.Where(static p => !p.IsZero))
                steps.Add(EquationSolver.Step("substitute", SolverTransformationKind.Elimination, equation.ToExpression(), Equation(left.ToExpression(), Int(0)),
                    $"The other equation now has only {string.Join(", ", unknowns.Where(u => u != variable))} in it."));
            var others = unknowns.Where(u => u != variable).ToList();
            var inner = SolveRecursive(remaining, others, steps, request, gaps);
            return inner.Select(solution =>
            {
                var next = new Dictionary<string, Value>(solution) { [variable] = Evaluate(replacement, solution) };
                steps.Add(EquationSolver.Step("back-substitute", SolverTransformationKind.EquivalencePreserving, Equation(Sym(variable), replacement.ToExpression()), Equation(Sym(variable), next[variable].Expression),
                    $"Put the value found back into the equation for {variable}."));
                return next;
            }).ToList();
        }

        if (unknowns.Count == 2)
        {
            try { return Eliminate(live, unknowns, steps, request, gaps); }
            catch (Declined) when (Branch(live, unknowns, steps, request, gaps) is { } factored) { return factored; }
        }
        if (Branch(live, unknowns, steps, request, gaps) is { } branched) return branched;
        throw new Declined("More than two unknowns remain and no equation is linear in one of them.");
    }

    private sealed record Split(List<string> ZeroVariables, List<(string Variable, SparsePolynomial Replacement)> Lines, SparsePolynomial? Cofactor);

    private static Value ZeroValue => new(RationalExpression.From(Rational.Zero), 0, Rational.Zero);

    /// <summary>
    /// Splits the solution set along a factorisation of one equation: a common variable factor gives that variable equal to zero, and what is left is
    /// kept as an equation in its place; a homogeneous form in two unknowns with rational roots gives one line through the origin per root. Each branch
    /// keeps every other equation, so the union of the branches is every solution. A branch the solver cannot finish is recorded in
    /// <paramref name="gaps"/>, and the result then claims only the solutions found.
    /// </summary>
    private static List<Dictionary<string, Value>>? Branch(List<SparsePolynomial> live, List<string> unknowns, List<SolveStep> steps, SolverRequest request, List<string> gaps)
    {
        foreach (var equation in live.OrderBy(static p => p.TotalDegree))
        {
            if (FindSplit(equation, unknowns) is not { } split) continue;
            steps.Add(EquationSolver.Step("factor", SolverTransformationKind.Elimination, equation.ToExpression(), Int(0),
                "The equation is a product, so each factor is set to zero in turn and every other equation is kept."));
            var results = new List<Dictionary<string, Value>>();
            void Run(List<SparsePolynomial> system, List<string> remaining, Func<Dictionary<string, Value>, Dictionary<string, Value>> restore)
            {
                try { results.AddRange(SolveRecursive(system, remaining, steps, request, gaps).Select(restore)); }
                catch (Declined declined) { gaps.Add(declined.Message); }
            }
            foreach (var variable in split.ZeroVariables)
                Run([.. live.Select(p => p.Compose(variable, SparsePolynomial.Zero))], [.. unknowns.Where(u => u != variable)],
                    solution => new(solution) { [variable] = ZeroValue });
            foreach (var (variable, replacement) in split.Lines)
                Run([.. live.Select(p => p.Compose(variable, replacement))], [.. unknowns.Where(u => u != variable)],
                    solution => new(solution) { [variable] = Evaluate(replacement, solution) });
            if (split.Cofactor is { } cofactor)
                Run([.. live.Select(p => ReferenceEquals(p, equation) ? cofactor : p)], unknowns, static solution => solution);
            return results;
        }
        return null;
    }

    private static Split? FindSplit(SparsePolynomial polynomial, List<string> unknowns)
    {
        var shared = unknowns.Where(u => polynomial.Terms.Keys.All(m => m.Exponents.GetValueOrDefault(u) >= 1)).ToList();
        if (shared.Count > 0)
        {
            var cofactor = SparsePolynomial.Zero;
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                var exponents = monomial.Exponents.ToDictionary(static e => e.Key, static e => e.Value);
                foreach (var variable in shared) exponents[variable] -= polynomial.Terms.Keys.Min(m => m.Exponents[variable]);
                cofactor = cofactor.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents.Where(static e => e.Value > 0).ToDictionary(static e => e.Key, static e => e.Value)), coefficient));
            }
            return new(shared, [], cofactor.TotalDegree > 0 ? cofactor : null);
        }
        var names = polynomial.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Distinct().ToList();
        if (names.Count != 2) return null;
        var degree = polynomial.TotalDegree;
        if (degree < 2 || polynomial.Terms.Keys.Any(m => m.Exponents.Values.Sum() != degree)) return null;
        var (u, w) = (names[0], names[1]);
        var coefficients = new Rational[degree + 1];
        for (var k = 0; k <= degree; k++)
        {
            var exponents = new Dictionary<string, int> { [u] = k, [w] = degree - k }.Where(static e => e.Value > 0).ToDictionary(static e => e.Key, static e => e.Value);
            coefficients[k] = polynomial.Terms.TryGetValue(new PolynomialMonomial(exponents), out var c) ? c : Rational.Zero;
        }
        var roots = new List<Rational>();
        while (coefficients.Length > 1 && RationalRoot(coefficients) is { } root)
        {
            roots.Add(root);
            coefficients = Deflate(coefficients, root);
        }
        if (coefficients.Length > 1) return null;
        var lines = roots.Distinct().Select(root => (u, SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [w] = 1 }), root))).ToList();
        return lines.Count == 0 ? null : new([], lines, null);
    }

    /// <summary>A rational root of the polynomial with the given coefficients (constant term first), by the rational root theorem, or null.</summary>
    private static Rational? RationalRoot(Rational[] coefficients)
    {
        var scale = coefficients.Aggregate(System.Numerics.BigInteger.One, static (acc, c) => acc * c.Denominator / System.Numerics.BigInteger.GreatestCommonDivisor(acc, c.Denominator));
        var integers = coefficients.Select(c => c.Numerator * (scale / c.Denominator)).ToArray();
        var constant = System.Numerics.BigInteger.Abs(integers[0]);
        var leading = System.Numerics.BigInteger.Abs(integers[^1]);
        if (constant.IsZero) return Rational.Zero;
        if (constant > 1_000_000_000 || leading > 1_000_000_000) return null;
        static IEnumerable<long> Divisors(long n) { for (long d = 1; d * d <= n; d++) if (n % d == 0) { yield return d; if (d * d != n) yield return n / d; } }
        foreach (var numerator in Divisors((long)constant))
        foreach (var denominator in Divisors((long)leading))
        foreach (var sign in new[] { 1, -1 })
        {
            var candidate = new Rational(sign * numerator, denominator);
            var value = Rational.Zero;
            for (var k = coefficients.Length - 1; k >= 0; k--) value = value * candidate + coefficients[k];
            if (value == Rational.Zero) return candidate;
        }
        return null;
    }

    private static Rational[] Deflate(Rational[] coefficients, Rational root)
    {
        var quotient = new Rational[coefficients.Length - 1];
        var carry = Rational.Zero;
        for (var k = coefficients.Length - 1; k >= 1; k--)
        {
            carry = carry * root + coefficients[k];
            quotient[k - 1] = carry;
        }
        return quotient;
    }


    private static List<Dictionary<string, Value>> SolveUnivariate(List<SparsePolynomial> equations, string variable, SolverRequest request)
    {
        var common = equations[0];
        foreach (var other in equations.Skip(1))
        {
            common = common.Gcd(other, variable);
            if (common.TotalDegree == 0) return [];
        }
        var analysis = PolynomialRealRoots.Analyze(common, variable, request.Profile);
        if (!analysis.Complete) throw new Declined(analysis.IncompleteReason ?? "The roots could not be isolated.");
        return analysis.Roots.Select(root => new Dictionary<string, Value>
        {
            [variable] = new(root.ToRadicalExpression(), root.Approximate(), root.Rational)
        }).ToList();
    }

    private static List<Dictionary<string, Value>> Eliminate(List<SparsePolynomial> equations, List<string> unknowns, List<SolveStep> steps, SolverRequest request, List<string> gaps)
    {
        foreach (var (x, y) in new[] { (unknowns[0], unknowns[1]), (unknowns[1], unknowns[0]) })
        {
            var usable = equations.Where(p => p.DegreeIn(y) > 0).ToList();
            if (usable.Count < 2) continue;
            var f = usable[0];
            var g = usable[1];
            if (f.DegreeIn(y) + g.DegreeIn(y) > MaximumSylvesterSize) throw new Declined("The elimination would need a larger resultant than the engine builds.");
            var resultant = SylvesterResultant(f, g, y, x);
            if (resultant.IsZero) throw new Declined("The first two equations share a common curve, so the intersection is not a finite set.");
            steps.Add(EquationSolver.Step("resultant", SolverTransformationKind.Elimination, f.ToExpression(), resultant.ToExpression(),
                "Eliminated one unknown with a resultant, which can introduce values that must be checked in every equation."));
            if (resultant.TotalDegree == 0) return [];
            var analysis = PolynomialRealRoots.Analyze(resultant, x, request.Profile);
            if (!analysis.Complete) throw new Declined(analysis.IncompleteReason ?? "The roots could not be isolated.");
            var solutions = new List<Dictionary<string, Value>>();
            foreach (var root in analysis.Roots)
            {
                if (root.Rational is not { } at) throw new NeedsProvider(SolverProviders.NumericalRootMethods);
                var constant = SparsePolynomial.FromTerm(new PolynomialMonomial(), at);
                var specialised = equations.Select(p => p.Compose(x, constant)).ToList();
                foreach (var solution in SolveRecursive(specialised, [y], steps, request, gaps))
                    solutions.Add(new(solution) { [x] = new(RationalExpression.From(at), RealRoot.ToDouble(at), at) });
            }
            return solutions;
        }
        throw new Declined("The equations cannot be reduced to one unknown.");
    }

    private static SparsePolynomial SylvesterResultant(SparsePolynomial f, SparsePolynomial g, string y, string x)
    {
        var m = f.DegreeIn(y);
        var n = g.DegreeIn(y);
        var size = m + n;
        var matrix = new SparsePolynomial[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) matrix[i, j] = SparsePolynomial.Zero;
        for (var row = 0; row < n; row++)
            for (var k = 0; k <= m; k++) matrix[row, row + k] = f.CoefficientOf(y, m - k);
        for (var row = 0; row < m; row++)
            for (var k = 0; k <= n; k++) matrix[n + row, row + k] = g.CoefficientOf(y, n - k);

        var sign = 1;
        var previous = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One);
        for (var k = 0; k < size - 1; k++)
        {
            if (matrix[k, k].IsZero)
            {
                var swap = -1;
                for (var i = k + 1; i < size; i++) if (!matrix[i, k].IsZero) { swap = i; break; }
                if (swap < 0) return SparsePolynomial.Zero;
                for (var j = 0; j < size; j++) (matrix[k, j], matrix[swap, j]) = (matrix[swap, j], matrix[k, j]);
                sign = -sign;
            }
            for (var i = k + 1; i < size; i++)
            for (var j = k + 1; j < size; j++)
            {
                var numerator = matrix[i, j].Multiply(matrix[k, k]).Subtract(matrix[i, k].Multiply(matrix[k, j]));
                matrix[i, j] = numerator.IsZero ? numerator : numerator.DivideBy(previous, x).Quotient;
            }
            previous = matrix[k, k];
        }
        return sign < 0 ? matrix[size - 1, size - 1].Scale(-Rational.One) : matrix[size - 1, size - 1];
    }

    private static Value Evaluate(SparsePolynomial polynomial, Dictionary<string, Value> assignment)
    {
        var exact = new Dictionary<string, Rational>();
        foreach (var (name, value) in assignment)
            if (value.Exact is { } rational) exact[name] = rational;
        if (polynomial.Terms.Keys.All(m => m.Exponents.Keys.All(exact.ContainsKey)))
        {
            var total = Rational.Zero;
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                var term = coefficient;
                foreach (var (name, power) in monomial.Exponents)
                    for (var i = 0; i < power; i++) term *= exact[name];
                total += term;
            }
            return new(RationalExpression.From(total), RealRoot.ToDouble(total), total);
        }
        var symbols = assignment.ToDictionary(static p => p.Key, static p => p.Value.Expression);
        var expression = SymbolicEngine.Substitute(polynomial.ToExpression(), symbols);
        if (RadicalSum.TryFrom(expression) is { } exactSum) expression = exactSum.ToExpression();
        var numeric = assignment.ToDictionary(static p => p.Key, static p => (ExpressionNode)new NumericValueExpression(NumericValue.Approximate(p.Value.Approximation)));
        var approximation = Number(polynomial.ToExpression(), numeric) ?? double.NaN;
        return new(expression, approximation, null);
    }

    // ---- result ----

    private static SolveResult Package(SolverRequest request, List<(ExpressionNode Left, ExpressionNode Right)> originals, List<string> unknowns,
        List<Dictionary<string, Value>> tuples, List<SolveStep> steps, List<string> gaps)
    {
        var rejected = new List<RejectedCandidate>();
        var accepted = new List<(SolutionTuple Tuple, double[] Order, Value[] Coordinates)>();
        foreach (var solution in tuples)
        {
            var numeric = unknowns.ToDictionary(u => u, u => (ExpressionNode)new NumericValueExpression(NumericValue.Approximate(solution[u].Approximation)));
            var exactAssignment = solution.Values.All(static v => v.Exact is not null)
                ? unknowns.ToDictionary(u => u, u => solution[u].Expression) : null;
            var verification = exactAssignment is null ? SolutionVerification.VerifiedByResidual : SolutionVerification.VerifiedExact;
            var failed = false;
            foreach (var (left, right) in originals)
            {
                if (exactAssignment is not null)
                {
                    if (Residual(left, right, exactAssignment) is { } exact && Math.Abs(exact) < 1e-12) continue;
                    failed = true;
                    break;
                }
                var l = Number(left, numeric);
                var r = Number(right, numeric);
                if (l is null || r is null || Math.Abs(l.Value - r.Value) > 1e-7 * (1 + Math.Abs(l.Value) + Math.Abs(r.Value))) { failed = true; break; }
            }
            var label = Fn("point", unknowns.Select(u => solution[u].Expression).ToArray());
            if (failed) { rejected.Add(new(label, RejectionReason.FailsOriginalRelation, "The tuple does not satisfy every original equation.")); continue; }
            var values = unknowns.Select(u => new SolutionEntry(solution[u].Expression, 1, verification, solution[u].Approximation)).ToImmutableArray();
            accepted.Add((new SolutionTuple(values, verification), unknowns.Select(u => solution[u].Approximation).ToArray(), unknowns.Select(u => solution[u]).ToArray()));
        }
        accepted.Sort((a, b) =>
        {
            for (var i = 0; i < a.Order.Length; i++)
            {
                var c = a.Order[i].CompareTo(b.Order[i]);
                if (c != 0) return c;
            }
            return 0;
        });
        // Two tuples are the same solution only when every coordinate is the same number. Coordinates are compared exactly where
        // they can be, so distinct solutions closer together than any fixed tolerance stay separate.
        var distinct = new List<(SolutionTuple Tuple, double[] Order, Value[] Coordinates)>();
        foreach (var item in accepted)
            if (!distinct.Any(kept => kept.Coordinates.Zip(item.Coordinates).All(static pair => SameCoordinate(pair.First, pair.Second)))) distinct.Add(item);
        SolutionSet set = distinct.Count == 0 ? new EmptySolutionSet() : new TupleSolutionSet([.. unknowns], [.. distinct.Select(static d => d.Tuple)]);
        if (gaps.Count > 0)
            return new(request, SolveStatus.Partial, set, SolutionCompleteness.SearchLimited, "system", steps: steps, rejected: rejected,
                completenessNote: "The solutions listed were found by splitting products and checked in each original equation, but not every branch could be finished: " + gaps[0]);
        return new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, "system", steps: steps, rejected: rejected,
            completenessNote: "Every real solution was found by exact elimination and then checked in each original equation.");
    }

    private static bool SameCoordinate(Value a, Value b)
    {
        if (a.Exact is { } x && b.Exact is { } y) return x == y;
        if (RadicalSum.ExactForm(a.Expression) is { } left && RadicalSum.ExactForm(b.Expression) is { } right) return left == right;
        if (a.Expression.CanonicalForm == b.Expression.CanonicalForm) return true;
        return Math.Abs(a.Approximation - b.Approximation) < 1e-9;
    }

    /// <summary>The solutions of a two-unknown system as numeric points, for drawing or geometric use.</summary>
    public static IReadOnlyList<(double X, double Y)> AsPoints(SolveResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Solutions is not TupleSolutionSet { Unknowns.Length: 2 } tuples) return [];
        return [.. tuples.Tuples.Select(static t => (t.Values[0].Approximation ?? double.NaN, t.Values[1].Approximation ?? double.NaN))];
    }
}
