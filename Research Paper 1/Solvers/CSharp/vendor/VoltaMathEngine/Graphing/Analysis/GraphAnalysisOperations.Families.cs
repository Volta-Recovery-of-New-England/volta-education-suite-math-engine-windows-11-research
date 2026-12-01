using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>Runs another registered calculator call and returns its result, so a provider is consumed rather than repeated.</summary>
    private static SymbolicResult Call(string name, params ExpressionNode[] arguments)
        => ProviderCalls.TryEvaluate(new FunctionExpression(name, arguments), new SymbolicContext(AssumptionContext.Empty))
           ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, $"the {name} call is not registered");

    // ---- regions --------------------------------------------------------------------------------------------------------------------------------

    private sealed record Atom(string Operator, ExpressionNode Difference);

    /// <summary>
    /// regionmember(R, x, y, vector(p, q)). Each relation of R is decided at the point by the exact sign of (left − right) there, and the and/or/not
    /// structure of R gives membership. Whether the point is interior, on the boundary or exterior is then read from the region's membership on a
    /// small circle around it (a sampled check). regionmember(R, x, y) asks for the whole stratification into cells, which needs a cylindrical
    /// algebraic decomposition provider.
    /// </summary>
    private static SymbolicResult Region(FunctionExpression call)
    {
        var region = call.Arguments[0];
        var x = Name(call.Arguments[1], "first variable");
        var y = Name(call.Arguments[2], "second variable");
        if (call.Arguments.Length == 3)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.CellDecompositionMissing, "dividing the region into cells over which every boundary polynomial keeps its sign needs a cylindrical algebraic decomposition, and no provider for it is registered; regionmember(R, x, y, vector(p, q)) decides one point exactly");
        if (call.Arguments[3] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } point)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the point must be written vector(p, q)");
        var p = point.Arguments[0]; var q = point.Arguments[1];
        // The sampled fallback's ring density: a typed fifth argument, else the 2D page's detail level passes its own.
        var samples = call.Arguments.Length == 5 ? Count(call.Arguments[4], "samples", 16, 1_000_000) : 96;
        if (Ex.FreeSymbols(p).Count > 0 || Ex.FreeSymbols(q).Count > 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the point's coordinates must be numbers");

        var atoms = new List<Atom>();
        Collect(region);
        if (atoms.Count == 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the region must be written with relations such as x^2 + y^2 < 1, joined by and, or and not");

        var notes = new List<string?> { "Read as vector(member or notmember, location), where the location is interior, boundary, exterior or isolated." };
        var exact = true;
        var sampled = false;
        var signs = new Dictionary<Atom, int>();
        foreach (var atom in atoms)
        {
            var value = Simplify(Ex.Substitute(Ex.Substitute(atom.Difference, x, p), y, q));
            int sign;
            if (Ex.TryRational(value, out var r)) sign = r.Numerator.Sign;
            else if (NumericalOperationsBridge.TryConstant(value, out var v) && double.IsFinite(v) && Math.Abs(v) > 1e-12 * Math.Max(1, Math.Abs(v)))
            { sign = Math.Sign(v); if (Math.Abs(v) < 1e-6) exact = false; }
            else throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the sign of {Show(atom.Difference)} at the point was not decided exactly");
            signs[atom] = sign;
            notes.Add($"{Show(atom.Difference)} {atom.Operator} 0 at the point: the left side is {Show(value)}, so the relation is {(Holds(atom.Operator, sign) ? "true" : "false")}{(sign == 0 ? ", and the point lies on its curve" : "")}.");
        }
        var member = Evaluate(region, a => Holds(a.Operator, signs[a]));

        // Location. A relation whose left side is not 0 at the point keeps its sign on a neighbourhood. The relations whose curves pass through the
        // point decide the rest: when there are at most two, each with a nonzero gradient there and (for two) non-parallel gradients, the map to
        // their left sides is a local diffeomorphism, so every combination of signs in {−, 0, +} occurs arbitrarily near the point, and the location
        // is exact. Otherwise it is read from samples on a small circle, and only membership is exact.
        string location;
        var through = atoms.Where(a => signs[a] == 0).ToList();
        var gradients = through.Select(a => Gradient(a.Difference)).ToList();
        if (through.Count <= 2 && gradients.All(static g => g is { } v && (v.X != 0 || v.Y != 0))
            && (through.Count < 2 || Cross() is { } cross && cross != 0))
        {
            bool inAll = true, inAny = false, inOther = false;
            var combinations = (int)Math.Pow(3, through.Count);
            for (var c = 0; c < combinations; c++)
            {
                var local = new Dictionary<Atom, int>(signs);
                var allZero = true;
                for (int i = 0, code = c; i < through.Count; i++, code /= 3) { local[through[i]] = code % 3 - 1; if (code % 3 != 1) allZero = false; }
                var holds = Evaluate(region, a => Holds(a.Operator, local[a]));
                inAll &= holds; inAny |= holds;
                // With one curve the all-zero combination is the curve itself, which holds points other than this one; with two transversal curves it is the point alone.
                if (!allZero || through.Count != 2) inOther |= holds;
            }
            location = member ? inAll ? "interior" : inOther ? "boundary" : "isolated" : inAny ? "boundary" : "exterior";
            notes.Add(through.Count == 0
                ? $"No relation's curve passes through the point, so every relation keeps its value on a neighbourhood and the point is {Where(location)}."
                : $"{(through.Count == 1 ? "One curve passes" : "Two curves cross transversally")} through the point with a nonzero gradient, so every combination of sides occurs next to it; the point is {Where(location)}, decided exactly.");
        }
        else
        {
            double px = Number(p, "point"), py = Number(q, "point");
            var compiled = atoms.ToDictionary(static a => a, a => CompileXY(a.Difference, x, y));
            var inside = 0; var outside = 0;
            var radius = 1e-6 * Math.Max(1, Math.Max(Math.Abs(px), Math.Abs(py)));
            for (var k = 0; k < samples; k++)
            {
                var angle = 2 * Math.PI * (k + 0.5) / samples;
                double sx = px + radius * Math.Cos(angle), sy = py + radius * Math.Sin(angle);
                var holds = Evaluate(region, a => { var d = compiled[a](sx, sy); return double.IsFinite(d) && Holds(a.Operator, Math.Sign(d)); });
                if (holds) inside++; else outside++;
            }
            // Curves through the point: a region lying on a curve, or squeezed into a cusp thinner than the sample spacing, is missed by samples
            // between the curves. Each sign change of a curve's left side between neighbouring samples is refined by bisection to a point of the
            // curve on the circle, and the region is evaluated there with that relation's left side taken as 0.
            var onCurve = 0;
            foreach (var atom in through)
            {
                var fn = compiled[atom];
                double Value(double angle) => fn(px + radius * Math.Cos(angle), py + radius * Math.Sin(angle));
                double AngleOf(int k) => 2 * Math.PI * (k + 0.5) / samples;
                void OnCurve(double angle)
                {
                    double cx = px + radius * Math.Cos(angle), cy = py + radius * Math.Sin(angle);
                    var holds = Evaluate(region, a => ReferenceEquals(a, atom) ? Holds(a.Operator, 0) : compiled[a](cx, cy) is var d && double.IsFinite(d) && Holds(a.Operator, Math.Sign(d)));
                    if (holds) { inside++; onCurve++; } else outside++;
                }
                var values = Enumerable.Range(0, samples).Select(k => Value(AngleOf(k))).ToArray();
                for (var k = 0; k < samples; k++)
                {
                    double v0 = values[k], v1 = values[(k + 1) % samples];
                    if (!double.IsFinite(v0) || !double.IsFinite(v1)) continue;
                    if (Math.Sign(v0) * Math.Sign(v1) <= 0 && v0 != v1)
                    {
                        // A sign change between neighbouring samples: the curve crosses the circle there.
                        OnCurve(Bisect(Value, AngleOf(k), AngleOf(k) + 2 * Math.PI / samples, v0));
                        continue;
                    }
                    // No sign change, but the left side may dip through 0 and back between samples (a cusp or a tangency narrower than the sample
                    // spacing). Where a sample is a local minimum of |left side| among its neighbours of the same sign, the minimum of the
                    // sign-adjusted value is found by golden-section search on the two neighbouring intervals; if it reaches 0 the curve is there.
                    double vp = values[(k + samples - 1) % samples], s = Math.Sign(v0);
                    if (s == 0 || !double.IsFinite(vp) || Math.Sign(vp) != s || s * v0 > s * vp || s * v0 > s * v1) continue;
                    var lo = AngleOf(k) - 2 * Math.PI / samples; var hi = AngleOf(k) + 2 * Math.PI / samples;
                    var at = Golden(angle => s * Value(angle), lo, hi);
                    var vm = Value(at);
                    if (!double.IsFinite(vm) || s * vm > 0) continue;
                    OnCurve(vm == 0 ? at : Bisect(Value, lo, at, vp));
                    if (vm != 0) OnCurve(Bisect(angle => -Value(angle), at, hi, -vm));
                }
            }
            location = member
                ? outside == 0 ? "interior" : inside == 0 ? "isolated" : "boundary"
                : inside == 0 ? "exterior" : "boundary";
            sampled = true;
            notes.Add($"{(through.Count > 2 ? "More than two curves pass" : "A curve through the point is singular there or two curves are tangent there")}, so the location is read from samples: on a circle of radius {Show(radius)} around the point, {inside} of the sample points are in the region ({onCurve} of them on a curve through the point, found by bisection), so the point is {Where(location)}. The location is numerical; membership itself is exact.");
        }
        if (atoms.Any(static a => a.Operator is "=" or "==") && location == "boundary" && member) notes.Add("The region contains an equation, so it is (part of) a curve; every point of it is a boundary point.");
        var answer = Ex.Fn("vector", Ex.Sym(member ? "member" : "notmember"), Ex.Sym(location));
        return Report(RegionName, answer, !exact ? ApproximationStatus.Unverified : sampled ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);

        static string Where(string location) => location switch
        {
            "isolated" => "an isolated point of the region",
            "interior" => "in the interior",
            "exterior" => "outside the region",
            _ => "on the boundary",
        };

        (int X, int Y)? Gradient(ExpressionNode difference)
        {
            int? At(ExpressionNode derivative) => ExactSign(Simplify(Ex.Substitute(Ex.Substitute(derivative, x, p), y, q)));
            try { return At(D(difference, x)) is { } gx && At(D(difference, y)) is { } gy ? (gx, gy) : null; }
            catch (Exception exception) when (exception is not OutOfMemoryException) { return null; }
        }

        int? Cross()
        {
            // The sign of the cross product needs the gradients' values, not only their signs.
            var g0 = through[0].Difference; var g1 = through[1].Difference;
            var value = Ex.Sub(Ex.Mul(D(g0, x), D(g1, y)), Ex.Mul(D(g0, y), D(g1, x)));
            return ExactSign(Simplify(Ex.Substitute(Ex.Substitute(value, x, p), y, q)));
        }

        void Collect(ExpressionNode node)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "and" or "or" } b: Collect(b.Left); Collect(b.Right); break;
                case UnaryExpression { Operator: "not" or "!" } u: Collect(u.Operand); break;
                case FunctionExpression { Name: "not", Arguments.Length: 1 } n: Collect(n.Arguments[0]); break;
                case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "=" or "==" or "!=" } b:
                    {
                        var difference = Normal(Ex.Sub(b.Left, b.Right));
                        var free = Ex.FreeSymbols(difference);
                        if (free.Any(s => s != x && s != y)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the relation {Show(node)} uses a name other than {x} and {y}");
                        atoms.Add(new Atom(b.Operator, difference));
                        break;
                    }
                default: throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"{Show(node)} is not a relation; write the region with <, ≤, >, ≥, = joined by and, or and not");
            }
        }

        bool Evaluate(ExpressionNode node, Func<Atom, bool> truth)
        {
            var index = 0;
            return Walk(node);
            bool Walk(ExpressionNode n) => n switch
            {
                BinaryExpression { Operator: "and" } b => Walk(b.Left) & Walk(b.Right),
                BinaryExpression { Operator: "or" } b => Walk(b.Left) | Walk(b.Right),
                UnaryExpression { Operator: "not" or "!" } u => !Walk(u.Operand),
                FunctionExpression { Name: "not" } f => !Walk(f.Arguments[0]),
                _ => truth(atoms[index++]),
            };
        }
    }

    /// <summary>The sign of a constant: exact for a rational, otherwise from its value when that clears 1e-9 relative to its size; null when undecided.</summary>
    private static int? ExactSign(ExpressionNode value)
    {
        if (Ex.TryRational(value, out var r)) return r.Numerator.Sign;
        return NumericalOperationsBridge.TryConstant(value, out var v) && double.IsFinite(v) && Math.Abs(v) > 1e-9 ? Math.Sign(v) : null;
    }

    private static bool Holds(string op, int sign) => op switch
    {
        "<" => sign < 0,
        "<=" => sign <= 0,
        ">" => sign > 0,
        ">=" => sign >= 0,
        "!=" => sign != 0,
        _ => sign == 0,
    };

    private static Func<double, double, double> CompileXY(ExpressionNode expression, string x, string y)
    {
        // Compile in x with y substituted as a placeholder value each call would be slow; instead compile once per y through a closure over a literal.
        return (u, v) =>
        {
            var inX = Ex.Substitute(expression, y, Ex.Literal(v));
            return DoubleFunction.TryCompile(inX, x, out var f, out _) ? f(u) : double.NaN;
        };
    }

    // ---- families -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// familycrit(F, x, y, c). The members of F(x, y, c) = 0 that are singular curves are the parameters where the picture of the family changes:
    /// c with a common solution of F = F_x = F_y = 0, found by eliminating x and y with a lexicographic Gröbner basis. The envelope comes from the
    /// existing envelope call.
    /// </summary>
    private static SymbolicResult Family(FunctionExpression call)
    {
        var family = call.Arguments[0];
        var x = Name(call.Arguments[1], "first variable");
        var y = Name(call.Arguments[2], "second variable");
        var c = Name(call.Arguments[3], "parameter");
        var names = new[] { x, y, c };
        var f = Polynomial(family, names, "F");
        var ring = new GbRing(3, MonomialOrder.Lex(3), CoefficientField.Rationals);
        var generators = new[] { f, f.Derivative(0), f.Derivative(1) }.Where(static p => !p.IsZero).Select(ring.FromExact).ToList();
        var (elimination, _) = IdealOperations.Eliminate(ring, generators, 2, new GroebnerBudget(GroebnerLimits.Default with { Seconds = 10 }));
        var notes = new List<string?> { "Read as vector(critical parameter values, envelope curves)." };
        var critical = new List<ExpressionNode>();
        var exact = true;
        var nonzero = elimination.Select(ring.ToExact).Where(static p => !p.IsZero).ToList();
        if (nonzero.Count == 0)
        {
            notes.Add($"Eliminating {x} and {y} from F = F_x = F_y = 0 leaves nothing: every member of the family is singular (or the system is inconsistent for no {c}), so no isolated critical members are listed.");
        }
        else
        {
            // The generator of lowest degree in c of the elimination ideal; its real roots are the critical members.
            var generator = nonzero.OrderBy(static p => p.Degree).First();
            if (generator.Degree == 0) notes.Add($"F = F_x = F_y = 0 has no solution for any {c}: every member of the family is a smooth curve.");
            else
            {
                var sparse = SparsePolynomialOf(generator.ToExpression(names));
                var roots = PolynomialRealRoots.Analyze(sparse, c, CasResourceProfile.Standard);
                if (!roots.Complete) throw new GraphAnalysisRefusal(GraphAnalysisCodes.ResourceLimited, $"the real roots in {c} were not all isolated: {roots.IncompleteReason}");
                notes.Add($"Eliminating {x} and {y} from F = F_x = F_y = 0 gives {Show(generator.ToExpression(names))} = 0.");
                foreach (var root in roots.Roots)
                {
                    var value = root.ToRadicalExpression();
                    // A real c can still give only non-real singular points; check for a real one with the curve-singularity solver.
                    var member = Simplify(Ex.Substitute(family, c, value));
                    string realNote;
                    if (root.Rational is { } rc && SparsePolynomial.TryFromExpression(Simplify(Ex.Substitute(family, c, Ex.Rat(rc))), out var memberPolynomial) && memberPolynomial.TotalDegree >= 1)
                    {
                        var solved = SolvePlanar([memberPolynomial, memberPolynomial.Derivative(x), memberPolynomial.Derivative(y)], x, y);
                        var realCount = solved?.Real.Count;
                        realNote = realCount is null ? "a whole component of it is singular" : realCount == 0 ? "its singular points are all non-real" : $"it has {realCount} real singular point{(realCount == 1 ? "" : "s")}";
                        if (realCount == 0) { notes.Add($"{c} = {Show(value)}: the member {Show(member)} = 0 is singular only at non-real points, so the real picture does not change there."); continue; }
                    }
                    else { realNote = "whether its singular points are real was not checked, since the parameter is irrational"; exact = false; }
                    critical.Add(value);
                    notes.Add($"{c} = {Show(value)}: the member {Show(member)} = 0 is a singular curve; {realNote}.");
                }
            }
        }

        ExpressionNode envelope = Ex.Sym("none");
        var envelopeResult = Call("envelope", family, Ex.Sym(c));
        if (envelopeResult.IsSuccess && envelopeResult.Expression is { } e)
        {
            envelope = e is FunctionExpression { Name: "vector", Arguments.Length: >= 1 } v ? v.Arguments[0] : e;
            notes.Add($"Envelope (from the envelope call): {Show(envelope)}.");
            foreach (var rule in (envelopeResult.Notes ?? []).Where(static r => System.Text.RegularExpressions.Regex.IsMatch(r, "^[a-z][a-z:-]*: "))) notes.Add(rule);
            if (envelopeResult.Status != SymbolicResultStatus.Evaluated) { exact = false; notes.Add("The envelope call's result is conditional; its notes give the condition."); }
        }
        else notes.Add($"The envelope call gave no envelope: {envelopeResult.Diagnostic}");
        notes.Add("The discriminant of F in a variable, which the discriminant operation computes, describes where members of the family have repeated roots; the critical members above are where a member is itself a singular curve.");
        return Report(FamilyName, Ex.Fn("vector", List(critical), envelope), exact ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
    }

    private static SparsePolynomial SparsePolynomialOf(ExpressionNode expression)
        => SparsePolynomial.TryFromExpression(expression, out var p) ? p : throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, $"{Show(expression)} is not a polynomial");

    /// <summary>
    /// bifurcdiag(f, x, λ). Bifurcation points of the equilibria f(x, λ) = 0 of x′ = f solve f = f_x = 0 exactly (Gröbner). Each is classified by the
    /// standard derivative conditions: a fold (saddle-node) where f_λ ≠ 0 and f_xx ≠ 0; a transcritical point where f_λ = 0, f_xx ≠ 0 and
    /// f_xλ² − f_xx f_λλ &gt; 0; a pitchfork where f_λ = f_xx = 0, f_xλ ≠ 0 and f_xxx ≠ 0. The signs are exact at every point, rational or not.
    /// </summary>
    private static SymbolicResult BifurcationDiagram(FunctionExpression call)
    {
        var x = Name(call.Arguments[1], "state variable");
        var lambda = Name(call.Arguments[2], "parameter");
        var f = Plane(call.Arguments[0], x, lambda, "f");
        var fx = f.Derivative(x); var fl = f.Derivative(lambda);
        var fxx = fx.Derivative(x); var fxl = fx.Derivative(lambda); var fll = fl.Derivative(lambda); var fxxx = fxx.Derivative(x);
        var equations = new List<SparsePolynomial> { f, fx };
        var solved = SolvePlanar(equations, x, lambda);
        if (solved is null) throw new GraphAnalysisRefusal(GraphAnalysisCodes.NonReduced, "f and f_x share a factor, so a whole branch of equilibria is degenerate; remove the repeated factor of f first");
        var notes = new List<string?> { $"Read as vector of vector({x}, {lambda}, type), one for each bifurcation point of the equilibria f = 0." };
        var items = new List<ExpressionNode>();
        var projections = new Dictionary<int, RPolyRoots?>();
        var allExact = true;
        foreach (var point in solved.Value.Real)
        {
            var px = Coordinate(point, 0, equations, x, lambda, projections);
            var pl = Coordinate(point, 1, equations, x, lambda, projections);
            int S(SparsePolynomial p) => point.SignOf(p, x, lambda);
            string kind;
            var sl = S(fl); var sxx = S(fxx); var sxl = S(fxl);
            if (sl != 0 && sxx != 0) kind = "fold";
            else if (sl == 0 && sxx != 0 && S(fxl.Multiply(fxl).Subtract(fxx.Multiply(fll))) > 0) kind = "transcritical";
            else if (sl == 0 && sxx == 0 && sxl != 0 && S(fxxx) != 0) kind = "pitchfork";
            else { kind = "degenerate"; allExact = false; }
            var at = $"({x}, {lambda}) = ({Show(px)}, {Show(pl)})";
            notes.Add(kind switch
            {
                "fold" => $"{at}: f_λ ≠ 0 and f_xx ≠ 0, a fold: two equilibria meet and disappear as {lambda} passes {Show(pl)}.",
                "transcritical" => $"{at}: f_λ = 0, f_xx ≠ 0 and f_xλ² − f_xx f_λλ > 0, a transcritical point: two branches cross and exchange stability.",
                "pitchfork" => $"{at}: f_λ = f_xx = 0, f_xλ ≠ 0 and f_xxx ≠ 0, a pitchfork: one branch splits into three.",
                _ => $"{at}: the derivative conditions of a fold, transcritical point or pitchfork all fail, so it is a degenerate (higher-codimension) point that these tests do not classify.",
            });
            if (kind == "pitchfork") notes.Add(PitchforkSymmetry(call.Arguments[0], x, lambda, px));
            items.Add(Ex.Fn("vector", px, pl, Ex.Sym(kind)));
        }
        if (solved.Value.Real.Count == 0) notes.Add("f = f_x = 0 has no real solution: the equilibrium branches never fold, cross or split.");
        notes.Add("The bifurcation call studies a system near a given parameter value; this call finds every bifurcation point of a scalar equation exactly.");
        return Report(BifurcationDiagramName, List(items), allExact ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
    }
}

internal static partial class GraphAnalysisOperations
{
    /// <summary>
    /// The symmetry condition of a pitchfork at x = x0: f(x0 + s, λ) odd in s for every λ. With it the pitchfork persists under symmetric
    /// perturbations; without it the point has codimension two and a small asymmetric term unfolds it into a fold and a smooth branch.
    /// </summary>
    private static string PitchforkSymmetry(ExpressionNode f, string x, string lambda, ExpressionNode x0)
    {
        if (!Ex.TryRational(x0, out var centre)) return $"The symmetry of the pitchfork about {x} = {Show(x0)} was not checked, since that point is irrational.";
        var s = new[] { "s", "s1", "s2", "shift" }.First(name => name != x && name != lambda && !Ex.FreeSymbols(f).Contains(name));
        var right = Ex.Substitute(f, x, Ex.Add(Ex.Rat(centre), Ex.Sym(s)));
        var left = Ex.Substitute(f, x, Ex.Sub(Ex.Rat(centre), Ex.Sym(s)));
        var odd = SparsePolynomial.TryFromExpression(Simplify(Ex.Add(right, left)), out var sum) && sum.IsZero;
        return odd
            ? $"f({Show(x0)} + {s}, {lambda}) is odd in {s} for every {lambda}: the pitchfork has the reflection symmetry that keeps it under symmetric perturbations."
            : $"non-generic: f({Show(x0)} + {s}, {lambda}) is not odd in {s}, so without that symmetry this pitchfork is a codimension-two point; a small asymmetric term unfolds it into a fold and a smooth branch.";
    }
}
