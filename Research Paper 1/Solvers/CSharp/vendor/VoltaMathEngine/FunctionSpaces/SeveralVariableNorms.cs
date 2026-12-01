using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// A bounded region of R^d written by iterated bounds, outermost variable first: a_1 ≤ x_1 ≤ b_1, a_2(x_1) ≤ x_2 ≤ b_2(x_1), and so on. Each bound
/// may mention only the variables before it.
/// </summary>
internal sealed record IteratedRegion(ImmutableArray<IteratedLevel> Levels)
{
    public ImmutableArray<string> Variables => [.. Levels.Select(static l => l.Variable)];

    public int Dimension => Levels.Length;

    public bool IsBox => Levels.All(l => Variables.All(v => !Ex.Mentions(l.Lower, v) && !Ex.Mentions(l.Upper, v)));

    public string Show() => string.Join(", ", Levels.Select(static l => $"{Ui.ReadableMathFormatter.Format(l.Lower)} ≤ {l.Variable} ≤ {Ui.ReadableMathFormatter.Format(l.Upper)}"));
}

/// <summary>
/// Norms and inner products of a (possibly complex-valued) function f = u + iv of several real variables on a bounded region given by iterated
/// bounds. Every integral is an iterated integral through <see cref="MultipleIntegrator"/>, which integrates exactly level by level when it can and
/// otherwise by nested quadrature. A finite norm is reported only when finiteness is proven: either u, v, the weight and every bound are built from
/// operations continuous on all of R^d, so the integrand is continuous on a closed bounded region, or every level of the iterated integral of
/// |f|^p w was evaluated exactly (Tonelli's theorem makes the iterated value the integral of the non-negative integrand) and an independent nested
/// quadrature agrees with it. Anything else is undecided rather than guessed from quadrature. Sobolev norms are decided only when u, v and all
/// partial derivatives through order k pass the continuity check, so that the classical derivatives are the weak ones.
/// </summary>
internal static class SeveralVariableNorms
{
    /// <summary>The largest number of variables, the declared maximum of the multiple integrator.</summary>
    internal static int MaximumDimension => MultipleIntegralProfile.Default.MaximumDimension;

    /// <summary>The largest number of partial derivatives summed in one Sobolev norm.</summary>
    internal const int MaximumSobolevTerms = 84;

    /// <summary>About this many interior points of the region are sampled to check the bounds' order and the weight's sign.</summary>
    private const int SamplePoints = 4096;

    internal const string MultiIndexNote = "The Sobolev norm sums ‖∂^α u‖² over every multi-index α with |α| ≤ k, each multi-index once.";

    private static readonly HashSet<string> ContinuousFunctions = new(StringComparer.Ordinal)
    {
        "exp", "sin", "cos", "sinh", "cosh", "tanh", "atan", "arctan", "abs", "erf",
    };

    // ---- continuity --------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// True when the expression is built only from operations continuous on all of R^d: constants and variables, +, −, ×, division by a non-zero
    /// constant, non-negative integer powers, a positive constant raised to a continuous power, and exp, sin, cos, sinh, cosh, tanh, atan, abs and erf
    /// of continuous arguments. False means only that this was not shown.
    /// </summary>
    internal static bool IsContinuous(ExpressionNode node) => node switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } => true,
        NamedConstantExpression { Name: "pi" or "e" } => true,
        SymbolExpression { Name: not "i" } => true,
        UnaryExpression { Operator: "-" or "+" } unary => IsContinuous(unary.Operand),
        BinaryExpression { Operator: "+" or "-" or "*" } binary => IsContinuous(binary.Left) && IsContinuous(binary.Right),
        BinaryExpression { Operator: "/" } quotient => IsContinuous(quotient.Left) && IsNonZeroConstant(quotient.Right),
        BinaryExpression { Operator: "^" } power => ContinuousPower(power.Left, power.Right),
        FunctionExpression { Arguments.Length: 1 } function => ContinuousFunctions.Contains(function.Name.ToLowerInvariant()) && IsContinuous(function.Arguments[0]),
        _ => false,
    };

    private static bool IsConstant(ExpressionNode node) => Ex.FreeSymbols(node).Count == 0 && !ComplexParts.MentionsImaginaryUnit(node);

    private static bool IsNonZeroConstant(ExpressionNode node)
        => IsConstant(node) && NumericalMethods.NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) && value != 0;

    private static bool ContinuousPower(ExpressionNode @base, ExpressionNode exponent)
    {
        if (Ex.TryRational(exponent, out var n) && n.Denominator.IsOne && n.Numerator >= 0) return IsContinuous(@base);
        return IsConstant(@base) && NumericalMethods.NumericalOperations.TryConstant(@base, out var b) && b > 0 && IsContinuous(exponent);
    }

    // ---- the region ------------------------------------------------------------------------------------------------------------------------------

    private static Func<double[], double> Compile(ExpressionNode node, ImmutableArray<string> names, string what)
    {
        if (names.IsEmpty)
        {
            if (DoubleFunction.TryCompile(node, "\u0000", out var constant, out _)) return _ => constant(0);
        }
        else if (DoubleFunction.TryCompileN(node, names, out var compiled)) return compiled;
        throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The {what} could not be evaluated as a real function of {string.Join(", ", names)}.");
    }

    /// <summary>
    /// Interior sample points of the region, a product grid of about <see cref="SamplePoints"/> points laid out level by level. Throws when a lower
    /// bound lies above its upper bound at a sample, since the bounds then describe no region.
    /// </summary>
    private static List<double[]> Samples(IteratedRegion region)
    {
        var d = region.Dimension;
        var perLevel = Math.Max(2, (int)Math.Floor(Math.Pow(SamplePoints, 1.0 / d)));
        var lowers = new Func<double[], double>[d];
        var uppers = new Func<double[], double>[d];
        for (var k = 0; k < d; k++)
        {
            var outer = region.Variables.Take(k).ToImmutableArray();
            lowers[k] = Compile(region.Levels[k].Lower, outer, $"lower bound of {region.Levels[k].Variable}");
            uppers[k] = Compile(region.Levels[k].Upper, outer, $"upper bound of {region.Levels[k].Variable}");
        }
        var points = new List<double[]>();
        var current = new double[d];
        void Fill(int k)
        {
            if (k == d) { points.Add((double[])current.Clone()); return; }
            var prefix = current.Take(k).ToArray();
            var lo = lowers[k](prefix);
            var hi = uppers[k](prefix);
            if (!double.IsFinite(lo) || !double.IsFinite(hi))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The bounds of {region.Variables[k]} are not finite numbers at {Point(region, prefix)}.");
            if (hi < lo)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
                    $"Each lower bound must lie below its upper bound, but the bounds of {region.Variables[k]} are reversed at {Point(region, prefix)}.");
            for (var j = 0; j < perLevel; j++)
            {
                current[k] = lo + (hi - lo) * (j + 0.5) / perLevel;
                Fill(k + 1);
            }
        }
        Fill(0);
        return points;
    }

    private static string Point(IteratedRegion region, double[] values)
        => values.Length == 0 ? "every point" : string.Join(", ", values.Select((v, k) => string.Create(CultureInfo.InvariantCulture, $"{region.Variables[k]} = {v:G6}")));

    private static void CheckWeight(ExpressionNode? weight, IteratedRegion region, List<double[]> samples)
    {
        if (weight is null) return;
        var w = Compile(weight, region.Variables, "weight");
        foreach (var point in samples)
        {
            var value = w(point);
            if (double.IsNaN(value)) throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The weight is not defined at {Point(region, point)}.");
            if (value < 0)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, string.Create(CultureInfo.InvariantCulture, $"The weight must be non-negative, but it is {value:G6} at {Point(region, point)}."));
        }
    }

    private static void CheckSymbols(IteratedRegion region, IEnumerable<(ExpressionNode? Node, string What)> parts)
    {
        foreach (var (node, what) in parts)
        {
            if (node is null) continue;
            var stray = Ex.FreeSymbols(node).FirstOrDefault(name => !region.Variables.Contains(name));
            if (stray is not null)
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The {what} mentions {stray}, which is not one of the variables {string.Join(", ", region.Variables)}.");
        }
    }

    private static bool BoundsContinuous(IteratedRegion region) => region.Levels.All(static l => IsContinuous(l.Lower) && IsContinuous(l.Upper));

    private static string Space(string name, ExpressionNode? weight, IteratedRegion region)
        => name + (weight is null ? "" : " with weight " + Ui.ReadableMathFormatter.Format(weight)) + " on the region " + region.Show();

    /// <summary>The nested quadrature runs on the double-precision adaptive provider; its error figures are estimates, not bounds.</summary>
    private static readonly MultivariableOptions Quadrature = MultivariableOptions.Default with { Quadrature = NumericalQuadratureProvider.Instance };

    /// <summary>The iterated integral of a non-negative integrand: exact when every level is, otherwise nested quadrature; both are tried so they can be compared.</summary>
    private static MultipleIntegralResult Integrate(ExpressionNode integrand, IteratedRegion region)
        => new MultipleIntegrator(Quadrature).Integrate(new IteratedIntegral(integrand, region.Levels), MultipleIntegralMode.Auto, crossCheck: true);

    private static double ExactValue(MultipleIntegralResult result) => result.Approximate ?? double.NaN;

    // ---- Lp --------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>‖f‖_p on the region with weight w (null for w = 1), for f = re + i·im.</summary>
    internal static NormOutcome Lp(ExpressionNode re, ExpressionNode im, IteratedRegion region, Rational p, ExpressionNode? weight)
    {
        if (p < Rational.One)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidPRange, "Lp norms need p ≥ 1; for 0 < p < 1 the triangle inequality fails, so ‖·‖_p is not a norm.");
        CheckSymbols(region, [(re, "function"), (im, "function"), (weight, "weight")]);
        var samples = Samples(region);
        CheckWeight(weight, region, samples);
        var integrand = Power(re, im, p);
        if (weight is not null) integrand = Ex.Mul(integrand, weight);
        var space = Space("L^" + FunctionNorms.Show(p), weight, region);
        var continuous = IsContinuous(re) && IsContinuous(im) && (weight is null || IsContinuous(weight)) && BoundsContinuous(region);
        return Measured(integrand, region, p, space, continuous, out _,
            $"f{(weight is null ? "" : " and the weight")} and the bounds are continuous, so |f|^{FunctionNorms.Show(p)}{(weight is null ? "" : "·w")} is integrable on the closed bounded region.");
    }

    /// <summary>|f|^p for f = re + i·im: f^p itself for a real f and even integer p, |f|^p for a real f otherwise, and (re² + im²)^{p/2} for a complex f.</summary>
    private static ExpressionNode Power(ExpressionNode re, ExpressionNode im, Rational p)
    {
        if (Ex.IsZero(im))
        {
            var magnitude = p.Denominator.IsOne && p.Numerator.IsEven ? re : Ex.Fn("abs", re);
            return p == Rational.One ? magnitude : Ex.Pow(magnitude, Ex.Rat(p));
        }
        var squared = ComplexFunctionNorms.SquaredModulus(re, im);
        var half = p / new Rational(2, 1);
        return half == Rational.One ? squared : Ex.Pow(squared, Ex.Rat(half));
    }

    /// <summary>(∫ integrand)^{1/p} with membership decided as the class summary describes.</summary>
    private static NormOutcome Measured(ExpressionNode integrand, IteratedRegion region, Rational p, string space, bool continuous, out ExpressionNode? integral, string continuityNote)
    {
        var result = Integrate(integrand, region);
        integral = result.IsExact ? result.ExactValue : null;
        var notes = new List<string>();
        if (result.Diagnostic is { Length: > 0 } diagnostic) notes.Add(diagnostic);
        if (!continuous)
        {
            if (result.IsExact && result.CrossCheck == NumericalAgreement.Agrees)
            {
                notes.Insert(0, "Every level of the iterated integral was evaluated exactly, and an independent nested quadrature agrees with the value.");
                return Root(ExactValue(result), result.ExactValue, ApproximationStatus.Exact, 0, p, notes);
            }
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                $"Whether f is in {space} was not decided: the integrand was not shown continuous on the closed region, and its iterated integral was not evaluated exactly with an agreeing quadrature.",
                notes);
        }
        notes.Insert(0, continuityNote);
        if (result.IsExact) return Root(ExactValue(result), result.ExactValue, ApproximationStatus.Exact, 0, p, notes);
        if (result.HasApproximation)
            return Root(result.Numerical!.Value, null, ApproximationStatus.Estimate, result.Numerical.AchievedError, p, notes);
        return new(Membership.Member, double.NaN, null, ApproximationStatus.ResourceLimited, 0, FunctionSpaceCodes.ResourceLimited,
            $"f is in {space} because its integrand is continuous on a closed bounded region, but the value did not finish within its limits.", [.. notes]);
    }

    private static NormOutcome Root(double integral, ExpressionNode? closed, ApproximationStatus status, double error, Rational p, List<string> notes)
    {
        var inverse = 1 / FunctionNorms.D(p);
        var value = p == Rational.One ? integral : Math.Pow(Math.Max(0, integral), inverse);
        // d(I^{1/p}) = I^{1/p − 1} dI / p.
        var scaled = p == Rational.One || integral <= 0 ? error : error * inverse * Math.Pow(integral, inverse - 1);
        var root = closed is null ? null : p == Rational.One ? closed : Ex.SimplifyKeeping(Ex.Pow(closed, Ex.Rat(Rational.One / p)), []);
        return new(Membership.Member, value, root, status, scaled, null, "", [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    // ---- essential supremum ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// ‖f‖_∞ on a box for a continuous f, where the essential supremum is the maximum of |f|: the maximum of u² + v² over the box, from the global
    /// extrema finder, which gives a value only when its candidate list is proven complete.
    /// </summary>
    internal static NormOutcome EssentialSupremum(ExpressionNode re, ExpressionNode im, IteratedRegion region)
    {
        CheckSymbols(region, [(re, "function"), (im, "function")]);
        Samples(region);
        if (!region.IsBox || !IsContinuous(re) || !IsContinuous(im))
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                "The essential supremum in several variables is decided only for a continuous function on a box, where it is the maximum of |f|.", []);
        // For a real f, max |f| = max(max f, −min f) needs the critical points of f itself; |f|² would add a whole curve of critical points where f = 0.
        var real = Ex.IsZero(im);
        var body = real ? re : ComplexFunctionNorms.SquaredModulus(re, im);
        const string note = "f is continuous on the closed box, so its essential supremum is the maximum of |f|, found among the critical points, the faces and the vertices.";
        // A variable the function does not depend on would make every critical point one of a line of them, so the box is cut down to the variables it uses.
        var used = region.Levels.Where(l => body.TraversePreOrder().Any(n => n is SymbolExpression { Name: var name } && name == l.Variable)).ToList();
        if (used.Count == 0)
        {
            var constant = Ex.SimplifyKeeping(real ? Ex.Fn("abs", body) : Ex.Fn("sqrt", body), []);
            return new(Membership.Member, NumericalOperations.TryConstant(constant, out var c) ? c : double.NaN, constant, ApproximationStatus.Exact, 0, null, "",
                ["|f| is constant on the box, so it is its own essential supremum."]);
        }
        var function = new MultivariableFunction([.. used.Select(static l => l.Variable)], body);
        var box = new BoxRegion([.. used.Select(static l => new BoxBound(l.Variable, l.Lower, l.Upper))]);
        var found = new GlobalExtremaFinder(LinearAlgebra.LinearAlgebraProvider.Options).Find(function, box);
        if (found.Maximum is not { } maximum || (real && found.Minimum is null) || !found.IsDetermined)
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                "f is continuous on the closed box, so it is bounded, but the maximum of |f| was not established" + (found.Diagnostic is null ? "." : ": " + found.Diagnostic), []);
        if (!real)
            return new(Membership.Member, Math.Sqrt(Math.Max(0, maximum.ValueApproximate)), Ex.SimplifyKeeping(Ex.Fn("sqrt", maximum.Value), []), ApproximationStatus.Exact, 0, null, "", [note]);
        var minimum = found.Minimum!;
        var top = Math.Abs(maximum.ValueApproximate) >= Math.Abs(minimum.ValueApproximate) ? maximum : minimum;
        return new(Membership.Member, Math.Abs(top.ValueApproximate), Ex.SimplifyKeeping(Ex.Fn("abs", top.Value), []), ApproximationStatus.Exact, 0, null, "", [note]);
    }

    // ---- inner product ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>The real and imaginary parts of ⟨f, g⟩_w on the region, or a refusal in the first part when either function is not shown to be in L²_w.</summary>
    internal static (NormOutcome Re, NormOutcome? Im) Inner((ExpressionNode Re, ExpressionNode Im) f, (ExpressionNode Re, ExpressionNode Im) g, IteratedRegion region, ExpressionNode? weight)
    {
        var two = new Rational(2, 1);
        foreach (var (h, name) in new[] { (f, "first"), (g, "second") })
        {
            var norm = Lp(h.Re, h.Im, region, two, weight);
            if (!norm.IsMember) return (norm with { Message = $"The {name} function: " + norm.Message, Notes = norm.Notes.Add(FunctionNorms.ConventionNote) }, null);
        }
        var (real, imaginary) = ComplexFunctionNorms.ProductParts(f, g);
        var re = Product(real, region, weight);
        if (!re.IsMember) return (re, null);
        var im = Product(imaginary, region, weight);
        return im.IsMember ? (re with { Notes = re.Notes.Add(FunctionNorms.ConventionNote) }, im) : (im, null);
    }

    /// <summary>∫ h·w over the region for a product of two functions in L²_w, which converges absolutely by Cauchy–Schwarz.</summary>
    private static NormOutcome Product(ExpressionNode product, IteratedRegion region, ExpressionNode? weight)
    {
        if (Ex.IsZero(product)) return new(Membership.Member, 0, Ex.Int(0), ApproximationStatus.Exact, 0, null, "", []);
        if (weight is not null) product = Ex.Mul(product, weight);
        var result = Integrate(product, region);
        if (result.IsExact) return new(Membership.Member, ExactValue(result), result.ExactValue, ApproximationStatus.Exact, 0, null, "", []);
        if (result.HasApproximation)
            return new(Membership.Member, result.Numerical!.Value, null, ApproximationStatus.Estimate, result.Numerical.AchievedError, null, "", []);
        return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.ResourceLimited,
            "The inner product integral did not finish within its limits although both functions are square-integrable" + (result.Diagnostic is null ? "." : ": " + result.Diagnostic), []);
    }

    // ---- Sobolev ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>‖u‖_{H^k} (or the seminorm, which keeps only |α| = k) on the region, with an optional weight on every term, for u = re + i·im.</summary>
    internal static NormOutcome Sobolev(ExpressionNode re, ExpressionNode im, IteratedRegion region, int k, ExpressionNode? weight, bool seminorm)
    {
        if (k < 0 || k > FunctionNorms.MaximumSobolevOrder)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The Sobolev order must be a whole number from 0 to {FunctionNorms.MaximumSobolevOrder}.");
        CheckSymbols(region, [(re, "function"), (im, "function"), (weight, "weight")]);
        var samples = Samples(region);
        CheckWeight(weight, region, samples);
        var indices = MultiIndices(region.Dimension, k).ToList();
        if (indices.Count > MaximumSobolevTerms)
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.ResourceLimited,
                $"The norm of order {k} in {region.Dimension} variables has {indices.Count} partial derivatives, more than the {MaximumSobolevTerms} summed in one norm.", []);
        var space = "H^" + k.ToString(CultureInfo.InvariantCulture);
        var derivatives = new Dictionary<string, (ExpressionNode Re, ExpressionNode Im)> { [Key(new int[region.Dimension])] = (re, im) };
        var differentiator = new CalculusDifferentiator();
        foreach (var alpha in indices.OrderBy(static a => a.Sum()))
        {
            var key = Key(alpha);
            if (derivatives.ContainsKey(key)) continue;
            var j = Array.FindIndex(alpha, static n => n > 0);
            var lower = (int[])alpha.Clone();
            lower[j]--;
            var (r, i) = derivatives[Key(lower)];
            derivatives[key] = (Derivative(differentiator, r, region.Variables[j]), Derivative(differentiator, i, region.Variables[j]));
        }
        if (!derivatives.Values.All(static d => IsContinuous(d.Re) && IsContinuous(d.Im)) || (weight is not null && !IsContinuous(weight)) || !BoundsContinuous(region))
            return NormOutcome.Refusal(Membership.Undecided, FunctionSpaceCodes.UndecidedMembership,
                $"Membership in {space} in several variables is decided only when u, the weight, the bounds and every partial derivative of u through order {k} are continuous, so that the classical derivatives are the weak ones; that was not shown here.",
                [MultiIndexNote]);
        var terms = indices.Where(a => !seminorm || a.Sum() == k).Select(a => derivatives[Key(a)]).Select(static d => ComplexFunctionNorms.SquaredModulus(d.Re, d.Im)).ToList();
        ExpressionNode integrand = terms.Aggregate(static (s, t) => Ex.Add(s, t));
        integrand = Ex.SimplifyKeeping(weight is null ? integrand : Ex.Mul(integrand, weight), []);
        var outcome = Measured(integrand, region, new Rational(2, 1), Space(space, weight, region), continuous: true, out var integral,
            $"u and its partial derivatives through order {k} are continuous on the closed bounded region, so they are its weak derivatives and each is square-integrable.");
        if (!outcome.IsMember) return outcome with { Notes = outcome.Notes.Add(MultiIndexNote) };
        var squared = outcome.Closed is not null && integral is not null ? Ui.ReadableMathFormatter.Format(integral) : (outcome.Value * outcome.Value).ToString("G15", CultureInfo.InvariantCulture);
        return outcome with { Notes = [$"The squared {(seminorm ? "seminorm" : "norm")} in {space} is {squared}.", MultiIndexNote, .. outcome.Notes] };
    }

    private static ExpressionNode Derivative(CalculusDifferentiator differentiator, ExpressionNode node, string variable)
    {
        if (Ex.IsZero(node)) return Ex.Int(0);
        var d = differentiator.Differentiate(node, variable);
        if (!d.IsExact || d.Expression is null)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.UndecidedMembership, $"A partial derivative in {variable} was not computed exactly.");
        return Ex.SimplifyKeeping(d.Expression, []);
    }

    private static string Key(int[] alpha) => string.Join(",", alpha);

    /// <summary>Every multi-index of length d with |α| ≤ k.</summary>
    private static IEnumerable<int[]> MultiIndices(int d, int k)
    {
        var current = new int[d];
        IEnumerable<int[]> Walk(int position, int left)
        {
            if (position == d) { yield return (int[])current.Clone(); yield break; }
            for (var n = 0; n <= left; n++)
            {
                current[position] = n;
                foreach (var alpha in Walk(position + 1, left - n)) yield return alpha;
            }
            current[position] = 0;
        }
        return Walk(0, k);
    }
}
