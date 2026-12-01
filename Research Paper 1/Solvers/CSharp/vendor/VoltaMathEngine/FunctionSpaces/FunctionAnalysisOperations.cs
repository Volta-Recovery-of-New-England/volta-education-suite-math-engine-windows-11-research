using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// Calculator calls for function spaces on an interval of one real variable: lpnorm and lpmember (‖f‖_p and membership in L^p, p ≥ 1 or inf), innerl2 (the
/// weighted L² inner product), sobolevnorm and weakdiff (H^k norms and weak derivatives of piecewise smooth functions), orthocoef, orthosum and
/// parseval (generalized Fourier coefficients, partial sums and Bessel or Parseval sums for a classical or declared orthogonal system), gramfit
/// (best approximation from a basis that need not be orthogonal) and stieltjes (Riemann–Stieltjes and Lebesgue–Stieltjes integrals, with cantor
/// as a declared integrator). lpnorm, lpmember, innerl2, sobolevnorm and weakdiff also take a complex-valued function, split into real and imaginary
/// parts, and all but weakdiff take a function of several variables on a bounded iterated region; the expansions, gramfit and stieltjes stay real
/// and one-variable. A floating-point value carries its status and is never certified, because no interval arithmetic is registered.
/// </summary>
internal static class FunctionAnalysisOperations
{
    internal const string LpNormName = "lp-norm";

    internal const string LpMemberName = "lp-membership";

    internal const string InnerName = "l2-inner-product";

    internal const string SobolevName = "sobolev-norm";

    internal const string WeakDerivativeName = "weak-derivative";

    internal const string CoefficientsName = "orthogonal-coefficients";

    internal const string PartialSumName = "orthogonal-partial-sum";

    internal const string ParsevalName = "parseval-sum";

    internal const string GramFitName = "gram-best-approximation";

    internal const string StieltjesName = "stieltjes-integral";

    /// <summary>A closed form longer than this is shown as a decimal, with a note that the value was computed exactly.</summary>
    internal const int LongestShownClosedForm = 240;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (LpNormName, "The Lp norm of f on (a, b), p ≥ 1 or inf for the essential supremum, with an optional weight: lpnorm(f, x, a, b, p) or lpnorm(f, x, a, b, p, w)", (e, _) => Guard(e, LpNormName, "lpnorm", 5, 6, LpNorm)),
        (LpMemberName, "Whether f lies in Lp on (a, b), decided by a proven finite value or a proven divergence: lpmember(f, x, a, b, p) or lpmember(f, x, a, b, p, w)", (e, _) => Guard(e, LpMemberName, "lpmember", 5, 6, LpMember)),
        (InnerName, "The weighted L² inner product ⟨f, g⟩ = ∫ f·g·w on (a, b): innerl2(f, g, x, a, b) or innerl2(f, g, x, a, b, w)", (e, _) => Guard(e, InnerName, "innerl2", 5, 6, Inner)),
        (SobolevName, "The Sobolev norm or seminorm of order k on (a, b) with weak derivatives: sobolevnorm(u, x, a, b, k), with an optional weight and semi", (e, _) => Guard(e, SobolevName, "sobolevnorm", 5, 7, Sobolev)),
        (WeakDerivativeName, "The weak derivative of a piecewise smooth u on (a, b), or the reason it is not a function: weakdiff(u, x, a, b)", (e, _) => Guard(e, WeakDerivativeName, "weakdiff", 4, 4, WeakDerivative)),
        (CoefficientsName, "Generalized Fourier coefficients of f for a classical system through order N, or for a declared orthogonal system: orthocoef(f, x, legendre, N) or orthocoef(f, x, vector(φ0, φ1, …), a, b)", (e, _) => Guard(e, CoefficientsName, "orthocoef", 4, 6, Coefficients)),
        (PartialSumName, "The partial sum S_N of the orthogonal expansion of f, its best approximation from the span, with the squared error: orthosum(f, x, fourier, N) or the same forms as orthocoef", (e, _) => Guard(e, PartialSumName, "orthosum", 4, 6, PartialSum)),
        (ParsevalName, "The Bessel sum Σ |c_n|²‖φ_n‖² through N against ‖f‖², with Parseval's identity for a complete system: parseval(f, x, fourier, N) or the same forms as orthocoef", (e, _) => Guard(e, ParsevalName, "parseval", 4, 6, Parseval)),
        (GramFitName, "The best weighted L² approximation of f from a basis that need not be orthogonal, from the Gram system: gramfit(f, x, vector(ψ0, ψ1, …), a, b), with an optional weight and condition bound", (e, _) => Guard(e, GramFitName, "gramfit", 5, 7, GramFitCall)),
        (StieltjesName, "The Riemann–Stieltjes integral ∫ f dα over [a, b] with its total variation, or a Lebesgue–Stieltjes convention: stieltjes(f, alpha, x, a, b) or the same with rs, closed, open, leftopen or rightopen", (e, _) => Guard(e, StieltjesName, "stieltjes", 5, 6, Stieltjes)),
    ];

    /// <summary>A request this layer refuses, with its code and the sentence that says why.</summary>
    private sealed class Stop(string? code, string message) : Exception(message)
    {
        public string? Code { get; } = code;
    }

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Stop stop) { return Refused(operation, stop.Code, stop.Message); }
        catch (FunctionSpaceRefusal refusal) { return Refused(operation, refusal.Code, refusal.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Refused(string operation, string? code, string text) => SymbolicResult.Failed(code is null ? text : $"{code}: {text}", operation);

    /// <summary>The calculator result, with the note on missing interval arithmetic whenever the value was not computed exactly.</summary>
    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string> notes)
    {
        var list = notes.Where(note => !string.IsNullOrWhiteSpace(note)).Distinct(StringComparer.Ordinal).ToList();
        if (status != ApproximationStatus.Exact && !list.Contains(OrthogonalExpansions.UncertifiedNote)) list.Add(OrthogonalExpansions.UncertifiedNote);
        return ApproximationOperations.Report(operation, answer, status, list);
    }

    /// <summary>The closed form when there is one of a readable length, otherwise the decimal value.</summary>
    private static ExpressionNode Shown(ExpressionNode? closed, double value, List<string> notes)
    {
        if (closed is null) return NumericalOperations.Number(value);
        if (closed.CanonicalForm.Length <= LongestShownClosedForm) return closed;
        notes.Add("The value was computed exactly, but its closed form is too long to show; the decimal is the exact value rounded to double precision.");
        return NumericalOperations.Number(value);
    }

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string Format(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    private static bool IsInfinity(ExpressionNode node) => Word(node) is "inf" or "infinity" or "oo" or "∞";

    /// <summary>The variable: a single real variable. A vector of variables asks for a function of several variables, which is outside these spaces.</summary>
    private static string Variable(ExpressionNode node)
    {
        if (node is FunctionExpression { Name: "vector" })
            throw new Stop(FunctionSpaceCodes.UnsupportedDomain, "These spaces are on an interval of one real variable; functions of several variables are not supported.");
        return node is SymbolExpression { Name: var name } && !IsInfinity(node)
            ? name
            : throw new Stop(FunctionSpaceCodes.InvalidArgument, "The variable must be a single variable name.");
    }

    /// <summary>A real function of x: the imaginary unit puts it outside the real spaces these calls work in.</summary>
    private static ExpressionNode Real(ExpressionNode node, string x, string what)
    {
        if (x != "i" && node.TraversePreOrder().Any(n => n is SymbolExpression { Name: "i" }))
            throw new Stop(FunctionSpaceCodes.UnsupportedDomain, $"The {what} is complex-valued; only real functions of a real variable are supported.");
        return node;
    }

    /// <summary>The two ends of the interval; null stands for an infinite end, which inf, infinity, oo or ∞ asks for.</summary>
    private static (ExpressionNode? Lower, ExpressionNode? Upper) Interval(ExpressionNode lower, ExpressionNode upper, string x)
    {
        var a = End(lower, x, "lower", lowerEnd: true);
        var b = End(upper, x, "upper", lowerEnd: false);
        if (!(PiecewiseIntegrals.Bound(a, double.NegativeInfinity) < PiecewiseIntegrals.Bound(b, double.PositiveInfinity)))
            throw new Stop(FunctionSpaceCodes.InvalidArgument, "The interval needs a lower end below the upper end.");
        return (a, b);
    }

    private static ExpressionNode? End(ExpressionNode node, string x, string which, bool lowerEnd)
    {
        var negative = node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner);
        if (IsInfinity(node) || negative)
            return negative == lowerEnd ? null : throw new Stop(FunctionSpaceCodes.InvalidArgument, $"The {which} end cannot be {(negative ? "-inf" : "inf")}.");
        Real(node, x, which + " end");
        if (Ex.Mentions(node, x) || !NumericalOperations.TryConstant(node, out var value) || !double.IsFinite(value))
            throw new Stop(FunctionSpaceCodes.InvalidArgument, $"The {which} end must be a real number, inf or -inf.");
        return node;
    }

    private static ExpressionNode? Weight(ExpressionNode node, string x) => Real(node, x, "weight");

    private static bool IsVector(ExpressionNode node) => node is FunctionExpression { Name: "vector" };

    /// <summary>
    /// The real and imaginary parts of a function of real variables. A variable named i is a real variable, so nothing is split; otherwise the
    /// imaginary unit makes the function complex-valued, and its parts must be separable without a branch choice.
    /// </summary>
    private static (ExpressionNode Re, ExpressionNode Im) Parts(ExpressionNode node, IReadOnlyCollection<string> variables, string what)
    {
        if (variables.Contains("i")) return (node, Ex.Int(0));
        return ComplexParts.Split(node) ?? throw new Stop(FunctionSpaceCodes.UnsupportedDomain,
            $"The real and imaginary parts of the {what} were not separated: complex arguments are split only through sums, products, quotients, integer powers, exp, sin, cos, sinh, cosh, conj, re, im and abs.");
    }

    private static bool IsReal((ExpressionNode Re, ExpressionNode Im) parts) => Ex.IsZero(parts.Im);

    /// <summary>
    /// A bounded region of several variables: vector(x1, x2, …) with the lower ends vector(a1, a2, …) and the upper ends vector(b1, b2, …), outermost
    /// variable first, where each variable's ends may mention only the variables before it.
    /// </summary>
    private static IteratedRegion Region(ExpressionNode variables, ExpressionNode lower, ExpressionNode upper)
    {
        var names = new List<string>();
        foreach (var argument in ((FunctionExpression)variables).Arguments)
        {
            if (argument is not SymbolExpression { Name: var name } || IsInfinity(argument) || name == "i")
                throw new Stop(FunctionSpaceCodes.InvalidArgument, "Each variable in the vector must be a single variable name other than i.");
            if (names.Contains(name)) throw new Stop(FunctionSpaceCodes.InvalidArgument, $"The variable {name} appears twice.");
            names.Add(name);
        }
        if (names.Count < 2) throw new Stop(FunctionSpaceCodes.InvalidArgument, "A vector of variables needs at least two; give a single variable by itself.");
        if (names.Count > SeveralVariableNorms.MaximumDimension)
            throw new Stop(FunctionSpaceCodes.UnsupportedDomain, $"At most {SeveralVariableNorms.MaximumDimension} variables are supported.");
        if (lower is not FunctionExpression { Name: "vector" } lows || upper is not FunctionExpression { Name: "vector" } highs
            || lows.Arguments.Length != names.Count || highs.Arguments.Length != names.Count)
            throw new Stop(FunctionSpaceCodes.InvalidArgument,
                "For several variables, give the lower ends as vector(a1, a2, …) and the upper ends as vector(b1, b2, …), one for each variable, outermost first.");
        var levels = new List<IteratedLevel>();
        for (var k = 0; k < names.Count; k++)
        {
            foreach (var end in new[] { lows.Arguments[k], highs.Arguments[k] })
            {
                if (end.TraversePreOrder().Any(IsInfinity))
                    throw new Stop(FunctionSpaceCodes.UnsupportedDomain, "Regions of several variables must be bounded; every end must be finite.");
                if (ComplexParts.MentionsImaginaryUnit(end)) throw new Stop(FunctionSpaceCodes.InvalidArgument, "The ends of the region must be real.");
            }
            levels.Add(new IteratedLevel(names[k], lows.Arguments[k], highs.Arguments[k]));
        }
        try { _ = new IteratedIntegral(Ex.Int(1), [.. levels]); }
        catch (ArgumentException)
        {
            throw new Stop(FunctionSpaceCodes.UnsupportedDomain,
                "The region must be written by iterated bounds: each variable's ends may mention only the variables listed before it.");
        }
        return new IteratedRegion([.. levels]);
    }

    private static int Order(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value) || value < 0 || value > int.MaxValue)
            throw new Stop(FunctionSpaceCodes.InvalidArgument, $"The {what} must be a whole number, 0 or more.");
        return (int)value;
    }

    // ---- lpnorm and lpmember -----------------------------------------------------------------------------------------------------------------------

    /// <summary>p as a rational number of at least 1, or null for inf.</summary>
    private static Rational? Exponent(ExpressionNode node)
    {
        if (IsInfinity(node)) return null;
        if (Ex.TryRational(node, out var p)) return p;
        throw new Stop(FunctionSpaceCodes.InvalidArgument, "p must be a rational number of at least 1, or inf for the essential supremum.");
    }

    private static NormOutcome Norm(FunctionExpression call, out string space)
    {
        if (IsVector(call.Arguments[1]))
        {
            var region = Region(call.Arguments[1], call.Arguments[2], call.Arguments[3]);
            var parts = Parts(call.Arguments[0], region.Variables, "function");
            var q = Exponent(call.Arguments[4]);
            var w = call.Arguments.Length == 6 ? Weight(call.Arguments[5], "") : null;
            if (q is null)
            {
                if (w is not null) throw new Stop(FunctionSpaceCodes.InvalidArgument, "The essential supremum is taken without a weight; leave the weight out for p = inf.");
                space = "L^∞ on the region " + region.Show();
                return SeveralVariableNorms.EssentialSupremum(parts.Re, parts.Im, region);
            }
            space = FunctionNorms.SpaceName(q.Value, w) + " on the region " + region.Show();
            return SeveralVariableNorms.Lp(parts.Re, parts.Im, region, q.Value, w);
        }
        var x = Variable(call.Arguments[1]);
        var f = Parts(call.Arguments[0], [x], "function");
        var (a, b) = Interval(call.Arguments[2], call.Arguments[3], x);
        var p = Exponent(call.Arguments[4]);
        var weight = call.Arguments.Length == 6 ? Weight(call.Arguments[5], x) : null;
        if (p is null)
        {
            // The essential supremum is taken against Lebesgue measure; against w dx it would ignore the sets where w vanishes.
            if (weight is not null) throw new Stop(FunctionSpaceCodes.InvalidArgument, "The essential supremum is taken without a weight; leave the weight out for p = inf.");
            space = "L^∞";
            return IsReal(f) ? FunctionNorms.EssentialSupremum(f.Re, x, a, b) : ComplexFunctionNorms.EssentialSupremum(f.Re, f.Im, x, a, b);
        }
        space = FunctionNorms.SpaceName(p.Value, weight);
        return IsReal(f) ? FunctionNorms.Lp(f.Re, x, a, b, p.Value, weight) : ComplexFunctionNorms.Lp(f.Re, f.Im, x, a, b, p.Value, weight);
    }

    private static SymbolicResult LpNorm(FunctionExpression call)
    {
        var outcome = Norm(call, out var space);
        if (!outcome.IsMember) return Refused(LpNormName, outcome.Code, outcome.Message);
        var notes = new List<string> { $"‖f‖ in {space}." };
        var answer = Shown(outcome.Closed, outcome.Value, notes);
        if (outcome.Status != ApproximationStatus.Exact && outcome.ErrorEstimate > 0) notes.Add($"Error figure: {G(outcome.ErrorEstimate)}, an estimate, not a bound.");
        return Report(LpNormName, answer, outcome.Status, [.. notes, .. outcome.Notes]);
    }

    private static SymbolicResult LpMember(FunctionExpression call)
    {
        var outcome = Norm(call, out var space);
        // Membership is decided only by a proven divergence or a proven finite integral, so a decided verdict is exact even when the norm is numerical.
        switch (outcome.Membership)
        {
            case Membership.NotMember:
                return Report(LpMemberName, LiteralExpression.Boolean(false), ApproximationStatus.Exact, [$"{FunctionSpaceCodes.NotInSpace}: {outcome.Message}", .. outcome.Notes]);
            case Membership.Undecided:
                return Refused(LpMemberName, outcome.Code, outcome.Message);
            case Membership.Member when outcome.Code is not null:
                return Report(LpMemberName, LiteralExpression.Boolean(true), ApproximationStatus.Exact, [$"{outcome.Code}: {outcome.Message}", .. outcome.Notes]);
        }
        var value = outcome.Closed is { } closed && closed.CanonicalForm.Length <= LongestShownClosedForm ? Format(closed) : G(outcome.Value);
        return Report(LpMemberName, LiteralExpression.Boolean(true), ApproximationStatus.Exact,
            [$"f is in {space}: the integral was shown finite, and ‖f‖ = {value} ({ApproximationStatuses.StatusLine(outcome.Status)})", .. outcome.Notes]);
    }

    // ---- innerl2 -----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Inner(FunctionExpression call)
    {
        (NormOutcome Re, NormOutcome? Im) outcome;
        if (IsVector(call.Arguments[2]))
        {
            var region = Region(call.Arguments[2], call.Arguments[3], call.Arguments[4]);
            var w = call.Arguments.Length == 6 ? Weight(call.Arguments[5], "") : null;
            outcome = SeveralVariableNorms.Inner(Parts(call.Arguments[0], region.Variables, "first function"), Parts(call.Arguments[1], region.Variables, "second function"), region, w);
        }
        else
        {
            var x = Variable(call.Arguments[2]);
            var f = Parts(call.Arguments[0], [x], "first function");
            var g = Parts(call.Arguments[1], [x], "second function");
            var (a, b) = Interval(call.Arguments[3], call.Arguments[4], x);
            var weight = call.Arguments.Length == 6 ? Weight(call.Arguments[5], x) : null;
            outcome = IsReal(f) && IsReal(g) ? (FunctionNorms.Inner(f.Re, g.Re, x, a, b, weight), null) : ComplexFunctionNorms.Inner(f, g, x, a, b, weight);
        }
        var (re, im) = outcome;
        if (!re.IsMember) return Refused(InnerName, re.Code, re.Message);
        var notes = new List<string>();
        ExpressionNode answer;
        var status = re.Status;
        var error = re.ErrorEstimate;
        if (im is null) answer = Shown(re.Closed, re.Value, notes);
        else
        {
            status = ApproximationStatuses.Weakest(re.Status, im.Status);
            error += im.ErrorEstimate;
            var closed = re.Closed is not null && im.Closed is not null ? ComplexFunctionNorms.Combine(re.Closed, im.Closed) : null;
            if (closed is not null && closed.CanonicalForm.Length <= LongestShownClosedForm) answer = closed;
            else
            {
                if (closed is not null) notes.Add("The value was computed exactly, but its closed form is too long to show; the decimals are the exact parts rounded to double precision.");
                answer = ComplexFunctionNorms.Combine(NumericalOperations.Number(re.Value), NumericalOperations.Number(im.Value));
            }
        }
        if (status != ApproximationStatus.Exact && error > 0) notes.Add($"Error figure: {G(error)}, an estimate, not a bound.");
        return Report(InnerName, answer, status, [.. notes, .. re.Notes, .. im?.Notes ?? []]);
    }

    // ---- sobolevnorm and weakdiff ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Sobolev(FunctionExpression call)
    {
        var several = IsVector(call.Arguments[1]);
        var region = several ? Region(call.Arguments[1], call.Arguments[2], call.Arguments[3]) : null;
        var x = several ? "" : Variable(call.Arguments[1]);
        var u = Parts(call.Arguments[0], region is null ? [x] : region.Variables, "function");
        var (a, b) = several ? (null, null) : Interval(call.Arguments[2], call.Arguments[3], x);
        var k = Order(call.Arguments[4], "Sobolev order");
        ExpressionNode? weight = null;
        var semi = false;
        for (var i = 5; i < call.Arguments.Length; i++)
        {
            if (Word(call.Arguments[i]) == "semi")
            {
                if (i != call.Arguments.Length - 1) throw new Stop(FunctionSpaceCodes.InvalidArgument, "semi must be the last argument.");
                semi = true;
            }
            else if (i == 5) weight = Weight(call.Arguments[i], x);
            else throw new Stop(FunctionSpaceCodes.InvalidArgument, "The argument after the weight may only be semi, for the seminorm.");
        }
        var outcome = region is not null ? SeveralVariableNorms.Sobolev(u.Re, u.Im, region, k, weight, semi)
            : IsReal(u) ? FunctionNorms.Sobolev(u.Re, x, a, b, k, weight, semi)
            : ComplexFunctionNorms.Sobolev(u.Re, u.Im, x, a, b, k, weight, semi);
        if (!outcome.IsMember) return Refused(SobolevName, outcome.Code, outcome.Message);
        var notes = new List<string>();
        var answer = Shown(outcome.Closed, outcome.Value, notes);
        return Report(SobolevName, answer, outcome.Status, [.. notes, .. outcome.Notes]);
    }

    private static SymbolicResult WeakDerivative(FunctionExpression call)
    {
        if (IsVector(call.Arguments[1]))
            throw new Stop(FunctionSpaceCodes.UnsupportedDomain, "The weak derivative is taken in one variable; sobolevnorm measures the partial derivatives of a function of several variables.");
        var x = Variable(call.Arguments[1]);
        var u = Parts(call.Arguments[0], [x], "function");
        var (a, b) = Interval(call.Arguments[2], call.Arguments[3], x);
        var (derivative, code, message, notes) = IsReal(u) ? FunctionNorms.WeakDerivative(u.Re, x, a, b) : ComplexFunctionNorms.WeakDerivative(u.Re, u.Im, x, a, b);
        if (derivative is null) return Refused(WeakDerivativeName, code, message);
        return Report(WeakDerivativeName, derivative, ApproximationStatus.Exact, notes);
    }

    // ---- orthocoef, orthosum and parseval ----------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The system a call names: a classical family with its truncation order (and, for fourier, an optional interval), or a declared system given as
    /// vector(φ0, φ1, …) on (a, b) with an optional weight.
    /// </summary>
    private static (ExpressionNode F, OrthogonalSystem System) System(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1]);
        var f = Real(call.Arguments[0], x, "function");
        if (call.Arguments[2] is FunctionExpression { Name: "vector" } declared)
        {
            if (call.Arguments.Length < 5)
                throw new Stop(FunctionSpaceCodes.InvalidArgument, "A declared system needs its interval: vector(φ0, φ1, …), a, b, with an optional weight after them.");
            var (a, b) = Interval(call.Arguments[3], call.Arguments[4], x);
            var weight = call.Arguments.Length == 6 ? Weight(call.Arguments[5], x) : null;
            var elements = declared.Arguments.Select(element => Real(element, x, "system function")).ToArray();
            return (f, OrthogonalExpansions.Declared(elements, x, a, b, weight));
        }
        var word = Word(call.Arguments[2]);
        if (word is null || OrthogonalExpansions.Family(word) is not { } family)
            throw new Stop(FunctionSpaceCodes.InvalidArgument,
                "The third argument names a system: fourier, legendre, chebyshevt, chebyshevu, hermite, hermitep or laguerre, or vector(φ0, φ1, …) for a declared system.");
        var degree = Order(call.Arguments[3], "truncation order N");
        if (call.Arguments.Length == 5)
            throw new Stop(FunctionSpaceCodes.InvalidArgument, "An interval needs both ends.");
        if (call.Arguments.Length == 6)
        {
            if (family != OrthogonalFamily.Fourier)
                throw new Stop(FunctionSpaceCodes.InvalidArgument, $"The {word} system lives on its own interval with its own weight; only fourier takes an interval.");
            var (a, b) = Interval(call.Arguments[4], call.Arguments[5], x);
            if (a is null || b is null) throw new Stop(FunctionSpaceCodes.InvalidArgument, "The trigonometric system needs a finite interval.");
            return (f, OrthogonalExpansions.Classical(family, x, degree, a, b));
        }
        return (f, OrthogonalExpansions.Classical(family, x, degree));
    }

    /// <summary>
    /// The Sturm–Liouville system a call names as sturmliouville(p, q, w, a, b) or sturmliouville(p, q, w, a, b, left, right) followed by the number of
    /// eigenfunctions N, with p, q and w functions of the call's variable; null when the third argument is not one.
    /// </summary>
    private static SturmLiouvilleSystem? SturmLiouvilleOf(FunctionExpression call)
    {
        if (call.Arguments[2] is not FunctionExpression { Name: "sturmliouville" } problem) return null;
        if (call.Arguments.Length != 4 || problem.Arguments.Length is not (5 or 7))
            throw new Stop(FunctionSpaceCodes.InvalidArgument,
                "A Sturm–Liouville system is written sturmliouville(p, q, w, a, b), with Dirichlet ends, or sturmliouville(p, q, w, a, b, left, right), followed by the number of eigenfunctions N.");
        var x = Variable(call.Arguments[1]);
        var count = Order(call.Arguments[3], "number of eigenfunctions N");
        var left = problem.Arguments.Length == 7 ? SturmLiouvilleExpansions.Boundary(problem.Arguments[5]) : DifferentialEquations.Analytic.SturmLiouvilleBoundary.Dirichlet;
        var right = problem.Arguments.Length == 7 ? SturmLiouvilleExpansions.Boundary(problem.Arguments[6]) : DifferentialEquations.Analytic.SturmLiouvilleBoundary.Dirichlet;
        return SturmLiouvilleExpansions.System(problem.Arguments[0], problem.Arguments[1], problem.Arguments[2], x, problem.Arguments[3], problem.Arguments[4], left, right, count);
    }

    private static SymbolicResult SturmLiouvilleCoefficients(FunctionExpression call, SturmLiouvilleSystem system)
    {
        var f = Real(call.Arguments[0], system.Variable, "function");
        var expansion = SturmLiouvilleExpansions.Expand(f, system);
        var notes = new List<string> { $"Coefficients c_1 to c_{system.Count} of f in the eigenfunctions of {system.Name}, c_n = ⟨f, φ_n⟩_w/‖φ_n‖²_w, with φ_n the eigenfunction of the n-th eigenvalue in increasing order." };
        return Report(CoefficientsName, Ex.Fn("vector", [.. expansion.Coefficients.Select(c => (ExpressionNode)NumericalOperations.Number(c))]), expansion.Status, [.. notes, .. expansion.Notes]);
    }

    private static SymbolicResult SturmLiouvilleParseval(FunctionExpression call, SturmLiouvilleSystem system)
    {
        var f = Real(call.Arguments[0], system.Variable, "function");
        var expansion = SturmLiouvilleExpansions.Expand(f, system);
        var notes = new List<string> { $"The Bessel sum Σ |c_n|²‖φ_n‖²_w through N = {system.Count} for the eigenfunctions of {system.Name}, against ‖f‖²_w = {G(expansion.NormSquared)}; the shortfall is {G(expansion.Gap)}." };
        return Report(ParsevalName, NumericalOperations.Number(expansion.BesselSum), expansion.Status, [.. notes, .. expansion.Notes]);
    }

    private static SymbolicResult Coefficients(FunctionExpression call)
    {
        if (SturmLiouvilleOf(call) is { } eigenfunctions) return SturmLiouvilleCoefficients(call, eigenfunctions);
        var (f, system) = System(call);
        var expansion = OrthogonalExpansions.Coefficients(f, system);
        var notes = new List<string> { $"Coefficients c_0 to c_{system.Count - 1} of f in {system.Name}, c_n = ⟨f, φ_n⟩/‖φ_n‖²." };
        if (system.Family == OrthogonalFamily.Fourier) notes.Add("The trigonometric system is ordered 1, cos, sin, cos 2, sin 2, …, so the sine coefficient b_k is entry 2k and the cosine coefficient a_k is entry 2k − 1.");
        var entries = new ExpressionNode[system.Count];
        for (var n = 0; n < entries.Length; n++)
            entries[n] = expansion.Closed[n] is { } closed && closed.CanonicalForm.Length <= LongestShownClosedForm ? closed : NumericalOperations.Number(expansion.Coefficients[n]);
        return Report(CoefficientsName, Ex.Fn("vector", entries), expansion.Status, [.. notes, .. system.Notes, .. expansion.Notes]);
    }

    private static SymbolicResult PartialSum(FunctionExpression call)
    {
        if (SturmLiouvilleOf(call) is not null)
            throw new Stop(FunctionSpaceCodes.NoClosedForm,
                "The eigenfunctions of a Sturm–Liouville system are computed on a grid and have no closed form, so S_N cannot be written as an expression. orthocoef gives the coefficients and parseval gives ‖f − S_N‖²_w as the shortfall of the Bessel sum.");
        var (f, system) = System(call);
        var partial = OrthogonalExpansions.Partial(f, system);
        var notes = new List<string>();
        var error = partial.ErrorClosed is { } closed && closed.CanonicalForm.Length <= LongestShownClosedForm ? Format(closed) : G(partial.ErrorSquared);
        notes.Add($"Squared error ‖f − S_N‖² = {error}.");
        return Report(PartialSumName, partial.Sum, partial.Status, [.. notes, .. system.Notes, .. partial.Notes]);
    }

    private static SymbolicResult Parseval(FunctionExpression call)
    {
        if (SturmLiouvilleOf(call) is { } eigenfunctions) return SturmLiouvilleParseval(call, eigenfunctions);
        var (f, system) = System(call);
        var bessel = OrthogonalExpansions.Bessel(f, system);
        var notes = new List<string>();
        var answer = Shown(bessel.SumClosed, bessel.Sum, notes);
        var norm = bessel.NormSquaredClosed is { } closed && closed.CanonicalForm.Length <= LongestShownClosedForm ? Format(closed) : G(bessel.NormSquared);
        notes.Insert(0, $"The Bessel sum Σ |c_n|²‖φ_n‖² through N, against ‖f‖² = {norm}; the shortfall is {G(bessel.Gap)}.");
        return Report(ParsevalName, answer, bessel.Status, [.. notes, .. system.Notes, .. bessel.Notes]);
    }

    // ---- gramfit -----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult GramFitCall(FunctionExpression call)
    {
        var x = Variable(call.Arguments[1]);
        var f = Real(call.Arguments[0], x, "function");
        if (call.Arguments[2] is not FunctionExpression { Name: "vector" } basis)
            throw new Stop(FunctionSpaceCodes.InvalidArgument, "The basis is written vector(ψ0, ψ1, …).");
        var (a, b) = Interval(call.Arguments[3], call.Arguments[4], x);
        ExpressionNode? weight = null;
        var bound = OrthogonalExpansions.DefaultConditionBound;
        // A sixth argument that does not mention x is the condition bound; with seven arguments the sixth is the weight and the seventh the bound.
        if (call.Arguments.Length == 7 || call.Arguments.Length == 6 && Ex.Mentions(call.Arguments[5], x))
            weight = Weight(call.Arguments[5], x);
        var boundArgument = call.Arguments.Length == 7 ? call.Arguments[6] : call.Arguments.Length == 6 && weight is null ? call.Arguments[5] : null;
        if (boundArgument is not null && (!NumericalOperations.TryConstant(boundArgument, out bound) || !(bound >= 1) || !double.IsFinite(bound)))
            throw new Stop(FunctionSpaceCodes.InvalidArgument, "The condition bound must be a real number of at least 1.");
        var elements = basis.Arguments.Select(element => Real(element, x, "basis function")).ToArray();
        var fit = OrthogonalExpansions.Gram(f, elements, x, a, b, weight, bound);
        var coefficients = fit.Closed.Select((closed, n) => closed is not null && closed.CanonicalForm.Length <= LongestShownClosedForm ? Format(closed) : G(fit.Coefficients[n]));
        var error = fit.ErrorClosed is { } exact && exact.CanonicalForm.Length <= LongestShownClosedForm ? Format(exact) : G(fit.ErrorSquared);
        var notes = new List<string>
        {
            $"Coefficients on the basis: {string.Join(", ", coefficients)}.",
            $"Squared error ‖f − p‖² = {error}.",
            string.Create(CultureInfo.InvariantCulture, $"Condition number of the Gram matrix: {fit.ConditionNumber:G6}, within the bound {bound:G3}."),
        };
        return Report(GramFitName, fit.Fit, fit.Status, [.. notes, .. fit.Notes]);
    }

    // ---- stieltjes ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Stieltjes(FunctionExpression call)
    {
        var x = Variable(call.Arguments[2]);
        var f = Real(call.Arguments[0], x, "integrand");
        var alpha = Real(call.Arguments[1], x, "integrator");
        var (a, b) = Interval(call.Arguments[3], call.Arguments[4], x);
        StieltjesConvention? convention = null;
        if (call.Arguments.Length == 6)
            convention = StieltjesIntegrals.Convention(Word(call.Arguments[5])
                ?? throw new Stop(FunctionSpaceCodes.InvalidEndpointConvention, "The endpoint convention is one word: rs, closed, open, leftopen or rightopen."));
        var outcome = StieltjesIntegrals.Integrate(f, alpha, x, a, b, convention);
        var notes = new List<string>();
        var answer = Shown(outcome.Closed, outcome.Value, notes);
        var variation = outcome.VariationClosed is { } closed && closed.CanonicalForm.Length <= LongestShownClosedForm ? Format(closed) : G(outcome.TotalVariation);
        notes.Add($"Total variation of the integrator on the interval: {variation}.");
        if (outcome.Status != ApproximationStatus.Exact && outcome.ErrorEstimate > 0) notes.Add($"Error figure: {G(outcome.ErrorEstimate)}, an estimate, not a bound.");
        return Report(StieltjesName, answer, outcome.Status, [.. notes, .. outcome.Notes]);
    }
}
