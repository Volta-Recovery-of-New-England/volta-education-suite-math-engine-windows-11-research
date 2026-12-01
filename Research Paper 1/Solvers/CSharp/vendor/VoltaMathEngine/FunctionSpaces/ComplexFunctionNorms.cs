using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// Norms, inner products and weak derivatives of a complex-valued function f = u + iv of one real variable, through its real and imaginary parts:
/// |f|² = u² + v², so f is in L^p_w exactly when (u² + v²)^{p/2} w is integrable; ⟨f, g⟩ = ∫ f·conj(g)·w has real part ∫ (u_f u_g + v_f v_g) w and
/// imaginary part ∫ (v_f u_g − u_f v_g) w; ‖f‖²_{H^k} = ‖u‖²_{H^k} + ‖v‖²_{H^k}; and the weak derivative is u' + i v'. Each piece goes through the
/// real routines, so membership is still decided only by a proven divergence or a proven finite value.
/// </summary>
internal static class ComplexFunctionNorms
{
    /// <summary>u² + v², with sin² + cos² = 1 applied, so that |e^{ix}|² is 1 and not cos² x + sin² x.</summary>
    internal static ExpressionNode SquaredModulus(ExpressionNode re, ExpressionNode im) => Reduced(Ex.Add(Ex.Pow(re, 2), Ex.Pow(im, 2)));

    /// <summary>The real and imaginary parts of f·conj(g): u_f u_g + v_f v_g and v_f u_g − u_f v_g.</summary>
    internal static (ExpressionNode Re, ExpressionNode Im) ProductParts((ExpressionNode Re, ExpressionNode Im) f, (ExpressionNode Re, ExpressionNode Im) g)
        => (Reduced(Ex.Add(Ex.Mul(f.Re, g.Re), Ex.Mul(f.Im, g.Im))), Reduced(Ex.Sub(Ex.Mul(f.Im, g.Re), Ex.Mul(f.Re, g.Im))));

    private static ExpressionNode Reduced(ExpressionNode node) => Ex.SimplifyKeeping(TrigReduction.Reduce(Ex.SimplifyKeeping(node, [])), []);

    internal static ExpressionNode Combine(ExpressionNode re, ExpressionNode im) => Ex.SimplifyKeeping(Ex.Add(re, Ex.Mul(im, Ex.Sym("i"))), []);

    internal static NormOutcome Lp(ExpressionNode re, ExpressionNode im, string x, ExpressionNode? a, ExpressionNode? b, Rational p, ExpressionNode? weight)
        => FunctionNorms.LpOfSquaredModulus(SquaredModulus(re, im), x, a, b, p, weight);

    /// <summary>‖f‖_∞ as the essential supremum of the real function |f| = sqrt(u² + v²).</summary>
    internal static NormOutcome EssentialSupremum(ExpressionNode re, ExpressionNode im, string x, ExpressionNode? a, ExpressionNode? b)
        => FunctionNorms.EssentialSupremum(Ex.Fn("sqrt", SquaredModulus(re, im)), x, a, b);

    /// <summary>The real and imaginary parts of ⟨f, g⟩_w, or a refusal in the first part when either function is not shown to be in L²_w.</summary>
    internal static (NormOutcome Re, NormOutcome? Im) Inner((ExpressionNode Re, ExpressionNode Im) f, (ExpressionNode Re, ExpressionNode Im) g, string x,
        ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight)
    {
        var two = new Rational(2, 1);
        foreach (var (h, name) in new[] { (f, "first"), (g, "second") })
        {
            var norm = FunctionNorms.LpOfSquaredModulus(SquaredModulus(h.Re, h.Im), x, a, b, two, weight);
            if (!norm.IsMember)
                return (norm with { Message = $"The {name} function: " + norm.Message, Notes = norm.Notes.Add(FunctionNorms.ConventionNote) }, null);
        }
        var (real, imaginary) = ProductParts(f, g);
        var re = Part(real, x, a, b, weight);
        if (!re.IsMember) return (re, null);
        var im = Part(imaginary, x, a, b, weight);
        return im.IsMember ? (re with { Notes = re.Notes.Add(FunctionNorms.ConventionNote) }, im) : (im, null);
    }

    private static NormOutcome Part(ExpressionNode product, string x, ExpressionNode? a, ExpressionNode? b, ExpressionNode? weight)
        => Ex.IsZero(product) ? new(Membership.Member, 0, Ex.Int(0), ApproximationStatus.Exact, 0, null, "", []) : FunctionNorms.ProductIntegral(product, x, a, b, weight);

    /// <summary>‖u + iv‖_{H^k} = sqrt(‖u‖²_{H^k} + ‖v‖²_{H^k}); f is in H^k exactly when both parts are.</summary>
    internal static NormOutcome Sobolev(ExpressionNode re, ExpressionNode im, string x, ExpressionNode? a, ExpressionNode? b, int k, ExpressionNode? weight, bool seminorm)
    {
        var outcomes = new[] { (FunctionNorms.Sobolev(re, x, a, b, k, weight, seminorm), "real"), (FunctionNorms.Sobolev(im, x, a, b, k, weight, seminorm), "imaginary") };
        foreach (var (part, name) in outcomes.OrderBy(static o => o.Item1.Membership == Membership.NotMember ? 0 : 1))
            if (!part.IsMember) return part with { Message = $"The {name} part: " + part.Message };
        var (u, v) = (outcomes[0].Item1, outcomes[1].Item1);
        var squared = u.Value * u.Value + v.Value * v.Value;
        ExpressionNode? closedSquared = u.Closed is not null && v.Closed is not null ? Ex.SimplifyKeeping(Ex.Add(Ex.Pow(u.Closed, 2), Ex.Pow(v.Closed, 2)), []) : null;
        var space = "H^" + k.ToString(CultureInfo.InvariantCulture);
        var shown = closedSquared is null ? squared.ToString("G15", CultureInfo.InvariantCulture) : Ui.ReadableMathFormatter.Format(closedSquared);
        // Each part's first note states its own squared norm; the combined one replaces both.
        var notes = new List<string> { $"The squared {(seminorm ? "seminorm" : "norm")} in {space} is the sum over the real and imaginary parts, {shown}." };
        notes.AddRange(u.Notes.Skip(1));
        notes.AddRange(v.Notes.Skip(1));
        var root = closedSquared is null ? null : Ex.SimplifyKeeping(Ex.Fn("sqrt", closedSquared), []);
        return new(Membership.Member, Math.Sqrt(squared), root, ApproximationStatuses.Weakest(u.Status, v.Status), u.ErrorEstimate + v.ErrorEstimate, null, "",
            [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    internal static (ExpressionNode? Derivative, string? Code, string Message, ImmutableArray<string> Notes) WeakDerivative(ExpressionNode re, ExpressionNode im, string x,
        ExpressionNode? a, ExpressionNode? b)
    {
        var u = FunctionNorms.WeakDerivative(re, x, a, b);
        if (u.Derivative is null) return (null, u.Code, "The real part: " + u.Message, u.Notes);
        var v = FunctionNorms.WeakDerivative(im, x, a, b);
        if (v.Derivative is null) return (null, v.Code, "The imaginary part: " + v.Message, v.Notes);
        return (Combine(u.Derivative, v.Derivative), null, "", [.. u.Notes.Concat(v.Notes).Distinct(StringComparer.Ordinal)]);
    }
}
