using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;

namespace VoltaMathEngine.Spectral;

/// <summary>A refusal of the Poisson summation layer: the code, a colon and the sentence that says why.</summary>
internal sealed class PoissonStop(string code, string message) : Exception($"{code}: {message}")
{
    public string Code { get; } = code;
}

/// <summary>Codes owned by the Poisson summation layer.</summary>
internal static class PoissonCodes
{
    /// <summary>The Fourier transform of f has no closed form in the transform table, so the dual side cannot be summed; no numerical transform is attempted.</summary>
    internal const string NoClosedFormTransform = "unsupported:closed-form-transform";
}

/// <summary>Which sufficient condition was proven and what was shown for it.</summary>
internal sealed record PoissonHypothesis(string Condition, string Statement, ImmutableArray<string> Notes);

/// <summary>
/// Proves the hypotheses of the Poisson summation formula from the symbolic form of f. Two sufficient conditions are accepted, both from the
/// summation formula section of the Digital Library of Mathematical Functions: (1.8.14) f is twice continuously differentiable on the real line and
/// both f and |f″| are integrable there, which gives Σ f(n) = Σ f̂(m) over all integers; (1.8.15) f is continuous and of bounded variation on [0, ∞),
/// integrable there, and tends to 0 at infinity, which gives ½f(0) + Σ_{n≥1} f(n) = ∫₀^∞ f + 2 Σ_{m≥1} ∫₀^∞ f(x) cos(2πmx) dx. Applied to f(x) and to f(−x)
/// and added, (1.8.15) also gives the two-sided formula for a function continuous at 0 whose two halves each satisfy it; that second use is a
/// consequence derived here, not a statement of the cited section.
/// Everything is decided by the proof tools of the function-space layer: f is split into smooth pieces (with the singularities of f′ and f″ inside a
/// piece cut out as well), continuity across each breakpoint is read from one-sided limits, and integrability is decided by a closed form or a
/// comparison with a power. A grid of sample values is never a proof; when only that is available the request is refused.
/// </summary>
internal static class PoissonHypotheses
{
    /// <summary>One smooth cell of the line: f, f′ and f″ as single formulas on the open interval from Lower to Upper (a null end is infinite).</summary>
    private sealed record Cell(ExpressionNode? Lower, ExpressionNode? Upper, ExpressionNode F, ExpressionNode D1, ExpressionNode D2);

    internal static PoissonHypothesis Establish(ExpressionNode f, string x, bool oneSided)
    {
        var half = oneSided ? "[0, ∞)" : "the real line";
        var notes = new List<string>();
        List<Cell> cells;
        bool complete;
        try { (cells, complete) = Build(f, x, oneSided ? Ex.Int(0) : null, notes); }
        catch (FunctionSpaceRefusal refusal) when (refusal.Code == FunctionSpaceCodes.ResourceLimited)
        {
            throw new PoissonStop(SpectralCodes.ResourceLimited, refusal.Message);
        }
        catch (FunctionSpaceRefusal refusal)
        {
            throw new PoissonStop(SpectralCodes.HypothesisUnverified, $"the smooth pieces of f could not be found ({refusal.Message}), so neither sufficient condition could be established.");
        }
        if (!complete)
            throw new PoissonStop(SpectralCodes.HypothesisUnverified, "the breakpoints of f (or of its first two derivatives) could not all be located, so continuity could not be proven; neither sufficient condition could be established. Sampled values are not a proof and were not used.");

        // f must be integrable: a proven divergence on any cell is an invalid request, an undecided integral is an unverified one.
        foreach (var cell in cells)
        {
            var verdict = Integral(Ex.Fn("abs", cell.F), x, cell);
            if (verdict == IntegralVerdict.PositiveInfinity)
                throw new PoissonStop(SpectralCodes.InvalidDomain, $"f is not integrable over {half}: the integral of |f| over ({Show(cell)}) diverges.");
            if (verdict != IntegralVerdict.Finite)
                throw new PoissonStop(SpectralCodes.HypothesisUnverified, $"whether f is integrable over {half} was not decided (the integral of |f| over ({Show(cell)}) could be neither evaluated nor compared with a power), so neither sufficient condition could be established.");
        }
        notes.Add($"f is integrable over {half}: the integral of |f| is finite on every smooth piece, proven by a closed form or a comparison with a power.");

        // Continuity of f across every breakpoint; a one-sided limit that is not a finite number cannot be compared.
        for (var i = 0; i + 1 < cells.Count; i++)
        {
            var point = cells[i].Upper!;
            var at = Ui.ReadableMathFormatter.Format(point);
            var jump = FunctionNorms.Jump(cells[i].F, cells[i + 1].F, x, point);
            if (jump is true)
                throw new PoissonStop(SpectralCodes.HypothesisUnverified, $"f has a jump at {x} = {at}, so it is neither twice continuously differentiable nor continuous; neither sufficient condition holds.");
            if (jump is null)
                throw new PoissonStop(SpectralCodes.HypothesisUnverified, $"the one-sided limits of f at {x} = {at} could not be shown to be equal and finite, so continuity was not proven and neither sufficient condition could be established.");
        }
        if (oneSided && FunctionNorms.OneSided(cells[0].F, x, Ex.Int(0), LimitDirection.FromRight) is null)
            throw new PoissonStop(SpectralCodes.HypothesisUnverified, "the limit of f at 0 from the right is not a finite number, so f is not continuous on [0, ∞).");
        notes.Add("f is continuous: its one-sided limits agree at every breakpoint.");

        var reasons = new List<string>();
        if (!oneSided && TwiceDifferentiable(cells, x, reasons))
        {
            notes.Add("f′ and f″ are continuous across every breakpoint and f″ is integrable, so f is twice continuously differentiable with f and |f″| integrable.");
            return new("1.8.14", "f is twice continuously differentiable with f and |f″| integrable over the real line.", [.. notes]);
        }

        // Bounded variation of a continuous piecewise smooth function is the integral of |f′|.
        foreach (var cell in cells)
        {
            var verdict = Integral(Ex.Fn("abs", cell.D1), x, cell);
            if (verdict == IntegralVerdict.Finite) continue;
            reasons.Add(verdict == IntegralVerdict.PositiveInfinity
                ? $"|f′| is not integrable over ({Show(cell)}), so f is not of bounded variation"
                : $"whether |f′| is integrable over ({Show(cell)}) was not decided");
            throw new PoissonStop(SpectralCodes.HypothesisUnverified, $"neither sufficient condition could be established: {string.Join("; ", reasons)}.");
        }
        if (reasons.Count > 0) notes.Add($"The first condition (1.8.14, twice continuously differentiable) was not established: {string.Join("; ", reasons)}.");
        notes.Add("f′ is integrable over every smooth piece, so f is of bounded variation.");
        var statement = oneSided
            ? "f is continuous and of bounded variation on [0, ∞) (its total variation is the proven finite integral of |f′|), integrable there, and tends to 0 at infinity (a function of bounded variation has a limit, and integrability forces the limit to be 0)."
            : "f is continuous on the real line and of bounded variation on [0, ∞) and on (−∞, 0] (its total variation is the proven finite integral of |f′|), integrable, and tends to 0 at both ends (a function of bounded variation has a limit, and integrability forces the limit to be 0). The two-sided formula follows by applying the one-sided statement to f(x) and f(−x) and adding, which uses continuity at 0.";
        return new("1.8.15", statement, [.. notes]);
    }

    private static bool TwiceDifferentiable(List<Cell> cells, string x, List<string> reasons)
    {
        for (var i = 0; i + 1 < cells.Count; i++)
        {
            var point = cells[i].Upper!;
            var at = Ui.ReadableMathFormatter.Format(point);
            var j1 = FunctionNorms.Jump(cells[i].D1, cells[i + 1].D1, x, point);
            if (j1 is not false)
            {
                reasons.Add(j1 is true ? $"f′ jumps at {x} = {at}, so f has a corner there and is not twice continuously differentiable" : $"the one-sided limits of f′ at {x} = {at} were not shown equal and finite");
                return false;
            }
            var j2 = FunctionNorms.Jump(cells[i].D2, cells[i + 1].D2, x, point);
            if (j2 is not false)
            {
                reasons.Add(j2 is true ? $"f″ jumps at {x} = {at}, so f is not twice continuously differentiable" : $"the one-sided limits of f″ at {x} = {at} were not shown equal and finite");
                return false;
            }
        }
        foreach (var cell in cells)
        {
            var verdict = Integral(Ex.Fn("abs", cell.D2), x, cell);
            if (verdict == IntegralVerdict.Finite) continue;
            reasons.Add(verdict == IntegralVerdict.PositiveInfinity ? $"|f″| is not integrable over ({Show(cell)})" : $"whether |f″| is integrable over ({Show(cell)}) was not decided");
            return false;
        }
        return true;
    }

    private static string Show(Cell cell)
        => (cell.Lower is null ? "−∞" : Ui.ReadableMathFormatter.Format(cell.Lower)) + ", " + (cell.Upper is null ? "∞" : Ui.ReadableMathFormatter.Format(cell.Upper));

    /// <summary>Finite means proven finite, by a value or by comparison with a power; every other outcome is returned as it is.</summary>
    private static IntegralVerdict Integral(ExpressionNode integrand, string x, Cell cell)
    {
        try
        {
            var result = PiecewiseIntegrals.Integrate(integrand, x, cell.Lower, cell.Upper, nonNegative: true);
            return result.Verdict == IntegralVerdict.ResourceLimited && result.ShownFinite ? IntegralVerdict.Finite : result.Verdict;
        }
        catch (FunctionSpaceRefusal) { return IntegralVerdict.Undecided; }
    }

    /// <summary>The cells of f on (lower, ∞) or the line, each carrying f, f′ and f″; singularities of f′ and f″ become breakpoints of their own.</summary>
    private static (List<Cell> Cells, bool Complete) Build(ExpressionNode f, string x, ExpressionNode? lower, List<string> notes)
    {
        var complete = true;
        var differentiator = new CalculusDifferentiator();
        ExpressionNode Derive(ExpressionNode body)
        {
            var d = differentiator.Differentiate(body, x);
            if (!d.IsExact || d.Expression is null) throw new FunctionSpaceRefusal(FunctionSpaceCodes.UndecidedMembership, "a classical derivative on one piece was not computed exactly");
            return Ex.SimplifyKeeping(d.Expression, []);
        }
        var first = PiecewiseIntegrals.Split(f, x, lower, null);
        complete &= first.Complete;
        notes.AddRange(first.Notes);
        var cells = new List<Cell>();
        foreach (var p0 in first.Pieces)
        {
            var d1 = Derive(p0.Body);
            var second = PiecewiseIntegrals.Split(d1, x, p0.Lower, p0.Upper);
            complete &= second.Complete;
            notes.AddRange(second.Notes);
            foreach (var p1 in second.Pieces)
            {
                var d2 = Derive(p1.Body);
                var third = PiecewiseIntegrals.Split(d2, x, p1.Lower, p1.Upper);
                complete &= third.Complete;
                notes.AddRange(third.Notes);
                foreach (var p2 in third.Pieces) cells.Add(new Cell(p2.Lower, p2.Upper, p0.Body, p1.Body, p2.Body));
            }
        }
        return (cells, complete);
    }
}
