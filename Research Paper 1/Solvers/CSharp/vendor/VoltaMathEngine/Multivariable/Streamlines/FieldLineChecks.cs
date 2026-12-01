using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// The result of checking a first integral H along a line: the largest |H(x_i) − H(x_0)| over the stored points (per segment where H is undefined
/// between them), the drift tolerance it was held to (the stated factor times the integrator's absolute plus relative tolerance at the scale of H),
/// and the first offending point when it fails. A pass is numerical: small drift is consistent with the line, it does not certify it. A failure is
/// unverified with the offending index; nothing is claimed.
/// </summary>
public sealed record InvariantCheck(
    string Status,
    bool Passed,
    double MaximumDeviation,
    int? OffendingIndex,
    double DriftTolerance,
    double Factor,
    double SeedValue,
    int Segments,
    string Invariant,
    string? Diagnostic)
{
    /// <summary>
    /// The checked line with its verification set by this check: numerical when the check passed, unverified otherwise. Null when no check ran
    /// (no line, an unusable invariant, or no stream function).
    /// </summary>
    public FieldLine? Line { get; init; }
}

/// <summary>
/// Invariant checks on traced lines. A line of a field with a first integral H (H constant along the flow) must keep H; a planar divergence-free
/// field has the stream function ψ with ψ_y = u and ψ_x = −v as one, used only when a single-valued ψ is constructed and verified on the field's
/// whole domain; otherwise the check returns unverified:no-global-stream-function and a local chart may be supplied as H instead.
/// </summary>
public static class FieldLineChecks
{
    public const double DefaultFactor = 100;

    public static InvariantCheck Invariant(FieldLine line, ExpressionNode invariant, double factor = DefaultFactor)
    {
        var text = invariant.CanonicalForm;
        if (line.Points.Length == 0) return Fail(StreamlineStatus.Seed, text, factor, "There is no line to check.");
        var names = StreamField.VariableNames(line.Dimension);
        var free = Ex.FreeSymbols(invariant).Where(n => !names.Contains(n)).ToList();
        if (free.Count > 0) return Fail(StreamlineStatus.Parameters, text, factor, $"The invariant has unset names {string.Join(", ", free)}.");
        if (!DoubleFunction.TryCompileN(invariant, names, out var h)) return Fail(StreamlineStatus.Form, text, factor, "The invariant cannot be evaluated numerically.");
        var values = line.Points.Select(p => h(p)).ToArray();
        if (values.All(static v => !double.IsFinite(v))) return Fail(StreamlineStatus.UndefinedInvariant, text, factor, "The invariant is not defined at any point of the line.");

        var firstFinite = values.First(double.IsFinite);
        var tolerance = factor * (line.Tolerance.Absolute + line.Tolerance.Relative * Math.Max(1, Math.Abs(firstFinite)));
        var worst = 0.0;
        int? offending = null;
        var segments = 0;
        double? anchor = null;
        for (var i = 0; i < values.Length; i++)
        {
            if (!double.IsFinite(values[i])) { anchor = null; continue; }
            if (anchor is null) { anchor = values[i]; segments++; continue; }
            var deviation = Math.Abs(values[i] - anchor.Value);
            if (deviation > worst) worst = deviation;
            if (offending is null && deviation > tolerance) offending = i;
        }
        var passed = offending is null;
        var diagnostic = passed
            ? $"H stays within {worst:G4} of its starting value against the drift tolerance {tolerance:G4} ({factor:G4} times the integrator tolerance at the scale of H). A pass does not prove the line correct."
            : $"H drifts by {worst:G4}, past the drift tolerance {tolerance:G4}, first at point {offending}.";
        if (segments > 1) diagnostic += $" H is undefined between some points, so the line was checked in {segments} separate segments.";
        var checkedLine = passed
            ? line with { Verification = StreamlineStatus.Numerical, VerifiedBy = text }
            : line with { Verification = StreamlineStatus.Unverified, VerifiedBy = null };
        return new(passed ? StreamlineStatus.Numerical : StreamlineStatus.Unverified, passed, worst, offending, tolerance, factor, firstFinite, segments, text, diagnostic)
        {
            Line = checkedLine,
        };
    }

    /// <summary>The check with the stream function of a planar divergence-free field, when a single-valued one exists on the field's domain.</summary>
    public static InvariantCheck StreamFunction(StreamField field, FieldLine line, double factor = DefaultFactor)
    {
        var (psi, refusal) = BuildStreamFunction(field);
        return psi is null ? Fail(refusal!.Value.Status, "ψ", factor, refusal.Value.Message) : Invariant(line, psi, factor);
    }

    /// <summary>ψ with ψ_x = −v and ψ_y = u, the potential of (−v, u), constructed and verified; or the reason there is none.</summary>
    public static (ExpressionNode? StreamFunction, (string Status, string Message)? Refusal) BuildStreamFunction(StreamField field)
    {
        if (field.Dimension != 2) return (null, (StreamlineStatus.Unverified, "A stream function belongs to a planar field; give an invariant H for a spatial one."));
        var operators = new VectorFieldOperator();
        var divergence = operators.Divergence(field.Field);
        if (!divergence.IsExact || !divergence.Zero.IsProven)
            return (null, (StreamlineStatus.Unverified, "The field is not shown to be divergence-free, so it has no stream function; give an invariant H."));
        var rotated = new VectorField(field.Field.Variables, [Ex.Neg(field.Field.Components[1]), field.Field.Components[0]], field.Field.Restrictions);
        var construction = operators.ConstructPotential(rotated);
        if (construction.Status != PotentialConstructionStatus.Constructed || construction.Potential is null || construction.Verification is not { Verified: true })
            return (null, (StreamlineStatus.NoGlobalStreamFunction, "No single-valued stream function was constructed and verified on the whole domain of the field; supply a local chart as the invariant H for the part of the line it covers."));
        var conservative = operators.IsConservative(rotated);
        if (conservative.Verdict != ConservativeVerdict.Conservative)
            return (null, (StreamlineStatus.NoGlobalStreamFunction, "The rotated field is not shown to be a gradient on the whole domain, so a stream function may not be single-valued there; supply a local chart as the invariant H."));
        return (construction.Potential.Body, null);
    }

    private static InvariantCheck Fail(string status, string invariant, double factor, string message)
        => new(status, false, double.NaN, null, double.NaN, factor, double.NaN, 0, invariant, $"{status}: {message}");
}
