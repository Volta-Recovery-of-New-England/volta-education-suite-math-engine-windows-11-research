using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// What is known about the curvature of f on a declared convex domain. Each finding is proven, failed with a witness, or undecided, and carries the status
/// of the weakest step behind it after its certificate was replayed. Strict convexity is failed only by a witness; a route that cannot prove it leaves it
/// undecided. <see cref="M"/> is the strong convexity modulus when <see cref="Strong"/> is proven.
/// </summary>
internal sealed record ConvexityReport(
    ConvexFinding Convex, ConvexFinding Strict, ConvexFinding Strong, Rational? M,
    ConvexFinding Concave, ConvexFinding StrictConcave,
    ImmutableDictionary<string, Rational>? Witness,
    string? DcpCertificate, VerificationResult? DcpReplay,
    string? HessianCertificate, VerificationResult? HessianReplay)
{
    internal bool IsAffine => Convex.IsProven && Concave.IsProven;
}

/// <summary>
/// Decides convexity on a declared domain by two routes. The composition-rule route (<see cref="DisciplinedConvexity"/>) proves convexity or concavity
/// and strictness; it never proves the opposite. The second-order route (<see cref="HessianCertifier"/>) proves or refutes convexity, strictness and a
/// strong convexity modulus. Every certificate is checked by its replay, and a claim whose certificate does not replay is dropped to undecided. Concavity
/// is convexity of −f. f must be defined at every point of the domain; otherwise the analysis is refused.
/// </summary>
internal static class Convexity
{
    internal static (ConvexityReport? Report, string? Refusal) Certify(ExpressionNode f, ConvexDomain domain)
    {
        if (Undefined(f, domain) is { } refusal) return (null, refusal);

        var derivation = DisciplinedConvexity.Derive(f, domain);
        var dcpCertificate = DisciplinedConvexity.Write(derivation);
        var dcpReplay = DcpReplay.Verify(f, domain, dcpCertificate);
        var dcpValid = dcpReplay.Verdict == VerificationVerdict.Valid;
        var dcpStatus = AmpStatusRules.Effective(derivation.Status, dcpReplay);
        var curvature = dcpValid ? derivation.Curvature : Curvature.Unknown;
        var dcpWhy = dcpValid ? derivation.FirstFailure is { } failure ? $"the composition rules do not cover {VariationalAlgebra.Text(failure.Node)}" : "" : $"the composition certificate did not replay: {dcpReplay.Reason}";

        var (hessian, hessianCertificate, hessianReplay) = Second(f, domain);
        var (negative, _, _) = Second(Ex.Neg(f), domain);

        var convex = Combine(
            curvature.IsConvex() ? ConvexFinding.Holds(dcpStatus, "the composition rules derive it") : ConvexFinding.Unknown(dcpWhy),
            hessian.Convex);
        var concave = Combine(
            curvature.IsConcave() ? ConvexFinding.Holds(dcpStatus, "the composition rules derive it") : ConvexFinding.Unknown(dcpWhy),
            negative.Convex);
        // The chord route: a violated chord inequality refutes a curvature that neither route decided.
        ImmutableDictionary<string, Rational>? chordPoint = null;
        if (convex.Disposition == VariationsDisposition.Unknown && Chord(f, domain, ChordInequality.Violation) is { } up)
            (convex, chordPoint) = (ConvexFinding.Fails(up.Status, ChordInequality.Describe(domain, up)), ChordInequality.Midpoint(domain, up.A, up.B));
        if (concave.Disposition == VariationsDisposition.Unknown && Chord(Ex.Neg(f), domain, ChordInequality.Violation) is { } down)
            concave = ConvexFinding.Fails(down.Status, ChordInequality.Describe(domain, down, concave: true));
        if (convex.IsFailed && concave.IsFailed && convex.Detail == concave.Detail) concave = concave with { Detail = "the Hessian is indefinite there: " + concave.Detail };

        ConvexFinding strict, strong, strictConcave;
        Rational? m = null;
        if (curvature is Curvature.Affine or Curvature.Constant)
        {
            var flat = ConvexFinding.Fails(dcpStatus, "f is affine, so it is linear along every segment");
            (strict, strong, strictConcave) = (flat, flat with { Detail = "f is affine, so no m > 0 works" }, flat);
        }
        else
        {
            strict = convex.IsFailed ? convex : Combine(
                derivation.StrictlyConvex && dcpValid ? ConvexFinding.Holds(dcpStatus, "each variable appears in a strictly convex term of a convex sum") : ConvexFinding.Unknown(""),
                hessian.Strict);
            strictConcave = concave.IsFailed ? concave : Combine(
                derivation.StrictlyConcave && dcpValid ? ConvexFinding.Holds(dcpStatus, "each variable appears in a strictly concave term of a concave sum") : ConvexFinding.Unknown(""),
                negative.Strict);
            strong = convex.IsFailed ? convex : hessian.Strong;
            if (strong.IsProven) m = hessian.M;
        }
        // A convex f that meets one of its chords at the midpoint is affine on that segment, so it is neither strictly nor strongly convex.
        if (convex.IsProven && strict.Disposition == VariationsDisposition.Unknown && Chord(f, domain, ChordInequality.Equality) is { } flatUp)
        {
            strict = ConvexFinding.Fails(AmpStatus.Exact, ChordInequality.Describe(domain, flatUp));
            if (!strong.IsProven) strong = strict with { Detail = strict.Detail + " and no m > 0 works" };
        }
        if (concave.IsProven && strictConcave.Disposition == VariationsDisposition.Unknown && Chord(Ex.Neg(f), domain, ChordInequality.Equality) is { } flatDown)
            strictConcave = ConvexFinding.Fails(AmpStatus.Exact, ChordInequality.Describe(domain, flatDown, concave: true));
        if (strict.Disposition == VariationsDisposition.Unknown && strict.Detail.Length == 0) strict = ConvexFinding.Unknown("neither route proves strict convexity, and no witness against it was found");
        if (strictConcave.Disposition == VariationsDisposition.Unknown && strictConcave.Detail.Length == 0) strictConcave = ConvexFinding.Unknown("neither route proves strict concavity, and no witness against it was found");
        var witness = convex.IsFailed ? chordPoint ?? hessian.Witness : null;
        return (new(convex, strict, strong, m, concave, strictConcave, witness, dcpCertificate, dcpReplay, hessianCertificate, hessianReplay), null);
    }

    /// <summary>A chord witness from the search, kept only when its separate check recomputes it.</summary>
    private static ChordWitness? Chord(ExpressionNode f, ConvexDomain domain, Func<ExpressionNode, ConvexDomain, ChordWitness?> search) =>
        search(f, domain) is { } witness && ChordInequality.Check(f, domain, witness) ? witness : null;

    /// <summary>The Hessian analysis with its certificate and replay. An analysis whose certificate does not replay keeps no finding.</summary>
    private static (HessianAnalysis Analysis, string? Certificate, VerificationResult? Replay) Second(ExpressionNode f, ConvexDomain domain)
    {
        HessianAnalysis analysis;
        try { analysis = HessianCertifier.Analyze(f, domain); }
        catch (Exception ex) when (ex is VariationsStop or ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            var unknown = ConvexFinding.Unknown($"the Hessian was not formed: {ex.Message}");
            return (new(unknown, unknown, unknown, null, null, domain.Variables, [], []), null, null);
        }
        var certificate = HessianCertifier.Write(analysis);
        var replay = HessianReplay.Verify(f, domain, certificate);
        if (replay.Verdict == VerificationVerdict.Valid) return (analysis, certificate, replay);
        var dropped = ConvexFinding.Unknown($"the Hessian certificate did not replay: {replay.Reason}");
        return (analysis with { Convex = dropped, Strict = dropped, Strong = dropped, M = null, Witness = null }, certificate, replay);
    }

    /// <summary>A proven finding from the first route, else the second route's finding. Two routes that disagree leave the question undecided.</summary>
    private static ConvexFinding Combine(ConvexFinding rules, ConvexFinding hessian)
    {
        if (rules.IsProven && hessian.IsFailed) return ConvexFinding.Unknown($"the routes disagree: {rules.Detail}, but {hessian.Detail}");
        if (rules.IsProven && hessian.IsProven) return rules.Status <= hessian.Status ? rules : hessian;
        if (rules.IsProven) return rules;
        if (hessian.Disposition != VariationsDisposition.Unknown) return hessian;
        var reasons = new[] { rules.Detail, hessian.Detail }.Where(static d => d.Length > 0).ToList();
        return ConvexFinding.Unknown(string.Join("; ", reasons));
    }

    /// <summary>Why f is not shown to be defined at every point of the domain, or null when it is.</summary>
    internal static string? Undefined(ExpressionNode f, ConvexDomain domain)
    {
        foreach (var (subject, relation) in ConvexDomainParser.Requirements(f))
        {
            if (subject is FunctionExpression { Name: "det", Arguments: [MatrixExpression matrix] } && domain.PositiveDefinite.Any(p => p.CanonicalForm == matrix.CanonicalForm)
                && relation is DomainRelation.Positive or DomainRelation.NonZero or DomainRelation.NonNegative)
                continue;
            var shown = $"{VariationalAlgebra.Text(subject)} {ConvexDomainParser.Word(relation)}";
            var holds = relation switch
            {
                DomainRelation.NonNegative => SignProver.Prove(subject, domain, strict: false),
                DomainRelation.Positive => SignProver.Prove(subject, domain, strict: true),
                _ => SignProver.Prove(subject, domain, strict: true) is { Proven: true } up ? up : SignProver.Prove(Ex.Neg(subject), domain, strict: true),
            };
            if (holds.Proven) continue;
            if (holds.Refuted && relation != DomainRelation.NonZero && holds.Witness is { } w)
                return $"f is not defined on the whole domain: it needs {shown}, which fails at {ConvexText.Point(domain.Variables, w)}";
            return $"f is not shown to be defined on the whole domain: it needs {shown}";
        }
        return null;
    }
}
