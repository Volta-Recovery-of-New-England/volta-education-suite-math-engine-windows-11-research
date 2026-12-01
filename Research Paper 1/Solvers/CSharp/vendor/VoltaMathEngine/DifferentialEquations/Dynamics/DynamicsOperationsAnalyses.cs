using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// The calculator calls for bifurcations, centre manifolds, normal forms, the Hopf coefficient, maps, continuation, periodic orbits, Lyapunov
/// exponents and the planar existence and nonexistence criteria. Each call parses its arguments, runs one analysis and passes on what that analysis
/// decided, with its status and completeness, without adding a conclusion of its own.
/// </summary>
internal static partial class DynamicsOperations
{
    internal const string Bifurcations = "dynamics-bifurcations";
    internal const string BifurcationClassify = "dynamics-bifurcation-classify";
    internal const string CenterManifoldCall = "dynamics-center-manifold";
    internal const string NormalFormCall = "dynamics-normal-form";
    internal const string HopfCall = "dynamics-hopf-coefficient";
    internal const string LocalManifoldCall = "dynamics-local-manifold";
    internal const string LyapunovFind = "dynamics-lyapunov-construct";
    internal const string LaSalleCall = "dynamics-lasalle";
    internal const string DulacCall = "dynamics-dulac";
    internal const string PoincareBendixsonCall = "dynamics-poincare-bendixson";
    internal const string ContinuationCall = "dynamics-continuation";
    internal const string FloquetCall = "dynamics-floquet";
    internal const string MapCyclesCall = "dynamics-map-cycles";
    internal const string MapFixedCall = "dynamics-map-fixed-points";
    internal const string CascadeCall = "dynamics-period-doubling";
    internal const string MapLyapunovCall = "dynamics-map-lyapunov-exponents";
    internal const string FlowLyapunovCall = "dynamics-flow-lyapunov-exponents";

    private const int MaximumOrder = 8;

    // A property, not a field: the table in the other part of this class reads it while its own static fields are being initialized.
    private static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> Analyses =>
    [
        (Bifurcations, "Every equilibrium of a one-parameter polynomial family where an eigenvalue is zero or an imaginary pair crosses, each classified, with completeness as the solver proved it", (e, _) => Guard(e, Bifurcations, EvaluateBifurcations)),
        (BifurcationClassify, "The type of a local bifurcation at a given equilibrium and parameter value, with its normal-form coefficients and criticality", (e, _) => Guard(e, BifurcationClassify, EvaluateClassify)),
        (CenterManifoldCall, "The Taylor jet of a centre manifold at an equilibrium and the field reduced to it, exact through the requested order", (e, _) => Guard(e, CenterManifoldCall, EvaluateCenterManifold)),
        (NormalFormCall, "The normal form y' = a y^m + b y^(2m-1) on a one-dimensional centre manifold, with the stability it decides", (e, _) => Guard(e, NormalFormCall, EvaluateNormalForm)),
        (HopfCall, "The first Lyapunov coefficient at an equilibrium with a simple imaginary pair: exact in the plane, numerical with an error bound in higher dimension", (e, _) => Guard(e, HopfCall, EvaluateHopf)),
        (LocalManifoldCall, "The Taylor jet of the one-dimensional stable or unstable manifold of an equilibrium, exact through the requested order", (e, _) => Guard(e, LocalManifoldCall, EvaluateLocalManifold)),
        (LyapunovFind, "A quadratic Lyapunov function built from the linearization at an equilibrium, checked like a supplied one", (e, _) => Guard(e, LyapunovFind, EvaluateLyapunovFind)),
        (LaSalleCall, "LaSalle's invariance argument on a sublevel set of a supplied Lyapunov function", (e, _) => Guard(e, LaSalleCall, EvaluateLaSalle)),
        (DulacCall, "Dulac's criterion with a weight x^a y^b W(x, y): a divergence of one strict sign rules out closed orbits", (e, _) => Guard(e, DulacCall, EvaluateDulac)),
        (PoincareBendixsonCall, "The Poincaré–Bendixson criterion on an annulus or a polygon with a hole: an inward region free of equilibria contains a closed orbit", (e, _) => Guard(e, PoincareBendixsonCall, EvaluatePoincareBendixson)),
        (ContinuationCall, "Numerical continuation of an equilibrium branch in a parameter, with the folds, branch points and Hopf points found on it", (e, _) => Guard(e, ContinuationCall, EvaluateContinuation)),
        (FloquetCall, "A periodic orbit found by shooting from a guess, with its period and Floquet multipliers", (e, _) => Guard(e, FloquetCall, EvaluateFloquet)),
        (MapCyclesCall, "Every real cycle of a given least period of a one-dimensional polynomial map, with multipliers and stability", (e, _) => Guard(e, MapCyclesCall, EvaluateMapCycles)),
        (MapFixedCall, "The fixed points of a polynomial map in any dimension, with their multipliers and stability", (e, _) => Guard(e, MapFixedCall, EvaluateMapFixed)),
        (CascadeCall, "The flips of a period-doubling cascade of a one-dimensional map, the ratios of their gaps and the extrapolated onset of chaos", (e, _) => Guard(e, CascadeCall, EvaluateCascade)),
        (MapLyapunovCall, "The Lyapunov exponents of a polynomial map along an orbit, estimated by Benettin's QR method", (e, _) => Guard(e, MapLyapunovCall, EvaluateMapLyapunov)),
        (FlowLyapunovCall, "The Lyapunov exponents of a polynomial flow along an orbit, estimated by Benettin's QR method on the variational equations", (e, _) => Guard(e, FlowLyapunovCall, EvaluateFlowLyapunov)),
    ];

    // ---- bifurcations ------------------------------------------------------------------------------------------------------------------------

    // bifurcations(vector(F1, ..., Fn), vector(x1, ..., xn), mu)
    private static SymbolicResult EvaluateBifurcations(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "bifurcations", Bifurcations, 3, 3, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], Bifurcations, out var field, out failure)) return failure!;
        if (!TryParameter(call.Arguments[2], field!, Bifurcations, out var mu, out failure)) return failure!;

        var routes = new List<BifurcationLocation> { LocalBifurcations.LocateFolds(field!, mu) };
        if (field!.Dimension >= 2) routes.Add(LocalBifurcations.LocateHopf(field, mu));

        var rows = new List<ExpressionNode>();
        var lines = new List<string>();
        var statuses = new List<AmpStatus>();
        var numericalTypes = new List<string>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var route in routes)
        {
            statuses.Add(route.Status);
            lines.Add($"{Capitalize(route.Route)}: {Word(route.Disposition)}; {route.Points.Length} point(s){(route.Complete ? ", proven to be all of them" : ", not proven to be all of them")}. {Sentence(route.Detail)}");
            foreach (var point in route.Points)
            {
                var key = point.ParameterExpression.CanonicalForm + "|" + string.Join(",", point.StateExpressions.Select(static s => s.CanonicalForm));
                if (!seen.Add(key)) continue;
                var classification = ClassifyWithStructure(field, mu, point);
                if (classification.Disposition is DynamicsDisposition.Proven) statuses.Add(classification.Status);
                // A type resting on conditions that hold only numerically keeps its token, but the list then cannot be reported as proven.
                if (classification.Disposition is DynamicsDisposition.Unverified)
                    numericalTypes.Add($"the {KindToken(classification.Kind)} type at {mu} = {ReadableMathFormatter.Format(point.ParameterExpression)}");
                rows.Add(Ex.Fn("vector", Symbol(KindToken(classification.Kind)), point.ParameterExpression, Ex.Fn("vector", [.. point.StateExpressions])));
                lines.Add($"{KindWords(classification.Kind)} at {mu} = {ReadableMathFormatter.Format(point.ParameterExpression)}, {StateText(field.Variables, point.StateExpressions)}{CriticalityWords(classification)}{NotVerifiedWords(classification)}. {Sentence(classification.Detail)}");
            }
            foreach (var excluded in route.Excluded)
                lines.Add($"Excluded at {mu} = {ReadableMathFormatter.Format(excluded.ParameterExpression)}, {StateText(field.Variables, excluded.StateExpressions)}: {Sentence(excluded.Note)}");
        }
        if (field.Dimension > 4)
            lines.Add("Hopf points are located only for two to four state variables, so none were searched for here.");

        var failed = routes.FirstOrDefault(static r => r.Disposition is DynamicsDisposition.Refused or DynamicsDisposition.ProviderMissing or DynamicsDisposition.Contradiction);
        if (failed is not null && rows.Count == 0)
            return Report(Bifurcations, Symbol("none"), failed.Disposition, AmpStatus.Formal, failed.Conditions, failed.Detail) is var refused
                ? refused with { Notes = [.. refused.Notes ?? [], .. lines] } : refused;

        var answer = rows.Count == 0 ? Symbol("none") : Ex.Fn("vector", [.. rows]);
        var complete = routes.All(static r => r.Complete && r.Disposition == DynamicsDisposition.Proven);
        var status = statuses.Count == 0 ? AmpStatus.Exact : AmpStatusRules.Weakest([.. statuses]);
        var typeDetail = numericalTypes.Count == 0 ? ""
            : $"{string.Join("; ", numericalTypes)} rest{(numericalTypes.Count == 1 ? "s" : "")} on conditions that hold only numerically, which is not a proof, so {(numericalTypes.Count == 1 ? "that type is" : "those types are")} not verified";
        var result = !complete
            ? Report(Bifurcations, answer, DynamicsDisposition.Unknown, status, [], "the list is not proven complete, so other bifurcation points may exist" + (typeDetail.Length == 0 ? "" : "; " + typeDetail))
            : typeDetail.Length > 0
                ? Report(Bifurcations, answer, DynamicsDisposition.Unverified, status, [], typeDetail)
                : Report(Bifurcations, answer, DynamicsDisposition.Proven, status, [], "");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // bifurcation(vector(F...), vector(x...), mu, mu0, vector(c...))
    private static SymbolicResult EvaluateClassify(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "bifurcation", BifurcationClassify, 5, 5, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], BifurcationClassify, out var field, out failure)) return failure!;
        if (!TryParameter(call.Arguments[2], field!, BifurcationClassify, out var mu, out failure)) return failure!;
        if (!Ex.TryRational(call.Arguments[3], out var value))
            return SymbolicResult.Failed("The parameter value must be an exact rational number.", BifurcationClassify);
        if (!TryPoint(call.Arguments[4], field!.Dimension, BifurcationClassify, out var state, out failure)) return failure!;

        var point = new LocatedPoint(mu, Ex.Rat(value), value, ExactMatrix.ToDouble(value), [.. state.Select(Ex.Rat)], [.. state.Select(static v => (Rational?)v)],
            [.. state.Select(ExactMatrix.ToDouble)], "");
        var classification = ClassifyWithStructure(field, mu, point);
        var lines = new List<string> { Sentence($"{KindWords(classification.Kind)}{CriticalityWords(classification)}{NotVerifiedWords(classification)}: {classification.Detail}") };
        lines.AddRange(classification.Coefficients.Select(CoefficientLine));
        if (classification.Kind is BifurcationKind.Fold or BifurcationKind.Transcritical or BifurcationKind.Pitchfork or BifurcationKind.Hopf or BifurcationKind.BogdanovTakens
            && !classification.Generic)
            lines.Add("Not every genericity and transversality condition was shown to hold, so this is the type the spectrum and coefficients point to, not a proven generic bifurcation.");
        var disposition = classification.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Proven : classification.Disposition;
        var result = Report(BifurcationClassify, Symbol(KindToken(classification.Kind)), disposition, classification.Status, classification.Conditions, classification.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    /// <summary>
    /// Classifies with every structure the family visibly has: each reflection x ↦ Sx it is equivariant under and that fixes the point, then a trivial
    /// branch at the origin, then none. The analysis verifies each declaration exactly; the first classification it does not refuse is kept.
    /// </summary>
    internal static BifurcationClassification ClassifyWithStructure(PolynomialVectorField field, string mu, LocatedPoint point)
    {
        var plain = LocalBifurcations.Classify(field, mu, point);
        if (!point.IsRational) return plain;
        var state = point.RationalState;
        var declarations = new List<BifurcationDeclaration>();
        foreach (var reflection in Reflections(field))
            if (state.Select((x, i) => reflection[i] > 0 || x == Rational.Zero).All(static ok => ok)) declarations.Add(BifurcationDeclaration.Symmetric(reflection));
        if (state.All(static x => x == Rational.Zero) && HasTrivialBranch(field)) declarations.Add(BifurcationDeclaration.TrivialBranchAtOrigin);
        foreach (var declaration in declarations)
        {
            var structured = LocalBifurcations.Classify(field, mu, point, declaration);
            if (structured.Disposition != DynamicsDisposition.Refused) return structured;
        }
        return plain;
    }

    private static IEnumerable<int[]> Reflections(PolynomialVectorField field)
    {
        var n = field.Dimension;
        for (var mask = 1; mask < 1 << n; mask++)
        {
            var s = Enumerable.Range(0, n).Select(i => (mask >> i & 1) == 1 ? -1 : 1).ToArray();
            if (Enumerable.Range(0, n).All(i => field.Components[i].Terms.Keys.All(m => Parity(m, field.Variables, s) == s[i]))) yield return s;
        }
    }

    private static int Parity(PolynomialMonomial monomial, IReadOnlyList<string> variables, int[] s)
    {
        var sign = 1;
        for (var j = 0; j < variables.Count; j++)
            if (s[j] < 0 && monomial.Exponents.TryGetValue(variables[j], out var e) && e % 2 == 1) sign = -sign;
        return sign;
    }

    private static bool HasTrivialBranch(PolynomialVectorField field) =>
        field.Components.All(c => c.Terms.Keys.All(m => field.Variables.Any(v => m.Exponents.TryGetValue(v, out var e) && e > 0)));

    private static string KindToken(BifurcationKind kind) => kind switch
    {
        BifurcationKind.Fold => "fold",
        BifurcationKind.Transcritical => "transcritical",
        BifurcationKind.Pitchfork => "pitchfork",
        BifurcationKind.Hopf => "hopf",
        BifurcationKind.BogdanovTakens => "bogdanov_takens",
        BifurcationKind.DegenerateOrHigherCodimension => "degenerate",
        BifurcationKind.Hyperbolic => "hyperbolic",
        _ => "unclassified",
    };

    private static string KindWords(BifurcationKind kind) => kind switch
    {
        BifurcationKind.Fold => "Fold",
        BifurcationKind.Transcritical => "Transcritical bifurcation",
        BifurcationKind.Pitchfork => "Pitchfork",
        BifurcationKind.Hopf => "Hopf bifurcation",
        BifurcationKind.BogdanovTakens => "Bogdanov–Takens point",
        BifurcationKind.DegenerateOrHigherCodimension => "Degenerate or higher-codimension point",
        BifurcationKind.Hyperbolic => "Hyperbolic equilibrium (no local bifurcation)",
        _ => "Unclassified point",
    };

    private static string CriticalityWords(BifurcationClassification c) => c.Criticality switch
    {
        BifurcationCriticality.Supercritical => " (supercritical)",
        BifurcationCriticality.Subcritical => " (subcritical)",
        BifurcationCriticality.Undecided => " (criticality undecided)",
        _ => "",
    };

    /// <summary>A type that rests on conditions holding only numerically is shown with its label and marked as not verified.</summary>
    private static string NotVerifiedWords(BifurcationClassification c) => c.Disposition == DynamicsDisposition.Unverified ? " (not verified)" : "";

    private static string CoefficientLine(BifurcationCoefficient c)
    {
        var value = c.Exact is { } exact ? exact.ToString()
            : c.Surd is { } surd ? ReadableMathFormatter.Format(Surd(surd))
            : c.Approximation.ToString("G8", CultureInfo.InvariantCulture);
        var sign = c.Sign switch { > 0 => "positive", < 0 => "negative", 0 => "zero", _ => "sign undecided" };
        return $"Coefficient {c.Name} = {value} ({sign}, {c.Status.ToString().ToLowerInvariant()}).";
    }

    // ---- centre manifold and normal form -------------------------------------------------------------------------------------------------------

    // centermanifold(vector(F...), vector(x...), vector(c...), order)
    private static SymbolicResult EvaluateCenterManifold(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "centermanifold", CenterManifoldCall, 3, 4, out var call, out var failure)) return failure!;
        if (!TryFieldAndPoint(call, CenterManifoldCall, out var field, out var point, out failure)) return failure!;
        if (!TryOrder(call, 3, 3, CenterManifoldCall, out var order, out failure)) return failure!;

        var graph = CenterManifold.TaylorGraph(field!, point, order);
        if (graph.Parametrization is null)
            return Report(CenterManifoldCall, Symbol("none"), graph.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : graph.Disposition, graph.Status, graph.Conditions, graph.Detail);
        var reduced = CenterManifold.ReducedField(field!, point, order);
        var answer = Ex.Fn("vector", [.. field!.Variables.Select((x, i) => (ExpressionNode)new BinaryExpression("=", Ex.Sym(x), Ex.Add(Ex.Rat(point[i]), graph.Parametrization[i].ToExpression())))]);
        var lines = new List<string>
        {
            $"Centre dimension {graph.CenterDimension}. The manifold is written as x = x* + T(u, h(u)) in the centre coordinate{(graph.CenterVariables!.Count == 1 ? "" : "s")} {string.Join(", ", graph.CenterVariables)}; the scale of these coordinates is a choice, the manifold is not.",
            $"Exact through total degree {graph.Order}; the remainder beyond that is not bounded.",
        };
        if (graph.HyperbolicVariables is { Count: > 0 } hyperbolic && graph.Graph is { } h)
            lines.Add("Graph: " + string.Join("; ", hyperbolic.Select((v, i) => $"{v} = {ReadableMathFormatter.Format(h[i].ToExpression())}")) + ".");
        if (reduced.Field is { } f && reduced.CenterVariables is { } u)
            lines.Add("Reduced field: " + string.Join("; ", u.Select((v, i) => $"{v}' = {ReadableMathFormatter.Format(f[i].ToExpression())}")) + ".");
        var result = Report(CenterManifoldCall, answer, DynamicsDisposition.Proven, graph.Status, graph.Conditions, "");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // normalform(vector(F...), vector(x...), vector(c...), order)
    private static SymbolicResult EvaluateNormalForm(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "normalform", NormalFormCall, 3, 4, out var call, out var failure)) return failure!;
        if (!TryFieldAndPoint(call, NormalFormCall, out var field, out var point, out failure)) return failure!;
        if (!TryOrder(call, 3, 5, NormalFormCall, out var order, out failure)) return failure!;

        var form = CenterManifold.NormalForm(field!, point, order);
        if (form.Field is not { Count: 1 } f || form.Coefficients is null)
            return Report(NormalFormCall, Symbol("none"), form.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : form.Disposition, form.Status, form.Conditions, form.Detail);
        var lines = new List<string> { $"In the centre coordinate {form.CenterVariables![0]}: {form.CenterVariables[0]}' = {ReadableMathFormatter.Format(f[0].ToExpression())}." };
        lines.AddRange(form.Coefficients.Select(static p => $"{p.Key} = {p.Value}."));
        lines.Add("Only m, the sign of a when m is odd, b/a² and the stability do not depend on how the centre coordinate is scaled.");
        if (form.Detail.Length > 0) lines.Add(Sentence(form.Detail));
        var result = Report(NormalFormCall, f[0].ToExpression(), DynamicsDisposition.Proven, form.Status, form.Conditions, "");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // hopf(vector(F...), vector(x...), vector(c...))
    private static SymbolicResult EvaluateHopf(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "hopf", HopfCall, 3, 3, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], HopfCall, out var field, out failure)) return failure!;
        if (field!.Parameters.Length > 0)
            return SymbolicResult.Failed($"refused: the field still contains the parameter {field.Parameters[0]}; give it a value first", HopfCall);
        if (field.Dimension == 2)
        {
            if (!TryPoint(call.Arguments[2], 2, HopfCall, out var point, out failure)) return failure!;
            var planar = HopfCoefficient.Planar(field, point);
            if (planar.UnitNormalizedFirstLyapunov is not { } l1)
                return Report(HopfCall, Symbol("none"), planar.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : planar.Disposition, planar.Status, [], planar.Detail);
            var lines = new List<string>
            {
                $"Normalized with Aq = iωq, Aᵀp = −iωp, ⟨q, q⟩ = 1 and ⟨p, q⟩ = 1; ω = {(planar.Omega is { } w ? ReadableMathFormatter.Format(Surd(w)) : "?")}. Rescaling q rescales l1 by a positive factor, so only its sign is invariant.",
                HopfSignLine(planar.Sign),
            };
            if (planar.Detail.Length > 0) lines.Add(Sentence(planar.Detail));
            var result = Report(HopfCall, Surd(l1), planar.Sign is null ? DynamicsDisposition.Unknown : DynamicsDisposition.Proven, planar.Status, [], "the sign of l1 is undecided");
            return result with { Notes = [.. result.Notes ?? [], .. lines] };
        }
        if (!TryDoubles(call.Arguments[2], field.Dimension, HopfCall, out var doubles, out failure)) return failure!;
        var numeric = HopfCoefficient.Numerical(field, doubles);
        if (double.IsNaN(numeric.FirstLyapunov))
            return Report(HopfCall, Symbol("none"), numeric.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : numeric.Disposition, numeric.Status, [], numeric.Detail);
        var notes = new List<string>
        {
            $"l1 = {numeric.FirstLyapunov.ToString("G10", CultureInfo.InvariantCulture)} ± {numeric.ErrorBound.ToString("G3", CultureInfo.InvariantCulture)} (a rounding-error estimate, not an enclosure); ω = {numeric.Omega.ToString("G10", CultureInfo.InvariantCulture)}.",
            NumericalHopfSignLine(numeric.Sign),
        };
        if (numeric.Detail.Length > 0) notes.Add(Sentence(numeric.Detail));
        // The value of l1 is a computed number and keeps the Numerical status; its sign, and with it the criticality, holds only in floating point.
        var signCondition = new List<DynamicsCondition>();
        if (numeric.Sign is not null)
            signCondition.Add(DynamicsCondition.Numerically("sign of l1", "invariant formula in double precision",
                $"the computed l1 = {numeric.FirstLyapunov.ToString("G10", CultureInfo.InvariantCulture)} is larger in magnitude than its stated bound {numeric.ErrorBound.ToString("G3", CultureInfo.InvariantCulture)}, a rounding-error estimate rather than an enclosure"));
        var numericResult = Report(HopfCall, LinearAlgebra.ApproximateNumber.Write(numeric.FirstLyapunov), numeric.Sign is null ? DynamicsDisposition.Unknown : DynamicsDisposition.Proven, numeric.Status, signCondition,
            "the sign of l1 is not resolved above its error bound");
        return numericResult with { Notes = [.. numericResult.Notes ?? [], .. notes] };
    }

    private static string HopfSignLine(int? sign) => sign switch
    {
        < 0 => "l1 < 0: the equilibrium is a weakly attracting focus, and a Hopf bifurcation through it is supercritical (a stable cycle appears).",
        > 0 => "l1 > 0: the equilibrium is a weakly repelling focus, and a Hopf bifurcation through it is subcritical (an unstable cycle appears).",
        0 => "l1 = 0: the Hopf point is degenerate; higher Lyapunov coefficients decide it.",
        _ => "The sign of l1 is undecided.",
    };

    /// <summary>The sign line for an l1 computed in double precision: the sign and the criticality it implies hold only numerically, so they are not verified.</summary>
    private static string NumericalHopfSignLine(int? sign) => sign switch
    {
        < 0 => "l1 < 0 in double precision only, which is not a proof, so this is not verified: the equilibrium would be a weakly attracting focus, and a Hopf bifurcation through it supercritical (a stable cycle appears).",
        > 0 => "l1 > 0 in double precision only, which is not a proof, so this is not verified: the equilibrium would be a weakly repelling focus, and a Hopf bifurcation through it subcritical (an unstable cycle appears).",
        _ => HopfSignLine(sign),
    };

    // localmanifold(vector(F...), vector(x...), vector(c...), stable|unstable, order)
    private static SymbolicResult EvaluateLocalManifold(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "localmanifold", LocalManifoldCall, 4, 5, out var call, out var failure)) return failure!;
        if (!TryFieldAndPoint(call, LocalManifoldCall, out var field, out var point, out failure)) return failure!;
        if (call.Arguments[3] is not SymbolExpression { Name: var which } || !(which.Equals("stable", StringComparison.OrdinalIgnoreCase) || which.Equals("unstable", StringComparison.OrdinalIgnoreCase)))
            return SymbolicResult.Failed("The fourth argument must be stable or unstable.", LocalManifoldCall);
        var kind = which.Equals("stable", StringComparison.OrdinalIgnoreCase) ? ManifoldKind.Stable : ManifoldKind.Unstable;
        if (!TryOrder(call, 4, 3, LocalManifoldCall, out var order, out failure)) return failure!;

        var jet = InvariantManifolds.HigherOrderLocalManifold(field!, point, kind, order);
        if (jet.Parametrization is null)
            return Report(LocalManifoldCall, Symbol("none"), jet.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : jet.Disposition, jet.Status, [], jet.Detail);
        var answer = Ex.Fn("vector", [.. field!.Variables.Select((x, i) => (ExpressionNode)new BinaryExpression("=", Ex.Sym(x), Ex.Add(Ex.Rat(point[i]), jet.Parametrization[i].ToExpression())))]);
        var lines = new List<string>
        {
            $"Eigenvalue {jet.Eigenvalue}. Written as x = x* + T(u, h(u)) with u = {jet.GraphVariable} along the eigenvector; the scale of u is a choice, the curve is not.",
            $"Exact through total degree {jet.Order}; the remainder beyond that is not bounded.",
        };
        if (jet.Field is { } f) lines.Add($"Restricted field: {jet.GraphVariable}' = {ReadableMathFormatter.Format(f.ToExpression())}.");
        var result = Report(LocalManifoldCall, answer, DynamicsDisposition.Proven, jet.Status, [], "");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // ---- Lyapunov construction and LaSalle -----------------------------------------------------------------------------------------------------

    // findlyapunov(vector(F...), vector(x...), vector(c...))
    private static SymbolicResult EvaluateLyapunovFind(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "findlyapunov", LyapunovFind, 3, 3, out var call, out var failure)) return failure!;
        if (!TryFieldAndPoint(call, LyapunovFind, out var field, out var point, out failure)) return failure!;
        var construction = LyapunovAnalysis.LinearizationCandidate(field!, point);
        var conditions = new List<DynamicsCondition> { construction.Condition };
        if (construction.LocalDecay is { } decay) conditions.Add(decay);
        if (construction.Check is { } check) conditions.AddRange(check.Conditions);
        if (construction.Candidate is null)
            return Report(LyapunovFind, Symbol("none"), construction.Condition.Disposition is DynamicsDisposition.Proven or DynamicsDisposition.Failed ? DynamicsDisposition.Refused : construction.Condition.Disposition,
                construction.Condition.Status, conditions, construction.Condition.Detail);
        var verdict = construction.Verdict switch
        {
            LyapunovVerdict.GloballyAsymptoticallyStable => "globally asymptotically stable",
            LyapunovVerdict.LocallyAsymptoticallyStable => "locally asymptotically stable",
            LyapunovVerdict.Stable => "stable",
            _ => "",
        };
        var status = AmpStatusRules.Weakest([.. conditions.Where(static c => c.IsProven).Select(static c => c.Status).DefaultIfEmpty(AmpStatus.Exact)]);
        var result = construction.Verdict == LyapunovVerdict.None
            ? Report(LyapunovFind, construction.Candidate.ToExpression(), DynamicsDisposition.Unknown, AmpStatus.Formal, conditions, "the candidate proves no stability; failing to find one does not show that none exists")
            : Report(LyapunovFind, construction.Candidate.ToExpression(), DynamicsDisposition.Proven, status, conditions, "");
        return verdict.Length == 0 ? result : result with { Notes = [$"The candidate proves the equilibrium {verdict}.", .. result.Notes ?? []] };
    }

    // lasalle(vector(F...), vector(x...), vector(c...), V, level)
    private static SymbolicResult EvaluateLaSalle(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "lasalle", LaSalleCall, 5, 5, out var call, out var failure)) return failure!;
        if (!TryFieldAndPoint(call, LaSalleCall, out var field, out var point, out failure)) return failure!;
        if (!TrySource(call.Arguments[3], LaSalleCall, out var source, out failure)) return failure!;
        if (!PolynomialVectorField.TryParsePolynomial(source, out var candidate))
            return SymbolicResult.Failed("refused: the Lyapunov function must be an exact polynomial", LaSalleCall);
        if (!Ex.TryRational(call.Arguments[4], out var level) || level <= Rational.Zero)
            return SymbolicResult.Failed("The level must be a positive exact rational number.", LaSalleCall);

        var check = LyapunovAnalysis.LaSalle(field!, point, candidate, SignDomain.Everywhere, level);
        var lines = new List<string>();
        if (check.InvariantSet == LaSalleInvariantSet.Equilibria)
            lines.Add("Largest invariant set where V' = 0: " + string.Join("; ", check.Equilibria.Select(e => "(" + string.Join(", ", e) + ")")) + ".");
        else if (check.InvariantSet == LaSalleInvariantSet.WholeSublevelSet)
            lines.Add("V' vanishes identically, so the whole sublevel set is invariant.");
        var answer = Symbol(check.AsymptoticallyStable ? "asymptotically_stable" : check.Disposition == DynamicsDisposition.Proven ? "not_shown_asymptotically_stable" : "undecided");
        var status = AmpStatusRules.Weakest([.. check.Conditions.Where(static c => c.IsProven).Select(static c => c.Status).DefaultIfEmpty(AmpStatus.Exact)]);
        var disposition = check.Disposition is DynamicsDisposition.Proven or DynamicsDisposition.Failed ? check.Disposition : check.Disposition;
        var result = Report(LaSalleCall, answer, disposition, status, check.Conditions, check.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines, Sentence(check.Detail)] };
    }

    // ---- planar criteria -----------------------------------------------------------------------------------------------------------------------

    // dulac(vector(P, Q), vector(x, y), W) or dulac(vector(P, Q), vector(x, y), W, a, b) for the weight x^a y^b W
    private static SymbolicResult EvaluateDulac(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "dulac", DulacCall, 3, 5, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 4) return SymbolicResult.Failed("Use dulac(vector(P, Q), vector(x, y), W) or dulac(vector(P, Q), vector(x, y), W, a, b) for the weight x^a y^b W.", DulacCall);
        if (!TryPlanar(call, "dulac", DulacCall, out var field, out failure)) return failure!;
        if (!TrySource(call.Arguments[2], DulacCall, out var source, out failure)) return failure!;
        if (!PolynomialVectorField.TryParsePolynomial(source, out var factor))
            return SymbolicResult.Failed("refused: the factor W of the weight must be an exact polynomial", DulacCall);
        int a = 0, b = 0;
        if (call.Arguments.Length == 5 && !(TrySmallInteger(call.Arguments[3], out a) && TrySmallInteger(call.Arguments[4], out b)))
            return SymbolicResult.Failed("The exponents a and b of the weight x^a y^b W must be integers.", DulacCall);
        var verdict = PlanarCriteria.Dulac(field!, SignDomain.Everywhere, new DulacWeight(a, b, factor));
        return Criterion(DulacCall, verdict, "no_closed_orbits");
    }

    // poincarebendixson(vector(P, Q), vector(x, y), vector(cx, cy), r1, r2)
    // poincarebendixson(vector(P, Q), vector(x, y), vector(vector(x1, y1), ...), vector(vector(x1, y1), ...))
    private static SymbolicResult EvaluatePoincareBendixson(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "poincarebendixson", PoincareBendixsonCall, 4, 5, out var call, out var failure)) return failure!;
        if (!TryPlanar(call, "poincarebendixson", PoincareBendixsonCall, out var field, out failure)) return failure!;
        CriterionVerdict verdict;
        if (call.Arguments.Length == 5)
        {
            if (!TryPoint(call.Arguments[2], 2, PoincareBendixsonCall, out var centre, out failure)) return failure!;
            if (!Ex.TryRational(call.Arguments[3], out var inner) || !Ex.TryRational(call.Arguments[4], out var outer) || inner < Rational.Zero || outer <= inner)
                return SymbolicResult.Failed("The radii must be exact rational numbers with 0 ≤ r1 < r2.", PoincareBendixsonCall);
            verdict = PlanarCriteria.PoincareBendixson(field!, new Annulus(centre[0], centre[1], inner, outer), SignDomain.Everywhere);
        }
        else
        {
            if (!TryPolygon(call.Arguments[2], out var outer) || !TryPolygon(call.Arguments[3], out var hole))
                return SymbolicResult.Failed("Each polygon must be a list of at least three vertices with exact rational coordinates, written vector(vector(x1, y1), vector(x2, y2), ...).", PoincareBendixsonCall);
            verdict = PlanarCriteria.PoincareBendixson(field!, new PolygonRegion(outer, [new PolygonHole(hole)]), SignDomain.Everywhere);
        }
        return Criterion(PoincareBendixsonCall, verdict, "closed_orbit_exists");
    }

    private static SymbolicResult Criterion(string operation, CriterionVerdict verdict, string provenToken)
    {
        var conditions = verdict.Hypotheses.IsDefaultOrEmpty ? [verdict.Verdict] : verdict.Hypotheses.Add(verdict.Verdict);
        return verdict.Disposition switch
        {
            DynamicsDisposition.Proven => Report(operation, Symbol(provenToken), DynamicsDisposition.Proven, verdict.Verdict.Status, conditions, ""),
            DynamicsDisposition.Failed => Report(operation, Symbol("no_conclusion"), DynamicsDisposition.Failed, verdict.Verdict.Status, conditions, verdict.Verdict.Detail),
            var other => Report(operation, Symbol("undecided"), other, AmpStatus.Formal, conditions, verdict.Verdict.Detail),
        };
    }

    // ---- continuation and periodic orbits ------------------------------------------------------------------------------------------------------

    // continuation(vector(F...), vector(x...), mu, vector(x0...), mu0, mu1)
    private static SymbolicResult EvaluateContinuation(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "continuation", ContinuationCall, 6, 6, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], ContinuationCall, out var field, out failure)) return failure!;
        if (!TryParameter(call.Arguments[2], field!, ContinuationCall, out var mu, out failure)) return failure!;
        if (!TryDoubles(call.Arguments[3], field!.Dimension, ContinuationCall, out var start, out failure)) return failure!;
        if (!TryDouble(call.Arguments[4], out var from) || !TryDouble(call.Arguments[5], out var to))
            return SymbolicResult.Failed("The start and end parameter values must be numbers.", ContinuationCall);

        var location = NumericalBifurcations.Continue(field, mu, start, from, to, null);
        var rows = location.Points.Select(p => Ex.Fn("vector", Symbol(SpecialToken(p.Note)), LinearAlgebra.ApproximateNumber.Write(p.ParameterApproximation), Ex.Fn("vector", [.. p.ApproximateState.Select(LinearAlgebra.ApproximateNumber.Write)]))).ToList();
        var lines = location.Points.Select(p => $"{mu} ≈ {Num(p.ParameterApproximation)}, {StateText(field.Variables, p.ApproximateState)}: {Sentence(p.Note)}").ToList();
        lines.AddRange(location.Excluded.Select(p => $"Neutral saddle (not a bifurcation) at {mu} ≈ {Num(p.ParameterApproximation)}: {Sentence(p.Note)}"));
        lines.Add(Sentence(location.Detail));
        var answer = rows.Count == 0 ? Symbol("none") : Ex.Fn("vector", [.. rows]);
        var disposition = location.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Proven : location.Disposition;
        var result = Report(ContinuationCall, answer, disposition, location.Status, location.Conditions, location.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    private static string SpecialToken(string note) =>
        note.StartsWith(nameof(SpecialPointKind.Fold), StringComparison.Ordinal) ? "fold"
        : note.StartsWith(nameof(SpecialPointKind.BranchPoint), StringComparison.Ordinal) ? "branch_point"
        : note.StartsWith(nameof(SpecialPointKind.Hopf), StringComparison.Ordinal) ? "hopf"
        : "special_point";

    // floquet(vector(F...), vector(x...), vector(guess...), T [, shooting | collocation])
    private static SymbolicResult EvaluateFloquet(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "floquet", FloquetCall, 4, 5, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], FloquetCall, out var field, out failure)) return failure!;
        if (!TryDoubles(call.Arguments[2], field!.Dimension, FloquetCall, out var guess, out failure)) return failure!;
        if (!TryDouble(call.Arguments[3], out var period) || !(period > 0))
            return SymbolicResult.Failed("The period guess must be a positive number.", FloquetCall);
        var collocation = false;
        if (call.Arguments.Length == 5)
        {
            if (call.Arguments[4] is not SymbolExpression { Name: "shooting" or "collocation" } method)
                return SymbolicResult.Failed("The method must be shooting or collocation.", FloquetCall);
            collocation = method.Name == "collocation";
        }

        var orbit = collocation ? PeriodicCollocation.FindPeriodicOrbit(field, guess, period) : FloquetAnalysis.FindPeriodicOrbit(field, guess, period);
        if (orbit.Floquet is not { } floquet)
            return Report(FloquetCall, Symbol("none"), orbit.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Unverified : orbit.Disposition, orbit.Status, [], orbit.Detail);
        var lines = new List<string>
        {
            $"Period T ≈ {Num(orbit.Period)} through {StateText(field.Variables, orbit.Point)}; {(collocation ? "collocation" : "shooting")} residual {orbit.Residual.ToString("G3", CultureInfo.InvariantCulture)}.",
            "Multipliers: " + string.Join(", ", floquet.Multipliers.Select(ComplexText)) + $" (the trivial multiplier is off 1 by {floquet.TrivialMultiplierError.ToString("G3", CultureInfo.InvariantCulture)}).",
            floquet.Stability switch
            {
                OrbitStability.Stable => "Every nontrivial multiplier is inside the unit circle: the orbit is orbitally stable (numerically).",
                OrbitStability.Unstable => "A nontrivial multiplier is outside the unit circle: the orbit is unstable (numerically).",
                OrbitStability.NonHyperbolic => "A nontrivial multiplier is on the unit circle within the tolerance: the orbit is not hyperbolic.",
                _ => "The stability of the orbit is undecided.",
            },
        };
        if (orbit.EarlierReturn)
            lines.Add($"The orbit came back near its start at t ≈ {Num(orbit.EarlierReturnTime)}, so the period found may be a multiple of the least period.");
        if (orbit.Detail.Length > 0) lines.Add(Sentence(orbit.Detail));
        var answer = Ex.Fn("vector", [.. floquet.Multipliers.Select(ComplexNode)]);
        var disposition = orbit.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Proven : orbit.Disposition;
        var result = Report(FloquetCall, answer, disposition, AmpStatus.Numerical, [], orbit.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // ---- maps ----------------------------------------------------------------------------------------------------------------------------------

    // mapcycles(f, x, k)
    private static SymbolicResult EvaluateMapCycles(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "mapcycles", MapCyclesCall, 3, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[0] is FunctionExpression { Name: "vector" }) return EvaluateMapCyclesInSeveralVariables(call);
        if (!TryMapPolynomial(call.Arguments[0], call.Arguments[1], MapCyclesCall, out var f, out var x, out failure)) return failure!;
        if (!TrySmallInteger(call.Arguments[2], out var k) || k < 1)
            return SymbolicResult.Failed("The period must be a positive integer.", MapCyclesCall);

        var cycles = MapDynamics.Cycles(f!, x, k);
        var lines = cycles.Cycles.Select(c =>
            $"Cycle {{{string.Join(", ", c.Points.Select(ReadableMathFormatter.Format))}}}: multiplier {(c.ExactMultiplier is { } m ? ReadableMathFormatter.Format(m) : Num(c.Multiplier))}, {StabilityWords(c.Stability)} ({c.Status.ToString().ToLowerInvariant()}).").ToList();
        lines.Add(cycles.Complete ? $"These are all the real cycles of least period {k}." : $"Not proven to be all the real cycles of least period {k}.");
        if (cycles.Detail.Length > 0) lines.Add(Sentence(cycles.Detail));
        var answer = cycles.Cycles.Length == 0 ? Symbol("none") : Ex.Fn("vector", [.. cycles.Cycles.Select(c => Ex.Fn("vector", [.. c.Points]))]);
        var result = cycles.Complete
            ? Report(MapCyclesCall, answer, DynamicsDisposition.Proven, cycles.Status, [], "")
            : Report(MapCyclesCall, answer, cycles.Cycles.Length == 0 && cycles.Status == AmpStatus.Formal ? DynamicsDisposition.Refused : DynamicsDisposition.Unknown, cycles.Status, [], cycles.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // mapcycles(vector(G...), vector(x...), k)
    private static SymbolicResult EvaluateMapCyclesInSeveralVariables(FunctionExpression call)
    {
        if (!TryField(call.Arguments[0], call.Arguments[1], MapCyclesCall, out var map, out var failure)) return failure!;
        if (!TrySmallInteger(call.Arguments[2], out var k) || k < 1)
            return SymbolicResult.Failed("The period must be a positive integer.", MapCyclesCall);

        var cycles = PolynomialMapCycles.Cycles(map!, k);
        if (cycles.Disposition is DynamicsDisposition.Refused or DynamicsDisposition.ResourceLimited)
            return Report(MapCyclesCall, Symbol("none"), cycles.Disposition, AmpStatus.Formal, [], cycles.Detail);
        var lines = cycles.Cycles.Select(c =>
            $"Cycle ({string.Join(", ", map!.Variables)}) = {string.Join(" → ", c.Points.Select(p => $"({string.Join(", ", p.Select(ReadableMathFormatter.Format))})"))}: multipliers {string.Join(", ", c.Multipliers.Select(ComplexText))}, {StabilityWords(c.Stability)}{(c.Marginal == MultiplierCrossingKind.None ? "" : $" (marginal: {c.Marginal})")}{(c.ExactPoints ? "" : "; the points are approximate")}.").ToList();
        lines.Add(cycles.Complete ? $"These are all the real cycles of least period {k}." : $"Not proven to be all the real cycles of least period {k}.");
        if (cycles.Detail.Length > 0) lines.Add(Sentence(cycles.Detail));
        var answer = cycles.Cycles.Length == 0 ? Symbol("none") : Ex.Fn("vector", [.. cycles.Cycles.Select(c => Ex.Fn("vector", [.. c.Points.Select(p => Ex.Fn("vector", [.. p]))]))]);
        var result = Report(MapCyclesCall, answer, cycles.Complete ? DynamicsDisposition.Proven : DynamicsDisposition.Unknown, AmpStatus.Numerical, [], cycles.Complete ? "" : cycles.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // mapfixed(vector(G...), vector(x...))
    private static SymbolicResult EvaluateMapFixed(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "mapfixed", MapFixedCall, 2, 2, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], MapFixedCall, out var map, out failure)) return failure!;
        var points = MapDynamics.FixedPoints(map!);
        var lines = points.Points.Select(p =>
            $"Fixed point {StateText(map!.Variables, p.Point)}: multipliers {string.Join(", ", p.Multipliers.Select(ComplexText))}, {StabilityWords(p.Stability)}{(p.Marginal == MultiplierCrossingKind.None ? "" : $" (marginal: {p.Marginal})")} ({p.Status.ToString().ToLowerInvariant()}).").ToList();
        lines.Add(points.Complete ? "These are all the real fixed points." : "Not proven to be all the real fixed points.");
        if (points.Detail.Length > 0) lines.Add(Sentence(points.Detail));
        var answer = points.Points.Length == 0 ? Symbol("none") : Ex.Fn("vector", [.. points.Points.Select(p => Ex.Fn("vector", [.. p.Point]))]);
        var status = points.Points.Length == 0 ? AmpStatus.Exact : AmpStatusRules.Weakest([.. points.Points.Select(static p => p.Status)]);
        var disposition = points.Disposition != DynamicsDisposition.Proven ? points.Disposition : points.Complete ? DynamicsDisposition.Proven : DynamicsDisposition.Unknown;
        var result = Report(MapFixedCall, answer, disposition, status, [], points.Detail.Length > 0 ? points.Detail : "the list is not proven complete");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // cascade(f, x, r, r0, x0, flips)
    private static SymbolicResult EvaluateCascade(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "cascade", CascadeCall, 6, 6, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression { Name: var x } || call.Arguments[2] is not SymbolExpression { Name: var r })
            return SymbolicResult.Failed("The state variable and the parameter must be names.", CascadeCall);
        if (!TrySource(call.Arguments[0], CascadeCall, out var source, out failure)) return failure!;
        if (!PolynomialVectorField.TryParsePolynomial(source, out var f))
            return SymbolicResult.Failed("refused: the map must be an exact polynomial in the state and the parameter", CascadeCall);
        if (!TryDouble(call.Arguments[3], out var r0) || !TryDouble(call.Arguments[4], out var x0) || !TrySmallInteger(call.Arguments[5], out var flips) || flips < 1)
            return SymbolicResult.Failed("The starting parameter and point must be numbers and the number of flips a positive integer.", CascadeCall);

        var cascade = MapDynamics.PeriodDoublingCascade(f, x, r, r0, x0, flips);
        var lines = cascade.Flips.Select(p => $"Period {p.Period} → {2 * p.Period} at {r} ≈ {Num(p.Parameter)} ± {p.ParameterUncertainty.ToString("G2", CultureInfo.InvariantCulture)}.").ToList();
        lines.AddRange(cascade.Ratios.Select(q => $"Gap ratio δ{q.Index} ≈ {Num(q.Value)} ± {q.Uncertainty.ToString("G2", CultureInfo.InvariantCulture)} (an estimate of the cascade limit)."));
        if (cascade.Onset is { } onset) lines.Add($"Onset of chaos ≈ {Num(onset.Value)} ± {onset.Uncertainty.ToString("G2", CultureInfo.InvariantCulture)}, extrapolated, not bounded.");
        if (cascade.Detail.Length > 0) lines.Add(Sentence(cascade.Detail));
        var answer = cascade.Flips.Length == 0 ? Symbol("none") : Ex.Fn("vector", [.. cascade.Flips.Select(p => LinearAlgebra.ApproximateNumber.Write(p.Parameter))]);
        var disposition = cascade.Flips.Length == 0 && cascade.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Unknown : cascade.Disposition;
        var result = Report(CascadeCall, answer, disposition, cascade.Status, [], cascade.Detail);
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    // maplyapunov(vector(G...), vector(x...), vector(x0...), iterations)
    private static SymbolicResult EvaluateMapLyapunov(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "maplyapunov", MapLyapunovCall, 4, 4, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], MapLyapunovCall, out var map, out failure)) return failure!;
        if (!TryDoubles(call.Arguments[2], map!.Dimension, MapLyapunovCall, out var start, out failure)) return failure!;
        if (!TrySmallInteger(call.Arguments[3], out var iterations) || iterations < 100 || iterations > 10_000_000)
            return SymbolicResult.Failed("The number of iterations must be an integer from 100 to 10000000.", MapLyapunovCall);
        return Spectrum(MapLyapunovCall, LyapunovSpectrum.ForMap(map, start, iterations));
    }

    // flowlyapunov(vector(F...), vector(x...), vector(x0...), duration)
    private static SymbolicResult EvaluateFlowLyapunov(ExpressionNode expression)
    {
        if (!OdeOperations.TryCall(expression, "flowlyapunov", FlowLyapunovCall, 4, 4, out var call, out var failure)) return failure!;
        if (!TryField(call.Arguments[0], call.Arguments[1], FlowLyapunovCall, out var field, out failure)) return failure!;
        if (!TryDoubles(call.Arguments[2], field!.Dimension, FlowLyapunovCall, out var start, out failure)) return failure!;
        if (!TryDouble(call.Arguments[3], out var duration) || !(duration >= 4) || duration > 100_000)
            return SymbolicResult.Failed("The duration must be a number from 4 to 100000.", FlowLyapunovCall);
        return Spectrum(FlowLyapunovCall, LyapunovSpectrum.ForFlow(field, start, duration));
    }

    private static SymbolicResult Spectrum(string operation, LyapunovSpectrumEstimate estimate)
    {
        if (estimate.Exponents.IsDefaultOrEmpty)
            return Report(operation, Symbol("none"), estimate.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Refused : estimate.Disposition, estimate.Status, [], estimate.Detail);
        var lines = new List<string>
        {
            "Exponents: " + string.Join(", ", estimate.Exponents.Select(Num)) + $"; sum {Num(estimate.Sum)}.",
            estimate.Converged
                ? $"The running averages moved by less than {estimate.Tolerance.ToString("G2", CultureInfo.InvariantCulture)} over the last quarter of the run (spread {estimate.Spread.ToString("G2", CultureInfo.InvariantCulture)}). That is a sign of convergence, not a proof."
                : $"The running averages had not settled to within {estimate.Tolerance.ToString("G2", CultureInfo.InvariantCulture)} (spread {estimate.Spread.ToString("G2", CultureInfo.InvariantCulture)}); a longer run may change them.",
        };
        if (estimate.Detail.Length > 0) lines.Add(Sentence(estimate.Detail));
        var answer = Ex.Fn("vector", [.. estimate.Exponents.Select(LinearAlgebra.ApproximateNumber.Write)]);
        var disposition = estimate.Disposition == DynamicsDisposition.Proven && !estimate.Converged ? DynamicsDisposition.Unverified : estimate.Disposition;
        var result = Report(operation, answer, disposition, estimate.Status, [], estimate.Converged ? estimate.Detail : "the estimates had not settled");
        return result with { Notes = [.. result.Notes ?? [], .. lines] };
    }

    private static string StabilityWords(CycleStability stability) => stability switch
    {
        CycleStability.Stable => "attracting",
        CycleStability.Unstable => "repelling",
        CycleStability.Marginal => "marginal",
        _ => "stability undecided",
    };

    // ---- argument helpers ----------------------------------------------------------------------------------------------------------------------

    private static bool TryField(ExpressionNode componentsNode, ExpressionNode variablesNode, string operation, out PolynomialVectorField? field, out SymbolicResult? failure)
    {
        field = null;
        if (!TryVariables(variablesNode, operation, out var variables, out failure)) return false;
        if (!TryComponents(componentsNode, variables.Count, operation, out var components, out failure)) return false;
        if (!PolynomialVectorField.TryParse(variables, components, out field, out var reason))
        {
            failure = SymbolicResult.Failed($"refused: this analysis needs a polynomial field: {reason}", operation);
            return false;
        }
        return true;
    }

    private static bool TryFieldAndPoint(FunctionExpression call, string operation, out PolynomialVectorField? field, out IReadOnlyList<Rational> point, out SymbolicResult? failure)
    {
        point = [];
        if (!TryField(call.Arguments[0], call.Arguments[1], operation, out field, out failure)) return false;
        if (field!.Parameters.Length > 0)
        {
            failure = SymbolicResult.Failed($"refused: the field still contains the parameter {field.Parameters[0]}; give it a value first", operation);
            return false;
        }
        return TryPoint(call.Arguments[2], field.Dimension, operation, out point, out failure);
    }

    private static bool TryPlanar(FunctionExpression call, string name, string operation, out PolynomialVectorField? field, out SymbolicResult? failure)
    {
        field = null;
        if (!TryVariables(call.Arguments[1], operation, out var variables, out failure)) return false;
        if (variables.Count != 2)
        {
            failure = SymbolicResult.Failed($"Use {name}(vector(P, Q), vector(x, y), ...): the criterion is for a planar field in two state variables.", operation);
            return false;
        }
        return TryField(call.Arguments[0], call.Arguments[1], operation, out field, out failure);
    }

    private static bool TryParameter(ExpressionNode node, PolynomialVectorField field, string operation, out string parameter, out SymbolicResult? failure)
    {
        parameter = "";
        failure = null;
        if (node is not SymbolExpression { Name: var name })
        {
            failure = SymbolicResult.Failed("The parameter must be a name.", operation);
            return false;
        }
        if (field.Variables.Contains(name, StringComparer.OrdinalIgnoreCase))
        {
            failure = SymbolicResult.Failed($"{name} is a state variable, not a parameter.", operation);
            return false;
        }
        var others = field.Parameters.Where(p => !p.Equals(name, StringComparison.OrdinalIgnoreCase)).ToList();
        if (others.Count > 0)
        {
            failure = SymbolicResult.Failed($"refused: the family may contain only the parameter {name}; give {string.Join(", ", others)} a value first", operation);
            return false;
        }
        parameter = name;
        return true;
    }

    private static bool TryOrder(FunctionExpression call, int index, int fallback, string operation, out int order, out SymbolicResult? failure)
    {
        failure = null;
        order = fallback;
        if (call.Arguments.Length <= index) return true;
        if (TrySmallInteger(call.Arguments[index], out order) && order >= 2 && order <= MaximumOrder) return true;
        failure = SymbolicResult.Failed($"The order must be an integer from 2 to {MaximumOrder}.", operation);
        return false;
    }

    private static bool TryMapPolynomial(ExpressionNode map, ExpressionNode variable, string operation, out SparsePolynomial? polynomial, out string name, out SymbolicResult? failure)
    {
        polynomial = null;
        name = "";
        failure = null;
        if (variable is not SymbolExpression { Name: var x })
        {
            failure = SymbolicResult.Failed("The state variable must be a name.", operation);
            return false;
        }
        name = x;
        if (!TrySource(map, operation, out var source, out failure)) return false;
        if (!PolynomialVectorField.TryParsePolynomial(source, out var parsed))
        {
            failure = SymbolicResult.Failed("refused: the map must be an exact polynomial", operation);
            return false;
        }
        var stray = parsed.Terms.Keys.SelectMany(static m => m.Exponents.Keys).FirstOrDefault(v => !v.Equals(x, StringComparison.OrdinalIgnoreCase));
        if (stray is not null)
        {
            failure = SymbolicResult.Failed($"refused: the map still contains {stray}; give it a value first", operation);
            return false;
        }
        polynomial = parsed;
        return true;
    }

    private static bool TryDoubles(ExpressionNode node, int count, string operation, out IReadOnlyList<double> values, out SymbolicResult? failure)
    {
        var items = Items(node);
        values = [];
        failure = null;
        if (items.Count != count)
        {
            failure = SymbolicResult.Failed($"The point needs one coordinate per state variable: {count} expected, {items.Count} given.", operation);
            return false;
        }
        var list = new List<double>();
        foreach (var item in items)
        {
            if (!TryDouble(item, out var value))
            {
                failure = SymbolicResult.Failed("Each coordinate must be a number.", operation);
                return false;
            }
            list.Add(value);
        }
        values = list;
        return true;
    }

    private static bool TryDouble(ExpressionNode node, out double value)
    {
        if (Ex.TryRational(node, out var exact))
        {
            value = ExactMatrix.ToDouble(exact);
            return true;
        }
        value = double.NaN;
        if (!DoubleFunction.TryCompile(node, "zzunused", out var compiled, out _)) return false;
        value = compiled(0);
        return double.IsFinite(value);
    }

    private static bool TrySmallInteger(ExpressionNode node, out int value)
    {
        value = 0;
        if (!Ex.TryRational(node, out var exact) || exact.Denominator != BigInteger.One || BigInteger.Abs(exact.Numerator) > 100_000_000) return false;
        value = (int)exact.Numerator;
        return true;
    }

    private static bool TryPolygon(ExpressionNode node, out ImmutableArray<PlanePoint> vertices)
    {
        vertices = [];
        var items = Items(node);
        if (items.Count < 3) return false;
        var list = new List<PlanePoint>();
        foreach (var item in items)
        {
            if (item is not FunctionExpression { Name: "vector", Arguments.Length: 2 } pair || !Ex.TryRational(pair.Arguments[0], out var px) || !Ex.TryRational(pair.Arguments[1], out var py))
                return false;
            list.Add(new PlanePoint(px, py));
        }
        vertices = [.. list];
        return true;
    }

    // ---- formatting ----------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Surd(SurdReal value)
    {
        var rational = Ex.Rat(value.A);
        if (value.B == Rational.Zero) return rational;
        var root = Ex.Mul(Ex.Rat(value.B), Ex.Fn("sqrt", Ex.Rat(value.W)));
        return value.A == Rational.Zero ? root : Ex.Add(rational, root);
    }

    private static ExpressionNode ComplexNode(Complex z) =>
        Math.Abs(z.Imaginary) < 1e-14 * Math.Max(1, z.Magnitude) ? LinearAlgebra.ApproximateNumber.Write(z.Real) : Ex.Add(LinearAlgebra.ApproximateNumber.Write(z.Real), Ex.Mul(LinearAlgebra.ApproximateNumber.Write(z.Imaginary), Ex.Sym("i")));

    private static string ComplexText(Complex z) =>
        Math.Abs(z.Imaginary) < 1e-14 * Math.Max(1, z.Magnitude) ? Num(z.Real) : $"{Num(z.Real)} {(z.Imaginary < 0 ? "−" : "+")} {Num(Math.Abs(z.Imaginary))}i";

    private static string Num(double value) => value.ToString("G8", CultureInfo.InvariantCulture);

    private static string StateText(IReadOnlyList<string> variables, IReadOnlyList<ExpressionNode> state) =>
        $"({string.Join(", ", variables)}) = ({string.Join(", ", state.Select(ReadableMathFormatter.Format))})";

    private static string StateText(IReadOnlyList<string> variables, IReadOnlyList<double> state) =>
        $"({string.Join(", ", variables)}) ≈ ({string.Join(", ", state.Select(Num))})";

    private static string Sentence(string text)
    {
        var trimmed = text.Trim();
        if (trimmed.Length == 0) return "";
        trimmed = Capitalize(trimmed);
        return trimmed.EndsWith('.') ? trimmed : trimmed + ".";
    }
}
