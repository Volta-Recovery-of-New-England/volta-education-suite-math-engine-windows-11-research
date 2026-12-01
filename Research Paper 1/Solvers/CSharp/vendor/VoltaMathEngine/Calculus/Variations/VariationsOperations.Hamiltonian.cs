using System.Globalization;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Lab;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus.Variations;

internal static partial class VariationsOperations
{
    internal const int MaximumBracketDimension = 6;

    // hamiltonian(L, t, q) or hamiltonian(L, t, vector(q)), with the velocities in terms of the momenta optionally last.
    private static SymbolicResult EvaluateHamiltonian(ExpressionNode expression)
    {
        if (!TryCall(expression, "hamiltonian", LegendreTransform, 3, 4, out var call, out var failure)) return failure!;
        var independent = Names(call.Arguments[1], "independent variable");
        if (independent.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one independent variable");
        var space = new JetSpace(independent[0], Names(call.Arguments[2], "unknown functions"));
        var inversion = call.Arguments.Length == 4 ? Items(call.Arguments[3]) : null;
        var system = Legendre.Transform(call.Arguments[0], space, inversion);
        var answer = system.CanonicalEquations.Count == 0
            ? Symbol("none")
            : Ex.Fn("vector", [EulerLagrange.Equation(Symbol("H"), VariationalAlgebra.Display(system.Hamiltonian)), .. system.CanonicalEquations]);
        var status = system.Disposition is VariationsDisposition.Proven or VariationsDisposition.Failed ? AmpStatus.Exact : AmpStatus.Formal;
        return Report(LegendreTransform, answer, system.Disposition, status, system.Conditions, system.Detail, system.Notes);
    }

    // poissonbracket(F, G, vector(q), vector(p))
    private static SymbolicResult EvaluatePoissonBracket(ExpressionNode expression)
    {
        if (!TryCall(expression, "poissonbracket", PoissonBracket, 4, 4, out var call, out var failure)) return failure!;
        var positions = Names(call.Arguments[2], "positions");
        var momenta = Names(call.Arguments[3], "momenta");
        if (positions.Count != momenta.Count)
            throw new VariationsStop(VariationsDisposition.Refused, $"give one momentum for each position: {positions.Count} positions and {momenta.Count} momenta");
        if (positions.Count > MaximumBracketDimension)
            throw new VariationsStop(VariationsDisposition.Refused, $"give at most {MaximumBracketDimension} positions");
        var all = positions.Concat(momenta).ToList();
        if (all.Distinct(StringComparer.Ordinal).Count() != all.Count)
            throw new VariationsStop(VariationsDisposition.Refused, "the positions and momenta must be distinct names");
        var bracket = Legendre.Bracket(call.Arguments[0], call.Arguments[1], positions, momenta);
        var notes = new List<string>
        {
            "Convention: {F, G} = Σ (∂F/∂q ∂G/∂p − ∂F/∂p ∂G/∂q), so {q, p} = 1 and, along Hamilton's equations, dF/dt = {F, H} + ∂F/∂t.",
        };
        if (VariationalAlgebra.DecideZero(bracket).Value == true)
            notes.Add("The bracket is identically zero, so F and G are in involution: when G is the Hamiltonian and F has no explicit time dependence, F is conserved.");
        return Report(PoissonBracket, VariationalAlgebra.Display(bracket), VariationsDisposition.Proven, AmpStatus.Exact, [], "", notes);
    }

    // fenchel(f, x, p) or fenchel(f, x, p, domain) for the exact conjugate, or fenchel(f, x, p0, a, b) for a numerical value of the conjugate of f
    // restricted to [a, b].
    private static SymbolicResult EvaluateFenchel(ExpressionNode expression)
    {
        if (!TryCall(expression, "fenchel", FenchelConjugate, 3, 5, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 4 && call.Arguments[3] is not (BinaryExpression or SymbolExpression { Name: "real" or "reals" }))
            throw new VariationsStop(VariationsDisposition.Refused, "give fenchel(f, x, p) or fenchel(f, x, p, domain) for the exact conjugate, or fenchel(f, x, p0, a, b) for a numerical value over [a, b]");
        var variable = Names(call.Arguments[1], "variable");
        if (variable.Count != 1) throw new VariationsStop(VariationsDisposition.Refused, "give one variable");
        var f = call.Arguments[0];
        var x = variable[0];
        if (call.Arguments.Length <= 4) return ExactFenchel(f, x, call.Arguments[2], call.Arguments.Length == 4 ? call.Arguments[3] : null);

        if (Ex.FreeSymbols(f).FirstOrDefault(s => s != x) is { } other)
            throw new VariationsStop(VariationsDisposition.Refused, $"for a numerical value, f must depend on {x} only; {other} has no value");
        if (LabEngineBridge.Evaluate(call.Arguments[2]) is not { } slope || !double.IsFinite(slope)
            || LabEngineBridge.Evaluate(call.Arguments[3]) is not { } a || LabEngineBridge.Evaluate(call.Arguments[4]) is not { } b
            || !double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            throw new VariationsStop(VariationsDisposition.Refused, "give a number for p and finite numbers a < b for the interval");
        if (!DoubleFunction.TryCompile(f, x, out var function, out var diagnostic))
            throw new VariationsStop(VariationsDisposition.Refused, $"f could not be evaluated numerically ({diagnostic})");

        const int samples = 4000;
        double Objective(double t)
        {
            var value = slope * t - function(t);
            return double.IsFinite(value) ? value : double.NegativeInfinity;
        }
        var h = (b - a) / samples;
        var (best, bestValue, defined) = (-1, double.NegativeInfinity, 0);
        for (var i = 0; i <= samples; i++)
        {
            var value = Objective(a + i * h);
            if (double.IsNegativeInfinity(value)) continue;
            defined++;
            if (value > bestValue) (best, bestValue) = (i, value);
        }
        if (defined < samples / 2)
            return Report(FenchelConjugate, Symbol("none"), VariationsDisposition.Unverified, AmpStatus.Formal, [],
                $"f could be evaluated at only {defined} of {samples + 1} points of [{Number(a)}, {Number(b)}], too few for a numerical supremum; points where f is undefined lie outside its effective domain");

        var argument = a + best * h;
        if (best > 0 && best < samples)
        {
            // Golden-section search on the two neighbouring cells.
            var (lo, hi) = (argument - h, argument + h);
            var ratio = (Math.Sqrt(5) - 1) / 2;
            for (var step = 0; step < 80; step++)
            {
                var (c, d) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
                if (Objective(c) >= Objective(d)) hi = d; else lo = c;
            }
            var refined = (lo + hi) / 2;
            if (Objective(refined) >= bestValue) (argument, bestValue) = (refined, Objective(refined));
        }
        var shown = Math.Abs(bestValue) < 1e-12 ? 0 : bestValue;
        var answer = Ex.Literal(double.Parse(shown.ToString("G12", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture));
        var restricted = $"the conjugate of f restricted to [{Number(a)}, {Number(b)}] (f taken as +∞ outside) at p = {Number(slope)} is {Number(shown)}";
        var notes = new List<string> { "Points where f is undefined are treated as outside its effective domain; the effective domain is not assumed to be bounded or finite." };
        if (best == 0 || best == samples || double.IsNegativeInfinity(Objective(a + (best - 1) * h)) || double.IsNegativeInfinity(Objective(a + (best + 1) * h)))
            return Report(FenchelConjugate, answer, VariationsDisposition.Unknown, AmpStatus.Formal, [],
                $"the supremum over [{Number(a)}, {Number(b)}] is reached at the endpoint x = {Number(argument)} of the interval or of the points where f is defined, so the conjugate on the whole line may be larger or +∞; {restricted}", notes);

        // Sampling alone cannot exclude a narrower peak between sample points. When f is certified convex, p x − f(x) is concave and has no other peak, so
        // the refined interior maximum is the supremum up to floating-point precision; otherwise the sampled value is only a lower bound.
        var wholeLine = WholeLine(f, x, argument);
        var sampled = $"the largest of {samples + 1} sampled values of p x − f(x), refined by golden-section search, is at x = {Number(argument)}";
        notes.Insert(0, Sentence(restricted));
        if (!wholeLine.IsProven)
        {
            var unverified = new VariationsCondition("supremum over the interval", VariationsDisposition.Unverified, AmpStatus.Numerical,
                $"{sampled}; f is not certified convex, so a narrower peak between sample points is not excluded and the value is only a lower bound for the supremum");
            return Report(FenchelConjugate, answer, VariationsDisposition.Unverified, AmpStatus.Formal, [unverified, wholeLine],
                $"the supremum over [{Number(a)}, {Number(b)}] was sampled, and without a certificate that f is convex sampling does not exclude a larger value between sample points", notes);
        }
        var supremum = new VariationsCondition("supremum over the interval", VariationsDisposition.Proven, AmpStatus.Numerical,
            $"{sampled}; f is certified convex, so p x − f(x) is concave and this interior maximum is the supremum, up to floating-point precision");
        return Report(FenchelConjugate, answer, VariationsDisposition.Proven, AmpStatusRules.Weakest(AmpStatus.Numerical, wholeLine.Status), [supremum, wholeLine], "", notes);
    }

    /// <summary>
    /// The exact conjugate on the natural interval of f, or on a declared interval, through <see cref="Optimization.Convex.ConvexConjugate"/>, which
    /// first proves f convex there.
    /// </summary>
    private static SymbolicResult ExactFenchel(ExpressionNode f, string x, ExpressionNode dual, ExpressionNode? declared)
    {
        if (dual is not SymbolExpression { Name: var p })
            throw new VariationsStop(VariationsDisposition.Refused, "give a name for the slope, as in fenchel(f, x, p); for a value at a number, use fenchel(f, x, p0, a, b)");
        if (p == x) throw new VariationsStop(VariationsDisposition.Refused, "the slope needs a name other than the variable");
        if (Ex.Mentions(f, p)) throw new VariationsStop(VariationsDisposition.Refused, $"f must not depend on {p}, the slope");
        Optimization.Convex.VariableRange range;
        if (declared is null)
        {
            var (natural, refusal) = Optimization.Convex.ConvexDomainParser.NaturalInterval(f, x);
            range = natural ?? throw new VariationsStop(VariationsDisposition.Refused, refusal!);
        }
        else
        {
            var parsed = Optimization.Convex.ConvexDomainParser.Parse(f, [x], [declared]);
            if (parsed.Domain is not { IsBox: true } domain) throw new VariationsStop(VariationsDisposition.Refused, parsed.Refusal ?? "the domain must be an interval");
            range = domain.Range(x);
        }
        var outcome = Optimization.Convex.ConvexConjugate.Exact(f, x, p, range);
        return Report(FenchelConjugate, outcome.Answer ?? Symbol("none"), outcome.Disposition, outcome.Status, outcome.Conditions, outcome.Detail, outcome.Notes);
    }

    /// <summary>
    /// Whether the supremum found over [a, b] is the conjugate on the whole line: when f is convex on its natural interval, p x − f(x) is concave, so a
    /// maximum inside [a, b] and inside the domain of f is a maximum over the whole domain.
    /// </summary>
    private static VariationsCondition WholeLine(ExpressionNode f, string x, double argument)
    {
        const string name = "whole line";
        var (natural, refusal) = Optimization.Convex.ConvexDomainParser.NaturalInterval(f, x);
        if (natural is null) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"the domain of f is not an interval, so convexity was not checked: {refusal}");
        var domain = Optimization.Convex.ConvexDomain.Box([natural]);
        var (report, why) = Optimization.Convex.Convexity.Certify(f, domain);
        if (report is null) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"convexity was not checked: {why}");
        if (!report.Convex.IsProven)
            return new(name, VariationsDisposition.Unknown, AmpStatus.Formal,
                $"the value is the conjugate on the whole line only if f is convex on {domain.Text}, and convexity is {(report.Convex.IsFailed ? "refuted" : "undecided")}: {report.Convex.Detail}");
        return new(name, VariationsDisposition.Proven, AmpStatusRules.Weakest(AmpStatus.Numerical, report.Convex.Status),
            $"f is convex on {domain.Text} ({report.Convex.Detail}), so p x − f(x) is concave and the interior maximum near x = {Number(argument)} is the supremum over the whole domain");
    }

    private static string Number(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
