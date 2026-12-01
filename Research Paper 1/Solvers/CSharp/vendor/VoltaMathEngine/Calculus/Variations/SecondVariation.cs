using System.Globalization;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Lab;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>What the second variation decided about an extremal: the verdict, how firmly, and every condition behind it.</summary>
internal sealed record SecondVariationAnalysis(
    string Verdict,
    VariationsDisposition Disposition,
    AmpStatus Status,
    IReadOnlyList<VariationsCondition> Conditions,
    string Detail,
    IReadOnlyList<string> Notes);

/// <summary>
/// A run of the Jacobi equation: whether it found a conjugate point in the interval, and where. <see cref="HoldsNumerically"/> marks a run that found no
/// conjugate point in floating point only: the disposition is then Unverified, because a numerical integration cannot prove that no zero was missed.
/// </summary>
internal sealed record JacobiOutcome(VariationsDisposition Disposition, AmpStatus Status, double? ConjugatePoint, string Detail, bool HoldsNumerically = false);

/// <summary>
/// The second variation of ∫ L(x, y, y′) dx along an extremal with fixed endpoints. The Legendre condition asks for the sign of P = L_y′y′ along the curve;
/// the Jacobi condition asks whether the solution of −(P u′)′ + Q u = 0, u(a) = 0, u′(a) = 1, with Q = L_yy − d/dx L_yy′, vanishes again in (a, b];
/// the Weierstrass excess function separates a weak minimum from a strong one. The strengthened Legendre condition with no conjugate point in (a, b] gives a
/// weak local minimum. A conjugate point inside (a, b) rules a minimum out. A first conjugate point exactly at b is left undecided.
/// </summary>
internal static class SecondVariation
{
    internal const string WeakMinimum = "weakminimum";
    internal const string StrongMinimum = "strongminimum";
    internal const string NotMinimum = "notminimum";

    private const int Pieces = 128;
    private const int MaximumDepth = 8;
    private const string Slope = "zz_excess_slope";
    private static readonly (int Numerator, int Denominator)[] Offsets = [(-1, 2), (1, 2), (-1, 1), (1, 1), (-2, 1), (2, 1), (-3, 1), (3, 1), (-5, 1), (5, 1), (-10, 1), (10, 1), (-50, 1), (50, 1)];

    internal static SecondVariationAnalysis Analyze(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> curves, ExpressionNode left, ExpressionNode right)
    {
        if (space.Unknowns.Count != 1) return VectorSecondVariation.Analyze(lagrangian, space, curves, left, right);
        var curve = curves[0];
        var order = space.Order(lagrangian);
        if (order == 0) throw new VariationsStop(VariationsDisposition.Refused, "the Lagrangian has no derivative of the unknown, so there is no second variation in the slope");
        if (order > 1) throw new VariationsStop(VariationsDisposition.Refused, "the second-variation conditions here are for Lagrangians with first derivatives only");

        var x = space.Independent;
        var y = space.Unknowns[0];
        var slope = JetSpace.Name(y, 1);
        if (Ex.FreeSymbols(curve).FirstOrDefault(s => space.IsJet(s, out _, out _)) is { } jet)
            throw new VariationsStop(VariationsDisposition.Refused, $"the curve must be a function of {x}; it mentions {jet}");
        if (LabEngineBridge.Evaluate(left) is not { } a || LabEngineBridge.Evaluate(right) is not { } b || !double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            throw new VariationsStop(VariationsDisposition.Refused, "give the endpoints as numbers a < b");

        var path = new Dictionary<string, ExpressionNode> { [y] = curve };
        var conditions = new List<VariationsCondition>();
        var euler = JetSpace.Compact(space.AlongCurve(space.Euler(lagrangian, y), path));
        switch (VariationalAlgebra.DecideZero(euler).Value)
        {
            case false:
                throw new VariationsStop(VariationsDisposition.Refused,
                    $"the curve is not an extremal: along it the Euler–Lagrange expression is {VariationalAlgebra.Text(euler)}, not zero, and the second variation is studied along an extremal");
            case null:
                conditions.Add(new("extremal", VariationsDisposition.Unknown, AmpStatus.Formal, $"whether the Euler–Lagrange expression {VariationalAlgebra.Text(euler)} vanishes along the curve could not be decided"));
                return Undecided(conditions, "whether the curve is an extremal could not be decided", []);
        }
        conditions.Add(VariationsCondition.Exact("extremal", "the Euler–Lagrange expression vanishes along the curve"));

        var lvv = JetSpace.Partial(JetSpace.Partial(lagrangian, slope), slope);
        var p = JetSpace.Compact(space.AlongCurve(lvv, path));
        var cross = JetSpace.Compact(space.AlongCurve(JetSpace.Partial(JetSpace.Partial(lagrangian, y), slope), path));
        var q = JetSpace.Compact(Ex.Sub(space.AlongCurve(JetSpace.Partial(JetSpace.Partial(lagrangian, y), y), path), VariationalAlgebra.D(cross, x)));
        var notes = new List<string>
        {
            $"Along the curve P = L_y′y′ = {VariationalAlgebra.Text(p)} and Q = L_yy − d/dx L_yy′ = {VariationalAlgebra.Text(q)}; the Jacobi equation is −(P u′)′ + Q u = 0 with u(a) = 0 and u′(a) = 1.",
            "The endpoints are fixed. For free endpoints, first apply the natural boundary or transversality conditions with naturalbc.",
            "A weak minimum is compared with curves close in value and slope; a strong minimum with curves close in value only.",
        };

        foreach (var (end, name) in new[] { (left, "left"), (right, "right") })
            if (VariationalAlgebra.DecideZero(VariationalAlgebra.Substitute(p, [x], [end])).Value == true)
                throw new VariationsStop(VariationsDisposition.Refused,
                    $"P = L_y′y′ vanishes at the {name} endpoint, a singular point of the Jacobi equation; singular endpoints are not handled");

        var legendre = Legendre(p, x, a, b);
        conditions.Add(legendre);
        if (legendre.Disposition == VariationsDisposition.Failed)
            return new(NotMinimum, VariationsDisposition.Proven, AmpStatusRules.Weakest(AmpStatus.Exact, legendre.Status), conditions, "", notes);
        if (!legendre.IsProven)
            return Undecided(conditions, "the sign of P = L_y′y′ on the interval could not be decided, so the Jacobi condition was not tested", notes);

        var jacobi = Jacobi(p, q, x, left, right, a, b);
        conditions.Add(new("Jacobi condition", jacobi.Disposition, jacobi.Status, jacobi.Detail));
        var status = AmpStatusRules.Weakest(AmpStatus.Exact, legendre.Status, jacobi.Status);
        if (jacobi.Disposition == VariationsDisposition.Failed) return new(NotMinimum, VariationsDisposition.Proven, status, conditions, "", notes);
        if (jacobi.Disposition != VariationsDisposition.Proven && !jacobi.HoldsNumerically)
            return new("none", jacobi.Disposition, AmpStatus.Formal, conditions, jacobi.Detail, notes);

        var weierstrass = Weierstrass(lagrangian, space, path, lvv, legendre, left, right);
        conditions.Add(weierstrass);
        if (jacobi.HoldsNumerically) return NumericalVerdict(weierstrass.IsProven, conditions, notes);
        return weierstrass.IsProven
            ? new(StrongMinimum, VariationsDisposition.Proven, AmpStatusRules.Weakest(status, weierstrass.Status), conditions, "", notes)
            : new(WeakMinimum, VariationsDisposition.Proven, status, conditions, "", notes);
    }

    /// <summary>
    /// The verdict the conditions point to when the Jacobi condition holds only numerically. The verdict is kept as the answer, but it is not verified:
    /// a numerical integration that finds no zero of the Jacobi solution does not exclude a conjugate point it stepped over.
    /// </summary>
    internal static SecondVariationAnalysis NumericalVerdict(bool strong, List<VariationsCondition> conditions, List<string> notes) =>
        new(strong ? StrongMinimum : WeakMinimum, VariationsDisposition.Unverified, AmpStatus.Formal, conditions,
            $"the Jacobi condition holds only numerically, which is not a proof, so the {(strong ? "strong" : "weak")} minimum is not verified", notes);

    private static SecondVariationAnalysis Undecided(List<VariationsCondition> conditions, string detail, List<string> notes) =>
        new("none", VariationsDisposition.Unknown, AmpStatus.Formal, conditions, detail, notes);

    // ---- Legendre ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>The strengthened Legendre condition P &gt; 0 on [a, b], decided exactly for a rational constant and otherwise by interval enclosures on a subdivision.</summary>
    internal static VariationsCondition Legendre(ExpressionNode p, string x, double a, double b)
    {
        const string name = "Legendre condition";
        var shown = VariationalAlgebra.Text(p);
        if (Ex.FreeSymbols(p).FirstOrDefault(s => s != x) is { } other)
            return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"P = {shown} depends on {other}, whose sign is not known");
        if (!Ex.Mentions(p, x) && Ex.TryRational(p, out var constant))
            return constant.Numerator.Sign > 0
                ? VariationsCondition.Exact(name, $"P = {shown} > 0, the strengthened Legendre condition")
                : new(name, VariationsDisposition.Failed, AmpStatus.Exact, NegativeDetail(shown, "everywhere", constant.Numerator.Sign == 0));

        return PositiveOn(p, x, a, b) switch
        {
            (false, var lo, var hi) => new(name, VariationsDisposition.Failed, AmpStatus.Certified, NegativeDetail(shown, $"on [{Number(lo)}, {Number(hi)}] by an interval enclosure", false)),
            (null, _, _) => new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"interval enclosures of P = {shown} on [{Number(a)}, {Number(b)}] did not exclude zero or a negative value"),
            _ => new(name, VariationsDisposition.Proven, AmpStatus.Certified, $"P = {shown} > 0 on [{Number(a)}, {Number(b)}] by interval enclosures on a subdivision, the strengthened Legendre condition"),
        };
    }

    /// <summary>
    /// Whether f &gt; 0 on [a, b] by interval enclosures on a subdivision: true when every piece is enclosed above zero, false with a piece enclosed below zero,
    /// and null when neither is reached within the depth limit.
    /// </summary>
    internal static (bool? Positive, double Low, double High) PositiveOn(ExpressionNode f, string x, double a, double b)
    {
        var undecided = false;
        var pending = new Stack<(double Low, double High, int Depth)>();
        var width = (b - a) / Pieces;
        for (var i = Pieces - 1; i >= 0; i--) pending.Push((a + i * width, i == Pieces - 1 ? b : a + (i + 1) * width, 0));
        while (pending.Count > 0)
        {
            var (lo, hi, depth) = pending.Pop();
            if (IntervalEnclosure.Of(f, x, lo, hi) is not { } enclosure) { undecided = true; continue; }
            if (enclosure.Low > 0) continue;
            if (enclosure.High < 0) return (false, lo, hi);
            if (depth >= MaximumDepth) { undecided = true; continue; }
            var mid = 0.5 * (lo + hi);
            pending.Push((mid, hi, depth + 1));
            pending.Push((lo, mid, depth + 1));
        }
        return (undecided ? null : true, a, b);
    }

    private static string NegativeDetail(string shown, string where, bool zero) => zero
        ? $"P = {shown} is zero, so the Lagrangian is linear in the slope along the curve and the second variation has no slope term; the Legendre test does not apply"
        : $"P = {shown} < 0 {where}, so the Legendre necessary condition P ≥ 0 fails and the curve is not a weak minimum (for a maximum, apply the test to −L)";

    // ---- Jacobi -----------------------------------------------------------------------------------------------------------------------------

    private static JacobiOutcome Jacobi(ExpressionNode p, ExpressionNode q, string x, ExpressionNode left, ExpressionNode right, double a, double b)
    {
        if (!Ex.Mentions(p, x) && !Ex.Mentions(q, x)) return ConstantJacobi(p, q, left, right);
        if (Ex.FreeSymbols(q).FirstOrDefault(s => s != x) is { } other)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"Q depends on {other}, which has no value, so the Jacobi equation could not be solved numerically");
        if (!DoubleFunction.TryCompile(p, x, out var pf, out var pd))
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"P could not be evaluated numerically ({pd})");
        if (!DoubleFunction.TryCompile(q, x, out var qf, out var qd))
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"Q could not be evaluated numerically ({qd})");
        return NumericalJacobi(pf, qf, a, b);
    }

    /// <summary>
    /// Constant P and Q: u″ = (Q/P) u. When Q/P ≥ 0 the solution u = x − a or sinh(ω(x − a))/ω has no further zero. When Q/P = −ω² it is sin(ω(x − a))/ω,
    /// whose first zero after a is a + π/ω, compared with b exactly first and then by an interval enclosure.
    /// </summary>
    private static JacobiOutcome ConstantJacobi(ExpressionNode p, ExpressionNode q, ExpressionNode left, ExpressionNode right)
    {
        var ratio = JetSpace.Compact(Ex.Div(q, p));
        var (sign, status) = ConstantSign(ratio);
        if (sign is null)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"the sign of Q/P = {VariationalAlgebra.Text(ratio)} could not be decided");
        if (sign >= 0)
        {
            var solution = sign == 0 ? "x − a" : $"sinh(ω(x − a))/ω with ω = √(Q/P) = {VariationalAlgebra.Text(JetSpace.Compact(Ex.Fn("sqrt", ratio)))}";
            return new(VariationsDisposition.Proven, status, null, $"P and Q are constant and Q/P ≥ 0, so the Jacobi solution u = {solution} has no zero after a and there is no conjugate point");
        }

        var omega = JetSpace.Compact(Ex.Fn("sqrt", Ex.Neg(ratio)));
        var conjugate = JetSpace.Compact(Ex.Add(left, Ex.Div(Ex.Pi, omega)));
        var lead = $"P and Q are constant with Q/P = {VariationalAlgebra.Text(ratio)} < 0, so u = sin(ω(x − a))/ω with ω = {VariationalAlgebra.Text(omega)}, and the first conjugate point is a + π/ω = {VariationalAlgebra.Text(conjugate)}";
        var gap = JetSpace.Compact(Ex.Sub(right, conjugate));
        if (VariationalAlgebra.DecideZero(gap).Value == true)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, LabEngineBridge.Evaluate(conjugate),
                $"{lead}, which is exactly b; with the first conjugate point at the endpoint the second variation is zero for a nonzero variation, and these conditions do not decide whether the curve is a minimum");
        var (gapSign, gapStatus) = ConstantSign(gap);
        var combined = AmpStatusRules.Weakest(status, gapStatus);
        if (gapSign < 0)
            return new(VariationsDisposition.Proven, combined, null, $"{lead}, which lies beyond b, so there is no conjugate point in (a, b]");
        if (gapSign > 0)
            return new(VariationsDisposition.Failed, combined, LabEngineBridge.Evaluate(conjugate), $"{lead}, which lies inside (a, b), so the curve is not a weak minimum (Jacobi's necessary condition){Witness(p, q, left, right)}");
        return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"{lead}, and whether it lies before or after b could not be decided");
    }

    /// <summary>An independent check that does not use the Jacobi solution: η = sin(π(x − a)/(b − a)) gives ∫(P η′² + Q η²) dx = (b − a)/2 · (P (π/(b − a))² + Q).</summary>
    private static string Witness(ExpressionNode p, ExpressionNode q, ExpressionNode left, ExpressionNode right)
    {
        var length = Ex.Sub(right, left);
        var value = JetSpace.Compact(Ex.Mul(Ex.Div(length, Ex.Int(2)), Ex.Add(Ex.Mul(p, Ex.Pow(Ex.Div(Ex.Pi, length), 2)), q)));
        var (sign, _) = ConstantSign(value);
        return sign < 0
            ? $". The variation η = sin(π(x − a)/(b − a)) gives ∫(P η′² + Q η²) dx = {VariationalAlgebra.Text(value)} ≈ {Number(LabEngineBridge.Evaluate(value) ?? double.NaN)} < 0"
            : "";
    }

    /// <summary>
    /// The Jacobi equation as the system u′ = w/P, w′ = Q u with w = P u′, u(a) = 0 and w(a) = P(a), integrated to b with a stop at the first zero of u.
    /// Every verdict is numerical. A zero inside (a, b) fails the condition. No zero in (a, b] is Unverified, since stepping can miss a zero. A zero within a
    /// small band of b, or u(b) too close to zero, is left undecided.
    /// </summary>
    internal static JacobiOutcome NumericalJacobi(Func<double, double> p, Func<double, double> q, double a, double b)
    {
        var span = b - a;
        var start = p(a);
        if (!double.IsFinite(start) || start <= 0)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, "P could not be evaluated as a positive number at a");
        var options = new OdeOptions(new NumericalTolerance(1e-12, 1e-12), Step: span / 200, MaximumSteps: 200_000,
            Events: [new OdeEventSpec(static (_, s) => s[0], Direction: -1, Terminal: true)]);
        var run = OdeSolver.Solve((t, s) => [s[1] / p(t), q(t) * s[0]], a, [0, start], b, OdeMethod.AdaptiveRk45, options);
        if (!run.Complete)
            return new(VariationsDisposition.Unverified, AmpStatus.Formal, null, $"the numerical integration of the Jacobi equation did not reach b: {run.Diagnostic}");

        var band = 1e-6 * Math.Max(1, span);
        var how = $"by the {run.Method} method with tolerance 1e-12, which is numerical evidence and not a proof";
        if (run.Termination == OdeTermination.Event && run.Events.Length > 0)
        {
            var zero = run.Events[^1].Time;
            return b - zero > band
                ? new(VariationsDisposition.Failed, AmpStatus.Numerical, zero, $"the Jacobi solution vanishes at x ≈ {Number(zero)}, a conjugate point inside (a, b), so the curve is not a weak minimum (Jacobi's necessary condition); found {how}")
                : new(VariationsDisposition.Unknown, AmpStatus.Formal, zero, $"the Jacobi solution vanishes at x ≈ {Number(zero)}, within {Number(band)} of b, so whether the first conjugate point is inside the interval or exactly at b could not be decided numerically");
        }
        var scale = run.States.Max(static s => Math.Abs(s[0]));
        var end = run.Final[0];
        if (!(end > band * scale))
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"u(b) ≈ {Number(end)} is too close to zero to decide whether b is a conjugate point");
        return new(VariationsDisposition.Unverified, AmpStatus.Numerical, null, $"the Jacobi solution has no zero in (a, b], with u(b) ≈ {Number(end)}; found {how}", HoldsNumerically: true);
    }

    // ---- Weierstrass ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The excess function E(x, y, y′, w) = L(x, y, w) − L(x, y, y′) − (w − y′) L_y′(x, y, y′). When L_y′y′ depends on x alone, E = ½ L_y′y′ (w − y′)², which is
    /// non-negative for every y and w once P &gt; 0, and the minimum is strong. Otherwise a negative value at an exactly evaluated point of the extremal rules
    /// out a strong minimum, and anything else is left undecided.
    /// </summary>
    private static VariationsCondition Weierstrass(ExpressionNode lagrangian, JetSpace space, Dictionary<string, ExpressionNode> path, ExpressionNode lvv,
        VariationsCondition legendre, ExpressionNode left, ExpressionNode right)
    {
        const string name = "Weierstrass condition";
        var x = space.Independent;
        var y = space.Unknowns[0];
        var slope = JetSpace.Name(y, 1);
        var w = Ex.Sym(Slope);
        var excess = Ex.Sub(Ex.Sub(VariationalAlgebra.Substitute(lagrangian, [slope], [w]), lagrangian),
            Ex.Mul(Ex.Sub(w, JetSpace.Jet(y, 1)), JetSpace.Partial(lagrangian, slope)));

        if (!Ex.Mentions(lvv, y) && !Ex.Mentions(lvv, slope))
        {
            var quadratic = Ex.Mul(Ex.Div(lvv, Ex.Int(2)), Ex.Pow(Ex.Sub(w, JetSpace.Jet(y, 1)), 2));
            if (VariationalAlgebra.DecideZero(Ex.Sub(excess, quadratic)).Value == true)
                return new(name, VariationsDisposition.Proven, legendre.Status,
                    "L_y′y′ depends on x alone, so E = ½ L_y′y′ (w − y′)², which is at least zero for every y and every slope w since P > 0 on the interval; with no conjugate point the minimum is strong");
        }

        var along = space.AlongCurve(excess, path);
        var curveSlope = JetSpace.Compact(VariationalAlgebra.D(path[y], x));
        for (var k = 0; k <= 8; k++)
        {
            var point = JetSpace.Compact(Ex.Add(left, Ex.Mul(Ex.Rat(new Rational(k, 8)), Ex.Sub(right, left))));
            var slopeThere = JetSpace.Compact(VariationalAlgebra.Substitute(curveSlope, [x], [point]));
            foreach (var (numerator, denominator) in Offsets)
            {
                var trial = JetSpace.Compact(Ex.Add(slopeThere, Ex.Rat(new Rational(numerator, denominator))));
                var value = JetSpace.Compact(VariationalAlgebra.Substitute(along, [x, Slope], [point, trial]));
                if (LabEngineBridge.Evaluate(value) is not { } numeric || !double.IsFinite(numeric) || numeric >= -1e-9) continue;
                var (sign, status) = ConstantSign(value);
                if (sign < 0)
                    return new(name, VariationsDisposition.Failed, status,
                        $"along the curve at {x} = {VariationalAlgebra.Text(point)} with slope w = {VariationalAlgebra.Text(trial)}, E = {VariationalAlgebra.Text(value)} < 0, so the Weierstrass necessary condition fails and the curve is not a strong minimum; the weak minimum is not affected");
            }
        }
        return new(name, VariationsDisposition.Unknown, AmpStatus.Formal,
            "whether E(x, y, y′, w) = L(x, y, w) − L(x, y, y′) − (w − y′) L_y′ ≥ 0 near the curve could not be decided; a search along the curve found no negative value, which is not a proof, so only a weak minimum is claimed");
    }

    // ---- helpers ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>The sign of an expression without variables: exact for a rational, otherwise from an interval enclosure, or null when neither decides.</summary>
    internal static (int? Sign, AmpStatus Status) ConstantSign(ExpressionNode value)
    {
        if (Ex.TryRational(value, out var rational)) return (rational.Numerator.Sign, AmpStatus.Exact);
        if (VariationalAlgebra.DecideZero(value).Value == true) return (0, AmpStatus.Exact);
        if (Ex.FreeSymbols(value).Count != 0 || IntervalEnclosure.Of(value, "zz_no_variable", 0, 0) is not { } enclosure) return (null, AmpStatus.Formal);
        if (enclosure.Low > 0) return (1, AmpStatus.Certified);
        if (enclosure.High < 0) return (-1, AmpStatus.Certified);
        return (null, AmpStatus.Formal);
    }

    private static string Number(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
