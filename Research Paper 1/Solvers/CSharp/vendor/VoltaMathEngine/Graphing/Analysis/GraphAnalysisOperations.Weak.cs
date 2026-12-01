using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>
    /// A crease of a piecewise smooth u(x, t): the zero line a·x + b·t + c0 = 0 of an argument w of |w| or sign(w). Across it u is continuous (|w|)
    /// or jumps (sign(w)). Linear is true when w has degree at most one in x and t, so the line and its coefficients are exact.
    /// </summary>
    internal sealed record Crease(ExpressionNode W, bool Jump, bool Linear, double A, double B, double C0);

    /// <summary>
    /// Whether u(x, t) is a weak solution of the transport equation u_t + c u_x = 0, decided exactly where it can be:
    /// <list type="bullet">
    /// <item>away from the creases the classical residual u_t + c u_x, with d|w| = sign(w) dw, must simplify to 0;</item>
    /// <item>across a crease where u is continuous (|w|) nothing more is needed, because u is Lipschitz there and the weak form follows from the
    /// classical one on each side;</item>
    /// <item>across a crease where u jumps (sign(w)) the Rankine–Hugoniot condition for a linear equation says the crease must be a characteristic:
    /// w_t + c w_x = 0 on it, which for a linear w is an exact constant.</item>
    /// </list>
    /// Verdict is "weak" (decided exactly), "not-weak" (a condition fails exactly) or "undecided".
    /// </summary>
    internal static (string Verdict, ExpressionNode Residual, IReadOnlyList<Crease> Creases, IReadOnlyList<string> Reasons) TransportWeak(ExpressionNode u, string x, string t, ExpressionNode c)
    {
        var reasons = new List<string>();
        var residual = Tidy(Ex.Add(PiecewiseDerivative(u, t), Ex.Mul(c, PiecewiseDerivative(u, x))));
        var classical = IsZero(residual);
        var creases = new List<Crease>();
        var jumps = SignOnlyArguments(u).Select(static w => w.CanonicalForm).ToHashSet();
        foreach (var w in SignArguments(u).DistinctBy(static w => w.CanonicalForm))
        {
            var wx = Tidy(D(w, x)); var wt = Tidy(D(w, t));
            Rational a = default, b = default, c0 = default;
            var linear = Ex.TryRational(wx, out a) && Ex.TryRational(wt, out b) && Ex.TryRational(Tidy(Ex.Substitute(Ex.Substitute(w, x, Ex.Int(0)), t, Ex.Int(0))), out c0);
            creases.Add(linear
                ? new(w, jumps.Contains(w.CanonicalForm), true, a.ToDouble(), b.ToDouble(), c0.ToDouble())
                : new(w, jumps.Contains(w.CanonicalForm), false, double.NaN, double.NaN, double.NaN));
        }

        var verdict = classical ? "weak" : "undecided";
        if (!classical)
        {
            if (Ex.TryRational(residual, out var r) && !r.Numerator.IsZero) { verdict = "not-weak"; reasons.Add($"u_t + c u_x = {Show(residual)} away from the creases, not 0"); }
            else if (Witness(residual, creases.Select(static k => k.W).ToList(), x, t) is { } point)
            {
                verdict = "not-weak";
                reasons.Add($"u_t + c u_x = {Show(residual)} away from the creases, which is {Show(point.Value)} at (x, t) = ({Show(point.X)}, {Show(point.T)}), not 0");
            }
            else reasons.Add($"u_t + c u_x = {Show(residual)} away from the creases was not shown to be 0");
        }
        foreach (var crease in creases.Where(static k => k.Jump))
        {
            var speed = Tidy(Ex.Add(D(crease.W, t), Ex.Mul(c, D(crease.W, x))));
            if (IsZero(speed)) continue;
            if (Ex.TryRational(speed, out var s) && !s.Numerator.IsZero)
            {
                verdict = "not-weak";
                reasons.Add($"u jumps across {Show(crease.W)} = 0, which is not a characteristic (w_t + c w_x = {Show(speed)}), so the Rankine–Hugoniot condition fails");
            }
            else if (verdict == "weak") { verdict = "undecided"; reasons.Add($"whether the jump across {Show(crease.W)} = 0 follows the characteristics was not decided"); }
        }
        return (verdict, residual, creases, reasons);
    }

    /// <summary>weakview(u, x, t, c) or weakview(u, x, t, c, vector(xmin, xmax), vector(tmin, tmax)): whether u is a weak solution of u_t + c u_x = 0.</summary>
    private static SymbolicResult TransportView(FunctionExpression call)
    {
        if (call.Arguments.Length is not (4 or 6)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "write weakview(u, x, t, c), with vector(xmin, xmax) and vector(tmin, tmax) after it to draw a window");
        var u = call.Arguments[0];
        var x = Name(call.Arguments[1], "space variable");
        var t = Name(call.Arguments[2], "time variable");
        if (x == t) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the space and time variables must differ");
        var c = call.Arguments[3];
        _ = Number(c, "speed");
        var (verdict, residual, creases, reasons) = TransportWeak(u, x, t, c);
        var notes = new List<string?>
        {
            $"Read as vector(verdict, u_t + c·u_x away from the creases); the verdict is 1 for a weak solution, 0 for not one and undefined when it was not decided.",
            $"Away from the creases u_t + {Show(c)}·u_x = {Show(residual)}.",
        };
        foreach (var crease in creases)
            notes.Add($"Crease {Show(crease.W)} = 0: u {(crease.Jump ? "jumps" : "is continuous but not differentiable")} across it{(crease.Linear ? ", a straight line in the (x, t) plane" : "")}.");
        if (creases.Count == 0) notes.Add("u has no crease, so a weak solution is a classical one.");
        notes.AddRange(reasons.Select(static r => r.EndsWith('.') ? r : r + "."));
        notes.Add(verdict switch
        {
            "weak" => "Weak solution: the classical residual is 0 on each side, u is continuous across each |w| crease, and each jump runs along a characteristic, which is the Rankine–Hugoniot condition for a linear equation.",
            "not-weak" => "Not a weak solution.",
            _ => $"{GraphAnalysisCodes.Undecided}: whether u is a weak solution was not decided.",
        });
        var answer = Ex.Fn("vector", verdict switch { "weak" => Ex.Int(1), "not-weak" => Ex.Int(0), _ => Ex.Sym("undefined") }, residual);
        return Report(TransportWeakName, answer, verdict == "undecided" ? ApproximationStatus.Unverified : ApproximationStatus.Exact, notes);
    }

    /// <summary>A rational point off every crease where the residual evaluates exactly to a nonzero rational, or null when none of the trial points gives one.</summary>
    private static (ExpressionNode X, ExpressionNode T, ExpressionNode Value)? Witness(ExpressionNode residual, IReadOnlyList<ExpressionNode> creases, string x, string t)
    {
        int[] trial = [1, -1, 2, -2, 3, 5, -7, 11];
        foreach (var px in trial)
            foreach (var pt in trial)
            {
                var X = Ex.Rat(new Rational(px, 3)); var T = Ex.Rat(new Rational(pt, 5));
                ExpressionNode At(ExpressionNode node) => Tidy(Ex.Substitute(Ex.Substitute(node, x, X), t, T));
                try
                {
                    if (creases.Any(w => !Ex.TryRational(At(w), out var v) || v.Numerator.IsZero)) continue;
                    var value = At(residual);
                    if (Ex.TryRational(value, out var q) && !q.Numerator.IsZero) return (X, T, value);
                }
                catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { }
            }
        return null;
    }

    /// <summary>
    /// The classical derivative of u on each piece, away from the zeros of the arguments of sign: there each sign(w) is locally constant, so it is
    /// held fixed while differentiating. |w| is differentiated by the engine as sign(w)·w′, which is the same piecewise derivative.
    /// </summary>
    internal static ExpressionNode PiecewiseDerivative(ExpressionNode u, string x)
    {
        var signs = SignOnlyArguments(u).DistinctBy(static w => w.CanonicalForm).ToList();
        if (signs.Count == 0) return D(u, x);
        var names = signs.Select((w, i) => (w, Name: $"pwsign{i}")).ToList();
        ExpressionNode Hide(ExpressionNode node)
        {
            if (node is FunctionExpression { Name: "sign", Arguments.Length: 1 } call && names.FirstOrDefault(n => n.w.CanonicalForm == call.Arguments[0].CanonicalForm) is { Name: { } name }) return Ex.Sym(name);
            return node.Children.IsDefaultOrEmpty ? node : SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Hide)]);
        }
        var derivative = D(Hide(u), x);
        foreach (var (w, name) in names) derivative = Ex.Substitute(derivative, name, Ex.Fn("sign", w));
        return Tidy(derivative);
    }

    private static bool IsZero(ExpressionNode node) => Ex.TryRational(node, out var r) && r.Numerator.IsZero || Ex.TryRational(Normal(node), out var n) && n.Numerator.IsZero;

    /// <summary>The arguments u of every sign(u) in the expression (the arguments where the expression may jump).</summary>
    private static IEnumerable<ExpressionNode> SignOnlyArguments(ExpressionNode node)
    {
        if (node is FunctionExpression { Name: "sign", Arguments.Length: 1 } call) yield return call.Arguments[0];
        if (node.Children.IsDefaultOrEmpty) yield break;
        foreach (var child in node.Children)
            foreach (var u in SignOnlyArguments(child)) yield return u;
    }

    /// <summary>
    /// The weak identity ∫ u φ′ dx = −∫ u′ φ dx for the bump φ(x) = (1 − ((x − c)/ρ)²)³ on (c − ρ, c + ρ), integrated by 64-point Gauss–Legendre on each
    /// side of c separately so that a crease at c does not spoil the quadrature. Returns the residual relative to ∫ |u φ′|.
    /// </summary>
    internal static double WeakResidual1D(Func<double, double> u, Func<double, double> du, double c, double rho)
    {
        double residual = 0, scale = 0;
        foreach (var (lo, hi) in new[] { (c - rho, c), (c, c + rho) })
            for (var i = 0; i < GaussNodes.Length; i++)
            {
                var s = (lo + hi) / 2 + (hi - lo) / 2 * GaussNodes[i];
                var w = (hi - lo) / 2 * GaussWeights[i];
                var z = (s - c) / rho;
                var phi = Math.Pow(1 - z * z, 3);
                var dphi = -6 * z * (1 - z * z) * (1 - z * z) / rho;
                residual += w * (u(s) * dphi + du(s) * phi);
                scale += w * Math.Abs(u(s) * dphi);
            }
        return Math.Abs(residual) / Math.Max(scale, 1e-300);
    }

    /// <summary>
    /// The weak identity ∫∫ u (φ_t + c φ_x) = 0 for the bump φ = (1 − r²/ρ²)³ around (x0, t0), integrated on a 2N×2N midpoint grid of the square
    /// around the disc, relative to ∫∫ |u (φ_t + c φ_x)|. A crease through the disc limits the accuracy to second order in the spacing, which is why
    /// this check is evidence only.
    /// </summary>
    internal static double WeakResidualTransport(Func<double, double, double> u, double c, double x0, double t0, double rho, int n)
    {
        double residual = 0, scale = 0;
        var h = rho / n;
        for (var i = -n; i < n; i++)
            for (var j = -n; j < n; j++)
            {
                double dx = (i + 0.5) * h, dt = (j + 0.5) * h;
                var q = (dx * dx + dt * dt) / (rho * rho);
                if (q >= 1) continue;
                var common = -6 * (1 - q) * (1 - q) / (rho * rho);
                var value = u(x0 + dx, t0 + dt) * (common * dt + c * common * dx);
                residual += value * h * h;
                scale += Math.Abs(value) * h * h;
            }
        return Math.Abs(residual) / Math.Max(scale, 1e-300);
    }

    private static readonly double[] GaussNodes = BuildGauss().Nodes;
    private static readonly double[] GaussWeights = BuildGauss().Weights;

    private static (double[] Nodes, double[] Weights) BuildGauss()
    {
        const int n = 64;
        var nodes = new double[n]; var weights = new double[n];
        for (var i = 0; i < n; i++)
        {
            var z = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
            for (var k = 0; k < 100; k++)
            {
                double p0 = 1, p1 = z;
                for (var m = 2; m <= n; m++) { var p2 = ((2 * m - 1) * z * p1 - (m - 1) * p0) / m; p0 = p1; p1 = p2; }
                var dp = n * (z * p1 - p0) / (z * z - 1);
                var step = p1 / dp;
                z -= step;
                if (Math.Abs(step) < 1e-15) break;
            }
            double q0 = 1, q1 = z;
            for (var m = 2; m <= n; m++) { var q2 = ((2 * m - 1) * z * q1 - (m - 1) * q0) / m; q0 = q1; q1 = q2; }
            var derivative = n * (z * q1 - q0) / (z * z - 1);
            nodes[i] = z;
            weights[i] = 2 / ((1 - z * z) * derivative * derivative);
        }
        return (nodes, weights);
    }
}
