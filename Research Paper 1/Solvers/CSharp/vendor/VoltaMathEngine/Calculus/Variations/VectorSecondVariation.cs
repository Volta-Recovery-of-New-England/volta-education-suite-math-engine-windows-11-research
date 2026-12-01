using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Lab;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// The second variation of ∫ L(x, y, y′) dx for several unknown functions y = (y₁, …, yₙ) along an extremal with fixed endpoints:
/// δ²J = ∫ (η′ᵀ P η′ + 2 η′ᵀ C η + ηᵀ R η) dx with P = L_y′y′, C_ij = L_(yᵢ′ yⱼ) and R = L_yy along the curve.
/// The Legendre condition asks whether the matrix P is positive definite on [a, b]. The Jacobi condition asks whether the matrix solution U of the
/// accessory equation (P U′ + C U)′ = Cᵀ U′ + R U with U(a) = 0, U′(a) = I becomes singular again in (a, b]. The Weierstrass excess function separates a
/// weak minimum from a strong one.
/// </summary>
internal static class VectorSecondVariation
{
    /// <summary>The largest number of unknown functions; the leading minors of P are expanded symbolically.</summary>
    internal const int MaximumUnknowns = 4;

    private const int Samples = 1024;
    private const int Modes = 8;
    private const int Panels = 256;
    private const double DipRatio = 1e-3;
    private const double GramMargin = 1e-8;
    private const string Slope = "zz_excess_slope_";
    private static readonly double[] GaussNodes = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526];
    private static readonly double[] GaussWeights = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538];

    internal static SecondVariationAnalysis Analyze(ExpressionNode lagrangian, JetSpace space, IReadOnlyList<ExpressionNode> curves, ExpressionNode left, ExpressionNode right)
    {
        var n = space.Unknowns.Count;
        if (n > MaximumUnknowns)
            throw new VariationsStop(VariationsDisposition.ResourceLimited, $"the second variation is tested for at most {MaximumUnknowns} unknown functions; {n} were given");
        var order = space.Order(lagrangian);
        if (order == 0) throw new VariationsStop(VariationsDisposition.Refused, "the Lagrangian has no derivative of the unknowns, so there is no second variation in the slopes");
        if (order > 1) throw new VariationsStop(VariationsDisposition.Refused, "the second-variation conditions here are for Lagrangians with first derivatives only");

        var x = space.Independent;
        foreach (var curve in curves)
            if (Ex.FreeSymbols(curve).FirstOrDefault(s => space.IsJet(s, out _, out _)) is { } jet)
                throw new VariationsStop(VariationsDisposition.Refused, $"each curve must be a function of {x}; one mentions {jet}");
        if (LabEngineBridge.Evaluate(left) is not { } a || LabEngineBridge.Evaluate(right) is not { } b || !double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            throw new VariationsStop(VariationsDisposition.Refused, "give the endpoints as numbers a < b");

        var path = new Dictionary<string, ExpressionNode>();
        for (var i = 0; i < n; i++) path[space.Unknowns[i]] = curves[i];
        var conditions = new List<VariationsCondition>();
        var undecidedEuler = new List<string>();
        foreach (var y in space.Unknowns)
        {
            var euler = JetSpace.Compact(space.AlongCurve(space.Euler(lagrangian, y), path));
            switch (VariationalAlgebra.DecideZero(euler).Value)
            {
                case false:
                    throw new VariationsStop(VariationsDisposition.Refused,
                        $"the curve is not an extremal: along it the Euler–Lagrange expression for {y} is {VariationalAlgebra.Text(euler)}, not zero, and the second variation is studied along an extremal");
                case null:
                    undecidedEuler.Add($"{y}: {VariationalAlgebra.Text(euler)}");
                    break;
            }
        }
        if (undecidedEuler.Count > 0)
        {
            conditions.Add(new("extremal", VariationsDisposition.Unknown, AmpStatus.Formal, $"whether the Euler–Lagrange expressions vanish along the curve could not be decided ({string.Join("; ", undecidedEuler)})"));
            return Undecided(conditions, "whether the curve is an extremal could not be decided", []);
        }
        conditions.Add(VariationsCondition.Exact("extremal", "every Euler–Lagrange expression vanishes along the curve"));

        var slopes = space.Unknowns.Select(static y => JetSpace.Name(y, 1)).ToArray();
        var lvv = new ExpressionNode[n, n];
        var p = new ExpressionNode[n, n];
        var c = new ExpressionNode[n, n];
        var r = new ExpressionNode[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                lvv[i, j] = JetSpace.Partial(JetSpace.Partial(lagrangian, slopes[i]), slopes[j]);
                p[i, j] = JetSpace.Compact(space.AlongCurve(lvv[i, j], path));
                c[i, j] = JetSpace.Compact(space.AlongCurve(JetSpace.Partial(JetSpace.Partial(lagrangian, space.Unknowns[j]), slopes[i]), path));
                r[i, j] = JetSpace.Compact(space.AlongCurve(JetSpace.Partial(JetSpace.Partial(lagrangian, space.Unknowns[i]), space.Unknowns[j]), path));
            }
        var notes = new List<string>
        {
            $"Along the curve P = L_y′y′ = {MatrixText(p)}, C = (L_(yᵢ′ yⱼ)) = {MatrixText(c)} and R = L_yy = {MatrixText(r)}; the second variation is ∫(η′ᵀPη′ + 2η′ᵀCη + ηᵀRη) dx.",
            "The Jacobi condition integrates the accessory system U′ = P⁻¹(W − CU), W′ = CᵀU′ + RU with U(a) = 0 and W(a) = P(a), and watches det U; a conjugate point is where det U vanishes again.",
            "The endpoints are fixed. For free endpoints, first apply the natural boundary or transversality conditions with naturalbc.",
            "A weak minimum is compared with curves close in value and slope; a strong minimum with curves close in value only.",
        };

        var minors = LeadingMinors(p);
        var legendre = Legendre(p, minors, x, left, right, a, b);
        conditions.Add(legendre);
        if (legendre.Disposition == VariationsDisposition.Failed)
            return new(SecondVariation.NotMinimum, VariationsDisposition.Proven, AmpStatusRules.Weakest(AmpStatus.Exact, legendre.Status), conditions, "", notes);
        if (!legendre.IsProven)
            return Undecided(conditions, "whether P = L_y′y′ is positive definite on the interval could not be decided, so the Jacobi condition was not tested", notes);

        var jacobi = Jacobi(p, c, r, x, a, b);
        conditions.Add(new("Jacobi condition", jacobi.Disposition, jacobi.Status, jacobi.Detail));
        var status = AmpStatusRules.Weakest(AmpStatus.Exact, legendre.Status, jacobi.Status);
        if (jacobi.Disposition == VariationsDisposition.Failed) return new(SecondVariation.NotMinimum, VariationsDisposition.Proven, status, conditions, "", notes);
        if (jacobi.Disposition != VariationsDisposition.Proven && !jacobi.HoldsNumerically)
            return new("none", jacobi.Disposition, AmpStatus.Formal, conditions, jacobi.Detail, notes);

        var weierstrass = Weierstrass(lagrangian, space, lvv, legendre);
        conditions.Add(weierstrass);
        if (jacobi.HoldsNumerically) return SecondVariation.NumericalVerdict(weierstrass.IsProven, conditions, notes);
        return weierstrass.IsProven
            ? new(SecondVariation.StrongMinimum, VariationsDisposition.Proven, AmpStatusRules.Weakest(status, weierstrass.Status), conditions, "", notes)
            : new(SecondVariation.WeakMinimum, VariationsDisposition.Proven, status, conditions, "", notes);
    }

    private static SecondVariationAnalysis Undecided(List<VariationsCondition> conditions, string detail, List<string> notes) =>
        new("none", VariationsDisposition.Unknown, AmpStatus.Formal, conditions, detail, notes);

    // ---- Legendre ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The strengthened Legendre condition: P positive definite on [a, b]. A constant rational P is classified by its exact inertia. Otherwise P is sampled
    /// at 17 points, and a negative eigenvalue found numerically is turned into a witness: a rational vector v with vᵀP(x)v &lt; 0 decided exactly or by an
    /// interval enclosure. Positive definiteness is proven by Sylvester's criterion, with every leading minor enclosed above zero on a subdivision.
    /// </summary>
    private static VariationsCondition Legendre(ExpressionNode[,] p, IReadOnlyList<ExpressionNode> minors, string x, ExpressionNode left, ExpressionNode right, double a, double b)
    {
        const string name = "Legendre condition";
        var n = p.GetLength(0);
        var shown = MatrixText(p);
        var entries = Entries(p).ToList();
        if (entries.SelectMany(Ex.FreeSymbols).FirstOrDefault(s => s != x) is { } other)
            return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"P = {shown} depends on {other}, whose value is not known");

        if (entries.All(e => !Ex.Mentions(e, x) && Ex.TryRational(e, out _)))
        {
            var rows = new Rational[n][];
            for (var i = 0; i < n; i++)
            {
                rows[i] = new Rational[n];
                for (var j = 0; j < n; j++) { Ex.TryRational(p[i, j], out var value); rows[i][j] = value; }
            }
            var inertia = QuadraticForms.Diagonalize(ExactMatrix.FromRows(rows))!.Inertia;
            if (inertia.Negative > 0)
                return new(name, VariationsDisposition.Failed, AmpStatus.Exact,
                    $"P = {shown} is constant with inertia {inertia} (positive, negative, zero), so it has a negative direction; the Legendre necessary condition P ≥ 0 fails and the curve is not a weak minimum (for a maximum, apply the test to −L)");
            if (inertia.Zero > 0)
                return new(name, VariationsDisposition.Unknown, AmpStatus.Exact,
                    $"P = {shown} is constant with inertia {inertia} (positive, negative, zero): positive semidefinite but singular, so the necessary condition holds and the strengthened condition fails; these conditions do not decide whether the curve is a minimum");
            return VariationsCondition.Exact(name, $"P = {shown} is constant with inertia {inertia} (positive, negative, zero), so it is positive definite, the strengthened Legendre condition");
        }

        var compiled = new Func<double, double>[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if (!DoubleFunction.TryCompile(p[i, j], x, out compiled[i, j], out var why))
                    return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"P could not be evaluated numerically ({why})");

        for (var k = 0; k <= 16; k++)
        {
            var at = a + k * (b - a) / 16;
            var values = new double[n][];
            for (var i = 0; i < n; i++) values[i] = Enumerable.Range(0, n).Select(j => compiled[i, j](at)).ToArray();
            if (values.SelectMany(static row => row).Any(static v => !double.IsFinite(v))) continue;
            var symmetric = DenseMatrix.FromRows([.. values.Select((row, i) => row.Select((v, j) => 0.5 * (v + values[j][i])).ToArray())]);
            if (DenseSpectral.SymmetricEigenSystem(symmetric).Value is not { } eigen || eigen.Values[0] >= -1e-12 * Math.Max(1, Math.Abs(eigen.Values[^1]))) continue;
            var v = Enumerable.Range(0, n).Select(i => new Rational(new BigInteger(Math.Round(eigen.Vectors[i, 0] * 1e6)), 1_000_000)).ToArray();
            var point = JetSpace.Compact(Ex.Add(left, Ex.Mul(Ex.Rat(new Rational(k, 16)), Ex.Sub(right, left))));
            ExpressionNode form = Ex.Int(0);
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    if (v[i] != Rational.Zero && v[j] != Rational.Zero)
                        form = Ex.Add(form, Ex.Mul(Ex.Rat(v[i] * v[j]), VariationalAlgebra.Substitute(p[i, j], [x], [point])));
            form = JetSpace.Compact(form);
            var (sign, status) = SecondVariation.ConstantSign(form);
            if (sign < 0)
                return new(name, VariationsDisposition.Failed, status,
                    $"at {x} = {VariationalAlgebra.Text(point)} the vector v = ({string.Join(", ", v.Select(static q => q.ToString()))}) gives vᵀPv = {VariationalAlgebra.Text(form)} < 0, so P is not positive semidefinite there; the Legendre necessary condition fails and the curve is not a weak minimum (for a maximum, apply the test to −L)");
        }

        for (var k = 0; k < minors.Count; k++)
        {
            var (positive, _, _) = SecondVariation.PositiveOn(minors[k], x, a, b);
            if (positive != true)
                return new(name, VariationsDisposition.Unknown, AmpStatus.Formal,
                    $"interval enclosures of the leading minor Δ{k + 1} = {VariationalAlgebra.Text(minors[k])} of P on [{Number(a)}, {Number(b)}] did not exclude zero or a negative value, and sampling found no negative direction");
        }
        return new(name, VariationsDisposition.Proven, AmpStatus.Certified,
            $"every leading minor of P = {shown} is above zero on [{Number(a)}, {Number(b)}] by interval enclosures on a subdivision, so P is positive definite by Sylvester's criterion, the strengthened Legendre condition");
    }

    /// <summary>The leading principal minors Δ₁, …, Δₙ of a symbolic matrix, by cofactor expansion.</summary>
    internal static IReadOnlyList<ExpressionNode> LeadingMinors(ExpressionNode[,] m)
    {
        var result = new List<ExpressionNode>();
        for (var k = 1; k <= m.GetLength(0); k++) result.Add(JetSpace.Compact(Determinant(m, [.. Enumerable.Range(0, k)], [.. Enumerable.Range(0, k)])));
        return result;
    }

    private static ExpressionNode Determinant(ExpressionNode[,] m, int[] rows, int[] columns)
    {
        if (rows.Length == 1) return m[rows[0], columns[0]];
        ExpressionNode sum = Ex.Int(0);
        for (var j = 0; j < columns.Length; j++)
        {
            var minor = Determinant(m, rows[1..], [.. columns.Where((_, index) => index != j)]);
            var term = Ex.Mul(m[rows[0], columns[j]], minor);
            sum = j % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
        }
        return sum;
    }

    // ---- Jacobi -----------------------------------------------------------------------------------------------------------------------------

    private static JacobiOutcome Jacobi(ExpressionNode[,] p, ExpressionNode[,] c, ExpressionNode[,] r, string x, double a, double b)
    {
        var n = p.GetLength(0);
        var all = new[] { (p, "P"), (c, "C"), (r, "R") };
        var functions = new Func<double, double>[3][,];
        for (var m = 0; m < 3; m++)
        {
            var (matrix, label) = all[m];
            functions[m] = new Func<double, double>[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    if (Ex.FreeSymbols(matrix[i, j]).FirstOrDefault(s => s != x) is { } other)
                        return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"{label} depends on {other}, which has no value, so the accessory equation could not be solved numerically");
                    if (!DoubleFunction.TryCompile(matrix[i, j], x, out functions[m][i, j], out var why))
                        return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"{label} could not be evaluated numerically ({why})");
                }
        }
        Func<double, double[,]> Evaluate(Func<double, double>[,] f) => t =>
        {
            var value = new double[n, n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) value[i, j] = f[i, j](t);
            return value;
        };
        return MatrixJacobi(Evaluate(functions[0]), Evaluate(functions[1]), Evaluate(functions[2]), n, a, b);
    }

    /// <summary>
    /// The matrix Jacobi test, numerically. The accessory system is integrated from a to b and g(x) = det U / (‖U‖²_F + ‖W/p₀‖²_F)^(n/2) is sampled, where
    /// p₀ scales W to the size of P(a); g starts at zero, rises, and vanishes again exactly at a conjugate point. A sign change of g, or a negative direction
    /// of the second variation found by a Rayleigh–Ritz test on sine modes, rules out a minimum. A dip of g near zero without a sign change, a zero near b,
    /// or g(b) near zero is left undecided. Every verdict is numerical evidence, not a proof, so no zero in (a, b] is Unverified rather than Proven.
    /// </summary>
    internal static JacobiOutcome MatrixJacobi(Func<double, double[,]> p, Func<double, double[,]> c, Func<double, double[,]> r, int n, double a, double b)
    {
        var span = b - a;
        var p0 = p(a);
        var scale = Math.Sqrt(Enumerable.Range(0, n * n).Sum(k => p0[k / n, k % n] * p0[k / n, k % n]) / n);
        if (!double.IsFinite(scale) || scale <= 0)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, "P could not be evaluated as a nonzero matrix at a");

        var size = n * n;
        double[] Rhs(double t, double[] s)
        {
            var pt = p(t);
            var ct = c(t);
            var rt = r(t);
            var right = new double[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    var sum = s[size + i * n + j];
                    for (var k = 0; k < n; k++) sum -= ct[i, k] * s[k * n + j];
                    right[i, j] = sum;
                }
            var du = Solve(pt, right, n);
            var result = new double[2 * size];
            if (du is null) { Array.Fill(result, double.NaN); return result; }
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    result[i * n + j] = du[i, j];
                    var sum = 0.0;
                    for (var k = 0; k < n; k++) sum += ct[k, i] * du[k, j] + rt[i, k] * s[k * n + j];
                    result[size + i * n + j] = sum;
                }
            return result;
        }

        var start = new double[2 * size];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) start[size + i * n + j] = p0[i, j];
        var options = new OdeOptions(new NumericalTolerance(1e-12, 1e-12), Step: span / 200, MaximumSteps: 400_000);
        var run = OdeSolver.Solve(Rhs, a, start, b, OdeMethod.AdaptiveRk45, options);
        if (!run.Complete || run.Termination != OdeTermination.ReachedEnd)
            return new(VariationsDisposition.Unverified, AmpStatus.Formal, null, $"the numerical integration of the accessory equation did not reach b: {run.Diagnostic}");

        double G(double t)
        {
            if (!run.TryEvaluate(t, out var s)) return double.NaN;
            var u = new double[n, n];
            var norm = 0.0;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    u[i, j] = s[i * n + j];
                    var w = s[size + i * n + j] / scale;
                    norm += u[i, j] * u[i, j] + w * w;
                }
            return Det(u, n) / Math.Pow(norm, n / 2.0);
        }

        var xs = new double[Samples + 1];
        var gs = new double[Samples + 1];
        for (var k = 0; k <= Samples; k++) { xs[k] = k == Samples ? b : a + k * span / Samples; gs[k] = G(xs[k]); }
        if (gs.Any(static v => !double.IsFinite(v)))
            return new(VariationsDisposition.Unverified, AmpStatus.Formal, null, "det U could not be evaluated along the numerical solution");

        var band = Math.Max(1e-6 * Math.Max(1, span), 2.0 * span / Samples);
        var how = $"by the {run.Method} method with tolerance 1e-12, which is numerical evidence and not a proof";
        double? crossing = null, dip = null, nearEnd = null;
        var peak = 0.0;
        for (var k = 1; k <= Samples; k++)
        {
            if (gs[k] < -1e-9 * peak && peak > 0)
            {
                var zero = Bisect(G, xs[k - 1], xs[k]);
                if (b - zero > band) crossing = zero; else nearEnd = zero;
                break;
            }
            if (k < Samples && peak > 0 && gs[k] <= gs[k - 1] && gs[k] <= gs[k + 1] && gs[k] < DipRatio * peak && b - xs[k] > band)
                dip ??= GoldenMinimum(G, xs[k - 1], xs[k + 1]);
            peak = Math.Max(peak, gs[k]);
        }

        var ritz = Ritz(p, c, r, n, a, b);
        var ritzNote = ritz is { } q
            ? q.Lowest < -GramMargin * Math.Max(1, q.Largest)
                ? $"; independently, a combination of the first {Modes} sine modes sin(kπ(x − a)/(b − a)) in each component makes the second variation negative, with Rayleigh quotient ≈ {Number(q.Lowest)}"
                : $"; independently, the second variation restricted to the first {Modes} sine modes in each component has no negative direction (lowest Rayleigh quotient ≈ {Number(q.Lowest)})"
            : "";
        var negative = ritz is { } neg && neg.Lowest < -GramMargin * Math.Max(1, neg.Largest);

        if (crossing is { } at)
            return new(VariationsDisposition.Failed, AmpStatus.Numerical, at,
                $"the determinant det U changes sign at x ≈ {Number(at)}, a conjugate point inside (a, b), so the curve is not a weak minimum (Jacobi's necessary condition){ritzNote}; found {how}");
        if (negative)
            return new(VariationsDisposition.Failed, AmpStatus.Numerical, dip,
                $"the second variation takes a negative value{(dip is { } d ? $" (det U dips to zero near x ≈ {Number(d)}, a conjugate point of even multiplicity)" : "")}, so the curve is not a weak minimum{ritzNote}; found {how}");
        if (dip is { } low)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, low,
                $"the determinant det U nearly vanishes near x ≈ {Number(low)} without changing sign, which may be a conjugate point of even multiplicity, and no negative direction of the second variation was found{ritzNote}; whether there is a conjugate point could not be decided numerically");
        if (nearEnd is { } end)
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, end,
                $"the determinant det U vanishes at x ≈ {Number(end)}, within {Number(band)} of b, so whether the first conjugate point is inside the interval or exactly at b could not be decided numerically");
        if (!(gs[^1] > DipRatio * peak))
            return new(VariationsDisposition.Unknown, AmpStatus.Formal, null, $"the determinant det U at b is too close to zero to decide whether b is a conjugate point");
        return new(VariationsDisposition.Unverified, AmpStatus.Numerical, null, $"the determinant det U has no zero in (a, b]{ritzNote}; found {how}", HoldsNumerically: true);
    }

    private static double GoldenMinimum(Func<double, double> g, double lo, double hi)
    {
        var ratio = (Math.Sqrt(5) - 1) / 2;
        for (var i = 0; i < 60; i++)
        {
            var left = hi - ratio * (hi - lo);
            var right = lo + ratio * (hi - lo);
            if (g(left) <= g(right)) hi = right; else lo = left;
        }
        return 0.5 * (lo + hi);
    }

    private static double Bisect(Func<double, double> g, double lo, double hi)
    {
        var glo = g(lo);
        for (var i = 0; i < 60; i++)
        {
            var mid = 0.5 * (lo + hi);
            var gm = g(mid);
            if (Math.Sign(gm) == Math.Sign(glo)) { lo = mid; glo = gm; } else hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    /// <summary>
    /// A Rayleigh–Ritz test of the second variation on the basis sin(kπ(x − a)/(b − a)) eᵢ, k = 1, …, 8: the lowest and largest eigenvalues of the Gram matrix
    /// of the quadratic form divided by the L² mass (b − a)/2, by four-point Gauss–Legendre quadrature on 256 panels.
    /// </summary>
    private static (double Lowest, double Largest)? Ritz(Func<double, double[,]> p, Func<double, double[,]> c, Func<double, double[,]> r, int n, double a, double b)
    {
        var length = b - a;
        var size = n * Modes;
        var gram = new double[size, size];
        var width = length / Panels;
        for (var panel = 0; panel < Panels; panel++)
            for (var g = 0; g < GaussNodes.Length; g++)
            {
                var t = a + width * (panel + 0.5 + 0.5 * GaussNodes[g]);
                var weight = 0.5 * width * GaussWeights[g];
                var (pt, ct, rt) = (p(t), c(t), r(t));
                var phi = new double[Modes];
                var dphi = new double[Modes];
                for (var k = 0; k < Modes; k++)
                {
                    var omega = (k + 1) * Math.PI / length;
                    phi[k] = Math.Sin(omega * (t - a));
                    dphi[k] = omega * Math.Cos(omega * (t - a));
                }
                for (var i = 0; i < n; i++)
                    for (var k = 0; k < Modes; k++)
                        for (var j = 0; j < n; j++)
                            for (var m = 0; m < Modes; m++)
                                gram[i * Modes + k, j * Modes + m] += weight * (dphi[k] * dphi[m] * pt[i, j] + dphi[k] * phi[m] * ct[i, j] + phi[k] * dphi[m] * ct[j, i] + phi[k] * phi[m] * rt[i, j]);
            }
        var rows = new double[size][];
        for (var i = 0; i < size; i++) rows[i] = Enumerable.Range(0, size).Select(j => (gram[i, j] + gram[j, i]) / length).ToArray();
        if (rows.SelectMany(static row => row).Any(static v => !double.IsFinite(v))) return null;
        return DenseSpectral.SymmetricEigenSystem(DenseMatrix.FromRows(rows)).Value is { } eigen ? (eigen.Values[0], eigen.Values[^1]) : null;
    }

    /// <summary>X with P X = B by Gaussian elimination with partial pivoting, or null when P is numerically singular.</summary>
    private static double[,]? Solve(double[,] p, double[,] rhs, int n)
    {
        var m = (double[,])p.Clone();
        var x = (double[,])rhs.Clone();
        var norm = 0.0;
        foreach (var v in m) norm = Math.Max(norm, Math.Abs(v));
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var row = col + 1; row < n; row++) if (Math.Abs(m[row, col]) > Math.Abs(m[pivot, col])) pivot = row;
            if (!(Math.Abs(m[pivot, col]) > 1e-14 * norm)) return null;
            if (pivot != col)
                for (var k = 0; k < n; k++) { (m[col, k], m[pivot, k]) = (m[pivot, k], m[col, k]); (x[col, k], x[pivot, k]) = (x[pivot, k], x[col, k]); }
            for (var row = col + 1; row < n; row++)
            {
                var f = m[row, col] / m[col, col];
                for (var k = col; k < n; k++) m[row, k] -= f * m[col, k];
                for (var k = 0; k < n; k++) x[row, k] -= f * x[col, k];
            }
        }
        for (var col = n - 1; col >= 0; col--)
            for (var k = 0; k < n; k++)
            {
                var sum = x[col, k];
                for (var j = col + 1; j < n; j++) sum -= m[col, j] * x[j, k];
                x[col, k] = sum / m[col, col];
            }
        return x;
    }

    private static double Det(double[,] u, int n)
    {
        var m = (double[,])u.Clone();
        var det = 1.0;
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var row = col + 1; row < n; row++) if (Math.Abs(m[row, col]) > Math.Abs(m[pivot, col])) pivot = row;
            if (m[pivot, col] == 0) return 0;
            if (pivot != col) { det = -det; for (var k = 0; k < n; k++) (m[col, k], m[pivot, k]) = (m[pivot, k], m[col, k]); }
            det *= m[col, col];
            for (var row = col + 1; row < n; row++)
            {
                var f = m[row, col] / m[col, col];
                for (var k = col; k < n; k++) m[row, k] -= f * m[col, k];
            }
        }
        return det;
    }

    // ---- Weierstrass ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// E(x, y, y′, w) = L(x, y, w) − L(x, y, y′) − (w − y′)ᵀ L_y′. When L_y′y′ depends on x alone and E = ½ (w − y′)ᵀ L_y′y′ (w − y′) identically, E ≥ 0 for every
    /// y and w once P is positive definite, and the minimum is strong. Anything else is left undecided and only a weak minimum is claimed.
    /// </summary>
    private static VariationsCondition Weierstrass(ExpressionNode lagrangian, JetSpace space, ExpressionNode[,] lvv, VariationsCondition legendre)
    {
        const string name = "Weierstrass condition";
        var n = space.Unknowns.Count;
        var slopes = space.Unknowns.Select(static y => JetSpace.Name(y, 1)).ToArray();
        var trial = Enumerable.Range(0, n).Select(i => Slope + i.ToString(CultureInfo.InvariantCulture)).ToArray();
        var excess = Ex.Sub(VariationalAlgebra.Substitute(lagrangian, slopes, [.. trial.Select(Ex.Sym)]), lagrangian);
        for (var i = 0; i < n; i++)
            excess = Ex.Sub(excess, Ex.Mul(Ex.Sub(Ex.Sym(trial[i]), JetSpace.Jet(space.Unknowns[i], 1)), JetSpace.Partial(lagrangian, slopes[i])));

        var jets = space.Unknowns.Concat(slopes).ToHashSet(StringComparer.Ordinal);
        if (Entries(lvv).All(e => !Ex.FreeSymbols(e).Any(jets.Contains)))
        {
            ExpressionNode quadratic = Ex.Int(0);
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    quadratic = Ex.Add(quadratic, Ex.Mul(Ex.Mul(lvv[i, j], Ex.Sub(Ex.Sym(trial[i]), JetSpace.Jet(space.Unknowns[i], 1))), Ex.Sub(Ex.Sym(trial[j]), JetSpace.Jet(space.Unknowns[j], 1))));
            if (VariationalAlgebra.DecideZero(Ex.Sub(excess, Ex.Div(quadratic, Ex.Int(2)))).Value == true)
                return new(name, VariationsDisposition.Proven, legendre.Status,
                    "L_y′y′ depends on x alone, so E = ½ (w − y′)ᵀ L_y′y′ (w − y′), which is at least zero for every y and every slope vector w since P is positive definite on the interval; with no conjugate point the minimum is strong");
        }
        return new(name, VariationsDisposition.Unknown, AmpStatus.Formal,
            "whether E(x, y, y′, w) = L(x, y, w) − L(x, y, y′) − (w − y′)ᵀ L_y′ ≥ 0 near the curve could not be decided, so only a weak minimum is claimed");
    }

    // ---- helpers ----------------------------------------------------------------------------------------------------------------------------

    private static IEnumerable<ExpressionNode> Entries(ExpressionNode[,] m)
    {
        foreach (var e in m) yield return e;
    }

    private static string MatrixText(ExpressionNode[,] m)
    {
        var n = m.GetLength(0);
        return "[" + string.Join(", ", Enumerable.Range(0, n).Select(i => "[" + string.Join(", ", Enumerable.Range(0, n).Select(j => VariationalAlgebra.Text(m[i, j]))) + "]")) + "]";
    }

    private static string Number(double value) => value.ToString("G10", CultureInfo.InvariantCulture);
}
