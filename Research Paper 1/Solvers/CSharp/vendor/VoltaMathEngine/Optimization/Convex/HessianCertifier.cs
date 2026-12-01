using System.Collections.Immutable;
using System.Globalization;
using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using AmpStatus = VoltaMathEngine.Calculus.Amp.AmpStatus;
using AmpStatusRules = VoltaMathEngine.Calculus.Amp.AmpStatusRules;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>One conclusion of a convexity analysis: proven, failed with a witness, or undecided, with the status of the weakest step behind it.</summary>
internal sealed record ConvexFinding(VariationsDisposition Disposition, AmpStatus Status, string Detail)
{
    internal static ConvexFinding Unknown(string detail) => new(VariationsDisposition.Unknown, AmpStatus.Formal, detail);
    internal static ConvexFinding Holds(AmpStatus status, string detail) => new(VariationsDisposition.Proven, status, detail);
    internal static ConvexFinding Fails(AmpStatus status, string detail) => new(VariationsDisposition.Failed, status, detail);
    internal bool IsProven => Disposition == VariationsDisposition.Proven;
    internal bool IsFailed => Disposition == VariationsDisposition.Failed;
}

/// <summary>
/// One checkable claim about the Hessian H. Kinds: <c>minor</c>, a principal minor on <see cref="Rows"/> is nonnegative (or positive when
/// <see cref="Strict"/>) on the domain; <c>inertia</c>, a constant H with PᵀHP = diag(D); <c>negative-minor</c>, a principal minor is negative (or not
/// positive) at <see cref="Point"/>; <c>direction</c>, vᵀH v &lt; 0 at <see cref="Point"/> for v = <see cref="Values"/>; <c>lower-bound</c>, f″ − m ≥ 0 on the
/// domain for m = <see cref="Bound"/>; <c>gershgorin</c>, every Gershgorin disc of H on the closed box lies right of m; <c>vanishing-limit</c>, f″ → 0 at
/// an infinite end of sign <see cref="Values"/>[0]; <c>isolated-zeros</c>, f″ is a rational function that is not identically zero.
/// </summary>
internal sealed record HessianClaim(string Kind, ImmutableArray<int> Rows, bool Strict, string Method, AmpStatus Status, ExpressionNode Expression,
    ImmutableDictionary<string, Rational>? Point = null, ExactMatrix? P = null, ImmutableArray<Rational> Values = default, Rational? Bound = null);

/// <summary>The Hessian route's findings, the Hessian entries in row-major order, and the claims they rest on.</summary>
internal sealed record HessianAnalysis(ConvexFinding Convex, ConvexFinding Strict, ConvexFinding Strong, Rational? M, ImmutableDictionary<string, Rational>? Witness,
    ImmutableArray<string> Variables, ImmutableArray<ExpressionNode> Entries, ImmutableArray<HessianClaim> Claims)
{
    internal ExpressionNode Entry(int i, int j) => Entries[i * Variables.Length + j];
}

/// <summary>
/// The second-order route to convexity. f is convex on a convex open set exactly when its Hessian is positive semidefinite there; strictly convex when it is
/// positive definite (or in one variable when f″ ≥ 0 vanishes only at isolated points); m-strongly convex when H − mI is positive semidefinite. A constant
/// rational Hessian is decided by exact congruence diagonalization; one variable by the sign of f″; several variables by the signs of all principal minors
/// (semidefinite) and of the leading principal minors (definite). A minor that is negative at a point inside the domain is a witness that f is not convex.
/// </summary>
internal static class HessianCertifier
{
    internal const string Format = "amp.convexity.hessian";
    internal const int Version = 1;
    internal const int MaximumVariables = 4;

    internal static HessianAnalysis Analyze(ExpressionNode f, ConvexDomain domain)
    {
        var variables = domain.Variables;
        var n = variables.Length;
        var entries = new ExpressionNode[n * n];
        for (var i = 0; i < n; i++)
        {
            var di = VariationalAlgebra.D(f, variables[i]);
            for (var j = i; j < n; j++)
                entries[i * n + j] = entries[j * n + i] = Tidy(VariationalAlgebra.D(di, variables[j]));
        }
        var claims = new List<HessianClaim>();
        var constant = entries.All(e => Ex.TryRational(e, out _));
        if (constant) return Constant(domain, [.. entries], claims);
        if (n > MaximumVariables)
        {
            var unknown = ConvexFinding.Unknown($"the Hessian is not constant and has more than {MaximumVariables} variables");
            return new(unknown, unknown, unknown, null, null, variables, [.. entries], []);
        }
        return n == 1 ? OneVariable(domain, entries[0], claims) : Several(domain, [.. entries], claims);
    }

    internal static ExpressionNode Tidy(ExpressionNode e) => VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(e));

    // ---- constant Hessian -------------------------------------------------------------------------------------------------------------------

    private static HessianAnalysis Constant(ConvexDomain domain, ImmutableArray<ExpressionNode> entries, List<HessianClaim> claims)
    {
        var variables = domain.Variables;
        var n = variables.Length;
        var values = entries.Select(static e => { Ex.TryRational(e, out var r); return r; }).ToList();
        var h = new ExactMatrix(n, n, values);
        var diagonal = QuadraticForms.Diagonalize(h) ?? throw new InvalidOperationException("the Hessian is not symmetric");
        claims.Add(new("inertia", [], false, "congruence diagonalization", AmpStatus.Exact, Ex.Int(0), P: diagonal.P, Values: [.. diagonal.D]));
        var inertia = diagonal.Inertia;
        var text = MatrixText(h);
        if (inertia.Negative > 0)
        {
            var k = Array.FindIndex(diagonal.D, static d => d < Rational.Zero);
            var v = Enumerable.Range(0, n).Select(r => diagonal.P[r, k]).ToImmutableArray();
            var point = SignProver.InteriorPoint(domain);
            claims.Add(new("direction", [], false, "constant Hessian", AmpStatus.Exact, Ex.Rat(diagonal.D[k]), point, Values: v));
            var fails = ConvexFinding.Fails(AmpStatus.Exact, $"the Hessian {text} has a negative direction v = ({string.Join(", ", v.Select(ConvexText.Number))}) with vᵀHv = {ConvexText.Number(diagonal.D[k])}");
            return new(fails, fails, fails, null, point, variables, entries, [.. claims]);
        }
        var convex = ConvexFinding.Holds(AmpStatus.Exact, $"the Hessian {text} is positive semidefinite (inertia {inertia.Positive} positive, {inertia.Zero} zero)");
        if (inertia.Zero > 0)
        {
            var k = Array.FindIndex(diagonal.D, static d => d == Rational.Zero);
            var v = Enumerable.Range(0, n).Select(r => diagonal.P[r, k]).ToList();
            var flat = ConvexFinding.Fails(AmpStatus.Exact,
                $"the Hessian is constant and singular, so f is affine along v = ({string.Join(", ", v.Select(ConvexText.Number))}), where vᵀHv = 0");
            return new(convex, flat, flat with { Detail = "the best m is 0, because " + flat.Detail }, Rational.Zero, null, variables, entries, [.. claims]);
        }
        var strict = ConvexFinding.Holds(AmpStatus.Exact, $"the Hessian {text} is positive definite");
        var (m, exactMinimum) = SmallestEigenvalueBound(h);
        claims.Add(new("lower-bound", [], false, exactMinimum ? "smallest eigenvalue" : "Sturm count of the characteristic polynomial", AmpStatus.Exact, Ex.Int(0), Bound: m));
        var strong = ConvexFinding.Holds(AmpStatus.Exact, exactMinimum
            ? $"m = {ConvexText.Number(m)}, the smallest eigenvalue of the Hessian"
            : $"m = {ConvexText.Number(m)}: the characteristic polynomial has no root below it, so H − mI is positive semidefinite");
        return new(convex, strict, strong, m, null, variables, entries, [.. claims]);
    }

    /// <summary>The smallest eigenvalue when it is rational; otherwise the largest k/10⁶ with no eigenvalue below it. H must be positive definite.</summary>
    internal static (Rational Bound, bool Exact) SmallestEigenvalueBound(ExactMatrix h)
    {
        var p = CharacteristicPolynomial(h);
        var squareFree = PolynomialFactoring.SquareFree(p.Monic()).Aggregate(RPoly.One, static (acc, q) => acc.Mul(q.Part));
        var rational = PolynomialFactoring.Factor(p).Factors.Where(static f => f.Poly.Degree == 1).Select(static f => -f.Poly[0] / f.Poly[1]).OrderBy(static r => r).ToList();
        if (rational.Count > 0 && Below(squareFree, rational[0]) == 0) return (rational[0], true);
        var scale = new Rational(1_000_000, 1);
        long lo = 0, hi = (long)Math.Ceiling((double)h[0, 0].Numerator / (double)h[0, 0].Denominator * 1_000_000) + 1;
        while (hi - lo > 1)
        {
            var mid = lo + (hi - lo) / 2;
            if (Below(squareFree, new Rational(mid, 1) / scale) == 0 && squareFree.Evaluate(new Rational(mid, 1) / scale) != Rational.Zero) lo = mid;
            else hi = mid;
        }
        return (new Rational(lo, 1) / scale, false);

        static int Below(RPoly q, Rational t)
        {
            var reduced = q;
            while (reduced.Degree > 0 && reduced.Evaluate(t) == Rational.Zero) reduced = reduced.DivRem(new RPoly([-t, Rational.One])).Quotient;
            return SignProver.CountRoots(reduced, null, t);
        }
    }

    /// <summary>det(tI − H) by the Faddeev–LeVerrier recurrence, in exact arithmetic.</summary>
    internal static RPoly CharacteristicPolynomial(ExactMatrix h)
    {
        var n = h.Rows;
        var c = new Rational[n + 1];
        c[n] = Rational.One;
        var m = new Rational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) m[i, j] = Rational.Zero;
        for (var k = 1; k <= n; k++)
        {
            var next = new Rational[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    var sum = Rational.Zero;
                    for (var l = 0; l < n; l++) sum += h[i, l] * (m[l, j]);
                    next[i, j] = sum + (i == j ? c[n - k + 1] : Rational.Zero);
                }
            m = next;
            var trace = Rational.Zero;
            for (var i = 0; i < n; i++)
                for (var l = 0; l < n; l++) trace += h[i, l] * m[l, i];
            c[n - k] = -trace / new Rational(k, 1);
        }
        return new RPoly(c);
    }

    // ---- one variable -----------------------------------------------------------------------------------------------------------------------

    private static HessianAnalysis OneVariable(ConvexDomain domain, ExpressionNode g, List<HessianClaim> claims)
    {
        var x = domain.Variables[0];
        var shown = VariationalAlgebra.Text(g);
        var nonnegative = SignProver.Prove(g, domain, strict: false);
        if (nonnegative.Refuted)
        {
            claims.Add(new("negative-minor", [0], false, nonnegative.Method, nonnegative.Status, g, nonnegative.Witness));
            var fails = ConvexFinding.Fails(nonnegative.Status, $"f″ = {shown} is negative at {ConvexText.Point(domain.Variables, nonnegative.Witness!)}");
            return new(fails, fails, fails, null, nonnegative.Witness, domain.Variables, [g], [.. claims]);
        }
        if (!nonnegative.Proven)
        {
            var unknown = ConvexFinding.Unknown($"the sign of f″ = {shown} is not decided on the domain{(nonnegative.Straddle is { } box ? ": " + box : "")}");
            return new(unknown, unknown, unknown, null, null, domain.Variables, [g], [.. claims]);
        }
        claims.Add(new("minor", [0], false, nonnegative.Method, nonnegative.Status, g));
        var convex = ConvexFinding.Holds(nonnegative.Status, $"f″ = {shown} is nonnegative on the domain ({nonnegative.Method})");

        ConvexFinding strict;
        var positive = SignProver.Prove(g, domain, strict: true);
        ImmutableDictionary<string, Rational>? zeroAt = null;
        if (positive.Proven)
        {
            claims.Add(new("minor", [0], true, positive.Method, positive.Status, g));
            strict = ConvexFinding.Holds(positive.Status, $"f″ = {shown} is positive on the domain");
        }
        else if (RationalForm.TryFrom(g) is { } form && !form.Numerator.IsZero)
        {
            claims.Add(new("isolated-zeros", [0], false, "rational function", AmpStatus.Exact, g));
            strict = ConvexFinding.Holds(nonnegative.Status, $"f″ = {shown} is nonnegative and, as a rational function that is not identically zero, vanishes only at isolated points, so f′ is strictly increasing");
        }
        else strict = ConvexFinding.Unknown($"f″ = {shown} is not shown to be positive, and its zeros are not shown to be isolated");
        if (positive.Refuted && positive.Witness is { } w && SignProver.Evaluate(g, domain, w) is ({ Negative: false, Zero: true, Positive: false }, var zeroStatus))
        {
            zeroAt = w;
            claims.Add(new("negative-minor", [0], true, "counterexample", zeroStatus, g, w));
        }

        var strong = Strong(domain, g, claims, zeroAt, out var m);
        return new(convex, strict, strong, m, null, domain.Variables, [g], [.. claims]);
    }

    private static ConvexFinding Strong(ConvexDomain domain, ExpressionNode g, List<HessianClaim> claims, ImmutableDictionary<string, Rational>? zeroAt, out Rational? m)
    {
        m = null;
        var x = domain.Variables[0];
        var shown = VariationalAlgebra.Text(g);
        if (zeroAt is { } z) return ConvexFinding.Fails(AmpStatus.Exact, $"f″ = 0 at {ConvexText.Point(domain.Variables, z)}, so no m > 0 works");
        var range = domain.Range(x);
        foreach (var (end, sign) in new[] { (range.Upper, 1), (range.Lower, -1) })
        {
            if (end is not null) continue;
            var limit = CalculusLimits.Evaluate(LimitRequest.AtInfinity(g, x, sign));
            var byLimit = limit is { Outcome: LimitOutcome.Finite, Value: { } value, Status: CalculusStatus.Exact } && Ex.TryRational(VariationalAlgebra.Simplify(value), out var r) && r == Rational.Zero;
            if (byLimit || SignProver.LimitAtInfinity(g, x, sign) is (0, { } zero) && zero == Rational.Zero)
            {
                claims.Add(new("vanishing-limit", [0], false, byLimit ? limit.Strategy : "degree count", AmpStatus.Exact, g, Values: [new Rational(sign, 1)]));
                return ConvexFinding.Fails(AmpStatus.Exact, $"f″ = {shown} → 0 as {x} → {(sign > 0 ? "∞" : "−∞")}, so every m > 0 fails far enough out");
            }
        }
        if (domain.ClosedBox() is { } box && BoxEnclosure.Of(g, box) is { } enclosure && enclosure.Lower > Rational.Zero)
        {
            m = enclosure.Lower;
            claims.Add(new("lower-bound", [0], false, "interval enclosure", AmpStatus.Certified, g, Bound: m));
            return ConvexFinding.Holds(AmpStatus.Certified, $"m = {ConvexText.Number(m.Value)}, a certified lower bound of f″ on the closed box");
        }
        foreach (var candidate in Candidates(domain, g))
        {
            var proof = SignProver.Prove(Ex.Sub(g, Ex.Rat(candidate)), domain, strict: false);
            if (!proof.Proven) continue;
            m = candidate;
            claims.Add(new("lower-bound", [0], false, proof.Method, proof.Status, g, Bound: candidate));
            return ConvexFinding.Holds(proof.Status, $"m = {ConvexText.Number(candidate)}: f″ − m is nonnegative on the domain");
        }
        return ConvexFinding.Unknown("no positive lower bound of f″ was proven");
    }

    /// <summary>Candidate values of m: f″ at rational points inside the domain where it is rational and positive, smallest first, then nine tenths of each.</summary>
    private static IEnumerable<Rational> Candidates(ConvexDomain domain, ExpressionNode g)
    {
        var values = new SortedSet<Rational>();
        foreach (var point in SignProver.InteriorPoints(domain))
            if (Ex.TryRational(VariationalAlgebra.Simplify(SignProver.Substitute(g, domain, point)), out var value) && value > Rational.Zero) values.Add(value);
        if (values.Count == 0) yield break;
        var smallest = values.Min;
        yield return smallest;
        yield return smallest * new Rational(9, 10);
        yield return smallest / new Rational(2, 1);
    }

    // ---- several variables ------------------------------------------------------------------------------------------------------------------

    private static HessianAnalysis Several(ConvexDomain domain, ImmutableArray<ExpressionNode> entries, List<HessianClaim> claims)
    {
        var variables = domain.Variables;
        var n = variables.Length;
        var statuses = new List<AmpStatus>();
        var undecided = new List<string>();
        foreach (var rows in Subsets(n))
        {
            var minor = Tidy(Minor(entries, n, rows));
            var proof = SignProver.Prove(minor, domain, strict: false);
            if (proof.Refuted)
            {
                claims.Add(new("negative-minor", rows, false, proof.Method, proof.Status, minor, proof.Witness));
                var detail = $"the principal minor on rows {RowsText(rows)}, {VariationalAlgebra.Text(minor)}, is negative at {ConvexText.Point(variables, proof.Witness!)}";
                var status = proof.Status;
                if (Direction(domain, entries, proof.Witness!) is { } direction)
                {
                    claims.Add(direction);
                    detail += $"; along v = ({string.Join(", ", direction.Values.Select(ConvexText.Number))}) the Hessian there gives vᵀHv = {VariationalAlgebra.Text(direction.Expression)}";
                }
                var fails = ConvexFinding.Fails(status, detail);
                return new(fails, fails, fails, null, proof.Witness, variables, entries, [.. claims]);
            }
            if (proof.Proven)
            {
                claims.Add(new("minor", rows, false, proof.Method, proof.Status, minor));
                statuses.Add(proof.Status);
            }
            else undecided.Add($"{VariationalAlgebra.Text(minor)} (rows {RowsText(rows)})");
        }
        if (undecided.Count > 0)
        {
            var unknown = ConvexFinding.Unknown($"the sign of the principal minor{(undecided.Count == 1 ? "" : "s")} {string.Join("; ", undecided)} is not decided");
            return new(unknown, unknown, unknown, null, null, variables, entries, [.. claims]);
        }
        var convexStatus = AmpStatusRules.Weakest([.. statuses]);
        var convex = ConvexFinding.Holds(convexStatus, "every principal minor of the Hessian is nonnegative on the domain");

        var strictStatuses = new List<AmpStatus>();
        ConvexFinding strict = ConvexFinding.Holds(AmpStatus.Exact, "");
        for (var k = 1; k <= n; k++)
        {
            ImmutableArray<int> rows = [.. Enumerable.Range(0, k)];
            var minor = Tidy(Minor(entries, n, rows));
            var proof = SignProver.Prove(minor, domain, strict: true);
            if (!proof.Proven) { strict = ConvexFinding.Unknown($"the leading principal minor {VariationalAlgebra.Text(minor)} is not shown to be positive"); break; }
            claims.Add(new("minor", rows, true, proof.Method, proof.Status, minor));
            strictStatuses.Add(proof.Status);
        }
        if (strict.IsProven) strict = ConvexFinding.Holds(AmpStatusRules.Weakest([.. strictStatuses]), "every leading principal minor of the Hessian is positive on the domain");

        var strong = ConvexFinding.Unknown("the Hessian is not constant and the domain is unbounded, so no m is certified");
        Rational? m = null;
        if (strict.IsProven && domain.ClosedBox() is { } box && Gershgorin(entries, n, box) is { } bound && bound > Rational.Zero)
        {
            m = bound;
            claims.Add(new("gershgorin", [], false, "interval enclosure", AmpStatus.Certified, Ex.Int(0), Bound: bound));
            strong = ConvexFinding.Holds(AmpStatus.Certified, $"m = {ConvexText.Number(bound)}, from Gershgorin discs of enclosures of the Hessian on the closed box");
        }
        else if (domain.ClosedBox() is not null) strong = ConvexFinding.Unknown("the Gershgorin bound on the closed box is not positive");
        return new(convex, strict, strong, m, null, variables, entries, [.. claims]);
    }

    /// <summary>A direction with vᵀH v &lt; 0 at the point, when the Hessian there is a rational matrix.</summary>
    private static HessianClaim? Direction(ConvexDomain domain, ImmutableArray<ExpressionNode> entries, ImmutableDictionary<string, Rational> point)
    {
        var n = domain.Variables.Length;
        var values = new List<Rational>();
        foreach (var e in entries)
        {
            if (!Ex.TryRational(VariationalAlgebra.Simplify(SignProver.Substitute(e, domain, point)), out var value)) return null;
            values.Add(value);
        }
        if (QuadraticForms.Diagonalize(new ExactMatrix(n, n, values)) is not { } diagonal) return null;
        var k = Array.FindIndex(diagonal.D, static d => d < Rational.Zero);
        if (k < 0) return null;
        return new("direction", [], false, "Hessian at the point", AmpStatus.Exact, Ex.Rat(diagonal.D[k]), point, Values: [.. Enumerable.Range(0, n).Select(r => diagonal.P[r, k])]);
    }

    /// <summary>min over rows of (lower end of Hᵢᵢ − Σⱼ≠ᵢ max |Hᵢⱼ|), from certified enclosures on the box; null when an entry has no enclosure.</summary>
    internal static Rational? Gershgorin(ImmutableArray<ExpressionNode> entries, int n, Calculus.RationalBox box)
    {
        Rational? best = null;
        for (var i = 0; i < n; i++)
        {
            if (BoxEnclosure.Of(entries[i * n + i], box) is not { } diagonal) return null;
            var radius = Rational.Zero;
            for (var j = 0; j < n; j++)
            {
                if (j == i) continue;
                if (BoxEnclosure.Of(entries[i * n + j], box) is not { } off) return null;
                var magnitude = Max(Abs(off.Lower), Abs(off.Upper));
                radius += magnitude;
            }
            var row = diagonal.Lower - radius;
            best = best is { } b && b < row ? b : row;
        }
        return best;
    }

    internal static IEnumerable<ImmutableArray<int>> Subsets(int n)
    {
        for (var size = 1; size <= n; size++)
            for (var mask = 1; mask < 1 << n; mask++)
                if (System.Numerics.BitOperations.PopCount((uint)mask) == size)
                    yield return [.. Enumerable.Range(0, n).Where(i => (mask & (1 << i)) != 0)];
    }

    /// <summary>The determinant of the principal submatrix on the rows, by cofactor expansion along the first row.</summary>
    internal static ExpressionNode Minor(IReadOnlyList<ExpressionNode> entries, int n, IReadOnlyList<int> rows)
    {
        if (rows.Count == 1) return entries[rows[0] * n + rows[0]];
        return Determinant([.. rows], [.. rows]);

        ExpressionNode Determinant(List<int> r, List<int> c)
        {
            if (r.Count == 1) return entries[r[0] * n + c[0]];
            ExpressionNode? sum = null;
            for (var k = 0; k < c.Count; k++)
            {
                var term = Ex.Mul(entries[r[0] * n + c[k]], Determinant(r.Skip(1).ToList(), c.Where((_, i) => i != k).ToList()));
                sum = sum is null ? term : k % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
            }
            return sum!;
        }
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static Rational Max(Rational a, Rational b) => a > b ? a : b;

    internal static string RowsText(IEnumerable<int> rows) => "{" + string.Join(", ", rows.Select(static r => (r + 1).ToString(CultureInfo.InvariantCulture))) + "}";

    private static string MatrixText(ExactMatrix h) =>
        "[" + string.Join("; ", Enumerable.Range(0, h.Rows).Select(i => string.Join(", ", Enumerable.Range(0, h.Columns).Select(j => ConvexText.Number(h[i, j]))))) + "]";

    // ---- certificate --------------------------------------------------------------------------------------------------------------------------

    internal static string Write(HessianAnalysis analysis)
    {
        var sb = new StringBuilder();
        sb.Append("format: ").Append(Format).Append('\n');
        sb.Append("version: ").Append(Version.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("variables: ").Append(string.Join(",", analysis.Variables)).Append('\n');
        sb.Append("convex: ").Append(Word(analysis.Convex)).Append('\n');
        sb.Append("strict: ").Append(Word(analysis.Strict)).Append('\n');
        sb.Append("strong: ").Append(Word(analysis.Strong)).Append('\n');
        if (analysis.M is { } best) sb.Append("m: ").Append(ConvexText.Number(best)).Append('\n');
        var n = analysis.Variables.Length;
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
                sb.Append("entry: ").Append(i).Append(',').Append(j).Append(" | ").Append(ExpressionSourceSerializer.Serialize(analysis.Entry(i, j))).Append('\n');
        foreach (var claim in analysis.Claims)
        {
            sb.Append("claim: ").Append(claim.Kind)
                .Append(" | rows=").Append(string.Join(",", claim.Rows))
                .Append(" | strict=").Append(claim.Strict ? "yes" : "no")
                .Append(" | method=").Append(claim.Method)
                .Append(" | status=").Append(claim.Status.ToString().ToLowerInvariant())
                .Append(" | expression=").Append(ExpressionSourceSerializer.Serialize(claim.Expression));
            if (claim.Point is { } point) sb.Append(" | point=").Append(string.Join(";", analysis.Variables.Select(v => $"{v}={ConvexText.Number(point[v])}")));
            if (claim.P is { } p) sb.Append(" | P=").Append(string.Join(",", Enumerable.Range(0, p.Rows * p.Columns).Select(k => ConvexText.Number(p[k / p.Columns, k % p.Columns]))));
            if (!claim.Values.IsDefaultOrEmpty) sb.Append(" | values=").Append(string.Join(",", claim.Values.Select(ConvexText.Number)));
            if (claim.Bound is { } bound) sb.Append(" | m=").Append(ConvexText.Number(bound));
            sb.Append('\n');
        }
        return sb.ToString();

        static string Word(ConvexFinding finding) => finding.IsProven ? "proven" : finding.IsFailed ? "failed" : "unknown";
    }
}
