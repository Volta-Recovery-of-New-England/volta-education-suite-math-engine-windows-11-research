using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>
/// Checks a Hessian certificate against f and the domain without using <see cref="HessianCertifier"/>. It differentiates f again with the calculus
/// differentiator, requires every written entry to equal its own entry, recomputes each cited minor from its own entries, proves each sign claim again,
/// checks PᵀHP = diag(D) exactly for a congruence claim, evaluates each witness at its point, and requires the claims to support each written conclusion.
/// </summary>
internal static class HessianReplay
{
    private sealed record Claim(string Kind, int[] Rows, bool Strict, ExpressionNode Expression, Dictionary<string, Rational>? Point, Rational[]? P, Rational[]? Values, Rational? Bound);

    internal static VerificationResult Verify(ExpressionNode f, ConvexDomain domain, string certificate)
    {
        try { return Check(f, domain, certificate); }
        catch (Exception ex) when (ex is FormatException or InvalidOperationException or ArgumentException or KeyNotFoundException or IndexOutOfRangeException or VariationsStop)
        {
            return Invalid($"the certificate is malformed: {ex.Message}");
        }
    }

    private static VerificationResult Invalid(string reason) => new(VerificationVerdict.Invalid, reason);

    private static VerificationResult Check(ExpressionNode f, ConvexDomain domain, string certificate)
    {
        var lines = certificate.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        string Field(string key) => lines.Single(l => l.StartsWith(key + ": ", StringComparison.Ordinal))[(key.Length + 2)..];
        string? Optional(string key) => lines.SingleOrDefault(l => l.StartsWith(key + ": ", StringComparison.Ordinal))?[(key.Length + 2)..];
        if (Field("format") != HessianCertifier.Format) return Invalid("the format is not a Hessian certificate");
        if (Field("version") != HessianCertifier.Version.ToString(CultureInfo.InvariantCulture)) return Invalid("the version is not supported");
        var variables = domain.Variables;
        if (Field("variables") != string.Join(",", variables)) return Invalid("the variables do not match the domain");
        var n = variables.Length;

        // The replay's own Hessian.
        var differentiator = new CalculusDifferentiator();
        ExpressionNode D(ExpressionNode e, string v) => differentiator.Differentiate(e, v).Expression ?? throw new InvalidOperationException($"{VariationalAlgebra.Text(e)} is not differentiated");
        var h = new ExpressionNode[n * n];
        for (var i = 0; i < n; i++)
        {
            var di = D(f, variables[i]);
            for (var j = i; j < n; j++) h[i * n + j] = h[j * n + i] = D(di, variables[j]);
        }
        var written = lines.Where(static l => l.StartsWith("entry: ", StringComparison.Ordinal)).ToList();
        if (written.Count != n * (n + 1) / 2) return Invalid("the certificate does not write every Hessian entry");
        foreach (var line in written)
        {
            var parts = line["entry: ".Length..].Split(" | ");
            var ij = parts[0].Split(',');
            var (i, j) = (int.Parse(ij[0], CultureInfo.InvariantCulture), int.Parse(ij[1], CultureInfo.InvariantCulture));
            if (VariationalAlgebra.DecideEqual(Parse(parts[1]), h[i * n + j]).Value != true) return Invalid($"the entry ({i + 1}, {j + 1}) is not the second derivative");
        }

        var constant = h.All(e => Ex.TryRational(VariationalAlgebra.Simplify(e), out _));
        var claims = new List<Claim>();
        foreach (var line in lines.Where(static l => l.StartsWith("claim: ", StringComparison.Ordinal)))
        {
            var parts = line["claim: ".Length..].Split(" | ");
            var fields = parts.Skip(1).ToDictionary(static p => p[..p.IndexOf('=')], static p => p[(p.IndexOf('=') + 1)..], StringComparer.Ordinal);
            var claim = new Claim(parts[0],
                [.. fields["rows"].Split(',', StringSplitOptions.RemoveEmptyEntries).Select(static r => int.Parse(r, CultureInfo.InvariantCulture))],
                fields["strict"] == "yes",
                Parse(fields["expression"]),
                fields.TryGetValue("point", out var point) ? point.Split(';').Select(static p => p.Split('=')).ToDictionary(static p => p[0], static p => Number(p[1]), StringComparer.Ordinal) : null,
                fields.TryGetValue("P", out var pText) ? [.. pText.Split(',').Select(Number)] : null,
                fields.TryGetValue("values", out var values) ? [.. values.Split(',').Select(Number)] : null,
                fields.TryGetValue("m", out var m) ? Number(m) : null);
            if (CheckClaim(claim) is { } failure) return Invalid($"the {claim.Kind} claim fails: {failure}");
            claims.Add(claim);
        }

        // Conclusions must rest on the claims.
        var convex = Field("convex");
        var strict = Field("strict");
        var strong = Field("strong");
        var best = Optional("m") is { } mText ? Number(mText) : (Rational?)null;
        var inertia = claims.FirstOrDefault(static c => c.Kind == "inertia");
        bool Has(string kind, Func<Claim, bool>? where = null) => claims.Any(c => c.Kind == kind && (where?.Invoke(c) ?? true));
        bool Minor(int[] rows, bool strictly) => Has("minor", c => c.Rows.SequenceEqual(rows) && (c.Strict || !strictly));
        var witness = Has("direction") || Has("negative-minor", static c => !c.Strict);

        switch (convex)
        {
            case "proven" when constant ? inertia is { } ic && ic.Values!.All(static d => d >= Rational.Zero)
                                        : n == 1 ? Minor([0], false) : Subsets(n).All(rows => Minor(rows, false)):
            case "failed" when witness:
            case "unknown":
                break;
            default:
                return Invalid($"the conclusion that convexity is {convex} does not follow from the claims");
        }
        var singular = inertia is { } si && si.Values!.Any(static d => d == Rational.Zero);
        switch (strict)
        {
            case "proven" when convex == "proven" && (constant ? inertia is { } ic && ic.Values!.All(static d => d > Rational.Zero)
                                                   : n == 1 ? Minor([0], true) || Has("isolated-zeros") : Enumerable.Range(1, n).All(k => Minor([.. Enumerable.Range(0, k)], true))):
            case "failed" when witness || singular:
            case "unknown":
                break;
            default:
                return Invalid($"the conclusion that strict convexity is {strict} does not follow from the claims");
        }
        switch (strong)
        {
            case "proven" when strict == "proven" && best is { } bm && bm > Rational.Zero && (Has("lower-bound", c => c.Bound == bm) || Has("gershgorin", c => c.Bound == bm)):
            case "failed" when witness || singular || Has("vanishing-limit") || Has("negative-minor", static c => c.Strict):
            case "unknown":
                break;
            default:
                return Invalid($"the conclusion that strong convexity is {strong} does not follow from the claims");
        }
        return new(VerificationVerdict.Valid, $"{written.Count} entries and {claims.Count} claims replayed");

        string? CheckClaim(Claim c)
        {
            switch (c.Kind)
            {
                case "minor":
                    {
                        if (!SameMinor(c)) return "the expression is not that principal minor";
                        var proof = SignProver.Prove(c.Expression, domain, c.Strict);
                        return proof.Proven ? null : $"the sign of {VariationalAlgebra.Text(c.Expression)} is not proven again";
                    }
                case "negative-minor":
                    {
                        if (!SameMinor(c)) return "the expression is not that principal minor";
                        if (c.Point is not { } point || !SignProver.Inside(domain, point)) return "the point is not inside the domain";
                        var (sign, _) = SignProver.Evaluate(c.Expression, domain, point);
                        if (sign is not { } s) return "the sign at the point is not decided";
                        return (c.Strict ? !s.Positive : s.IsNegative) ? null : "the minor does not have the claimed sign at the point";
                    }
                case "inertia":
                    {
                        if (!constant) return "the Hessian is not constant";
                        if (c.P is not { } p || c.Values is not { } d || p.Length != n * n || d.Length != n) return "the congruence has the wrong size";
                        var matrix = Constant();
                        var pm = new ExactMatrix(n, n, p);
                        var product = pm.Transpose() * matrix * pm;
                        for (var i = 0; i < n; i++)
                            for (var j = 0; j < n; j++)
                                if (product[i, j] != (i == j ? d[i] : Rational.Zero)) return "PᵀHP is not diag(D)";
                        return MatrixDeterminant(pm) != Rational.Zero ? null : "P is singular";
                    }
                case "direction":
                    {
                        if (c.Values is not { } v || v.Length != n) return "the direction has the wrong size";
                        if (c.Point is not { } point || !SignProver.Inside(domain, point)) return "the point is not inside the domain";
                        var value = Rational.Zero;
                        for (var i = 0; i < n; i++)
                            for (var j = 0; j < n; j++)
                            {
                                if (!Ex.TryRational(VariationalAlgebra.Simplify(SignProver.Substitute(h[i * n + j], domain, point)), out var hij)) return "the Hessian at the point is not rational";
                                value += v[i] * hij * v[j];
                            }
                        if (value >= Rational.Zero) return "vᵀHv is not negative";
                        return Ex.TryRational(c.Expression, out var written) && written == value ? null : "the written value of vᵀHv is wrong";
                    }
                case "lower-bound":
                    {
                        if (c.Bound is not { } m) return "no bound is written";
                        if (constant)
                        {
                            var shifted = Constant();
                            var entries = Enumerable.Range(0, n * n).Select(k => shifted[k / n, k % n] - (k / n == k % n ? m : Rational.Zero)).ToList();
                            return QuadraticForms.Diagonalize(new ExactMatrix(n, n, entries)) is { Inertia.Negative: 0 } ? null : "H − mI is not positive semidefinite";
                        }
                        if (n != 1 || VariationalAlgebra.DecideEqual(c.Expression, h[0]).Value != true) return "the expression is not f″";
                        if (domain.ClosedBox() is { } box && BoxEnclosure.Of(h[0], box) is { } enclosure && enclosure.Lower >= m) return null;
                        return SignProver.Prove(Ex.Sub(h[0], Ex.Rat(m)), domain, strict: false).Proven ? null : "f″ − m is not proven nonnegative";
                    }
                case "gershgorin":
                    {
                        if (c.Bound is not { } m || domain.ClosedBox() is not { } box) return "there is no bound or no closed box";
                        for (var i = 0; i < n; i++)
                        {
                            if (BoxEnclosure.Of(h[i * n + i], box) is not { } diagonal) return "an entry has no enclosure";
                            var row = diagonal.Lower;
                            for (var j = 0; j < n; j++)
                            {
                                if (j == i) continue;
                                if (BoxEnclosure.Of(h[i * n + j], box) is not { } off) return "an entry has no enclosure";
                                row -= Abs(off.Lower) > Abs(off.Upper) ? Abs(off.Lower) : Abs(off.Upper);
                            }
                            if (row < m) return $"row {i + 1} gives less than m";
                        }
                        return null;
                    }
                case "vanishing-limit":
                    {
                        if (n != 1 || c.Values is not [var direction] || domain.Range(variables[0]) is var range && (direction > Rational.Zero ? range.Upper : range.Lower) is not null)
                            return "the end is not an infinite end of the domain";
                        var limit = CalculusLimits.Evaluate(LimitRequest.AtInfinity(h[0], variables[0], direction > Rational.Zero ? 1 : -1));
                        var byLimit = limit is { Outcome: LimitOutcome.Finite, Value: { } value, Status: CalculusStatus.Exact } && Ex.TryRational(VariationalAlgebra.Simplify(value), out var r) && r == Rational.Zero;
                        return byLimit || SignProver.LimitAtInfinity(h[0], variables[0], direction > Rational.Zero ? 1 : -1) is (0, { } zero) && zero == Rational.Zero ? null : "f″ is not shown to tend to 0 there";
                    }
                case "isolated-zeros":
                    return n == 1 && RationalForm.TryFrom(h[0]) is { } form && !form.Numerator.IsZero ? null : "f″ is not a nonzero rational function";
                default:
                    return "the kind is not known";
            }
        }

        bool SameMinor(Claim c) =>
            c.Rows.Length > 0 && c.Rows.All(r => r >= 0 && r < n) && c.Rows.Distinct().Count() == c.Rows.Length &&
            VariationalAlgebra.DecideEqual(c.Expression, Determinant(c.Rows)).Value == true;

        ExpressionNode Determinant(int[] rows)
        {
            // Leibniz expansion over permutations of the rows: independent of the certifier's cofactor expansion.
            ExpressionNode sum = Ex.Int(0);
            foreach (var (permutation, sign) in Permutations(rows.Length))
            {
                ExpressionNode term = Ex.Int(sign);
                for (var k = 0; k < rows.Length; k++) term = Ex.Mul(term, h[rows[k] * n + rows[permutation[k]]]);
                sum = Ex.Add(sum, term);
            }
            return sum;
        }

        ExactMatrix Constant() => new(n, n, [.. h.Select(static e => { Ex.TryRational(VariationalAlgebra.Simplify(e), out var r); return r; })]);
    }

    private static Rational MatrixDeterminant(ExactMatrix m)
    {
        var total = Rational.Zero;
        foreach (var (permutation, sign) in Permutations(m.Rows))
        {
            var term = new Rational(sign, 1);
            for (var k = 0; k < m.Rows; k++) term *= m[k, permutation[k]];
            total += term;
        }
        return total;
    }

    private static IEnumerable<(int[] Permutation, int Sign)> Permutations(int n)
    {
        var items = Enumerable.Range(0, n).ToArray();
        return Walk(0, 1);

        IEnumerable<(int[], int)> Walk(int k, int sign)
        {
            if (k == n) { yield return ((int[])items.Clone(), sign); yield break; }
            for (var i = k; i < n; i++)
            {
                (items[k], items[i]) = (items[i], items[k]);
                foreach (var p in Walk(k + 1, i == k ? sign : -sign)) yield return p;
                (items[k], items[i]) = (items[i], items[k]);
            }
        }
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static IEnumerable<int[]> Subsets(int n) =>
        Enumerable.Range(1, (1 << n) - 1).Select(mask => Enumerable.Range(0, n).Where(i => (mask & (1 << i)) != 0).ToArray());

    private static Rational Number(string text) => ConvexText.TryParseNumber(text, out var value) ? value : throw new FormatException($"{text} is not a number");

    private static ExpressionNode Parse(string canonical) =>
        new MathExpressionParser().Parse(canonical).Expression ?? throw new FormatException($"{canonical} does not parse");
}
