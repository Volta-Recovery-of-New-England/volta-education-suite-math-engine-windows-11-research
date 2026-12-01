using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The exact minimum of xᵀAx over the standard simplex, its minimizer, the singular supports skipped and the PSD verdict.</summary>
public sealed record CopositiveResult(string Status, Rational Minimum, ImmutableArray<Rational> Argmin, int SingularSupports, int Supports, PsdVerdict Psd, string Detail);

/// <summary>The smallest Pólya level r ≤ rmax with every coefficient of (Σxᵢ)ʳ·q nonnegative, or none, with the most negative coefficient sign seen.</summary>
public sealed record PolyaResult(string Status, int? Level, int Checked, string Detail);

/// <summary>A Parrilo level: the numeric margin λ and, when it is clearly positive, an exact certificate at a rational λ' just below it.</summary>
public sealed record ParriloResult(string Status, int Level, double? Lambda, Rational? ExactLambda, int GramSize, string Detail);

/// <summary>
/// Copositivity of exact symmetric matrices: the exact minimum over the simplex by support enumeration, Pólya's coefficient hierarchy and Parrilo's
/// sum-of-squares hierarchy. The hierarchies are sufficient conditions only; failing a level never refutes copositivity.
/// </summary>
public static class Copositivity
{
    /// <summary>The largest order for exact support enumeration (2ⁿ − 1 supports).</summary>
    public const int EnumerationCap = 12;

    /// <summary>The largest number of exponent vectors one Pólya level may enumerate.</summary>
    public const long PolyaCap = 3_000_000;

    /// <summary>The largest Gram basis a Parrilo level builds.</summary>
    public const int ParriloGramCap = 500;

    /// <summary>
    /// Enumerates supports S, solves the bordered system A_S x = μ1, 1ᵀx = 1 exactly and keeps strictly positive solutions. The minimum is exact even
    /// when some systems are singular: at a minimizer of smallest support the bordered matrix is nonsingular, because a kernel vector (v, ν) has
    /// 1ᵀv = 0 and vᵀAv = vᵀAx* = 0, so moving along v keeps the value and reaches a smaller support.
    /// </summary>
    public static CopositiveResult Exact(Rational[,] a)
    {
        var n = Validate(a);
        if (n > EnumerationCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap,
                $"exact support enumeration is limited to n ≤ {EnumerationCap} ({(1 << EnumerationCap) - 1} supports); use the Pólya or Parrilo hierarchy for n = {n}");
        var psd = ExactPsd.Ldl(a).Verdict;
        Rational? best = null;
        ImmutableArray<Rational> argmin = [];
        var singular = 0;
        for (var mask = 1; mask < 1 << n; mask++)
        {
            var s = Enumerable.Range(0, n).Where(i => (mask >> i & 1) == 1).ToArray();
            var k = s.Length;
            var b = new Rational[k + 1, k + 1];
            var rhs = new Rational[k + 1];
            for (var i = 0; i < k; i++)
            {
                for (var j = 0; j < k; j++) b[i, j] = a[s[i], s[j]];
                b[i, k] = -Rational.One;
                b[k, i] = Rational.One;
                rhs[i] = Rational.Zero;
            }
            b[k, k] = Rational.Zero;
            rhs[k] = Rational.One;
            var solution = ExactPsd.Solve(b, rhs);
            if (solution is null) { singular++; continue; }
            if (Enumerable.Range(0, k).Any(i => solution[i] <= Rational.Zero)) continue;
            var mu = solution[k];
            if (best is null || mu < best.Value)
            {
                best = mu;
                var x = Enumerable.Repeat(Rational.Zero, n).ToArray();
                for (var i = 0; i < k; i++) x[s[i]] = solution[i];
                argmin = [.. x];
            }
        }
        var minimum = best!.Value;
        var status = minimum >= Rational.Zero ? PolynomialOptimizationCodes.CopositiveYes : PolynomialOptimizationCodes.CopositiveNo;
        var verdict = minimum >= Rational.Zero
            ? $"the minimum of xᵀAx on the simplex is {minimum} ≥ 0, so A is copositive"
            : $"xᵀAx = {minimum} < 0 at x = ({string.Join(", ", argmin)}) ≥ 0, so A is not copositive";
        var note = singular == 0 ? "" : $"; {singular} singular support system(s) were skipped, which cannot hide the minimum (a minimizer of smallest support has a nonsingular bordered system)";
        return new(status, minimum, argmin, singular, (1 << n) - 1, psd, $"{verdict}; A is {psd} (exact LDLᵀ){note}");
    }

    /// <summary>
    /// Pólya's hierarchy for a quadratic form: the coefficient of xᵅ (|α| = r + 2) in (Σxᵢ)ʳ·xᵀAx is (r!/α!)·(αᵀAα − Σ Aᵢᵢαᵢ), so its sign is that of
    /// αᵀAα − Σ Aᵢᵢαᵢ. The first r with every sign nonnegative certifies copositivity (Pólya's theorem, Laurent Thm 3.25, gives existence for A
    /// strictly copositive; no bound on r is claimed).
    /// </summary>
    public static PolyaResult Polya(Rational[,] a, int rmax)
    {
        var n = Validate(a);
        for (var i = 0; i < n; i++)
            if (a[i, i] < Rational.Zero)
                return new(PolynomialOptimizationCodes.CopositiveNo, null, 0, $"A[{i + 1},{i + 1}] = {a[i, i]} < 0, so eᵢᵀAeᵢ < 0 and A is not copositive; no Pólya level can succeed");
        var checkedLevels = 0;
        for (var r = 0; r <= rmax; r++)
        {
            var count = Binomial(r + 2 + n - 1, n - 1);
            if (count > PolyaCap)
                return new(PolynomialOptimizationCodes.CopositiveUndecided, null, checkedLevels,
                    $"no level r < {r} has all coefficients nonnegative; level {r} needs {count} coefficients, above the cap {PolyaCap}");
            checkedLevels++;
            if (Compositions(n, r + 2).All(alpha => Sign(a, alpha) >= Rational.Zero))
                return new(PolynomialOptimizationCodes.CopositivePolya, r, checkedLevels,
                    $"every coefficient of (Σxᵢ)^{r}·xᵀAx is nonnegative, so xᵀAx ≥ 0 on the nonnegative orthant and A is copositive (level r = {r})");
        }
        return new(PolynomialOptimizationCodes.CopositiveUndecided, null, checkedLevels,
            $"no level r ≤ {rmax} has all coefficients nonnegative; this does not refute copositivity (a copositive matrix with a zero on the simplex never passes)");
    }

    private static Rational Sign(Rational[,] a, int[] alpha)
    {
        var n = alpha.Length;
        var s = Rational.Zero;
        for (var i = 0; i < n; i++)
        {
            if (alpha[i] == 0) continue;
            for (var j = 0; j < n; j++) if (alpha[j] != 0) s += a[i, j] * new Rational(alpha[i] * alpha[j], 1);
            s -= a[i, i] * new Rational(alpha[i], 1);
        }
        return s;
    }

    /// <summary>Pólya's hierarchy for a homogeneous polynomial: the first r ≤ rmax with every coefficient of (Σxᵢ)ʳ·q nonnegative.</summary>
    public static PolyaResult PolyaForm(ExactPolynomial q, int rmax)
    {
        if (!q.IsHomogeneous)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "Pólya's hierarchy needs a homogeneous polynomial");
        var n = q.Variables;
        var sum = Enumerable.Range(0, n).Aggregate(ExactPolynomial.Zero(n), (s, i) => s.Add(ExactPolynomial.Variable(n, i)));
        var current = q;
        for (var r = 0; r <= rmax; r++)
        {
            if (r > 0) current = current.Multiply(sum);
            if (current.Terms.Count > PolyaCap)
                return new(PolynomialOptimizationCodes.CopositiveUndecided, null, r, $"level {r} has more than {PolyaCap} terms");
            if (current.Terms.Values.All(static c => c >= Rational.Zero))
                return new(PolynomialOptimizationCodes.CopositivePolya, r, r + 1,
                    $"every coefficient of (Σxᵢ)^{r}·q is nonnegative, so q ≥ 0 on the nonnegative orthant (level r = {r})");
        }
        return new(PolynomialOptimizationCodes.CopositiveUndecided, null, rmax + 1,
            $"no level r ≤ {rmax} has all coefficients nonnegative; this proves nothing about q (Pólya's theorem needs q > 0 on the simplex)");
    }

    /// <summary>
    /// Parrilo's level r: the largest λ with (Σxᵢ²)ʳ·Σ Aᵢⱼxᵢ²xⱼ² − λ(Σxᵢ²)^(r+2) a sum of squares of forms of degree r + 2. A clearly positive λ is
    /// confirmed by an exact certificate at a rational λ' ≤ λ, which proves A strictly copositive; a margin within 10⁻⁶ of zero is not a certificate.
    /// </summary>
    public static ParriloResult Parrilo(Rational[,] a, int r)
    {
        var n = Validate(a);
        var basis = Monomial.OfDegree(n, r + 2).ToImmutableArray();
        if (basis.Length > ParriloGramCap)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.UnsupportedSizeCap, $"level {r} needs a Gram basis of {basis.Length}; the cap is {ParriloGramCap}");
        var squares = Enumerable.Range(0, n).Aggregate(ExactPolynomial.Zero(n), (s, i) => s.Add(ExactPolynomial.Variable(n, i).Power(2)));
        var form = ExactPolynomial.Zero(n);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if (a[i, j] != Rational.Zero) form = form.Add(ExactPolynomial.Variable(n, i).Power(2).Multiply(ExactPolynomial.Variable(n, j).Power(2)).Scale(a[i, j]));
        var target = squares.Power(r).Multiply(form);
        var scale = squares.Power(r + 2);
        var block = new GramBlock(ExactPolynomial.Constant(n, Rational.One), basis);
        var program = new GramProgram(n, 1, [new(target, [scale.Negate()], [block])], [1.0], [], false);
        var solution = GramPrograms.Solve(program, 1e-8);
        if (!solution.Converged)
            return new(PolynomialOptimizationCodes.NotConverged, r, null, null, basis.Length, $"the semidefinite solver stopped with status {solution.Status}; the value is discarded");
        var lambda = solution.Unknowns[0];
        if (lambda <= 1e-6)
            return new(PolynomialOptimizationCodes.CopositiveUndecided, r, lambda, null, basis.Length,
                $"the largest margin at level {r} is λ = {lambda:G6}, not clearly positive, so this level gives no certificate");
        foreach (var fraction in new[] { 0.999, 0.9, 0.5 })
        {
            var exact = QuadraticModules.Floor(lambda * fraction);
            if (exact <= Rational.Zero) continue;
            var shifted = target.Subtract(scale.Scale(exact));
            var outcome = SosCertificates.Certify(_ => new GramProgram(n, 0, [new(shifted, [], [block])], [], [], true), [], semidefiniteFallback: false);
            if (QuadraticModules.Identity(shifted, outcome) is not null)
                return new(PolynomialOptimizationCodes.CopositiveParrilo, r, lambda, exact, basis.Length,
                    $"exact identity: (Σxᵢ²)^{r}·Σ Aᵢⱼxᵢ²xⱼ² − {exact}·(Σxᵢ²)^{r + 2} is a sum of squares, so xᵀAx > 0 for every nonzero x ≥ 0 and A is strictly copositive (numeric λ = {lambda:G6})");
        }
        return new(PolynomialOptimizationCodes.CopositiveUndecided, r, lambda, null, basis.Length,
            $"numeric margin λ = {lambda:G6} at level {r}, but no exact identity was recovered, so no certificate is claimed");
    }

    private static int Validate(Rational[,] a)
    {
        var n = a.GetLength(0);
        if (n == 0 || a.GetLength(1) != n)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, "the matrix must be square and nonempty");
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (a[i, j] != a[j, i])
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the matrix is not symmetric: A[{i + 1},{j + 1}] ≠ A[{j + 1},{i + 1}]");
        return n;
    }

    private static long Binomial(int n, int k)
    {
        BigInteger r = 1;
        for (var i = 1; i <= k; i++) r = r * (n - k + i) / i;
        return r > long.MaxValue ? long.MaxValue : (long)r;
    }

    private static IEnumerable<int[]> Compositions(int parts, int total)
    {
        var alpha = new int[parts];
        IEnumerable<int[]> Rec(int index, int remaining)
        {
            if (index == parts - 1) { alpha[index] = remaining; yield return alpha; yield break; }
            for (var v = remaining; v >= 0; v--)
            {
                alpha[index] = v;
                foreach (var c in Rec(index + 1, remaining - v)) yield return c;
            }
        }
        return Rec(0, total);
    }
}
