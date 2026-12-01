using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>The inertia (n₊, n₋, n₀) of a symmetric form, with the signature n₊ − n₋ and the rank n₊ + n₋.</summary>
internal readonly record struct Inertia(int Positive, int Negative, int Zero)
{
    internal int Signature => Positive - Negative;
    internal int Rank => Positive + Negative;
    internal int Size => Positive + Negative + Zero;

    internal Definiteness Definiteness => this switch
    {
        _ when Size == 0 => Definiteness.Inconclusive,
        _ when Positive == Size => Definiteness.PositiveDefinite,
        _ when Negative == Size => Definiteness.NegativeDefinite,
        _ when Negative == 0 => Definiteness.PositiveSemidefinite,
        _ when Positive == 0 => Definiteness.NegativeSemidefinite,
        _ => Definiteness.Indefinite,
    };

    public override string ToString() => $"({Positive}, {Negative}, {Zero})";
}

/// <summary>PᵀSP = D with P invertible: the congruence found by Lagrange's method and the inertia read from the signs of D.</summary>
internal sealed record CongruenceDiagonalization(ExactMatrix P, Rational[] D, Inertia Inertia);

/// <summary>
/// The inertia of a floating-point symmetric matrix from a Bunch–Kaufman LDLᵀ factorization. A diagonal value, or a 2 × 2 block eigenvalue, within the
/// threshold of zero cannot be told from zero, so the classification depends on the tolerance and is reported as conditional.
/// </summary>
internal sealed record NumericalInertia(Inertia Inertia, int WithinTolerance, double Threshold, LinearTolerance Tolerance, IReadOnlyList<double> Pivots)
{
    internal bool IsConditional => WithinTolerance > 0;
}

/// <summary>
/// Bilinear and quadratic forms given by a symmetric matrix S over a field of characteristic other than 2. Congruence is S ↦ PᵀSP, not similarity.
/// Sylvester's law of inertia makes (n₊, n₋, n₀) invariant under congruence. The exact route is Lagrange's completion of squares over ℚ; the independent
/// exact check counts the real roots of the characteristic polynomial by Sturm sequences with multiplicity; the floating-point route is Bunch–Kaufman
/// LDLᵀ with a tolerance that scales with the size of S.
/// </summary>
internal static class QuadraticForms
{
    internal const string CharacteristicTwo = "unsupported:quadratic-form-char-2";
    internal const string ClassificationOverRationals = "unsupported:quadratic-form-classification-over-Q";

    /// <summary>The signature convention used in every report.</summary>
    internal const string SignatureConvention = "signature = n₊ − n₋";

    /// <summary>
    /// Lagrange's method. At step k a zero pivot is replaced first by swapping in a later nonzero diagonal entry and, failing that, by adding row and column j
    /// to row and column k for the first j with S[k, j] ≠ 0, which makes the pivot 2 S[k, j]. The rest of row and column k is then cleared. Each step is a
    /// congruence by an elementary matrix, accumulated in P. Null when S is not square and symmetric.
    /// </summary>
    internal static CongruenceDiagonalization? Diagonalize(ExactMatrix s)
    {
        if (!s.IsSquare || !s.IsSymmetric()) return null;
        var n = s.Rows;
        var a = s.ToArrays();
        var p = ExactMatrix.Identity(n).ToArrays();
        for (var k = 0; k < n; k++)
        {
            if (a[k][k] == Rational.Zero)
            {
                var swap = Enumerable.Range(k + 1, n - k - 1).FirstOrDefault(j => a[j][j] != Rational.Zero, -1);
                if (swap >= 0)
                {
                    SwapRowsAndColumns(a, k, swap);
                    for (var i = 0; i < n; i++) (p[i][k], p[i][swap]) = (p[i][swap], p[i][k]);
                }
                else
                {
                    var partner = Enumerable.Range(k + 1, n - k - 1).FirstOrDefault(j => a[k][j] != Rational.Zero, -1);
                    if (partner < 0) continue;
                    // Column k += column j, then row k += row j: the new pivot is a[k][k] + 2 a[k][j] + a[j][j] = 2 a[k][j].
                    for (var i = 0; i < n; i++) a[i][k] += a[i][partner];
                    for (var i = 0; i < n; i++) a[k][i] += a[partner][i];
                    for (var i = 0; i < n; i++) p[i][k] += p[i][partner];
                }
            }
            var pivot = a[k][k];
            for (var i = k + 1; i < n; i++)
            {
                if (a[i][k] == Rational.Zero) continue;
                var m = a[i][k] / pivot;
                // Column i −= m column k, then row i −= m row k.
                for (var r = 0; r < n; r++) a[r][i] -= m * a[r][k];
                for (var c = 0; c < n; c++) a[i][c] -= m * a[k][c];
                for (var r = 0; r < n; r++) p[r][i] -= m * p[r][k];
            }
        }
        var d = Enumerable.Range(0, n).Select(i => a[i][i]).ToArray();
        return new(ExactMatrix.FromRows(p), d, Count(d));
    }

    private static void SwapRowsAndColumns(Rational[][] a, int i, int j)
    {
        (a[i], a[j]) = (a[j], a[i]);
        foreach (var row in a) (row[i], row[j]) = (row[j], row[i]);
    }

    internal static Inertia Count(IEnumerable<Rational> diagonal)
    {
        int positive = 0, negative = 0, zero = 0;
        foreach (var v in diagonal)
        {
            var sign = v.Numerator.Sign;
            if (sign > 0) positive++; else if (sign < 0) negative++; else zero++;
        }
        return new(positive, negative, zero);
    }

    /// <summary>PᵀSP, the congruence the diagonalization claims, recomputed exactly.</summary>
    internal static ExactMatrix Apply(ExactMatrix s, ExactMatrix p) => p.Transpose() * s * p;

    // ---- the independent check: Sturm counting with multiplicity --------------------------------------------------------------------------------

    /// <summary>
    /// The inertia from the characteristic polynomial, whose roots are all real for a symmetric matrix. The square-free decomposition χ = Π qᵢ^i (Yun) gives
    /// each multiplicity; Sturm sequences count the distinct roots of each qᵢ that are positive and negative, and n₀ is the order of the root at zero.
    /// This uses no step of Lagrange's method.
    /// </summary>
    internal static Inertia? SturmInertia(ExactMatrix s)
    {
        if (!s.IsSquare || !s.IsSymmetric()) return null;
        if (s.Rows == 0) return new(0, 0, 0);
        var chi = Trim(s.CharacteristicPolynomial().Value!.ToArray());
        int positive = 0, negative = 0, zero = 0;
        var multiplicity = 0;
        foreach (var factor in SquareFree(chi))
        {
            multiplicity++;
            if (factor.Length <= 1) continue;
            var f = factor;
            while (f[0] == Rational.Zero) { zero += multiplicity; f = f[1..]; }
            if (f.Length <= 1) continue;
            var chain = SturmChain(f);
            var atZero = SignChanges(chain, static q => Evaluate(q, Rational.Zero));
            var atPlusInfinity = SignChanges(chain, static q => q[^1]);
            var atMinusInfinity = SignChanges(chain, static q => (q.Length - 1) % 2 == 0 ? q[^1] : -q[^1]);
            positive += multiplicity * (atZero - atPlusInfinity);
            negative += multiplicity * (atMinusInfinity - atZero);
        }
        return new(positive, negative, zero);
    }

    /// <summary>Yun's algorithm: the factors q₁, q₂, … with χ = c Π qᵢ^i, each square-free, pairwise coprime, and possibly constant.</summary>
    private static List<Rational[]> SquareFree(Rational[] f)
    {
        var factors = new List<Rational[]>();
        var derivative = Derivative(f);
        var a = Gcd(f, derivative);
        var b = Divide(f, a).Quotient;
        var c = Divide(derivative, a).Quotient;
        var d = Subtract(c, Derivative(b));
        while (b.Length > 1)
        {
            a = Gcd(b, d);
            factors.Add(a);
            b = Divide(b, a).Quotient;
            c = Divide(d, a).Quotient;
            d = Subtract(c, Derivative(b));
        }
        return factors;
    }

    private static List<Rational[]> SturmChain(Rational[] f)
    {
        var chain = new List<Rational[]> { f, Derivative(f) };
        while (chain[^1].Length > 1)
        {
            var remainder = Divide(chain[^2], chain[^1]).Remainder;
            if (remainder.Length == 1 && remainder[0] == Rational.Zero) break;
            chain.Add(Negate(remainder));
        }
        return chain;
    }

    private static int SignChanges(List<Rational[]> chain, Func<Rational[], Rational> value)
    {
        var signs = chain.Select(q => value(q).Numerator.Sign).Where(static s => s != 0).ToArray();
        return signs.Zip(signs.Skip(1), static (x, y) => x != y).Count(static changed => changed);
    }

    // Dense polynomials over ℚ, coefficients from the constant term up, with no trailing zeros except for the zero polynomial [0].

    private static Rational[] Trim(Rational[] p)
    {
        var length = p.Length;
        while (length > 1 && p[length - 1] == Rational.Zero) length--;
        return length == 0 ? [Rational.Zero] : p[..length];
    }

    private static Rational Evaluate(Rational[] p, Rational x)
    {
        var value = Rational.Zero;
        for (var i = p.Length - 1; i >= 0; i--) value = value * x + p[i];
        return value;
    }

    private static Rational[] Derivative(Rational[] p) =>
        p.Length <= 1 ? [Rational.Zero] : Trim([.. Enumerable.Range(1, p.Length - 1).Select(i => new Rational(i, 1) * p[i])]);

    private static Rational[] Negate(Rational[] p) => [.. p.Select(static c => -c)];

    private static Rational[] Subtract(Rational[] p, Rational[] q)
    {
        var result = new Rational[Math.Max(p.Length, q.Length)];
        for (var i = 0; i < result.Length; i++) result[i] = (i < p.Length ? p[i] : Rational.Zero) - (i < q.Length ? q[i] : Rational.Zero);
        return Trim(result);
    }

    private static (Rational[] Quotient, Rational[] Remainder) Divide(Rational[] p, Rational[] q)
    {
        if (q.Length == 1 && q[0] == Rational.Zero) throw new DivideByZeroException();
        var remainder = (Rational[])p.Clone();
        if (p.Length < q.Length) return ([Rational.Zero], Trim(remainder));
        var quotient = new Rational[p.Length - q.Length + 1];
        Array.Fill(quotient, Rational.Zero);
        for (var i = p.Length - q.Length; i >= 0; i--)
        {
            var factor = remainder[i + q.Length - 1] / q[^1];
            quotient[i] = factor;
            if (factor == Rational.Zero) continue;
            for (var j = 0; j < q.Length; j++) remainder[i + j] -= factor * q[j];
        }
        return (Trim(quotient), Trim(remainder[..Math.Max(1, q.Length - 1)]));
    }

    private static Rational[] Gcd(Rational[] p, Rational[] q)
    {
        while (!(q.Length == 1 && q[0] == Rational.Zero))
            (p, q) = (q, Divide(p, q).Remainder);
        var lead = p[^1];
        return lead == Rational.Zero ? p : [.. p.Select(c => c / lead)];
    }

    // ---- floating point: Bunch–Kaufman LDLᵀ ---------------------------------------------------------------------------------------------------

    /// <summary>
    /// Bunch–Kaufman factorization PSPᵀ = L D Lᵀ with D made of 1 × 1 and 2 × 2 blocks (pivot growth constant α = (1 + √17)/8). Each 1 × 1 block contributes
    /// its sign and each 2 × 2 block the signs of its two eigenvalues. Values within the threshold <c>tolerance.Threshold(max |Sᵢⱼ|)</c> of zero are counted
    /// as zero and make the result conditional. Null when S is not square and symmetric to the tolerance.
    /// </summary>
    internal static NumericalInertia? Numerical(DenseMatrix s, LinearTolerance? requested = null)
    {
        var tolerance = requested ?? LinearTolerance.Standard;
        if (!s.IsSquare || !s.IsSymmetric(tolerance)) return null;
        var n = s.Rows;
        var a = s.ToArrays();
        for (var i = 0; i < n; i++) for (var j = 0; j < i; j++) a[i][j] = a[j][i] = 0.5 * (a[i][j] + a[j][i]);
        var scale = 0.0;
        foreach (var row in a) foreach (var v in row) scale = Math.Max(scale, Math.Abs(v));
        var threshold = tolerance.Threshold(scale);
        var alpha = (1 + Math.Sqrt(17)) / 8;
        int positive = 0, negative = 0, zero = 0, near = 0;
        var pivots = new List<double>();

        void Classify(double value)
        {
            pivots.Add(value);
            if (Math.Abs(value) <= threshold) { zero++; if (value != 0) near++; }
            else if (value > 0) positive++;
            else negative++;
        }

        var k = 0;
        while (k < n)
        {
            var colMax = 0.0;
            var r = k;
            for (var i = k + 1; i < n; i++) if (Math.Abs(a[i][k]) > colMax) { colMax = Math.Abs(a[i][k]); r = i; }
            var diag = Math.Abs(a[k][k]);
            if (Math.Max(diag, colMax) <= threshold)
            {
                // The rest of column k is negligible: a zero (or near-zero) pivot with nothing to eliminate.
                Classify(a[k][k]);
                k++;
                continue;
            }
            var size = 1;
            if (diag < alpha * colMax)
            {
                var rowMax = 0.0;
                for (var j = k; j < n; j++) if (j != r) rowMax = Math.Max(rowMax, Math.Abs(a[r][j]));
                if (diag * rowMax >= alpha * colMax * colMax) { }
                else if (Math.Abs(a[r][r]) >= alpha * rowMax) Swap(a, k, r);
                else { Swap(a, k + 1, r); size = 2; }
            }
            if (size == 1)
            {
                var pivot = a[k][k];
                Classify(pivot);
                for (var i = k + 1; i < n; i++)
                {
                    var m = a[i][k] / pivot;
                    for (var j = k + 1; j <= i; j++) { a[i][j] -= m * a[j][k]; a[j][i] = a[i][j]; }
                }
                for (var i = k + 1; i < n; i++) a[i][k] = a[k][i] = 0;
                k++;
            }
            else
            {
                double d11 = a[k][k], d21 = a[k + 1][k], d22 = a[k + 1][k + 1];
                var det = d11 * d22 - d21 * d21;
                // The two eigenvalues of the block.
                var mean = 0.5 * (d11 + d22);
                var radius = Math.Sqrt(0.25 * (d11 - d22) * (d11 - d22) + d21 * d21);
                Classify(mean + radius);
                Classify(mean - radius);
                for (var i = k + 2; i < n; i++)
                {
                    // [w1 w2] = [a_ik a_i,k+1] D⁻¹.
                    var w1 = (a[i][k] * d22 - a[i][k + 1] * d21) / det;
                    var w2 = (a[i][k + 1] * d11 - a[i][k] * d21) / det;
                    for (var j = k + 2; j <= i; j++) { a[i][j] -= w1 * a[j][k] + w2 * a[j][k + 1]; a[j][i] = a[i][j]; }
                }
                for (var i = k + 2; i < n; i++) a[i][k] = a[k][i] = a[i][k + 1] = a[k + 1][i] = 0;
                k += 2;
            }
        }
        return new(new(positive, negative, zero), near, threshold, tolerance, pivots);
    }

    private static void Swap(double[][] a, int i, int j)
    {
        if (i == j) return;
        (a[i], a[j]) = (a[j], a[i]);
        foreach (var row in a) (row[i], row[j]) = (row[j], row[i]);
    }
}
