using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Exact matrix operations for entries that are not rational numbers: symbols, pi, e, the imaginary unit and square roots of rational numbers, written in
/// any mixture. The entries are computed in <see cref="MatrixRing"/>, where every element has one reduced form, so a result is exact and canonical and a
/// zero is a real zero. A division by an expression that can vanish leaves a condition on the result. Every entry point returns null when the input is
/// outside this domain, so the caller keeps its own refusal.
/// </summary>
internal static class SymbolicMatrixAlgebra
{
    private const int CofactorLimit = LinearAlgebraProvider.SymbolicDeterminantLimit;
    private const string Rule = "exact-over-rational-radicals-imaginary-unit-and-symbols";

    private sealed record Value(RingFraction[,] Cells, bool IsScalar, bool IsVector = false)
    {
        public int Rows => Cells.GetLength(0);
        public int Columns => Cells.GetLength(1);
    }

    private sealed class Refusal(string message) : Exception(message);

    // ---- helpers ----------------------------------------------------------------------------------------------------------------

    private static bool TryCells(MatrixRing ring, ExpressionMatrix m, out RingFraction[,] cells)
    {
        cells = new RingFraction[m.RowCount, m.ColumnCount];
        for (var i = 0; i < m.RowCount; i++)
            for (var j = 0; j < m.ColumnCount; j++)
            {
                if (!ring.TryConvert(m[i, j], out var entry)) return false;
                cells[i, j] = entry;
            }
        return true;
    }

    private static ExpressionNode ToNode(MatrixRing ring, RingFraction[,] cells)
        => ExpressionMatrix.FromRows(Enumerable.Range(0, cells.GetLength(0)).Select(i => Enumerable.Range(0, cells.GetLength(1)).Select(j => ring.RenderFraction(cells[i, j])))).ToExpression();

    private static ExpressionNode ToVector(MatrixRing ring, IEnumerable<RingFraction> entries) => Ex.Fn("vector", entries.Select(ring.RenderFraction).ToArray());

    private static SymbolicResult Finish(MatrixRing ring, ExpressionNode node, string operation, params string[] extraRules)
    {
        var result = SymbolicResult.Evaluated(node, operation) with { Rules = [Rule, .. extraRules] };
        foreach (var condition in ring.Conditions) result = result.WithCondition(condition);
        return result;
    }

    private static RingFraction[,] Identity(int n)
    {
        var cells = new RingFraction[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) cells[i, j] = MatrixRing.FractionOf(i == j ? Rational.One : Rational.Zero);
        return cells;
    }

    private static RingFraction[,] Multiply(MatrixRing ring, RingFraction[,] a, RingFraction[,] b)
    {
        var (n, k, m) = (a.GetLength(0), a.GetLength(1), b.GetLength(1));
        var result = new RingFraction[n, m];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                var sum = MatrixRing.FractionOf(Rational.Zero);
                for (var t = 0; t < k; t++) sum = ring.Add(sum, ring.Multiply(a[i, t], b[t, j]));
                result[i, j] = sum;
            }
        return result;
    }

    private static RingFraction[,] Transposed(RingFraction[,] a)
    {
        var result = new RingFraction[a.GetLength(1), a.GetLength(0)];
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) result[j, i] = a[i, j];
        return result;
    }

    /// <summary>Largest size taken: cofactor expansion up to <see cref="CofactorLimit"/>, elimination in the fraction field beyond it (the entries stay exact because common factors cancel).</summary>
    private static int SizeLimit(MatrixRing ring) => ring.HasFreeSymbols ? 12 : 24;

    private static RingFraction Determinant(MatrixRing ring, RingFraction[,] a)
    {
        var n = a.GetLength(0);
        if (n > CofactorLimit) return DeterminantByElimination(ring, a);
        return DeterminantByCofactors(ring, a);
    }

    /// <summary>
    /// The exact determinant of a square matrix whose entries are polynomials with rational coefficients in named variables. The variables are carried
    /// in the ring under private keys, so a name that the ring would otherwise read as the imaginary unit or a surd stays an ordinary variable. False,
    /// with the reason, when the matrix is not square, exceeds the symbolic size limit or the result exceeds the term budget.
    /// </summary>
    internal static bool TryPolynomialDeterminant(SparsePolynomial[,] m, out SparsePolynomial determinant, out string? diagnostic)
    {
        ArgumentNullException.ThrowIfNull(m);
        determinant = SparsePolynomial.Zero;
        diagnostic = null;
        var n = m.GetLength(0);
        if (n != m.GetLength(1)) { diagnostic = "The matrix must be square."; return false; }
        if (n == 0) { determinant = MatrixRing.One; return true; }
        var ring = new MatrixRing();
        var toKey = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        var toName = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        SparsePolynomial Rename(SparsePolynomial p, IReadOnlyDictionary<string, string> map)
        {
            var result = SparsePolynomial.Zero;
            foreach (var (monomial, coefficient) in p.Terms)
                result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(monomial.Exponents.ToDictionary(e => map[e.Key], e => e.Value)), coefficient));
            return result;
        }
        foreach (var entry in m)
            foreach (var name in entry.Terms.Keys.SelectMany(static k => k.Exponents.Keys))
                if (!toKey.ContainsKey(name))
                {
                    var key = ring.RegisterSymbol(name, new SymbolExpression("v"));
                    toKey[name] = key;
                    toName[key] = name;
                }
        var cells = new RingFraction[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++) cells[i, j] = MatrixRing.FractionOf(Rename(m[i, j], toKey));
        try
        {
            var value = ring.Normalize(Determinant(ring, cells));
            if (!ring.IsConstant(value.Den, out var scale) || scale == Rational.Zero) { diagnostic = "The determinant did not reduce to a polynomial."; return false; }
            determinant = Rename(value.Num.Scale(Rational.One / scale), toName);
            return true;
        }
        catch (Refusal refusal) { diagnostic = refusal.Message; return false; }
        catch (InvalidOperationException exceeded) { diagnostic = exceeded.Message; return false; }
    }

    private static RingFraction DeterminantByElimination(MatrixRing ring, RingFraction[,] source)
    {
        var n = source.GetLength(0);
        if (n > SizeLimit(ring)) throw new Refusal($"A symbolic determinant is supported up to {SizeLimit(ring)} x {SizeLimit(ring)} for these entries.");
        var a = (RingFraction[,])source.Clone();
        var recording = ring.RecordConditions;
        ring.RecordConditions = false;
        try
        {
            if (TryBareiss(ring, a, out var exact)) return exact;
            var determinant = MatrixRing.FractionOf(Rational.One);
            for (var c = 0; c < n; c++)
            {
                var p = -1;
                for (var i = c; i < n; i++) if (!ring.IsZero(a[i, c])) { p = i; break; }
                if (p < 0) return MatrixRing.FractionOf(Rational.Zero);
                if (p != c)
                {
                    for (var j = 0; j < n; j++) (a[p, j], a[c, j]) = (a[c, j], a[p, j]);
                    determinant = ring.Negate(determinant);
                }
                determinant = ring.Multiply(determinant, a[c, c]);
                var inverse = ring.Invert(a[c, c]);
                for (var i = c + 1; i < n; i++)
                {
                    if (ring.IsZero(a[i, c])) continue;
                    var factor = ring.Multiply(a[i, c], inverse);
                    for (var j = c; j < n; j++) a[i, j] = ring.Subtract(a[i, j], ring.Multiply(factor, a[c, j]));
                }
            }
            return determinant;
        }
        finally { ring.RecordConditions = recording; }
    }

    /// <summary>
    /// Fraction-free (Bareiss) elimination: every intermediate entry is a minor of the matrix, so no fraction of polynomials grows. Only for entries that are
    /// polynomials without radicals or the imaginary unit; otherwise false and the caller eliminates in the fraction field.
    /// </summary>
    private static bool TryBareiss(MatrixRing ring, RingFraction[,] source, out RingFraction determinant)
    {
        determinant = default;
        var n = source.GetLength(0);
        var a = new SparsePolynomial[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var cell = ring.Normalize(source[i, j]);
                if (MatrixRing.HasAtoms(cell.Num) || !ring.IsConstant(cell.Den, out var scale)) return false;
                a[i, j] = cell.Num.Scale(Rational.One / scale);
            }
        var previous = MatrixRing.One;
        var negative = false;
        for (var k = 0; k < n - 1; k++)
        {
            if (a[k, k].IsZero)
            {
                var swap = -1;
                for (var i = k + 1; i < n; i++) if (!a[i, k].IsZero) { swap = i; break; }
                if (swap < 0) { determinant = MatrixRing.FractionOf(Rational.Zero); return true; }
                for (var j = 0; j < n; j++) (a[swap, j], a[k, j]) = (a[k, j], a[swap, j]);
                negative = !negative;
            }
            for (var i = k + 1; i < n; i++)
                for (var j = k + 1; j < n; j++)
                {
                    var numerator = ring.Reduce(a[i, j].Multiply(a[k, k])).Subtract(ring.Reduce(a[i, k].Multiply(a[k, j])));
                    if (!ring.TryDivide(numerator, previous, out var quotient)) return false;
                    a[i, j] = quotient;
                }
            previous = a[k, k];
        }
        var value = a[n - 1, n - 1];
        determinant = ring.Normalize(new RingFraction(negative ? value.Scale(new Rational(-1, 1)) : value, MatrixRing.One));
        return true;
    }

    private static RingFraction DeterminantByCofactors(MatrixRing ring, RingFraction[,] a)
    {
        var n = a.GetLength(0);
        if (n == 1) return a[0, 0];
        var sum = MatrixRing.FractionOf(Rational.Zero);
        for (var c = 0; c < n; c++)
        {
            if (ring.IsZero(a[0, c])) continue;
            var term = ring.Multiply(a[0, c], Determinant(ring, Minor(a, 0, c)));
            sum = c % 2 == 0 ? ring.Add(sum, term) : ring.Subtract(sum, term);
        }
        return sum;
    }

    private static RingFraction[,] Minor(RingFraction[,] a, int row, int column)
    {
        var n = a.GetLength(0);
        var result = new RingFraction[n - 1, n - 1];
        for (int i = 0, r = 0; i < n; i++)
        {
            if (i == row) continue;
            for (int j = 0, c = 0; j < n; j++) { if (j == column) continue; result[r, c++] = a[i, j]; }
            r++;
        }
        return result;
    }

    private static RingFraction[,] Adjugate(MatrixRing ring, RingFraction[,] a)
    {
        var n = a.GetLength(0);
        var result = new RingFraction[n, n];
        if (n == 1) { result[0, 0] = MatrixRing.FractionOf(Rational.One); return result; }
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var cofactor = Determinant(ring, Minor(a, i, j));
                result[j, i] = (i + j) % 2 == 0 ? cofactor : ring.Negate(cofactor);
            }
        return result;
    }

    private static RingFraction[,] Scaled(MatrixRing ring, RingFraction factor, RingFraction[,] a)
    {
        var result = new RingFraction[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < result.GetLength(0); i++) for (var j = 0; j < result.GetLength(1); j++) result[i, j] = ring.Multiply(factor, a[i, j]);
        return result;
    }

    private static RingFraction[,] Inverse(MatrixRing ring, RingFraction[,] a)
    {
        var n = a.GetLength(0);
        if (n > SizeLimit(ring)) throw new Refusal($"A symbolic inverse is supported up to {SizeLimit(ring)} x {SizeLimit(ring)} for these entries.");
        var determinant = Determinant(ring, a);
        if (ring.IsZero(determinant)) throw new Refusal("The matrix is singular: its determinant is exactly 0, so it has no inverse.");
        var reciprocal = ring.Invert(determinant);
        if (n <= CofactorLimit) return Scaled(ring, reciprocal, Adjugate(ring, a));
        var augmented = new RingFraction[n, 2 * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                augmented[i, j] = a[i, j];
                augmented[i, n + j] = MatrixRing.FractionOf(i == j ? Rational.One : Rational.Zero);
            }
        var recording = ring.RecordConditions;
        ring.RecordConditions = false;
        try { Eliminate(ring, augmented); }
        finally { ring.RecordConditions = recording; }
        var result = new RingFraction[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) result[i, j] = augmented[i, n + j];
        return result;
    }

    private static RingFraction[,] MatrixPower(MatrixRing ring, RingFraction[,] a, int exponent)
    {
        var n = a.GetLength(0);
        var baseValue = exponent < 0 ? Inverse(ring, a) : a;
        var result = Identity(n);
        for (var remaining = Math.Abs(exponent); remaining > 0; remaining >>= 1)
        {
            if ((remaining & 1) != 0) result = Multiply(ring, result, baseValue);
            if (remaining > 1) baseValue = Multiply(ring, baseValue, baseValue);
        }
        return result;
    }

    private static int PowerLimit(MatrixRing ring) => ring.HasFreeSymbols ? 64 : 4096;

    private static SymbolicResult? Guard(Func<SymbolicResult?> body, string operation)
    {
        try { return body(); }
        catch (Refusal refusal) { return SymbolicResult.Failed(refusal.Message, operation); }
        catch (ArgumentException exception) { return SymbolicResult.Failed(exception.Message, operation); }
        catch (InvalidOperationException) { return SymbolicResult.Failed("The exact result is larger than the symbolic limits allow.", operation); }
    }

    // ---- operations -------------------------------------------------------------------------------------------------------------

    public static SymbolicResult? Determinant(ExpressionMatrix m)
    {
        if (!m.IsSquare) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        if (m.RowCount > SizeLimit(ring)) return null;
        return Guard(() => Finish(ring, ring.RenderFraction(Determinant(ring, cells)), LinearAlgebraOperations.Determinant), LinearAlgebraOperations.Determinant);
    }

    /// <summary>The determinant in canonical form, only when an entry has a radical or the imaginary unit (where cofactor expansion leaves sqrt(2) sqrt(3) unreduced); otherwise null.</summary>
    public static ExpressionNode? DeterminantWithRadicals(ExpressionMatrix m)
    {
        var ring = new MatrixRing();
        if (!m.IsSquare || !TryCells(ring, m, out var cells) || m.RowCount > SizeLimit(ring) || !ring.UsedRadicalOrImaginary) return null;
        try { return ring.Conditions.Count == 0 ? ring.RenderFraction(Determinant(ring, cells)) : null; }
        catch (ArgumentException) { return null; }
        catch (InvalidOperationException) { return null; }
    }

    public static SymbolicResult? Inverse(ExpressionMatrix m)
    {
        if (!m.IsSquare) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        return Guard(() => Finish(ring, ToNode(ring, Inverse(ring, cells)), LinearAlgebraOperations.Inverse), LinearAlgebraOperations.Inverse);
    }

    public static SymbolicResult? Rank(ExpressionMatrix m)
    {
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        return Guard(() =>
        {
            var pivots = Eliminate(ring, cells);
            var generic = ring.Conditions.Count > 0;
            return Finish(ring, Ex.Int(pivots.Length), LinearAlgebraOperations.Rank, generic ? ["generic-rank-for-the-symbolic-entries-on-the-listed-conditions"] : []);
        }, LinearAlgebraOperations.Rank);
    }

    public static SymbolicResult? RowReduce(ExpressionMatrix m)
    {
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        return Guard(() =>
        {
            Eliminate(ring, cells);
            return Finish(ring, ToNode(ring, cells), LinearAlgebraOperations.RowReduce);
        }, LinearAlgebraOperations.RowReduce);
    }

    public static SymbolicResult? NullSpace(ExpressionMatrix m)
    {
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        return Guard(() =>
        {
            var pivots = Eliminate(ring, cells);
            var free = Enumerable.Range(0, m.ColumnCount).Except(pivots).ToArray();
            if (free.Length == 0) return Finish(ring, ToVector(ring, Enumerable.Repeat(MatrixRing.FractionOf(Rational.Zero), m.ColumnCount)), LinearAlgebraOperations.NullSpace);
            var basis = new RingFraction[m.ColumnCount, free.Length];
            for (var k = 0; k < free.Length; k++)
                for (var i = 0; i < m.ColumnCount; i++)
                {
                    var pivotRow = Array.IndexOf(pivots, i);
                    basis[i, k] = i == free[k] ? MatrixRing.FractionOf(Rational.One) : pivotRow >= 0 ? ring.Negate(cells[pivotRow, free[k]]) : MatrixRing.FractionOf(Rational.Zero);
                }
            return Finish(ring, ToNode(ring, basis), LinearAlgebraOperations.NullSpace);
        }, LinearAlgebraOperations.NullSpace);
    }

    /// <summary>Gauss-Jordan elimination in place; the pivot columns. A pivot that is a nonconstant expression is taken to be nonzero and recorded as a condition.</summary>
    private static int[] Eliminate(MatrixRing ring, RingFraction[,] a)
    {
        var (rows, columns) = (a.GetLength(0), a.GetLength(1));
        var pivots = new List<int>();
        var r = 0;
        for (var c = 0; c < columns && r < rows; c++)
        {
            var p = -1;
            for (var i = r; i < rows; i++) if (!ring.IsZero(a[i, c])) { p = i; break; }
            if (p < 0) continue;
            if (p != r) for (var j = 0; j < columns; j++) (a[p, j], a[r, j]) = (a[r, j], a[p, j]);
            var inverse = ring.Invert(a[r, c]);
            for (var j = 0; j < columns; j++) a[r, j] = ring.Multiply(a[r, j], inverse);
            for (var i = 0; i < rows; i++)
            {
                if (i == r || ring.IsZero(a[i, c])) continue;
                var factor = a[i, c];
                for (var j = 0; j < columns; j++) a[i, j] = ring.Subtract(a[i, j], ring.Multiply(factor, a[r, j]));
            }
            pivots.Add(c);
            r++;
        }
        return [.. pivots];
    }

    /// <summary>Coefficients c_0 .. c_n of the monic characteristic polynomial (Faddeev-LeVerrier: M_k = A M_(k-1) + c_(n-k+1) I and c_(n-k) = -tr(A M_k) / k).</summary>
    private static RingFraction[] CharacteristicCoefficients(MatrixRing ring, RingFraction[,] cells)
    {
        var n = cells.GetLength(0);
        var coefficients = new RingFraction[n + 1];
        coefficients[n] = MatrixRing.FractionOf(Rational.One);
        var previous = new RingFraction[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) previous[i, j] = MatrixRing.FractionOf(Rational.Zero);
        for (var k = 1; k <= n; k++)
        {
            var step = Multiply(ring, cells, previous);
            for (var i = 0; i < n; i++) step[i, i] = ring.Add(step[i, i], coefficients[n - k + 1]);
            var product = Multiply(ring, cells, step);
            var trace = MatrixRing.FractionOf(Rational.Zero);
            for (var i = 0; i < n; i++) trace = ring.Add(trace, product[i, i]);
            coefficients[n - k] = ring.Multiply(ring.Negate(trace), MatrixRing.FractionOf(new Rational(1, k)));
            previous = step;
        }
        return coefficients;
    }

    /// <summary>The two roots of x^2 - trace x + determinant, as exactly as the entries allow.</summary>
    private static ExpressionNode[]? QuadraticRoots(MatrixRing ring, RingFraction trace, RingFraction determinant, List<string> rules)
    {
        var discriminant = ring.Subtract(ring.Multiply(trace, trace), ring.Multiply(MatrixRing.FractionOf(new Rational(4, 1)), determinant));
        var half = MatrixRing.FractionOf(new Rational(1, 2));
        ExpressionNode[] Pair(RingFraction carried) => [ring.RenderFraction(ring.Multiply(half, ring.Subtract(trace, carried))), ring.RenderFraction(ring.Multiply(half, ring.Add(trace, carried)))];
        if (ring.IsConstant(discriminant.Num, out var constant) && !MatrixRing.HasAtoms(discriminant.Num))
        {
            if (!ring.TryConvert(Ex.Fn("sqrt", Ex.Rat(constant)), out var carried)) return null;
            rules.Add("exact-roots-of-the-quadratic-characteristic-polynomial");
            return Pair(carried);
        }
        if (ring.TrySquareRoot(discriminant.Num, out var squareRoot) && discriminant.Den.Terms.Count == 1)
        {
            rules.Add("exact-roots-of-the-quadratic-characteristic-polynomial");
            return Pair(MatrixRing.FractionOf(squareRoot));
        }
        var traceNode = ring.RenderFraction(trace);
        var rootNode = Ex.Fn("sqrt", ring.RenderFraction(discriminant));
        rules.Add("quadratic-formula-with-the-discriminant-left-under-the-root");
        return [Ex.Div(Ex.Sub(traceNode, rootNode), Ex.Int(2)), Ex.Div(Ex.Add(traceNode, rootNode), Ex.Int(2))];
    }

    /// <summary>Strongly connected components of the pattern of nonzero entries: the eigenvalues of the matrix are those of each component's own principal submatrix.</summary>
    private static List<int[]> IrreducibleBlocks(MatrixRing ring, RingFraction[,] cells)
    {
        var n = cells.GetLength(0);
        var reach = new bool[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) reach[i, j] = i == j || !ring.IsZero(cells[i, j]);
        for (var k = 0; k < n; k++) for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) if (reach[i, k] && reach[k, j]) reach[i, j] = true;
        var blocks = new List<int[]>();
        var seen = new bool[n];
        for (var i = 0; i < n; i++)
        {
            if (seen[i]) continue;
            var members = Enumerable.Range(0, n).Where(j => reach[i, j] && reach[j, i]).ToArray();
            foreach (var j in members) seen[j] = true;
            blocks.Add(members);
        }
        return blocks;
    }

    /// <summary>Divides a monic polynomial (coefficients c_0 .. c_d) by (x - root) when the root is exact; otherwise null.</summary>
    private static RingFraction[]? Deflate(MatrixRing ring, RingFraction[] c, RingFraction root)
    {
        var d = c.Length - 1;
        var quotient = new RingFraction[d];
        quotient[d - 1] = c[d];
        for (var k = d - 1; k >= 1; k--) quotient[k - 1] = ring.Add(c[k], ring.Multiply(root, quotient[k]));
        return ring.IsZero(ring.Add(c[0], ring.Multiply(root, quotient[0]))) ? quotient : null;
    }

    /// <summary>Rational roots of a polynomial with rational coefficients, by the rational root theorem.</summary>
    private static IEnumerable<RingFraction> RationalRootCandidates(MatrixRing ring, RingFraction[] c)
    {
        var values = new Rational[c.Length];
        for (var k = 0; k < c.Length; k++)
        {
            if (MatrixRing.HasAtoms(c[k].Num) || MatrixRing.HasFreeVariables(c[k].Num) || MatrixRing.HasFreeVariables(c[k].Den) || !ring.IsConstant(c[k].Num, out var top) || !ring.IsConstant(c[k].Den, out var bottom)) yield break;
            values[k] = top / bottom;
        }
        var scale = values.Aggregate(BigInteger.One, static (acc, v) => acc / BigInteger.GreatestCommonDivisor(acc, v.Denominator) * v.Denominator);
        var integers = values.Select(v => (v * new Rational(scale, BigInteger.One)).Numerator).ToArray();
        var constant = BigInteger.Abs(integers[0]);
        var lead = BigInteger.Abs(integers[^1]);
        if (constant.IsZero) { yield return MatrixRing.FractionOf(Rational.Zero); constant = BigInteger.Abs(integers.FirstOrDefault(static v => !v.IsZero)); }
        if (constant.IsZero || constant > 1_000_000_000 || lead > 1_000_000) yield break;
        var numerators = Divisors(constant);
        var denominators = Divisors(lead);
        foreach (var p in numerators)
            foreach (var q in denominators)
            {
                if (BigInteger.GreatestCommonDivisor(p, q) != BigInteger.One) continue;
                yield return MatrixRing.FractionOf(new Rational(p, q));
                yield return MatrixRing.FractionOf(new Rational(-p, q));
            }
    }

    private static List<BigInteger> Divisors(BigInteger n)
    {
        var result = new List<BigInteger>();
        var limit = (long)Math.Sqrt((double)n) + 1;
        for (long d = 1; d <= limit; d++)
        {
            if (n % d != 0) continue;
            result.Add(d);
            if (d != (long)(n / d)) result.Add(n / d);
        }
        return result;
    }

    /// <summary>The three roots of the monic cubic c_0 + c_1 x + c_2 x^2 + x^3 by Cardano's formula: x = t - c_2 / 3 with t^3 + p t + q = 0, t = w^k C + w^-k (-p / 3C) and C the cube root of -q/2 +/- sqrt(q^2/4 + p^3/27).</summary>
    private static ExpressionNode[] CubicRoots(MatrixRing ring, RingFraction[] c, List<string> rules)
    {
        var third = MatrixRing.FractionOf(new Rational(1, 3));
        var shift = ring.Multiply(c[2], third);
        var p = ring.Subtract(c[1], ring.Multiply(ring.Multiply(c[2], c[2]), third));
        var cube = ring.Multiply(ring.Multiply(c[2], c[2]), c[2]);
        var q = ring.Add(ring.Subtract(ring.Multiply(cube, MatrixRing.FractionOf(new Rational(2, 27))), ring.Multiply(ring.Multiply(c[2], c[1]), third)), c[0]);
        var shiftNode = ring.RenderFraction(shift);
        if (ring.IsZero(p) && ring.IsZero(q))
        {
            rules.Add("triple-root-of-the-cubic-characteristic-polynomial");
            var triple = Ex.Neg(shiftNode);
            return [triple, triple, triple];
        }
        // the cube root in Cardano's formula is zero exactly when p = 0 (the two cube-root bases multiply to -p^3/27), so a symbolic p must stay nonzero
        if (MatrixRing.HasFreeVariables(p.Num)) ring.RequireNonzero(p.Num);
        var sqrt3 = Ex.Fn("sqrt", Ex.Int(3));
        var omega = Ex.Div(Ex.Add(Ex.Int(-1), Ex.Mul(Ex.Sym("i"), sqrt3)), Ex.Int(2));
        var omegaBar = Ex.Div(Ex.Sub(Ex.Int(-1), Ex.Mul(Ex.Sym("i"), sqrt3)), Ex.Int(2));
        if (ring.IsZero(p))
        {
            // t^3 = -q: the three cube roots of -q, with no square root to cancel
            var pure = Ex.Pow(ring.RenderFraction(ring.Negate(q)), Ex.Rat(new Rational(1, 3)));
            rules.Add("cube-roots-of-the-constant-term-of-the-cubic-characteristic-polynomial");
            return [Ex.Sub(pure, shiftNode), Ex.Sub(Ex.Mul(omega, pure), shiftNode), Ex.Sub(Ex.Mul(omegaBar, pure), shiftNode)];
        }
        var discriminant = ring.Add(ring.Multiply(ring.Multiply(q, q), MatrixRing.FractionOf(new Rational(1, 4))), ring.Multiply(ring.Multiply(ring.Multiply(p, p), p), MatrixRing.FractionOf(new Rational(1, 27))));
        var halfQ = ring.RenderFraction(ring.Multiply(q, MatrixRing.FractionOf(new Rational(1, 2))));
        var root = Ex.Fn("sqrt", ring.RenderFraction(discriminant));
        // when p = 0 and q > 0 the plus sign would make the cube root zero, so the minus branch is taken
        var negativeBranch = ring.IsConstant(q.Num, out var top) && ring.IsConstant(q.Den, out var bottom) && !MatrixRing.HasAtoms(q.Num) && top / bottom > Rational.Zero;
        var cubeRootBase = negativeBranch ? Ex.Sub(Ex.Neg(halfQ), root) : Ex.Add(Ex.Neg(halfQ), root);
        var cardano = Ex.Pow(cubeRootBase, Ex.Rat(new Rational(1, 3)));
        var partner = Ex.Div(Ex.Neg(ring.RenderFraction(ring.Multiply(p, third))), cardano);
        rules.Add("cardano-formula-for-the-cubic-characteristic-polynomial");
        return
        [
            Ex.Sub(Ex.Add(cardano, partner), shiftNode),
            Ex.Sub(Ex.Add(Ex.Mul(omega, cardano), Ex.Mul(omegaBar, partner)), shiftNode),
            Ex.Sub(Ex.Add(Ex.Mul(omegaBar, cardano), Ex.Mul(omega, partner)), shiftNode),
        ];
    }

    /// <summary>
    /// The four roots of the monic quartic c_0 + c_1 x + c_2 x^2 + c_3 x^3 + x^4 by Ferrari's method: x = y - c_3 / 4 with y^4 + p y^2 + q y + r = 0; for q = 0 a
    /// quadratic in y^2, otherwise a root m of the resolvent cubic m^3 + p m^2 + (p^2 / 4 - r) m - q^2 / 8 gives y = (s S +- sqrt(-2m - 2p - s S q / m)) / 2 with S = sqrt(2m).
    /// </summary>
    private static ExpressionNode[] QuarticRoots(MatrixRing ring, RingFraction[] c, List<string> rules)
    {
        static RingFraction K(long n, long d) => MatrixRing.FractionOf(new Rational(n, d));
        var c3 = c[3];
        var c3Squared = ring.Multiply(c3, c3);
        var shift = ring.Multiply(c3, K(1, 4));
        var p = ring.Subtract(c[2], ring.Multiply(c3Squared, K(3, 8)));
        var q = ring.Add(ring.Subtract(ring.Multiply(ring.Multiply(c3Squared, c3), K(1, 8)), ring.Multiply(ring.Multiply(c3, c[2]), K(1, 2))), c[1]);
        var r = ring.Add(ring.Subtract(ring.Add(c[0], ring.Multiply(ring.Multiply(c3Squared, c[2]), K(1, 16))), ring.Multiply(ring.Multiply(c3, c[1]), K(1, 4))), ring.Multiply(ring.Multiply(c3Squared, c3Squared), K(-3, 256)));
        var shiftNode = ring.RenderFraction(shift);
        var pNode = ring.RenderFraction(p);
        if (ring.IsZero(q))
        {
            var discriminant = ring.Subtract(ring.Multiply(p, p), ring.Multiply(K(4, 1), r));
            var rootD = Ex.Fn("sqrt", ring.RenderFraction(discriminant));
            var plus = Ex.Div(Ex.Add(Ex.Neg(pNode), rootD), Ex.Int(2));
            var minus = Ex.Div(Ex.Sub(Ex.Neg(pNode), rootD), Ex.Int(2));
            rules.Add("biquadratic-roots-of-the-quartic-characteristic-polynomial");
            return
            [
                Ex.Sub(Ex.Fn("sqrt", plus), shiftNode), Ex.Sub(Ex.Neg(Ex.Fn("sqrt", plus)), shiftNode),
                Ex.Sub(Ex.Fn("sqrt", minus), shiftNode), Ex.Sub(Ex.Neg(Ex.Fn("sqrt", minus)), shiftNode),
            ];
        }
        // a symbolic q that vanishes at some parameter value takes the biquadratic route there, so the general formula needs q != 0
        if (MatrixRing.HasFreeVariables(q.Num)) ring.RequireNonzero(q.Num);
        var resolvent = new[] { ring.Multiply(ring.Multiply(q, q), K(-1, 8)), ring.Subtract(ring.Multiply(ring.Multiply(p, p), K(1, 4)), r), p, K(1, 1) };
        ExpressionNode? m = null;
        foreach (var candidate in RationalRootCandidates(ring, resolvent))
        {
            if (ring.IsZero(candidate) || Deflate(ring, resolvent, candidate) is null) continue;
            m = ring.RenderFraction(candidate);
            break;
        }
        m ??= CubicRoots(ring, resolvent, rules)[0];
        var twoM = Ex.Mul(Ex.Int(2), m);
        var s = Ex.Fn("sqrt", twoM);
        var tail = Ex.Div(Ex.Mul(s, ring.RenderFraction(q)), m);
        var baseTerm = Ex.Sub(Ex.Neg(twoM), Ex.Mul(Ex.Int(2), pNode));
        var roots = new List<ExpressionNode>();
        foreach (var sign in new[] { 1, -1 })
        {
            var centre = sign == 1 ? s : Ex.Neg(s);
            var inner = Ex.Fn("sqrt", sign == 1 ? Ex.Sub(baseTerm, tail) : Ex.Add(baseTerm, tail));
            roots.Add(Ex.Sub(Ex.Div(Ex.Add(centre, inner), Ex.Int(2)), shiftNode));
            roots.Add(Ex.Sub(Ex.Div(Ex.Sub(centre, inner), Ex.Int(2)), shiftNode));
        }
        rules.Add("ferrari-formula-for-the-quartic-characteristic-polynomial");
        return [.. roots];
    }

    /// <summary>All eigenvalues of one irreducible block, or null when they need the roots of an irreducible polynomial of degree 3 or more.</summary>
    private static List<ExpressionNode>? BlockEigenvalues(MatrixRing ring, RingFraction[,] block, List<string> rules)
    {
        var size = block.GetLength(0);
        if (size == 1) return [ring.RenderFraction(block[0, 0])];
        if (size == 2)
        {
            var roots2 = QuadraticRoots(ring, ring.Add(block[0, 0], block[1, 1]), ring.Subtract(ring.Multiply(block[0, 0], block[1, 1]), ring.Multiply(block[0, 1], block[1, 0])), rules);
            return roots2 is null ? null : [.. roots2];
        }
        var polynomial = CharacteristicCoefficients(ring, block);
        var found = new List<ExpressionNode>();
        var candidates = Enumerable.Range(0, size).Select(i => block[i, i]).Concat(RationalRootCandidates(ring, polynomial)).ToList();
        for (var progress = true; progress && polynomial.Length - 1 > 2;)
        {
            progress = false;
            foreach (var candidate in candidates)
            {
                var reduced = Deflate(ring, polynomial, candidate);
                if (reduced is null) continue;
                found.Add(ring.RenderFraction(candidate));
                polynomial = reduced;
                progress = true;
                break;
            }
        }
        switch (polynomial.Length - 1)
        {
            case 2:
            {
                var roots = QuadraticRoots(ring, ring.Negate(polynomial[1]), polynomial[0], rules);
                if (roots is null) return null;
                found.AddRange(roots);
                break;
            }
            case 1:
                found.Add(ring.RenderFraction(ring.Negate(polynomial[0])));
                break;
            case 0:
                break;
            case 3:
                found.AddRange(CubicRoots(ring, polynomial, rules));
                break;
            case 4:
                found.AddRange(QuarticRoots(ring, polynomial, rules));
                break;
            default:
                return null;
        }
        rules.Add("roots-found-by-factoring-the-characteristic-polynomial");
        return found;
    }

    public static SymbolicResult? CharacteristicPolynomial(ExpressionMatrix m, ExpressionNode variable)
    {
        if (!m.IsSquare || variable is not SymbolExpression symbol) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        if (ring.IsRegistered(symbol.Name)) return SymbolicResult.Failed($"The variable {symbol.Name} also appears in the matrix; use another name.", LinearAlgebraOperations.CharacteristicPolynomial);
        if (cells.Cast<RingFraction>().Any(static c => !c.Den.Terms.Any(static t => t.Key.Exponents.Count == 0) || c.Den.Terms.Count != 1)) return null;
        return Guard(() =>
        {
            var n = m.RowCount;
            var x = ring.RegisterSymbol(symbol.Name, symbol);
            var coefficients = CharacteristicCoefficients(ring, cells);
            var polynomial = SparsePolynomial.Zero;
            var key = ring.KeyOf(symbol.Name);
            for (var k = 0; k <= n; k++)
            {
                var power = k == 0 ? SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One) : SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [key] = k }), Rational.One);
                polynomial = polynomial.Add(ring.Reduce(coefficients[k].Num.Multiply(power)));
            }
            return Finish(ring, ring.RenderPolynomial(polynomial, x), LinearAlgebraOperations.CharacteristicPolynomial);
        }, LinearAlgebraOperations.CharacteristicPolynomial);
    }

    public static SymbolicResult? Eigenvalues(ExpressionMatrix m)
    {
        if (!m.IsSquare) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        var n = m.RowCount;
        if (cells.Cast<RingFraction>().Any(static c => c.Den.Terms.Count != 1 || !c.Den.Terms.Keys.All(static k => k.Exponents.Count == 0))) return null;
        return Guard(() =>
        {
            var upper = true;
            var lower = true;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    if (i > j && !ring.IsZero(cells[i, j])) upper = false;
                    if (i < j && !ring.IsZero(cells[i, j])) lower = false;
                }
            if (upper || lower)
                return Finish(ring, ToVector(ring, Enumerable.Range(0, n).Select(i => cells[i, i])), LinearAlgebraOperations.Eigenvalues, "eigenvalues-of-a-triangular-matrix-are-its-diagonal");
            var rules = new List<string>();
            var values = new List<ExpressionNode>();
            foreach (var members in IrreducibleBlocks(ring, cells))
            {
                var block = new RingFraction[members.Length, members.Length];
                for (var i = 0; i < members.Length; i++) for (var j = 0; j < members.Length; j++) block[i, j] = cells[members[i], members[j]];
                var roots = BlockEigenvalues(ring, block, rules);
                if (roots is null) return SymbolicResult.Failed($"A {members.Length} x {members.Length} block of this matrix has a characteristic polynomial with no root among its diagonal entries or rational numbers, so its eigenvalues have no closed form here." + (members.Length >= 5 ? " A general polynomial of degree 5 or more has no solution in radicals (Abel-Ruffini), so only the numerical eigenvalues are available." : ""), LinearAlgebraOperations.Eigenvalues);
                values.AddRange(roots);
            }
            return Finish(ring, Ex.Fn("vector", [.. values]), LinearAlgebraOperations.Eigenvalues, [.. rules.Distinct()]);
        }, LinearAlgebraOperations.Eigenvalues);
    }


    public static SymbolicResult? Solve(ExpressionMatrix m, ExpressionNode b)
    {
        if (!m.IsSquare) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        var entries = b switch
        {
            FunctionExpression { Name: "vector" } v => v.Arguments.ToArray(),
            MatrixExpression { Columns: 1 } column => Enumerable.Range(0, column.Rows).Select(i => column[i, 0]).ToArray(),
            _ => null
        };
        if (entries is null) return SymbolicResult.Failed("The right-hand side must be vector(...) with one entry per row.", LinearAlgebraOperations.Solve);
        if (entries.Length != m.RowCount) return SymbolicResult.Failed("The right-hand side must be vector(...) with one entry per row.", LinearAlgebraOperations.Solve);
        var rhs = new RingFraction[entries.Length, 1];
        for (var i = 0; i < entries.Length; i++)
        {
            if (!ring.TryConvert(entries[i], out var entry)) return null;
            rhs[i, 0] = entry;
        }
        bool singular;
        try { singular = ring.IsZero(Determinant(ring, cells)); }
        catch (Refusal) { return null; }
        if (singular) return Guard(() => ParametricSolve(ring, cells, rhs), LinearAlgebraOperations.Solve);
        return Guard(() =>
        {
            var solution = Multiply(ring, Inverse(ring, cells), rhs);
            return Finish(ring, ToVector(ring, Enumerable.Range(0, entries.Length).Select(i => solution[i, 0])), LinearAlgebraOperations.Solve, "unique-solution-by-the-adjugate-formula");
        }, LinearAlgebraOperations.Solve);
    }

    /// <summary>A singular square system: a particular solution plus a parameter for each free variable, or the statement that the system contradicts itself.</summary>
    private static SymbolicResult ParametricSolve(MatrixRing ring, RingFraction[,] cells, RingFraction[,] rhs)
    {
        var n = cells.GetLength(0);
        var augmented = new RingFraction[n, n + 1];
        for (var i = 0; i < n; i++) { for (var j = 0; j < n; j++) augmented[i, j] = cells[i, j]; augmented[i, n] = rhs[i, 0]; }
        var pivots = Eliminate(ring, augmented);
        if (pivots.Contains(n)) return SymbolicResult.Failed("The system is inconsistent: the reduced system contradicts itself (for symbol values that keep its pivots nonzero).", LinearAlgebraOperations.Solve);
        var free = Enumerable.Range(0, n).Except(pivots).ToArray();
        var baseName = "t";
        var names = free.Length == 1 ? new[] { baseName } : Enumerable.Range(1, free.Length).Select(k => baseName + k).ToArray();
        while (names.Any(ring.IsRegistered)) names = [.. names.Select(static name => name + "_")];
        var entries = new ExpressionNode[n];
        for (var i = 0; i < n; i++)
        {
            var row = Array.IndexOf(pivots, i);
            ExpressionNode sum = row >= 0 ? ring.RenderFraction(augmented[row, n]) : LiteralExpression.Integer(0);
            for (var k = 0; k < free.Length; k++)
            {
                var coefficient = i == free[k] ? MatrixRing.FractionOf(Rational.One) : row >= 0 ? ring.Negate(augmented[row, free[k]]) : MatrixRing.FractionOf(Rational.Zero);
                if (ring.IsZero(coefficient)) continue;
                sum = Ex.Add(sum, Ex.Mul(ring.RenderFraction(coefficient), Ex.Sym(names[k])));
            }
            entries[i] = Ex.SimplifyKeeping(sum, []);
        }
        return Finish(ring, Ex.Fn("vector", entries), LinearAlgebraOperations.Solve, "parametric-solution-set", "parameters-" + string.Join("-", names) + "-range-over-the-reals");
    }

    public static SymbolicResult? Power(ExpressionMatrix m, ExpressionNode exponent)
    {
        if (!m.IsSquare) return null;
        var ring = new MatrixRing();
        if (!TryCells(ring, m, out var cells)) return null;
        if (!Ex.TryRational(exponent, out var n) || n.Denominator != BigInteger.One) return null;
        if (BigInteger.Abs(n.Numerator) > PowerLimit(ring)) return null;
        return Guard(() => Finish(ring, ToNode(ring, MatrixPower(ring, cells, (int)n.Numerator)), LinearAlgebraOperations.Power), LinearAlgebraOperations.Power);
    }

    // ---- matrix arithmetic ------------------------------------------------------------------------------------------------------

    /// <summary>An expression that mixes matrices with the operators and with det, inv, transpose, trace, matmul and mpow, over entries outside the rational numbers.</summary>
    public static SymbolicResult? Arithmetic(ExpressionNode expression, string operation)
    {
        var ring = new MatrixRing();
        return Guard(() =>
        {
            if (expression is FunctionExpression { Name: "norm", Arguments.Length: 1 } norm && Evaluate(ring, norm.Arguments[0]) is { IsVector: true } vector)
            {
                if (vector.Cells.Cast<RingFraction>().Any(static c => c.Num.Terms.Keys.Any(static m => m.Exponents.ContainsKey("u")))) throw new Refusal("The norm of a vector with the imaginary unit needs the conjugate; use the complex norm.");
                var square = Dot(ring, vector, vector);
                return ring.IsConstant(square.Num, out var top) && ring.IsConstant(square.Den, out var bottom) && ring.TryConvert(Ex.Fn("sqrt", Ex.Rat(top / bottom)), out var exact)
                    ? Finish(ring, ring.RenderFraction(exact), operation)
                    : Finish(ring, Ex.Fn("sqrt", ring.RenderFraction(square)), operation);
            }
            var value = Evaluate(ring, expression);
            if (value is null) return null;
            var node = value.IsScalar ? ring.RenderFraction(value.Cells[0, 0])
                : value.IsVector ? ToVector(ring, Enumerable.Range(0, value.Rows).Select(i => value.Cells[i, 0]))
                : ToNode(ring, value.Cells);
            return Finish(ring, node, operation);
        }, operation);
    }

    private static Value? Evaluate(MatrixRing ring, ExpressionNode node)
    {
        switch (node)
        {
            case MatrixExpression matrix:
            {
                var rows = ExpressionMatrix.FromRows(Enumerable.Range(0, matrix.Rows).Select(i => Enumerable.Range(0, matrix.Columns).Select(j => matrix[i, j])));
                if (!TryCells(ring, rows, out var cells)) throw new Refusal(ring.Failure ?? "An entry is outside the supported domain.");
                return new(cells, false);
            }
            case FunctionExpression { Name: "vector" } vector when vector.Arguments.Length > 0:
            {
                var cells = new RingFraction[vector.Arguments.Length, 1];
                for (var i = 0; i < cells.GetLength(0); i++)
                {
                    if (!ring.TryConvert(vector.Arguments[i], out var entry)) throw new Refusal(ring.Failure ?? "An entry is outside the supported domain.");
                    cells[i, 0] = entry;
                }
                return new(cells, false, true);
            }
            case UnaryExpression { Operator: "-", Operand: var operand }:
            {
                var inner = Evaluate(ring, operand);
                return inner is null ? null : inner with { Cells = Scaled(ring, MatrixRing.FractionOf(new Rational(-1, 1)), inner.Cells) };
            }
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" or "^" } binary when MentionsMatrix(binary):
                return EvaluateBinary(ring, binary);
            case FunctionExpression call when MentionsMatrix(call):
                return EvaluateCall(ring, call);
            default:
                if (MentionsMatrix(node)) return null;
                if (!ring.TryConvert(node, out var scalar)) throw new Refusal(ring.Failure ?? "The value is outside the supported domain.");
                return new(new[,] { { scalar } }, true);
        }
    }

    private static bool MentionsMatrix(ExpressionNode node) => node switch
    {
        MatrixExpression => true,
        FunctionExpression { Name: "vector" } => true,
        FunctionExpression call => call.Arguments.Any(MentionsMatrix),
        BinaryExpression binary => MentionsMatrix(binary.Left) || MentionsMatrix(binary.Right),
        UnaryExpression unary => MentionsMatrix(unary.Operand),
        _ => false
    };

    private static Value? EvaluateBinary(MatrixRing ring, BinaryExpression binary)
    {
        if (binary.Operator == "^")
        {
            var baseValue = Evaluate(ring, binary.Left);
            if (baseValue is null) return null;
            if (!Ex.TryRational(binary.Right, out var exponent) || exponent.Denominator != BigInteger.One || BigInteger.Abs(exponent.Numerator) > PowerLimit(ring)) throw new Refusal("A matrix power needs a whole-number exponent within the limit.");
            if (baseValue.IsVector) throw new Refusal("A vector has no power.");
            if (baseValue.IsScalar) return new(new[,] { { ring.Power(baseValue.Cells[0, 0], (int)exponent.Numerator) } }, true);
            if (baseValue.Rows != baseValue.Columns) throw new Refusal("Only a square matrix has a power.");
            return new(MatrixPower(ring, baseValue.Cells, (int)exponent.Numerator), false);
        }
        var left = Evaluate(ring, binary.Left);
        var right = Evaluate(ring, binary.Right);
        if (left is null || right is null) return null;
        switch (binary.Operator)
        {
            case "+" or "-":
            {
                if (left.IsScalar != right.IsScalar || left.IsVector != right.IsVector || left.Rows != right.Rows || left.Columns != right.Columns)
                    throw new Refusal("These two cannot be added: a matrix, a vector and a number must each be added to its own kind and size.");
                var sign = binary.Operator == "-";
                var result = new RingFraction[left.Rows, left.Columns];
                for (var i = 0; i < left.Rows; i++) for (var j = 0; j < left.Columns; j++) result[i, j] = sign ? ring.Subtract(left.Cells[i, j], right.Cells[i, j]) : ring.Add(left.Cells[i, j], right.Cells[i, j]);
                return new(result, left.IsScalar, left.IsVector);
            }
            case "*":
                if (left.IsScalar) return right with { Cells = Scaled(ring, left.Cells[0, 0], right.Cells) };
                if (right.IsScalar) return left with { Cells = Scaled(ring, right.Cells[0, 0], left.Cells) };
                if (left.IsVector) throw new Refusal("Two vectors are not multiplied with *. Use dot(a, b) or cross(a, b).");
                if (right.IsVector)
                {
                    if (left.Columns != right.Rows) throw new Refusal("The matrix and the vector do not have matching sizes.");
                    return new(Multiply(ring, left.Cells, right.Cells), false, true);
                }
                if (left.Columns != right.Rows) throw new Refusal($"A {left.Rows} by {left.Columns} matrix cannot be multiplied by a {right.Rows} by {right.Columns} matrix.");
                return new(Multiply(ring, left.Cells, right.Cells), false);
            default:
                if (!right.IsScalar) throw new Refusal("A matrix can only be divided by a nonzero number or expression.");
                return left with { Cells = Scaled(ring, ring.Invert(right.Cells[0, 0]), left.Cells) };
        }
    }

    private static RingFraction Dot(MatrixRing ring, Value a, Value b)
    {
        var sum = MatrixRing.FractionOf(Rational.Zero);
        for (var i = 0; i < a.Rows; i++) sum = ring.Add(sum, ring.Multiply(a.Cells[i, 0], b.Cells[i, 0]));
        return sum;
    }

    private static Value? EvaluateCall(MatrixRing ring, FunctionExpression call)
    {
        var arguments = call.Arguments.Select(a => Evaluate(ring, a)).ToArray();
        if (arguments.Any(static a => a is null)) return null;
        var first = arguments.Length > 0 ? arguments[0]! : null;
        static Value Scalar(RingFraction f) => new(new[,] { { f } }, true);
        static bool Plain(Value? v) => v is { IsScalar: false, IsVector: false };
        switch (call.Name.ToLowerInvariant(), arguments.Length)
        {
            case ("dot", 2) when arguments[0]!.IsVector && arguments[1]!.IsVector && arguments[0]!.Rows == arguments[1]!.Rows:
                return Scalar(Dot(ring, arguments[0]!, arguments[1]!));
            case ("cross", 2) when arguments[0]!.IsVector && arguments[1]!.IsVector && arguments[0]!.Rows == 3 && arguments[1]!.Rows == 3:
            {
                RingFraction C(int i) => arguments[0]!.Cells[i, 0];
                RingFraction D(int i) => arguments[1]!.Cells[i, 0];
                RingFraction Part(int a, int b) => ring.Subtract(ring.Multiply(C(a), D(b)), ring.Multiply(C(b), D(a)));
                var cells = new RingFraction[3, 1];
                (cells[0, 0], cells[1, 0], cells[2, 0]) = (Part(1, 2), Part(2, 0), Part(0, 1));
                return new(cells, false, true);
            }
            case ("norm", 1) when first!.IsVector:
            {
                var square = Dot(ring, first, first);
                if (first.Cells.Cast<RingFraction>().Any(static c => c.Num.Terms.Keys.Any(static m => m.Exponents.ContainsKey("u")))) throw new Refusal("The norm of a vector with the imaginary unit needs the conjugate; use the complex norm.");
                if (ring.IsConstant(square.Num, out var top) && ring.IsConstant(square.Den, out var bottom) && ring.TryConvert(Ex.Fn("sqrt", Ex.Rat(top / bottom)), out var exact)) return Scalar(exact);
                throw new Refusal("The norm of a vector with symbols is a square root of a sum of squares and is only given on its own, not inside a larger expression.");
            }
            case ("transpose", 1) when Plain(first):
                return new(Transposed(first!.Cells), false);
            case ("trace", 1) when Plain(first) && first!.Rows == first.Columns:
            {
                var sum = MatrixRing.FractionOf(Rational.Zero);
                for (var i = 0; i < first.Rows; i++) sum = ring.Add(sum, first.Cells[i, i]);
                return Scalar(sum);
            }
            case ("determinant" or "det", 1) when Plain(first) && first!.Rows == first.Columns:
                if (first.Rows > SizeLimit(ring)) throw new Refusal($"A symbolic determinant is supported up to {SizeLimit(ring)} x {SizeLimit(ring)} for these entries.");
                return Scalar(Determinant(ring, first.Cells));
            case ("inverse" or "inv", 1) when Plain(first) && first!.Rows == first.Columns:
                return new(Inverse(ring, first.Cells), false);
            case ("matmul", 2) when Plain(arguments[0]) && Plain(arguments[1]):
                if (arguments[0]!.Columns != arguments[1]!.Rows) throw new Refusal($"A {arguments[0]!.Rows} by {arguments[0]!.Columns} matrix cannot be multiplied by a {arguments[1]!.Rows} by {arguments[1]!.Columns} matrix.");
                return new(Multiply(ring, arguments[0]!.Cells, arguments[1]!.Cells), false);
            case ("mpow", 2) when Plain(arguments[0]) && arguments[0]!.Rows == arguments[0]!.Columns && arguments[1]!.IsScalar:
                if (!Ex.TryRational(call.Arguments[1], out var exponent) || exponent.Denominator != BigInteger.One || BigInteger.Abs(exponent.Numerator) > PowerLimit(ring)) throw new Refusal("A matrix power needs a whole-number exponent within the limit.");
                return new(MatrixPower(ring, arguments[0]!.Cells, (int)exponent.Numerator), false);
            default:
                return null;
        }
    }
}
