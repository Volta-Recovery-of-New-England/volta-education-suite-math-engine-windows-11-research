using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// A rectangular matrix over the rationals. Every operation here is exact: no step rounds, so zero pivots, rank and singularity are mathematical decisions.
/// Supported scalar domain: the field of rational numbers. Resource bound: the dimension limit in <see cref="MaximumDimension"/>.
/// </summary>
public sealed class ExactMatrix : IEquatable<ExactMatrix>
{
    public const int MaximumDimension = 4096;
    public const int MinimalPolynomialDimension = 16;

    private readonly Rational[] _entries;

    public ExactMatrix(int rows, int columns, IEnumerable<Rational> entries)
    {
        if (rows < 1 || columns < 1) throw new ArgumentException("A matrix needs at least one row and one column.");
        if (rows > MaximumDimension || columns > MaximumDimension) throw new ArgumentException("The matrix is larger than the supported dimension bound.");
        _entries = entries.ToArray();
        if (_entries.Length != rows * columns) throw new ArgumentException("The entry count does not match the dimensions.");
        Rows = rows;
        Columns = columns;
    }

    public int Rows { get; }
    public int Columns { get; }
    public bool IsSquare => Rows == Columns;
    public Rational this[int row, int column] => _entries[row * Columns + column];

    public static ExactMatrix FromRows(params long[][] rows) => FromRows(rows.Select(static r => r.Select(static v => new Rational(v, 1)).ToArray()).ToArray());

    public static ExactMatrix FromRows(Rational[][] rows)
    {
        if (rows.Length == 0 || rows.Any(r => r.Length != rows[0].Length)) throw new ArgumentException("The rows must be rectangular and nonempty.");
        return new(rows.Length, rows[0].Length, rows.SelectMany(static r => r));
    }

    public static ExactMatrix Identity(int size) => new(size, size, Enumerable.Range(0, size * size).Select(i => i / size == i % size ? Rational.One : Rational.Zero));
    public static ExactMatrix Zero(int rows, int columns) => new(rows, columns, Enumerable.Repeat(Rational.Zero, rows * columns));

    public Rational[][] ToArrays() => Enumerable.Range(0, Rows).Select(i => Enumerable.Range(0, Columns).Select(j => this[i, j]).ToArray()).ToArray();

    public double[][] ToDoubles() => Enumerable.Range(0, Rows).Select(i => Enumerable.Range(0, Columns).Select(j => ToDouble(this[i, j])).ToArray()).ToArray();

    public static double ToDouble(Rational value) => value.ToDouble();

    public bool Equals(ExactMatrix? other) => other is not null && Rows == other.Rows && Columns == other.Columns && _entries.AsSpan().SequenceEqual(other._entries);
    public override bool Equals(object? obj) => Equals(obj as ExactMatrix);
    public override int GetHashCode() => HashCode.Combine(Rows, Columns, _entries.Length == 0 ? 0 : _entries[0].GetHashCode());

    public override string ToString() => "[" + string.Join("; ", Enumerable.Range(0, Rows).Select(i => string.Join(", ", Enumerable.Range(0, Columns).Select(j => this[i, j].ToString())))) + "]";

    // ---- arithmetic -------------------------------------------------------------------------------------------------------------------------------

    public static ExactMatrix operator +(ExactMatrix a, ExactMatrix b) { RequireSame(a, b); return Build(a.Rows, a.Columns, (i, j) => a[i, j] + b[i, j]); }
    public static ExactMatrix operator -(ExactMatrix a, ExactMatrix b) { RequireSame(a, b); return Build(a.Rows, a.Columns, (i, j) => a[i, j] - b[i, j]); }
    public static ExactMatrix operator *(Rational s, ExactMatrix a) => Build(a.Rows, a.Columns, (i, j) => s * a[i, j]);

    public static ExactMatrix operator *(ExactMatrix a, ExactMatrix b)
    {
        if (a.Columns != b.Rows) throw new ArgumentException($"Cannot multiply a {a.Rows}x{a.Columns} matrix by a {b.Rows}x{b.Columns} matrix.");
        return Build(a.Rows, b.Columns, (i, j) =>
        {
            var sum = Rational.Zero;
            for (var k = 0; k < a.Columns; k++) sum += a[i, k] * b[k, j];
            return sum;
        });
    }

    private static void RequireSame(ExactMatrix a, ExactMatrix b)
    {
        if (a.Rows != b.Rows || a.Columns != b.Columns) throw new ArgumentException("The matrices must have the same dimensions.");
    }

    private static ExactMatrix Build(int rows, int columns, Func<int, int, Rational> entry)
    {
        var data = new Rational[rows * columns];
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) data[i * columns + j] = entry(i, j);
        return new(rows, columns, data);
    }

    public ExactMatrix Transpose() => Build(Columns, Rows, (i, j) => this[j, i]);

    public Rational Trace()
    {
        if (!IsSquare) throw new InvalidOperationException("The trace is defined only for square matrices.");
        var sum = Rational.Zero;
        for (var i = 0; i < Rows; i++) sum += this[i, i];
        return sum;
    }

    /// <summary>Nonnegative integer powers by repeated squaring; a negative exponent goes through the verified inverse.</summary>
    public LinearOutcome<ExactMatrix> Power(int exponent)
    {
        if (!IsSquare) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.NotSquare, "power", "Only square matrices have powers.");
        if (Math.Abs((long)exponent) > 4096) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.ResourceLimit, "power", "The exponent is larger than the supported bound of 4096.");
        var baseMatrix = this;
        if (exponent < 0)
        {
            var inverse = Inverse();
            if (!inverse.IsOk) return LinearOutcome<ExactMatrix>.Fail(inverse.Status, "power", "A negative power needs an invertible matrix.");
            baseMatrix = inverse.Value!;
            exponent = -exponent;
        }
        var result = Identity(Rows);
        var factor = baseMatrix;
        while (exponent > 0)
        {
            if ((exponent & 1) == 1) result *= factor;
            exponent >>= 1;
            if (exponent > 0) factor *= factor;
        }
        return LinearOutcome<ExactMatrix>.Ok(result, "exponentiation-by-squaring", LinearExactness.Exact);
    }

    // ---- elimination ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The result of row reduction: the reduced matrix, where the pivots are, the sign and scale bookkeeping for the determinant, and the replayable steps.</summary>
    public sealed record Reduction(ExactMatrix Matrix, ImmutableArray<int> PivotColumns, ImmutableArray<RowOperation> Operations, Rational DeterminantFactor)
    {
        public int Rank => PivotColumns.Length;
    }

    /// <summary>Row echelon form with the first nonzero entry of each row as the pivot (not scaled to 1). Pivot choice is the first nonzero entry in the column.</summary>
    public Reduction RowEchelon() => Reduce(reduced: false);

    /// <summary>Reduced row echelon form: pivots are 1 and are the only nonzero entry in their columns. Unique for a given matrix over the rationals.</summary>
    public Reduction ReducedRowEchelon() => Reduce(reduced: true);

    private Reduction Reduce(bool reduced)
    {
        var m = ToArrays();
        var operations = ImmutableArray.CreateBuilder<RowOperation>();
        var pivots = ImmutableArray.CreateBuilder<int>();
        var factor = Rational.One;
        var row = 0;
        for (var column = 0; column < Columns && row < Rows; column++)
        {
            var pivotRow = -1;
            for (var r = row; r < Rows; r++) if (m[r][column].Numerator != BigInteger.Zero) { pivotRow = r; break; }
            if (pivotRow < 0) continue;
            if (pivotRow != row)
            {
                (m[row], m[pivotRow]) = (m[pivotRow], m[row]);
                operations.Add(new(RowOperationKind.Swap, row, pivotRow, Rational.One));
                factor = -factor;
            }
            if (reduced && m[row][column] != Rational.One)
            {
                var scale = Rational.One / m[row][column];
                for (var c = 0; c < Columns; c++) m[row][c] *= scale;
                operations.Add(new(RowOperationKind.Scale, row, row, scale));
                factor *= Rational.One / scale;
            }
            for (var r = reduced ? 0 : row + 1; r < Rows; r++)
            {
                if (r == row || m[r][column].Numerator == BigInteger.Zero) continue;
                var multiple = -(m[r][column] / m[row][column]);
                for (var c = 0; c < Columns; c++) m[r][c] += multiple * m[row][c];
                operations.Add(new(RowOperationKind.AddMultiple, r, row, multiple));
            }
            pivots.Add(column);
            row++;
        }
        return new(FromRows(m), pivots.ToImmutable(), operations.ToImmutable(), factor);
    }

    public static ExactMatrix Apply(ExactMatrix matrix, RowOperation operation)
    {
        var m = matrix.ToArrays();
        switch (operation.Kind)
        {
            case RowOperationKind.Swap: (m[operation.Target], m[operation.Source]) = (m[operation.Source], m[operation.Target]); break;
            case RowOperationKind.Scale:
                if (operation.Factor.Numerator == BigInteger.Zero) throw new ArgumentException("A row cannot be scaled by zero.");
                for (var c = 0; c < matrix.Columns; c++) m[operation.Target][c] *= operation.Factor;
                break;
            default:
                for (var c = 0; c < matrix.Columns; c++) m[operation.Target][c] += operation.Factor * m[operation.Source][c];
                break;
        }
        return FromRows(m);
    }

    // ---- properties -------------------------------------------------------------------------------------------------------------------------------

    public int Rank() => RowEchelon().Rank;
    public int Nullity() => Columns - Rank();

    public LinearOutcome<Rational> Determinant()
    {
        if (!IsSquare) return LinearOutcome<Rational>.Fail(LinearStatus.NotSquare, "determinant", "The determinant is defined only for square matrices.");
        var reduction = RowEchelon();
        if (reduction.Rank < Rows) return LinearOutcome<Rational>.Ok(Rational.Zero, "fraction-free-elimination", LinearExactness.Exact);
        var product = reduction.DeterminantFactor;
        for (var i = 0; i < Rows; i++) product *= reduction.Matrix[i, i];
        return LinearOutcome<Rational>.Ok(product, "fraction-free-elimination", LinearExactness.Exact);
    }

    public LinearOutcome<ExactMatrix> Inverse()
    {
        if (!IsSquare) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.NotSquare, "inverse", "Only square matrices have inverses.");
        var augmented = Build(Rows, 2 * Rows, (i, j) => j < Rows ? this[i, j] : (j - Rows == i ? Rational.One : Rational.Zero));
        var reduction = augmented.ReducedRowEchelon();
        if (reduction.PivotColumns.Length < Rows || reduction.PivotColumns[Rows - 1] >= Rows)
            return LinearOutcome<ExactMatrix>.Fail(LinearStatus.Singular, "inverse", "The matrix is singular, so it has no inverse.");
        return LinearOutcome<ExactMatrix>.Ok(Build(Rows, Rows, (i, j) => reduction.Matrix[i, Rows + j]), "gauss-jordan", LinearExactness.Exact);
    }

    /// <summary>A basis of the solutions of Ax = 0, one vector per free column, read from the reduced row echelon form.</summary>
    public ImmutableArray<ImmutableArray<Rational>> NullSpaceBasis()
    {
        var reduction = ReducedRowEchelon();
        var free = Enumerable.Range(0, Columns).Where(c => !reduction.PivotColumns.Contains(c)).ToArray();
        var basis = ImmutableArray.CreateBuilder<ImmutableArray<Rational>>();
        foreach (var f in free)
        {
            var v = new Rational[Columns];
            Array.Fill(v, Rational.Zero);
            v[f] = Rational.One;
            for (var p = 0; p < reduction.PivotColumns.Length; p++) v[reduction.PivotColumns[p]] = -reduction.Matrix[p, f];
            basis.Add([.. v]);
        }
        return basis.ToImmutable();
    }

    /// <summary>The columns of the original matrix at the pivot positions: a basis of the column space.</summary>
    public ImmutableArray<ImmutableArray<Rational>> ColumnSpaceBasis()
        => [.. RowEchelon().PivotColumns.Select(c => Enumerable.Range(0, Rows).Select(i => this[i, c]).ToImmutableArray())];

    /// <summary>The nonzero rows of the reduced row echelon form: a basis of the row space (these are transformed rows, not original rows).</summary>
    public ImmutableArray<ImmutableArray<Rational>> RowSpaceBasis()
    {
        var reduction = ReducedRowEchelon();
        return [.. Enumerable.Range(0, reduction.Rank).Select(i => Enumerable.Range(0, Columns).Select(j => reduction.Matrix[i, j]).ToImmutableArray())];
    }

    // ---- linear systems ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves Ax = b. The structure keeps the particular solution, the free-variable basis and the row operations, or names the contradiction row.</summary>
    public LinearSolution Solve(IReadOnlyList<Rational> b)
    {
        if (b.Count != Rows) throw new ArgumentException("The right-hand side must have one entry per row.");
        var augmented = Build(Rows, Columns + 1, (i, j) => j < Columns ? this[i, j] : b[i]);
        var reduction = augmented.ReducedRowEchelon();
        var pivots = reduction.PivotColumns;
        if (pivots.Contains(Columns))
        {
            var row = pivots.IndexOf(Columns);
            return new(SolutionKind.Inconsistent, [], [], [.. pivots], [], reduction.Operations, row);
        }
        var free = Enumerable.Range(0, Columns).Where(c => !pivots.Contains(c)).ToImmutableArray();
        var particular = new Rational[Columns];
        Array.Fill(particular, Rational.Zero);
        for (var p = 0; p < pivots.Length; p++) particular[pivots[p]] = reduction.Matrix[p, Columns];
        return new(free.Length == 0 ? SolutionKind.Unique : SolutionKind.Parameterized, [.. particular], NullSpaceBasis(), [.. pivots], free, reduction.Operations, null);
    }

    /// <summary>Solves AX = B for several right-hand sides with one elimination, keeping each column's identity.</summary>
    public IReadOnlyList<LinearSolution> SolveMany(ExactMatrix b)
    {
        if (b.Rows != Rows) throw new ArgumentException("The right-hand sides must have one entry per row.");
        return [.. Enumerable.Range(0, b.Columns).Select(c => Solve([.. Enumerable.Range(0, Rows).Select(i => b[i, c])]))];
    }

    /// <summary>Multiplies the matrix by a solution and returns whether it reproduces b exactly (the exact residual is zero).</summary>
    public bool Verify(LinearSolution solution, IReadOnlyList<Rational> b)
    {
        if (solution.Kind == SolutionKind.Inconsistent) return false;
        bool Holds(IReadOnlyList<Rational> x, bool homogeneous)
        {
            for (var i = 0; i < Rows; i++)
            {
                var sum = Rational.Zero;
                for (var j = 0; j < Columns; j++) sum += this[i, j] * x[j];
                if (sum != (homogeneous ? Rational.Zero : b[i])) return false;
            }
            return true;
        }
        return Holds(solution.Particular, false) && solution.FreeBasis.All(v => Holds(v, true));
    }

    // ---- polynomials and spectra -----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The characteristic polynomial det(xI - A) as coefficients from the constant term up, by the Faddeev-LeVerrier recurrence. The leading coefficient is 1.
    /// </summary>
    public LinearOutcome<ImmutableArray<Rational>> CharacteristicPolynomial()
    {
        if (!IsSquare) return LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.NotSquare, "characteristic-polynomial", "Only square matrices have a characteristic polynomial.");
        var n = Rows;
        var coefficients = new Rational[n + 1];
        coefficients[n] = Rational.One;
        var m = Zero(n, n);
        for (var k = 1; k <= n; k++)
        {
            m = this * m + (coefficients[n - k + 1] * Identity(n));
            coefficients[n - k] = -((this * m).Trace()) / new Rational(k, 1);
        }
        return LinearOutcome<ImmutableArray<Rational>>.Ok([.. coefficients], "faddeev-leverrier", LinearExactness.Exact);
    }

    /// <summary>Evaluates a polynomial (constant term first) at this matrix with Horner's rule.</summary>
    public ExactMatrix EvaluatePolynomial(IReadOnlyList<Rational> coefficients)
    {
        if (!IsSquare) throw new InvalidOperationException("Only square matrices can be substituted into a polynomial.");
        var result = Zero(Rows, Rows);
        for (var k = coefficients.Count - 1; k >= 0; k--) result = this * result + (coefficients[k] * Identity(Rows));
        return result;
    }

    /// <summary>
    /// The minimal polynomial found as the first linear dependence among I, A, A^2, ... (solved exactly). Bounded by the dimension, so it always exists for a
    /// square rational matrix.
    /// </summary>
    public LinearOutcome<ImmutableArray<Rational>> MinimalPolynomial()
    {
        if (!IsSquare) return LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.NotSquare, "minimal-polynomial", "Only square matrices have a minimal polynomial.");
        if (Rows > MinimalPolynomialDimension) return LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.ResourceLimit, "minimal-polynomial", "The minimal polynomial is supported up to dimension " + MinimalPolynomialDimension + ".");
        var n = Rows;
        var powers = new List<ExactMatrix> { Identity(n) };
        for (var degree = 1; degree <= n; degree++)
        {
            powers.Add(powers[^1] * this);
            // columns = flattened powers 0..degree-1, right-hand side = flattened power `degree`
            var system = Build(n * n, degree, (row, col) => powers[col][row / n, row % n]);
            var rhs = Enumerable.Range(0, n * n).Select(row => powers[degree][row / n, row % n]).ToArray();
            var solution = system.Solve(rhs);
            if (solution.Kind == SolutionKind.Inconsistent) continue;
            var coefficients = new Rational[degree + 1];
            for (var k = 0; k < degree; k++) coefficients[k] = -solution.Particular[k];
            coefficients[degree] = Rational.One;
            return LinearOutcome<ImmutableArray<Rational>>.Ok([.. coefficients], "krylov-dependence", LinearExactness.Exact);
        }
        return LinearOutcome<ImmutableArray<Rational>>.Fail(LinearStatus.Unsupported, "minimal-polynomial", "No dependence was found within the dimension bound.");
    }

    /// <summary>
    /// Every rational root of a polynomial with rational coefficients (constant term first), with multiplicity. Small coefficients are searched by the
    /// rational root theorem; past that, the real roots are isolated exactly with a Sturm sequence and the one candidate a/|leading| each isolating
    /// interval can hold is tested exactly, so the list is complete for any coefficient size.
    /// </summary>
    /// <exception cref="ArgumentException">The polynomial is zero, so every number is a root and there is no list to return.</exception>
    public static ImmutableArray<(Rational Root, int Multiplicity)> RationalRoots(IReadOnlyList<Rational> coefficients)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.All(static c => c == Rational.Zero)) throw new ArgumentException("The zero polynomial has every number as a root.", nameof(coefficients));
        var poly = coefficients.ToArray();
        var denominator = poly.Aggregate(BigInteger.One, static (acc, c) => acc * c.Denominator / BigInteger.GreatestCommonDivisor(acc, c.Denominator));
        var integers = poly.Select(c => c.Numerator * (denominator / c.Denominator)).ToList();
        var roots = new List<(Rational, int)>();
        while (integers.Count > 1 && integers[0].IsZero)
        {
            roots.Add((Rational.Zero, 1));
            integers.RemoveAt(0);
        }
        if (roots.Count > 0) roots = [(Rational.Zero, roots.Count)];
        var found = true;
        while (found && integers.Count > 1)
        {
            found = false;
            var lead = BigInteger.Abs(integers[^1]);
            var tail = BigInteger.Abs(integers[0]);
            if (tail > 1_000_000_000_000 || lead > 1_000_000_000_000)
            {
                foreach (var (root, multiplicity) in IsolatedRationalRoots(integers))
                {
                    var existing = roots.FindIndex(r => r.Item1 == root);
                    if (existing >= 0) roots[existing] = (root, roots[existing].Item2 + multiplicity); else roots.Add((root, multiplicity));
                }
                break;
            }
            foreach (var p in Divisors(tail))
                foreach (var q in Divisors(lead))
                    foreach (var sign in new[] { 1, -1 })
                    {
                        var candidate = new Rational(sign * p, q);
                        if (EvaluateAt(integers, candidate) != Rational.Zero) continue;
                        var existing = roots.FindIndex(r => r.Item1 == candidate);
                        if (existing >= 0) roots[existing] = (candidate, roots[existing].Item2 + 1); else roots.Add((candidate, 1));
                        integers = DivideByRoot(integers, candidate);
                        found = true;
                        goto next;
                    }
        next:;
        }
        return [.. roots.OrderBy(static r => r.Item1).Select(static r => (r.Item1, r.Item2))];
    }

    private static Rational EvaluateAt(List<BigInteger> coefficients, Rational x)
    {
        var sum = Rational.Zero;
        for (var k = coefficients.Count - 1; k >= 0; k--) sum = sum * x + new Rational(coefficients[k], 1);
        return sum;
    }

    private static List<BigInteger> DivideByRoot(List<BigInteger> coefficients, Rational root)
    {
        var quotient = new Rational[coefficients.Count - 1];
        var carry = Rational.Zero;
        for (var k = coefficients.Count - 1; k >= 1; k--)
        {
            carry = carry * root + new Rational(coefficients[k], 1);
            quotient[k - 1] = carry;
        }
        var denominator = quotient.Aggregate(BigInteger.One, static (acc, c) => acc * c.Denominator / BigInteger.GreatestCommonDivisor(acc, c.Denominator));
        return [.. quotient.Select(c => c.Numerator * (denominator / c.Denominator))];
    }

    /// <summary>
    /// The rational roots of an integer polynomial (constant term first, nonzero constant term) without factoring its coefficients. A rational root
    /// p/q in lowest terms has q dividing the leading coefficient a, so it is a point of the lattice (1/|a|)Z. Sturm sign counts split the Cauchy
    /// interval until each piece holds one real root and is narrower than 1/|a|; such a piece holds at most one lattice point, which is tested exactly.
    /// A piece with no lattice point in it is dropped at once, since it cannot hold a rational root.
    /// </summary>
    private static List<(Rational Root, int Multiplicity)> IsolatedRationalRoots(List<BigInteger> integers)
    {
        var found = new List<(Rational, int)>();
        if (integers.Count < 2) return found;
        var polynomial = new VoltaMathEngine.Calculus.RPoly(integers.Select(static c => new Rational(c, 1)));
        var sequence = new List<VoltaMathEngine.Calculus.RPoly> { polynomial, polynomial.Derivative() };
        while (!sequence[^1].IsConstant)
        {
            var remainder = sequence[^2].DivRem(sequence[^1]).Remainder;
            if (remainder.IsZero) break;
            sequence.Add(remainder.Neg());
        }
        var lead = BigInteger.Abs(integers[^1]);
        var largest = Rational.Zero;
        for (var k = 0; k < integers.Count - 1; k++)
        {
            var ratio = new Rational(BigInteger.Abs(integers[k]), lead);
            if (ratio > largest) largest = ratio;
        }
        // Cauchy: every root has |x| < 1 + max |a_k / a_n|, so neither end is a root.
        var bound = Rational.One + largest;
        var spacing = new Rational(BigInteger.One, lead);
        var pending = new Stack<(Rational Lower, Rational Upper, int LowerChanges, int UpperChanges)>();
        pending.Push((-bound, bound, SturmChanges(sequence, -bound), SturmChanges(sequence, bound)));
        while (pending.Count > 0)
        {
            var (lower, upper, lowerChanges, upperChanges) = pending.Pop();
            var count = lowerChanges - upperChanges;
            if (count <= 0) continue;
            var first = Ceiling(lower * new Rational(lead, 1));
            var last = Floor(upper * new Rational(lead, 1));
            if (first > last) continue;
            if (count == 1 && upper - lower < spacing)
            {
                for (var m = first; m <= last; m++)
                {
                    var candidate = new Rational(m, lead);
                    if (polynomial.Evaluate(candidate) != Rational.Zero) continue;
                    var multiplicity = 0;
                    var work = integers;
                    while (work.Count > 1 && EvaluateAt(work, candidate) == Rational.Zero) { work = DivideByRoot(work, candidate); multiplicity++; }
                    found.Add((candidate, multiplicity));
                }
                continue;
            }
            var split = NonRootSplit(polynomial, lower, upper);
            var splitChanges = SturmChanges(sequence, split);
            pending.Push((lower, split, lowerChanges, splitChanges));
            pending.Push((split, upper, splitChanges, upperChanges));
        }
        return found;
    }

    /// <summary>A point strictly inside the interval where the polynomial is not zero. The polynomial has finitely many roots, so one of these fractions misses them all.</summary>
    private static Rational NonRootSplit(VoltaMathEngine.Calculus.RPoly polynomial, Rational lower, Rational upper)
    {
        for (var denominator = 2; ; denominator++)
            for (var numerator = denominator / 2; numerator >= 1; numerator--)
            {
                var candidate = lower + (upper - lower) * new Rational(numerator, denominator);
                if (polynomial.Evaluate(candidate) != Rational.Zero) return candidate;
            }
    }

    private static int SturmChanges(List<VoltaMathEngine.Calculus.RPoly> sequence, Rational at)
    {
        var changes = 0;
        var previous = 0;
        foreach (var member in sequence)
        {
            var sign = member.Evaluate(at).Numerator.Sign;
            if (sign == 0) continue;
            if (previous != 0 && sign != previous) changes++;
            previous = sign;
        }
        return changes;
    }

    private static BigInteger Floor(Rational value)
    {
        var quotient = BigInteger.DivRem(value.Numerator, value.Denominator, out var remainder);
        return remainder.Sign < 0 ? quotient - 1 : quotient;
    }

    private static BigInteger Ceiling(Rational value)
    {
        var quotient = BigInteger.DivRem(value.Numerator, value.Denominator, out var remainder);
        return remainder.Sign > 0 ? quotient + 1 : quotient;
    }

    private static IEnumerable<BigInteger> Divisors(BigInteger value)
    {
        if (value.IsZero) { yield return BigInteger.One; yield break; }
        for (BigInteger d = 1; d * d <= value && d < 2_000_000; d++)
            if ((value % d).IsZero)
            {
                yield return d;
                if (d * d != value) yield return value / d;
            }
    }

    /// <summary>One eigenvalue with its algebraic multiplicity and an exact basis of its eigenspace.</summary>
    public sealed record Eigenpair(Rational Value, int AlgebraicMultiplicity, ImmutableArray<ImmutableArray<Rational>> EigenspaceBasis)
    {
        public int GeometricMultiplicity => EigenspaceBasis.Length;
    }

    public sealed record ExactSpectrum(ImmutableArray<Eigenpair> Pairs, int RationalMultiplicity, int Dimension)
    {
        /// <summary>True when every eigenvalue is rational and each eigenspace is as large as its multiplicity.</summary>
        public bool? IsDiagonalizableOverRationals => RationalMultiplicity == Dimension ? Pairs.All(static p => p.GeometricMultiplicity == p.AlgebraicMultiplicity) : false;
    }

    /// <summary>The rational eigenvalues and their eigenspaces. Eigenvalues outside the rationals are not returned; the multiplicity count shows how many were found.</summary>
    public LinearOutcome<ExactSpectrum> RationalSpectrum()
    {
        var polynomial = CharacteristicPolynomial();
        if (!polynomial.IsOk) return LinearOutcome<ExactSpectrum>.Fail(polynomial.Status, "rational-spectrum", polynomial.Diagnostic ?? "No characteristic polynomial.");
        var roots = RationalRoots(polynomial.Value!);
        var pairs = roots.Select(r => new Eigenpair(r.Root, r.Multiplicity, (this - (r.Root * Identity(Rows))).NullSpaceBasis())).ToImmutableArray();
        return LinearOutcome<ExactSpectrum>.Ok(new(pairs, pairs.Sum(static p => p.AlgebraicMultiplicity), Rows), "characteristic-polynomial-rational-roots", LinearExactness.Exact);
    }

    // ---- LU --------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>PA = LU with row pivoting only where a zero pivot forces a swap. L has a unit diagonal.</summary>
    public sealed record ExactLu(ExactMatrix L, ExactMatrix U, ImmutableArray<int> Permutation, int Sign)
    {
        public ExactMatrix PermutationMatrix(int size) => new(size, size, Enumerable.Range(0, size * size).Select(i => Permutation[i / size] == i % size ? Rational.One : Rational.Zero));
    }

    public LinearOutcome<ExactLu> LuDecomposition()
    {
        if (!IsSquare) return LinearOutcome<ExactLu>.Fail(LinearStatus.NotSquare, "lu", "LU factorization here is for square matrices.");
        var n = Rows;
        var u = ToArrays();
        var l = Zero(n, n).ToArrays();
        var perm = Enumerable.Range(0, n).ToArray();
        var sign = 1;
        for (var k = 0; k < n; k++)
        {
            var pivot = -1;
            for (var r = k; r < n; r++) if (u[r][k].Numerator != BigInteger.Zero) { pivot = r; break; }
            if (pivot < 0) return LinearOutcome<ExactLu>.Fail(LinearStatus.Singular, "lu", "A zero column was met, so the matrix is singular.");
            if (pivot != k)
            {
                (u[k], u[pivot]) = (u[pivot], u[k]);
                (l[k], l[pivot]) = (l[pivot], l[k]);
                (perm[k], perm[pivot]) = (perm[pivot], perm[k]);
                sign = -sign;
            }
            for (var r = k + 1; r < n; r++)
            {
                var multiplier = u[r][k] / u[k][k];
                l[r][k] = multiplier;
                for (var c = k; c < n; c++) u[r][c] -= multiplier * u[k][c];
            }
        }
        for (var i = 0; i < n; i++) l[i][i] = Rational.One;
        return LinearOutcome<ExactLu>.Ok(new(FromRows(l), FromRows(u), [.. perm], sign), "lu-first-nonzero-pivot", LinearExactness.Exact);
    }

    /// <summary>True when the matrix is symmetric (A equals its transpose).</summary>
    public bool IsSymmetric() => IsSquare && Equals(Transpose());
}
